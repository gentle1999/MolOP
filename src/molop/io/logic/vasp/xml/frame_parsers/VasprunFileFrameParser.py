"""Project one VASP ionic calculation into the shared frame model."""

from __future__ import annotations

from collections.abc import Mapping
from enum import Enum, auto
from typing import Any, cast
from xml.etree.ElementTree import Element

import numpy as np

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext, _HasParseMethod
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.codec_exceptions import ParseError
from molop.io.logic.qm.derivatives import finite_number
from molop.io.logic.vasp.common import validate_vasp_unit, vasp_energies
from molop.io.logic.vasp.xml.frame_models.VasprunFileFrame import (
    VasprunFileFrameDisk,
    VasprunFileFrameMemory,
)
from molop.unit import atom_ureg


class VasprunParsePhase(Enum):
    STRUCTURE = auto()
    ENERGY = auto()
    DERIVATIVES = auto()
    DONE = auto()


def _check_units(item: Element, field: str) -> None:
    for key, value in item.attrib.items():
        if key.lower() in {"unit", "units"}:
            validate_vasp_unit(field, value)


def _array(step: Element, name: str, count: int, path: str = "") -> np.ndarray:
    arrays = step.findall(f"{path}varray[@name='{name}']")
    if len(arrays) != 1 or len(arrays[0]) != count:
        raise ParseError(f"Missing, duplicate or incomplete vasprun.xml {name} array")
    _check_units(arrays[0], name)
    rows = []
    for v in arrays[0]:
        if v.attrib:
            _check_units(v, name)
        rows.append((v.text or "").split())
    if any(len(row) != 3 for row in rows):
        raise ParseError(f"Expected triplets in vasprun.xml {name}")
    return np.asarray([[finite_number(s) for s in row] for row in rows])


def _scalar(step: Element, name: str, parent: str = "energy") -> float | None:
    entries = step.findall(f"{parent}/i[@name='{name}']")
    if not entries:
        return None
    if len(entries) != 1:
        raise ParseError(f"Duplicate vasprun.xml {name}")
    _check_units(entries[0], "energy")
    return finite_number(entries[0].text or "")


def _energies(step: Element, cell: PeriodicCell, pressure: float, evidence: bool) -> dict[str, Any]:
    """Recover OUTCAR totals while retaining the original XML values as evidence."""
    if sum(bool(len(section)) for section in step.findall("energy")) > 1:
        raise ParseError("Multiple ionic energy tables in a vasprun.xml calculation")
    for section in step.findall("energy") + step.findall("scstep/energy"):
        _check_units(section, "energy")
    printed = {
        "free_energy": _scalar(step, "e_fr_energy"),
        "energy_without_entropy": _scalar(step, "e_wo_entrp"),
        "energy_sigma_zero": _scalar(step, "e_0_energy"),
    }
    if all(value is None for value in printed.values()):
        return {}
    pv = 0.0
    if pressure:
        pv = (atom_ureg.Quantity(pressure, "kbar") * cell.volume).m_as("eV")
    free = printed["free_energy"]
    if free is not None:
        free -= pv
    # Older VASP versions can mislabel the entropy contribution as E0.
    # Apply only the final pre-ionic SCF *difference* to the ionic free
    # energy, which may contain additional terms (e.g. dispersion).
    scf = step.find("scstep")
    scf_free = _scalar(scf, "e_fr_energy") if scf is not None and free is not None else None

    def corrected(field: str, label: str) -> float | None:
        value = printed[field]
        if value is None:
            return None
        if scf is not None and scf_free is not None and free is not None:
            target = _scalar(scf, label)
            if target is not None:
                return free + (target - scf_free)
        return value - pv

    return vasp_energies(
        free=free,
        without_entropy=corrected("energy_without_entropy", "e_wo_entrp"),
        sigma_zero=corrected("energy_sigma_zero", "e_0_energy"),
        evidence=evidence,
        printed=printed,
    )


class VasprunFileFrameParserMixin:
    def _parse_block_to_result(self, context: FrameParseContext) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        records = context.source_records
        if not records or not isinstance(step := records.get("step"), Element):
            raise ParseError("Expected an indexed vasprun.xml ionic step")
        atoms = records["atoms"]
        result = ModelParseResult()
        phase = VasprunParsePhase.STRUCTURE
        while phase is not VasprunParsePhase.DONE:
            if phase is VasprunParsePhase.STRUCTURE:
                if (
                    len(step.findall("structure")) != 1
                    or len(step.findall("structure/crystal")) != 1
                ):
                    raise ParseError("Missing or duplicate vasprun.xml ionic structure")
                cell = PeriodicCell(vectors=_array(step, "basis", 3, "structure/crystal/"))
                fractional = _array(step, "positions", len(atoms), "structure/")
                result.update(
                    {
                        "atoms": list(atoms),
                        "coords": cell.to_cartesian(fractional),
                        "periodic_cell": cell,
                    }
                )
                if parser.capture_source_evidence:
                    result.update(
                        {
                            "coordinate_source": "observed",
                            "coordinate_provenance": "vasprun.xml calculation/structure positions @ crystal basis",
                        }
                    )
                if (masses := records.get("masses")) is not None:
                    result.update(
                        {
                            "atomic_masses": masses.copy(),
                            "atomic_masses_source": "vasprun_atomtypes",
                        }
                    )
                phase = (
                    VasprunParsePhase.DONE
                    if parser.only_extract_structure
                    else VasprunParsePhase.ENERGY
                )
            elif phase is VasprunParsePhase.ENERGY:
                result.update(
                    _energies(
                        step,
                        result.fields["periodic_cell"],
                        records["pstress"],
                        parser.capture_source_evidence,
                    )
                )
                if (fermi := _scalar(step, "efermi", "dos")) is not None:
                    result.set("fermi_energy", fermi * atom_ureg.eV)
                phase = VasprunParsePhase.DERIVATIVES
            elif phase is VasprunParsePhase.DERIVATIVES:
                if step.find("varray[@name='forces']") is not None:
                    result.set(
                        "forces",
                        _array(step, "forces", len(atoms)) * atom_ureg.eV / atom_ureg.angstrom,
                    )
                    result.set("forces_orientation", "source")
                    if parser.capture_source_evidence:
                        result.set("force_source_field", "vasprun.xml calculation/forces")
                if (
                    records.get("isif") not in (0, 1)
                    and step.find("varray[@name='stress']") is not None
                ):
                    result.set("stress", _array(step, "stress", 3) * atom_ureg.kbar)
                phase = VasprunParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected vasprun.xml phase {phase}")
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        try:
            return self._parse_block_to_result(context).model_data()
        except ParseError:
            raise
        except ValueError as exc:
            raise ParseError(f"Invalid vasprun.xml calculation: {exc}") from exc


class VasprunFileFrameParserMemory(
    VasprunFileFrameParserMixin, BaseFrameParser[VasprunFileFrameMemory]
):
    _file_frame_class_ = VasprunFileFrameMemory


class VasprunFileFrameParserDisk(
    VasprunFileFrameParserMixin, BaseFrameParser[VasprunFileFrameDisk]
):
    _file_frame_class_ = VasprunFileFrameDisk
