"""The standalone gxtb development executable (before the xtb --gxtb interface)."""

from __future__ import annotations

from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import (
    ChargeSpinPopulations,
    MolecularOrbitals,
    Polarizability,
    QMModelChemistry,
    QMTaskRequest,
    Status,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
    _finite_number,
    _last_group,
    _last_number,
    _source_atom_order,
    _state_integer,
    _xtb_atomic_table,
    extract_xtb_bond_orders,
    legacy_orbital_table,
    spin_orbitals,
    xtb_energy,
)
from molop.io.logic.xtb.output.parsers._xtb_output_patterns import XTB_FLOAT_PATTERN, scalar_record
from molop.unit import atom_ureg


def _rows(pattern: str) -> MolOPPattern:
    return MolOPPattern(content_pattern="(?im)" + pattern, content_repeat=0)


# Both 1.0 and 1.1 identify themselves with a build date, not a release number.
_VERSION = _rows(
    r"(?<=(?P<leading>^[ \t]*(?:preliminary[ \t]+)?))g-?xtb(?:\(EEQ BC\))?[ \t]+version\b"
    r"(?:[ \t]*:[ \t]*(?P<value>[^\r\n]*))?"
)
_COORD = _rows(r"^[ \t]*coord file:[ \t]*(?P<value>[^\r\n]+)")
_CHARGE = scalar_record(r"charge(?=[ \t]|$)")
_OPEN = scalar_record(r"nopen(?=[ \t]|$)")
_UKS = _rows(r"^[ \t]*UKS[ \t]*\?[ \t]+(?P<value>[TF])[ \t]*$")
_TEL = _rows(r"^[ \t]*Tel\(K\)[ \t]+(?P<value>\S+)[ \t]*$")
_TOTAL = scalar_record(r"total\b(?![ \t]+WBO\b)")
_TIME = scalar_record(r"wall time for total\b", r"[ \t]+s")
_GRADIENT = scalar_record(r"norm of gradient\b")
_EIGENVALUES = _rows(r"^[ \t]*(?:(?P<spin>alpha|beta)[ \t]+)?eigenvalues[ \t]*$")
_CHARGES = _rows(r"^[ \t]*CN[ \t]+q_CN[ \t]+CN\(basis\)[ \t]+q[ \t]*$")
_CHARGE_ROW = _rows(
    rf"^[ \t]*(?P<index>\d+)[ \t]+(?P<symbol>[A-Za-z]+)(?:[ \t]+{XTB_FLOAT_PATTERN}){{3}}"
    rf"[ \t]+(?P<charge>{XTB_FLOAT_PATTERN})[ \t]*$"
)
_DENSITY_HEADER = _rows(r"^[ \t]*ord[ \t]+CN[ \t]+Z[ \t]+Nel[ \t]+s[ \t]+p[ \t]+d[ \t]+f[ \t]*$")
_DENSITY_ROW = _rows(
    rf"^[ \t]*##[ \t]+(?P<index>\d+)[ \t]+(?P<symbol>[A-Za-z]+)"
    rf"(?:[ \t]+{XTB_FLOAT_PATTERN}){{7}}[ \t]+a\+b[ \t]+dens[ \t]*$"
)
_DIPOLE = _rows(
    r"^[ \t]*dipole moment[ \t]+X[ \t]+Y[ \t]+Z[ \t]*\n"
    r"(?P<values>[^\r\n]+?)[ \t]+total[ \t]+\(au/Debye\)"
)


def ensure_gxtb_content(text: str) -> None:
    if not _VERSION.search(text[:20_000]):
        raise FormatMismatchError("Missing standalone g-xTB version banner.")


def locate_gxtb_runs(text: str) -> tuple[LocatedSourceSegment, ...]:
    versions = _VERSION.find_matches(text)
    if any(not (version["value"] or "").strip() for version in versions):
        raise ParseError("Missing g-xTB version in run banner")
    starts = [0]
    for index, version in enumerate(versions):
        following = versions[index + 1].start("leading") if index + 1 < len(versions) else len(text)
        # The coordinate name belongs to the following run and precedes its banner.
        coord = _COORD.search(text, version.end(), following)
        if (
            coord
            and _TOTAL.search(text, version.end(), coord.start())
            and (
                following == len(text)
                or _TOTAL.search(text, coord.end(), following)
                or _COORD.search(text, coord.end(), following)
            )
        ):
            raise ParseError("Missing g-xTB version after a new coordinate file")
        if following < len(text):
            starts.append(coord.start() if coord else following)
    starts.append(len(text))
    return tuple(
        LocatedSourceSegment(segment=block, frames=(block,))
        for block in (LocatedTextBlock(a, b) for a, b in zip(starts, starts[1:], strict=False))
    )


def extract_gxtb_metadata(text: str) -> dict[str, Any]:
    unpaired = _state_integer(_last_group(_OPEN, text), "unpaired electron count")
    if unpaired < 0:
        raise ValueError("g-xTB nopen cannot be negative")
    spin = {"F": "restricted", "T": "unrestricted"}.get((_last_group(_UKS, text) or "").upper())
    lower = text.lower()
    tasks = []
    if "g r a d i e n t" in lower or _GRADIENT.search(text):
        tasks.append(QMTaskRequest(task_type="gradient", derivative_order=1))
    if "numerical hessian" in lower or "vibrational frequencies" in lower:
        tasks.append(QMTaskRequest(task_type="freq", derivative_order=2))
    temperature = _last_number(_TEL, text)
    return {
        "qm_software": "g-xTB",
        "qm_software_version": _last_group(_VERSION, text),
        "method": "g-xTB",
        "model_chemistry": QMModelChemistry(
            method_family="SEMIEMPIRICAL", method="g-xTB", spin_treatment=spin
        ),
        "task_requests": tasks or [QMTaskRequest(task_type="sp", derivative_order=0)],
        "input_file_name": _last_group(_COORD, text) or "",
        "charge": _state_integer(_last_group(_CHARGE, text), "charge"),
        "multiplicity": unpaired + 1,
        "electron_temperature": temperature * atom_ureg.kelvin if temperature is not None else None,
    }


def extract_gxtb_status(text: str) -> dict[str, Any]:
    lower = text.lower()
    seconds = _last_number(_TIME, text)
    if seconds is not None and seconds < 0:
        seconds = None
    energy = _last_number(_TOTAL, text)
    failed = any(
        word in lower for word in ("scf failed", "scf not converged", "scf did not converge")
    )
    stopped = failed or any(
        word in lower for word in ("error stop", "abnormal termination", "fatal error")
    )
    return {
        "status": Status(
            scf_converged=False if failed else True if energy is not None else None,
            normal_terminated=False
            if stopped
            else True
            if seconds is not None and energy is not None
            else None,
        ),
        "wall_time": seconds * atom_ureg.second if seconds is not None else None,
    }


def _orbitals(text: str) -> MolecularOrbitals | None:
    headers = _EIGENVALUES.find_matches(text)
    if not headers:
        return None
    spins = [(header.group("spin") or "").lower() for header in headers]
    if spins == ["alpha", "beta"]:
        alpha = legacy_orbital_table(text[headers[0].end() : headers[1].start()])
        beta = legacy_orbital_table(text[headers[1].end() :])
        return spin_orbitals(alpha, beta) if alpha and beta else None
    if spins == [""] and (table := legacy_orbital_table(text[headers[0].end() :])):
        return MolecularOrbitals.from_spatial_orbitals(*table, closed_shell=True)
    return None


def gxtb_charge_table(text: str) -> tuple[list[int], dict[str, list[float]]]:
    if header := _CHARGES.search(text):
        return _xtb_atomic_table(text[header.end() :], _CHARGE_ROW, require_end=True)
    return [], {}


def gxtb_source_atoms(text: str) -> list[int]:
    charges = gxtb_charge_table(text)[0]
    # A damaged EEQ table need not lose the independently indexed atomic
    # density table between its own header and the Wiberg section.
    if header := _DENSITY_HEADER.search(text):
        end = text.find("largest Wiberg", header.end())
        if end >= 0:
            body = text[header.end() : end].strip()
            numbers, _ = _xtb_atomic_table(body, _DENSITY_ROW)
            if len(numbers) == len(body.splitlines()):
                return _source_atom_order(numbers, charges)
    return charges


def extract_gxtb_energy(text: str, *, capture_source_evidence: bool) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    rows = _TOTAL.find_matches(text)
    if rows and (energy := _finite_number(rows[-1].group("value"))) is not None:
        fields["energies"] = xtb_energy(
            energy, rows[-1].group().strip(), "g-xTB", capture_source_evidence
        )
    if (norm := _last_number(_GRADIENT, text)) is not None:
        fields["final_gradient_norm"] = norm * atom_ureg.Unit("hartree / bohr")
    return fields


def extract_gxtb_electronic(text: str, expected: list[int] | None = None) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    atoms, values = gxtb_charge_table(text)
    if atoms and (not expected or atoms == expected):
        fields["charge_spin_populations"] = ChargeSpinPopulations.model_validate(
            {
                "populations": {
                    "eeq_bc_charges": {
                        "scheme": "eeq_bc",
                        "quantity": "charge",
                        "values": values["charge"],
                        "source_label": "EEQ (BC) charges: q",
                    }
                }
            }
        )
    # Exclude the setup dipole of the EEQ model.
    if (start := _EIGENVALUES.search(text)) and (dipole := _DIPOLE.search(text, start.end())):
        parts = [_finite_number(token) for token in dipole.group("values").split()]
        if len(parts) == 3 and None not in parts:
            fields["polarizability"] = Polarizability(
                dipole=np.asarray(parts, dtype=float) * atom_ureg.elementary_charge * atom_ureg.bohr
            )
    atoms = expected or atoms
    if orders := extract_xtb_bond_orders(text, 0, atoms=atoms):
        orders["wiberg_bond_order"].metadata["source_program"] = "g-xTB"
        fields["bond_orders"] = orders
    if orbitals := _orbitals(text):
        fields["molecular_orbitals"] = orbitals
    return fields
