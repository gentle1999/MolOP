from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from enum import Enum, auto
from pathlib import Path
from typing import Any, cast

import numpy as np
from openbabel import pybel

from molop.io.codec_exceptions import ParseError
from molop.io.codec_types import ParseOptions, ParseResult, ReaderCodec, StructureLevel
from molop.io.codecs._shared.reader_helpers import _parse_options_from_kwargs
from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameDisk
from molop.io.logic.coords.models.XYZFile import XYZFileDisk
from molop.unit import atom_ureg


_OPENBABEL_FORMAT_ID = "openbabel"
_FALLBACK_FORMATS = ("sdf", "mol", "mol2", "pdb", "xyz", "smi", "cml")


def _candidate_formats(path: str | Path) -> list[str]:
    suffix = Path(path).suffix.lower().lstrip(".")
    candidates: list[str] = []
    if suffix and suffix in pybel.informats:
        candidates.append(suffix)
    for infmt in _FALLBACK_FORMATS:
        if infmt in pybel.informats and infmt not in candidates:
            candidates.append(infmt)
    return candidates


def _best_effort_charge(mol: pybel.Molecule) -> int:
    for attr in ("charge", "formalcharge"):
        if hasattr(mol, attr):
            try:
                return int(getattr(mol, attr))
            except (TypeError, ValueError):
                pass
    try:
        return int(mol.OBMol.GetTotalCharge())
    except Exception:
        return 0


def _best_effort_multiplicity(mol: pybel.Molecule) -> int:
    for attr in ("spin", "multiplicity"):
        if hasattr(mol, attr):
            try:
                value = int(getattr(mol, attr))
                if value:
                    return value
            except (TypeError, ValueError):
                pass
    try:
        value = int(mol.OBMol.GetTotalSpinMultiplicity())
        if value:
            return value
    except Exception:
        pass
    return 1


def _read_molecule(path: str, infmt: str, *, last: bool) -> tuple[int, pybel.Molecule] | None:
    selected = None
    try:
        mol_iter = cast(Iterator[pybel.Molecule], pybel.readfile(infmt, path))
    except Exception:
        return None
    try:
        for index, mol in enumerate(mol_iter):
            if mol is None:
                continue
            if mol.OBMol.NumAtoms():
                selected = index, mol
                if not last:
                    break
    except Exception:
        return None
    return selected


class OpenBabelParsePhase(Enum):
    FORMAT = auto()
    MOLECULE = auto()
    FRAME = auto()
    DONE = auto()


def _run_frame_phase(
    path: str, index: int, mol: pybel.Molecule, options: ParseOptions
) -> XYZFileDisk:
    # pybel builds all Atom wrappers on every access to mol.atoms.
    source_atoms = mol.atoms
    atoms = [atom.atomicnum for atom in source_atoms]
    coords = np.asarray([atom.coords for atom in source_atoms], dtype=float)
    charge = options.total_charge if options.total_charge is not None else _best_effort_charge(mol)
    multiplicity = (
        options.total_multiplicity
        if options.total_multiplicity is not None
        else _best_effort_multiplicity(mol)
    )
    frame = XYZFileFrameDisk(
        atoms=atoms,
        coords=coords * atom_ureg.angstrom,
        charge=charge,
        multiplicity=multiplicity,
        topology_reconstruction_backend=options.graph_reconstruction_backend,
        topology_reconstruction_failure_policy=options.reconstruction_failure_policy,
        topology_make_dative_bonds=options.make_dative_bonds,
        topology_make_stereochemistry=options.make_stereochemistry,
    )
    frame._source_frame_index = index
    frame.file_path = path
    file = XYZFileDisk(
        charge=charge,
        multiplicity=multiplicity,
    )
    file.file_path = path
    file._source_size_bytes = Path(path).stat().st_size
    file.append(frame)
    return file


@dataclass
class _OpenBabelFallbackReader:
    format_id: str = _OPENBABEL_FORMAT_ID
    extensions: frozenset[str] = frozenset()
    priority: int = -10_000

    def probe_file_format(self, path: str | Path) -> bool:
        _ = path
        return True

    def read(self, path: str | Path, **kwargs: Any) -> ParseResult[object]:
        path_str = str(path)
        options = _parse_options_from_kwargs(kwargs)
        formats = iter(_candidate_formats(path_str))
        phase = OpenBabelParsePhase.FORMAT
        infmt = ""
        selected = None
        file = None
        while phase is not OpenBabelParsePhase.DONE:
            if phase is OpenBabelParsePhase.FORMAT:
                infmt = next(formats, "")
                if not infmt:
                    raise ParseError(f"OpenBabel could not parse {path_str}.")
                phase = OpenBabelParsePhase.MOLECULE
            elif phase is OpenBabelParsePhase.MOLECULE:
                selected = _read_molecule(path_str, infmt, last=options.only_last_frame)
                phase = (
                    OpenBabelParsePhase.FRAME
                    if selected is not None
                    else OpenBabelParsePhase.FORMAT
                )
            elif phase is OpenBabelParsePhase.FRAME:
                assert selected is not None
                file = _run_frame_phase(path_str, *selected, options)
                phase = OpenBabelParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected Open Babel phase {phase!r}")
        assert file is not None
        return ParseResult(value=file, level=StructureLevel.COORDS, detected_format=infmt)


def register_openbabel_fallback_reader(registry=None) -> None:
    from molop.io.codec_registry import Registry, default_registry

    reg: Registry = default_registry if registry is None else registry

    def factory() -> ReaderCodec:
        return _OpenBabelFallbackReader()

    with reg._registration("openbabel") as needed:
        if needed:
            reg.register_openbabel_fallback(factory)


__all__ = ["register_openbabel_fallback_reader"]
