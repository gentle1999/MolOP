"""WFN Gaussian primitive assignments and orbital coefficient blocks."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from enum import Enum, auto
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import (
    Energies,
    EnergyObservation,
    GaussianBasis,
    GaussianBasisFunction,
    Wavefunction,
)
from molop.io.base_models.ParseContainers import TextParseContext
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.wavefunction.parsers._common import (
    atomic_number,
    export_flags,
    export_state,
    integer,
    number,
    orbital_fields,
    powers,
)
from molop.io.logic.wavefunction.parsers._wfn_components import WFN_COMPONENTS
from molop.unit import atom_ureg


_HEADER = MolOPPattern(
    content_pattern=(
        r"(?i)^[ \t]*GAUSSIAN\s+(?P<mo>\d+)\s+MOL\s+ORBITALS(?:\s+|(?=[0-9]{7}\s))"
        r"(?P<prim>\d+)\s+PRIMITIVES\s+(?P<centers>\d+)\s+NUCLEI\b"
    )
)
_CENTER = MolOPPattern(
    content_pattern=(
        r"(?i)^(?P<symbol>[a-z]+)\s*\d*\s*\(CENT(?:RE|ER)\s*(?P<id>\d+)\)"
        r"(?P<xyz>.+?)\s*CHARGE\s*=\s*(?P<charge>\S+)\s*$"
    )
)
_ORBITAL = MolOPPattern(
    content_pattern=(
        r"(?i)^MO\s*(?P<id>\d+)\b.*?\bOCC\s*NO\.?\s*=\s*(?P<occ>\S+)"
        r"\s+ORB\.?\s*ENERGY\s*=\s*(?P<energy>\S+)"
    )
)
_ENERGY = MolOPPattern(content_pattern=r"(?i)^(?P<label>.*?)\bENERGY\s*=\s*(?P<value>\S+)")
_VIRIAL = MolOPPattern(content_pattern=r"(?i)\bVIRIAL[^=]*=\s*(?P<value>\S+)")
_SPINS: dict[int, OrbitalSpin] = {1: "alpha", 2: "beta", 3: "alpha_beta"}


def is_pyscf_wfn(text: str) -> bool:
    return text[:128].lstrip("\ufeff \t\r\n").startswith("From PySCF")


def wfn_header(text: str) -> tuple[int, int, int, int]:
    prefix = text[:4096].lstrip("\ufeff")
    header = _HEADER.search(prefix)
    if header is None or prefix[: header.start()].strip().count("\n") > 0:
        raise FormatMismatchError("Missing WFN Gaussian orbital and primitive counts")
    return (
        integer(header.group("mo")),
        integer(header.group("prim")),
        integer(header.group("centers")),
        header.end() + len(text[:4096]) - len(prefix),
    )


def _next(lines: Iterator[str], section: str) -> str:
    line = next(lines, None)
    if line is None:
        raise ValueError(f"Incomplete WFN {section}")
    return line


def _floats(line: str, width: int) -> list[float]:
    """Accept free form, adjacent Fortran fields and D exponents."""
    try:
        return [number(token) for token in line.split()]
    except ValueError:
        line = line.strip()
        padded = line.rjust(((len(line) + width - 1) // width) * width)
        return [number(padded[i : i + width]) for i in range(0, len(padded), width)]


def _assignments(lines: Iterator[str], count: int, label: str) -> list[int]:
    values: list[int] = []
    while len(values) < count:
        line = _next(lines, label).upper().replace("CENTER", "CENTRE")
        if not line.startswith(label):
            raise ValueError(f"Expected WFN {label}")
        body = line[len(label) :]
        tokens = body.split()
        if any(len(token) > 3 for token in tokens):
            # The standard 20I3 record can run adjacent three-digit ids together.
            body = line[20:] if len(line) >= 20 and not line[len(label) : 20].strip() else body
            body = body.rjust(((len(body) + 2) // 3) * 3)
            tokens = [body[i : i + 3] for i in range(0, len(body), 3)]
        values.extend(integer(token) for token in tokens)
    if len(values) != count:
        raise ValueError(f"WFN {label} length disagrees with primitive count")
    return values


def _basis(lines: Iterator[str], count: int, centers: int) -> GaussianBasis:
    indices = _assignments(lines, count, "CENTRE ASSIGNMENTS")
    codes = _assignments(lines, count, "TYPE ASSIGNMENTS")
    exponents: list[float] = []
    while len(exponents) < count:
        line = _next(lines, "EXPONENTS")
        if not line.upper().startswith("EXPONENTS"):
            raise ValueError("Expected WFN EXPONENTS")
        exponents.extend(_floats(line[9:], 14))
    if len(exponents) != count:
        raise ValueError("WFN EXPONENTS length disagrees with primitive count")
    functions = []
    for i, (center, code) in enumerate(zip(indices, codes, strict=True)):
        if not 1 <= center <= centers or not 1 <= code <= len(WFN_COMPONENTS):
            raise ValueError(f"Invalid WFN primitive center {center} or type {code}")
        component = WFN_COMPONENTS[code - 1]
        functions.append(
            GaussianBasisFunction(
                center_index=center - 1,
                shell_index=i,
                primitive_start=i,
                primitive_count=1,
                angular_momentum=len(component),
                cartesian_powers=powers(component),
                source_type_code=code,
            )
        )
    return GaussianBasis(
        functions=functions,
        exponents=np.asarray(exponents) * atom_ureg.Unit("bohr**-2"),
        contraction_coefficients=np.ones(count),
        normalization="included_in_mo_coefficients",
    )


class WFNParsePhase(Enum):
    CENTERS = auto()
    PRIMITIVES = auto()
    ORBITALS = auto()
    FOOTER = auto()
    DONE = auto()


def _lines(stream: TextParseContext) -> Iterator[str]:
    while stream.cursor < len(stream.source):
        if row := stream.readline().strip():
            yield row


def _run_centers_phase(lines: Iterator[str], ncenters: int, fields: dict[str, Any]) -> list[float]:
    atoms, coords, charges = [], [], []
    for i in range(ncenters):
        center = _CENTER.match(_next(lines, "nuclear coordinates"))
        if not center or integer(center.group("id")) != i + 1:
            raise ValueError(f"Invalid WFN center {i + 1}")
        xyz = _floats(center.group("xyz"), 12)
        if len(xyz) != 3:
            raise ValueError("WFN centers need three Cartesian coordinates")
        atoms.append(atomic_number(center.group("symbol")))
        coords.append(xyz)
        charges.append(number(center.group("charge")))
    fields.update(
        atoms=atoms,
        coords=(np.asarray(coords) * atom_ureg.bohr).to("angstrom"),
    )
    return charges


@dataclass(slots=True)
class _Orbitals:
    matrix: np.ndarray
    indices: list[int]
    energies: list[float]
    occupations: list[float]


_NEXT_RECORD = MolOPPattern(content_pattern=r"(?i)^[ \t]*(?:(?:CAN)?MO[ \t]*\d|END[ \t]+DATA\b)")


def _coefficients(stream: TextParseContext, nprim: int) -> np.ndarray:
    # Most writers separate all coefficients. Parse one MO at a time and
    # use 16-column records only when the Fortran fields touch.
    marker = _NEXT_RECORD.search(stream.source, stream.cursor)
    if marker is None:
        raise ValueError("Missing WFN END DATA")
    block = stream.source[stream.cursor : marker.start()]
    stream.cursor = marker.start()
    if "_" in block or not block.isascii():
        raise ValueError("Invalid WFN orbital coefficients")
    try:
        row = np.asarray(block.replace("D", "E").replace("d", "e").split(), dtype=float)
    except ValueError:
        row = np.asarray([v for line in block.splitlines() for v in _floats(line, 16)])
    if row.size != nprim:
        raise ValueError(f"Expected {nprim} WFN orbital coefficients, found {row.size}")
    return row


def _run_orbitals_phase(
    stream: TextParseContext, lines: Iterator[str], nmo: int, nprim: int
) -> _Orbitals:
    if nmo * nprim > len(stream.source):
        raise ValueError("Incomplete WFN coefficient matrix")
    matrix = np.empty((nmo, nprim))
    indices, energies, occupations = [], [], []
    for i in range(nmo):
        header = _next(lines, "orbital header")
        mo = _ORBITAL.match(header)
        if mo:
            indices.append(integer(mo.group("id")))
            occupations.append(number(mo.group("occ")))
            energies.append(number(mo.group("energy")))
        elif header.upper().startswith("CANMO "):
            indices.append(integer(header.split()[1]))
        else:
            raise ValueError(f"Expected WFN orbital {i + 1}")
        matrix[i] = _coefficients(stream, nprim)
    if _next(lines, "END DATA").upper() != "END DATA":
        raise ValueError("Missing WFN END DATA")
    if not np.isfinite(matrix).all():
        raise ValueError("Non-finite WFN orbital coefficient")
    return _Orbitals(matrix, indices, energies, occupations)


def _run_footer_phase(
    text: str,
    lines: Iterator[str],
    fields: dict[str, Any],
    orbitals: _Orbitals,
    *,
    evidence: bool,
) -> tuple[list[OrbitalSpin], float | None, set[str]]:
    nmo = len(orbitals.indices)
    energies = orbitals.energies
    spins: list[OrbitalSpin] = ["unknown"] * nmo
    virial = None
    pyscf = is_pyscf_wfn(text)
    flags = _title_flags(text)
    if "no-mo-energy" in flags:
        energies.clear()
    energy_seen = ratio_seen = spins_seen = False
    for line in lines:
        if line.startswith(("#", "!")):
            continue
        if _HEADER.match(line):
            raise ValueError("Multiple WFN wavefunctions in one file")
        if _NEXT_RECORD.match(line) or line[0] in "+-.0123456789":
            raise ValueError("Unexpected WFN orbital data after END DATA")
        energy = _ENERGY.match(line)
        ratio = _VIRIAL.search(line)
        if (energy and energy_seen) or (ratio and ratio_seen):
            raise ValueError("Duplicate WFN energy or virial ratio")
        energy_seen |= energy is not None
        ratio_seen |= ratio is not None
        if "no-total" not in flags and energy:
            energy_hartree = number(energy.group("value"))
            label = energy.group("label").strip()
            # PySCF's WFN writer emits a literal zero/zero footer, even
            # when its caller supplied no total energy or virial ratio.
            if (
                pyscf
                and label.upper() in {"RHF", "ALDET"}
                and energy_hartree == 0
                and ratio
                and number(ratio.group("value")) == 0
            ):
                if label.upper() == "ALDET" and energies and not any(energies):
                    energies.clear()
                continue
            if label and label.upper() != "TOTAL":
                fields["method"] = label
            value = energy_hartree * atom_ureg.hartree
            observations = (
                [
                    EnergyObservation(
                        method=fields.get("method", "WFN"),
                        quantity_semantics="total_energy",
                        value=value,
                        source_label=line,
                    )
                ]
                if evidence
                else []
            )
            fields["energies"] = Energies(electronic_energy=value, observations=observations)
        if "no-virial" not in flags and ratio:
            virial = number(ratio.group("value"))
        if line.upper().startswith("$MOSPIN"):
            if spins_seen or line.upper().split() not in (["$MOSPIN"], ["$MOSPIN", "$END"]):
                raise ValueError("Invalid or repeated WFN $MOSPIN header")
            spins_seen = True
            codes: list[int] = []
            while len(codes) < nmo:
                codes.extend(integer(token) for token in _next(lines, "$MOSPIN").split())
            if len(codes) != nmo or not set(codes) <= _SPINS.keys():
                raise ValueError("Invalid WFN $MOSPIN assignments")
            spins = [_SPINS[code] for code in codes]
    return spins, virial, flags


def _assemble_wavefunction(
    orbitals: _Orbitals,
    basis: GaussianBasis,
    charges: list[float],
    spins: list[OrbitalSpin],
    virial: float | None,
    flags: set[str],
) -> Wavefunction:
    nmo = len(orbitals.indices)
    indices, energies, occupations = orbitals.indices, orbitals.energies, orbitals.occupations
    # Gaussian UHF WFN writes the occupied beta set after the full alpha
    # index range. A gap alone cannot distinguish this from omitted levels.
    breaks = [i for i in range(1, nmo) if indices[i] > indices[i - 1] + 1]
    inferred = False
    if (
        "unknown" in spins
        and len(breaks) == 1
        and len(energies) == nmo
        and all(0 <= occ <= 1 for occ in occupations)
        and energies[breaks[0]] < energies[breaks[0] - 1]
    ):
        split = breaks[0]
        spins = ["alpha" if i < split else "beta" for i in range(nmo)]
        inferred = True
    return Wavefunction(
        source_format="wfn",
        basis=basis,
        nuclear_charges=np.asarray(charges),
        coefficients=orbitals.matrix,
        orbital_kind="natural" if "natural" in flags else "molecular",
        source_indices=indices,
        occupations=np.asarray(occupations) if occupations else None,
        energies=np.asarray(energies) * atom_ureg.hartree if energies else None,
        spins=spins,
        spin_resolved="alpha" in spins or "beta" in spins,
        virial_ratio=virial,
        spin_assignment="orbital_indices"
        if inferred
        else "unknown"
        if "unknown" in spins
        else "reported",
        occupancy_origin="observed" if occupations else "unknown",
    )


def _title_flags(text: str) -> set[str]:
    return export_flags(text[:4096].lstrip("\ufeff \t\r\n").partition("\n")[0])


def extract_wfn(text: str, *, structure_only: bool, evidence: bool) -> dict[str, Any]:
    nmo, nprim, ncenters, offset = wfn_header(text)
    if not ncenters or not nprim or not nmo:
        raise ValueError("WFN counts must be positive")
    stream = TextParseContext(text)
    stream.cursor = offset
    stream.readline()
    lines = _lines(stream)
    fields: dict[str, Any] = {}
    charges: list[float] = []
    basis = None
    orbitals = None
    phase = WFNParsePhase.CENTERS
    while phase is not WFNParsePhase.DONE:
        if phase is WFNParsePhase.CENTERS:
            charges = _run_centers_phase(lines, ncenters, fields)
            if structure_only:
                fields.update(export_state(_title_flags(text)))
            phase = WFNParsePhase.DONE if structure_only else WFNParsePhase.PRIMITIVES
        elif phase is WFNParsePhase.PRIMITIVES:
            basis = _basis(lines, nprim, ncenters)
            phase = WFNParsePhase.ORBITALS
        elif phase is WFNParsePhase.ORBITALS:
            orbitals = _run_orbitals_phase(stream, lines, nmo, nprim)
            phase = WFNParsePhase.FOOTER
        elif phase is WFNParsePhase.FOOTER:
            assert basis is not None and orbitals is not None
            spins, virial, flags = _run_footer_phase(
                text, lines, fields, orbitals, evidence=evidence
            )
            wf = _assemble_wavefunction(orbitals, basis, charges, spins, virial, flags)
            fields.update(orbital_fields(wf, effective_charges=True, flags=flags))
            phase = WFNParsePhase.DONE
        else:
            raise AssertionError(f"Unexpected WFN phase {phase!r}")
    return fields
