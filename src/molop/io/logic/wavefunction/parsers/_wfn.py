"""WFN Gaussian primitive assignments and orbital coefficient blocks."""

from __future__ import annotations

from collections.abc import Iterator
from io import StringIO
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
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.wavefunction.parsers._common import (
    atomic_number,
    number,
    orbital_fields,
    powers,
)
from molop.unit import atom_ureg


_HEADER = MolOPPattern(
    content_pattern=(
        r"(?i)^[ \t]*GAUSSIAN\s+(?P<mo>\d+)\s+MOL\s+ORBITALS\s+"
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
# WFN f components 14..19 have a different ordering from Molden.
_COMPONENTS = (
    "",
    "x",
    "y",
    "z",
    "xx",
    "yy",
    "zz",
    "xy",
    "xz",
    "yz",
    "xxx",
    "yyy",
    "zzz",
    "xxy",
    "xxz",
    "yyz",
    "xyy",
    "xzz",
    "yzz",
    "xyz",
    "xxxx",
    "yyyy",
    "zzzz",
    "xxxy",
    "xxxz",
    "xyyy",
    "yyyz",
    "xzzz",
    "yzzz",
    "xxyy",
    "xxzz",
    "yyzz",
    "xxyz",
    "xyyz",
    "xyzz",
    *("x" * x + "y" * y + "z" * (5 - x - y) for x in range(6) for y in range(6 - x)),
)
_SPINS: dict[int, OrbitalSpin] = {1: "alpha", 2: "beta", 3: "alpha_beta"}


def is_pyscf_wfn(text: str) -> bool:
    return text[:128].lstrip("\ufeff \t\r\n").startswith("From PySCF")


def wfn_header(text: str) -> tuple[int, int, int, int]:
    prefix = text[:4096].lstrip("\ufeff")
    header = _HEADER.search(prefix)
    if header is None or prefix[: header.start()].strip().count("\n") > 0:
        raise FormatMismatchError("Missing WFN Gaussian orbital and primitive counts")
    return (
        int(header.group("mo")),
        int(header.group("prim")),
        int(header.group("centers")),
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
        values.extend(int(token) for token in tokens)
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
        if not 1 <= center <= centers or not 1 <= code <= len(_COMPONENTS):
            raise ValueError(f"Invalid WFN primitive center {center} or type {code}")
        component = _COMPONENTS[code - 1]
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


def extract_wfn(text: str, *, structure_only: bool, evidence: bool) -> dict[str, Any]:
    nmo, nprim, ncenters, offset = wfn_header(text)
    if not ncenters or not nprim or not nmo:
        raise ValueError("WFN counts must be positive")
    stream = StringIO(text)
    stream.seek(offset)
    stream.readline()
    lines = (line.strip() for line in stream if line.strip())
    atoms, coords, charges = [], [], []
    for i in range(ncenters):
        center = _CENTER.match(_next(lines, "nuclear coordinates"))
        if not center or int(center.group("id")) != i + 1:
            raise ValueError(f"Invalid WFN center {i + 1}")
        xyz = _floats(center.group("xyz"), 12)
        if len(xyz) != 3:
            raise ValueError("WFN centers need three Cartesian coordinates")
        atoms.append(atomic_number(center.group("symbol")))
        coords.append(xyz)
        charges.append(number(center.group("charge")))
    fields: dict[str, Any] = {
        "atoms": atoms,
        "coords": (np.asarray(coords) * atom_ureg.bohr).to("angstrom"),
    }
    if structure_only:
        return fields
    basis = _basis(lines, nprim, ncenters)
    if nmo * nprim > len(text):
        raise ValueError("Incomplete WFN coefficient matrix")
    matrix = np.empty((nmo, nprim))
    indices, energies, occupations = [], [], []
    for i in range(nmo):
        header = _next(lines, "orbital header")
        mo = _ORBITAL.match(header)
        if mo:
            indices.append(int(mo.group("id")))
            occupations.append(number(mo.group("occ")))
            energies.append(number(mo.group("energy")))
        elif header.upper().startswith("CANMO "):
            indices.append(int(header.split()[1]))
        else:
            raise ValueError(f"Expected WFN orbital {i + 1}")
        pos = 0
        while pos < nprim:
            block = _floats(_next(lines, "orbital coefficients"), 16)
            if pos + len(block) > nprim:
                raise ValueError("Too many WFN orbital coefficients")
            matrix[i, pos : pos + len(block)] = block
            pos += len(block)
    if _next(lines, "END DATA").upper() != "END DATA":
        raise ValueError("Missing WFN END DATA")
    spins: list[OrbitalSpin] = ["unknown"] * nmo
    virial = None
    pyscf = is_pyscf_wfn(text)
    for line in lines:
        if energy := _ENERGY.match(line):
            energy_hartree = number(energy.group("value"))
            label = energy.group("label").strip()
            # PySCF's WFN writer emits a literal zero/zero footer, even
            # when its caller supplied no total energy or virial ratio.
            ratio = _VIRIAL.search(line)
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
        if ratio := _VIRIAL.search(line):
            virial = number(ratio.group("value"))
        if line.upper().startswith("$MOSPIN"):
            codes: list[int] = []
            while len(codes) < nmo:
                codes.extend(int(token) for token in _next(lines, "$MOSPIN").split())
            if len(codes) != nmo or not set(codes) <= _SPINS.keys():
                raise ValueError("Invalid WFN $MOSPIN assignments")
            spins = [_SPINS[code] for code in codes]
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
    wf = Wavefunction(
        source_format="wfn",
        basis=basis,
        nuclear_charges=np.asarray(charges),
        coefficients=matrix,
        orbital_kind="molecular",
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
    fields.update(orbital_fields(wf, effective_charges=True))
    return fields
