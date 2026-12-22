"""Gaussian formatted checkpoint AO, MO and density records."""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import GaussianBasis, Wavefunction
from molop.io.logic.gaussian.fchk.output.parsers._fchk_records import FCHKRecord
from molop.io.logic.wavefunction.parsers._basis import ANGULAR, BasisBuilder
from molop.unit import atom_ureg
from molop.utils.functions import fill_symmetric_matrix


_DENSITIES = {
    f"{kind} {method} Density"
    for kind in ("Total", "Spin")
    for method in ("SCF", "MP2", "MP3", "MP4", "CC", "CI")
}
WAVEFUNCTION_LABELS = frozenset(
    {
        "Nuclear charges",
        "Number of basis functions",
        "Number of independent functions",
        "Number of contracted shells",
        "Number of primitive shells",
        "Shell types",
        "Number of primitives per shell",
        "Shell to atom map",
        "Coordinates of each shell",
        "Primitive exponents",
        "Contraction coefficients",
        "P(S=P) Contraction coefficients",
        "Alpha MO coefficients",
        "Beta MO coefficients",
        "Overlap Matrix",
        "Orthonormal basis",
        "Virial Ratio",
        "Post-SCF wavefunction norm",
        *_DENSITIES,
    }
)


def _integer(records: Mapping[str, FCHKRecord], label: str) -> int | None:
    record = records.get(label)
    return record.value if record and type(record.value) is int else None


def _scalar(records: Mapping[str, FCHKRecord], label: str) -> float | None:
    record = records.get(label)
    return (
        record.value
        if record and type(record.value) is float and np.isfinite(record.value)
        else None
    )


def _array(records: Mapping[str, FCHKRecord], label: str, kind: str = "R") -> np.ndarray:
    record = records.get(label)
    if record and record.data_type == kind and isinstance(record.value, list):
        values = np.asarray(record.value)
        if np.isfinite(values).all():
            return values
    return np.array([])


def _basis(records: Mapping[str, FCHKRecord], atoms: list[int], width: int) -> GaussianBasis | None:
    shells = _array(records, "Shell types", "I")
    counts = _array(records, "Number of primitives per shell", "I")
    centers = _array(records, "Shell to atom map", "I")
    exponents = _array(records, "Primitive exponents")
    coefficients = _array(records, "Contraction coefficients")
    p_coeff = _array(records, "P(S=P) Contraction coefficients")
    if (
        not len(shells)
        or len(shells) != len(counts)
        or len(shells) != len(centers)
        or _integer(records, "Number of contracted shells") not in (None, len(shells))
        or _integer(records, "Number of primitive shells") not in (None, len(exponents))
        or counts.sum() != len(exponents)
        or len(coefficients) != len(exponents)
        or (-1 in shells and len(p_coeff) != len(exponents))
        or np.any(counts < 1)
        or np.any(exponents <= 0)
        or np.any(np.abs(shells) >= len(ANGULAR))
        or np.any(centers < 1)
        or np.any(centers > len(atoms))
    ):
        return None
    builder = BasisBuilder("gaussian")
    offset = 0
    for code, count, center in zip(shells, counts, centers, strict=True):
        block = slice(offset, offset + count)
        columns = [exponents[block], coefficients[block]]
        if code == -1:
            columns.append(p_coeff[block])
        builder.add(
            int(center) - 1,
            "sp" if code == -1 else ANGULAR[abs(code)],
            list(zip(*columns, strict=True)),
            pure=code < -1,
        )
        offset += count
    if len(builder.functions) != width:
        return None
    xyz = _array(records, "Coordinates of each shell")
    return builder.build(
        shell_coordinates=xyz.reshape(-1, 3) if xyz.size == 3 * len(shells) else None
    )


def extract_fchk_wavefunction(
    records: Mapping[str, FCHKRecord], atoms: list[int], *, source_format: str = "g16fchk"
) -> Wavefunction | None:
    width = _integer(records, "Number of basis functions")
    if not width or width < 1:
        return None
    basis = _basis(records, atoms, width)
    matrices = {}
    for label in records.keys() & (_DENSITIES | {"Overlap Matrix"}):
        packed = _array(records, label)
        if packed.size == width * (width + 1) // 2:
            matrices[label] = fill_symmetric_matrix(packed)
    # Independent functions can be fewer than AOs after linear dependencies
    # are removed. Coefficients are consecutive AO vectors, one per MO.
    nmo = _integer(records, "Number of independent functions")
    transform = _array(records, "Orthonormal basis")
    orthonormal = None
    if transform.size and transform.size % width == 0:
        nrows = transform.size // width
        if nrows <= width and nmo in (None, nrows):
            orthonormal = transform.reshape(nrows, width)
    blocks, energies, occupations = [], [], []
    spins: list[OrbitalSpin] = []
    unrestricted = "Beta MO coefficients" in records or "Beta Orbital Energies" in records
    for channel in ("Alpha", "Beta"):
        data = _array(records, f"{channel} MO coefficients")
        if not data.size or data.size % width:
            continue
        matrix = data.reshape(-1, width)
        if nmo is not None and len(matrix) != nmo:
            continue
        blocks.append(matrix)
        spin: OrbitalSpin = "alpha" if channel == "Alpha" else "beta"
        if not unrestricted:
            spin = "alpha_beta"
        spins.extend(spin for _ in matrix)
        eigenvalues = _array(records, f"{channel} Orbital Energies")
        if len(eigenvalues) == len(matrix):
            energies.append(eigenvalues)
        counts = [
            _integer(records, f"Number of {key} electrons")
            for key in ([channel.lower()] if unrestricted else ["alpha", "beta"])
        ]
        if all(count is not None and 0 <= count <= len(matrix) for count in counts):
            occupations.append(
                sum(
                    (np.arange(len(matrix)) < count).astype(float)
                    for count in counts
                    if count is not None
                )
            )
    if basis is None and not matrices and not blocks and orthonormal is None:
        return None
    charges = _array(records, "Nuclear charges")
    return Wavefunction(
        source_format=source_format,
        orbital_kind="molecular" if blocks else "unknown",
        basis=basis,
        nuclear_charges=charges if len(charges) == len(atoms) else np.asarray(atoms, dtype=float),
        coefficients=np.vstack(blocks) if blocks else np.empty((0, width)),
        spins=spins,
        spin_resolved=unrestricted and bool(blocks),
        spin_assignment="reported" if blocks else "unknown",
        energies=np.concatenate(energies) * atom_ureg.hartree
        if energies and len(energies) == len(blocks)
        else None,
        occupations=np.concatenate(occupations)
        if occupations and len(occupations) == len(blocks)
        else None,
        occupancy_origin="electron_counts"
        if occupations and len(occupations) == len(blocks)
        else "unknown",
        overlap_matrix=matrices.pop("Overlap Matrix", None),
        orthonormal_basis=orthonormal,
        virial_ratio=_scalar(records, "Virial Ratio"),
        post_scf_norm=_scalar(records, "Post-SCF wavefunction norm"),
        density_matrices=matrices,
    )
