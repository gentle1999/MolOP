"""Validate orbital data and prepare atom-centered expansions in atomic units."""

from __future__ import annotations

from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass, replace
from functools import partial

import numpy as np

from molop.io.base_models.DataClasses import GaussianBasis, GaussianBasisFunction, Wavefunction
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.prepared import note_array_view
from molop.io.codecs._shared.frame_data import (
    borrowed_cartesian_positions,
    frame_atom_sequence,
    frame_fields,
)
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.logic.wavefunction._positions import OrbitalCenters, orbital_centers, same_positions
from molop.io.logic.wavefunction._requirements import EXPANSION_ARRAYS, record_attributes
from molop.io.logic.wavefunction._shells import BasisLayout
from molop.io.logic.wavefunction.parsers._common import EXPORT_TITLE, check_occupations
from molop.utils.functions import integer_index


@dataclass(frozen=True, slots=True)
class StateTitle:
    """Validated state metadata. The target decides how to write a complete pair."""

    caption: str
    charge: int | None
    multiplicity: int | None
    flags: tuple[str, ...]

    def render(self, pair: Callable[[int, int, str], str] | None = None) -> str:
        if pair is not None and self.charge is not None and self.multiplicity is not None:
            title = pair(self.charge, self.multiplicity, self.caption)
        else:
            title = self.caption
            if self.charge is not None:
                title += f" q={self.charge}"
            if self.multiplicity is not None:
                title += f" mult={self.multiplicity}"
        return " ".join((title, *self.flags))


@dataclass(kw_only=True)
class OrbitalData:
    """Borrow complete source arrays until the requested rows are rendered."""

    basis: BasisLayout
    count: int
    coefficients: np.ndarray
    occupations: np.ndarray
    energies: np.ndarray
    spins: Sequence[str]
    spin_known: bool
    symmetries: Sequence[str | None]
    atoms: Sequence[int]
    charges: np.ndarray
    centers: OrbitalCenters
    total_energy: float | None
    virial: float | None
    title: StateTitle

    def indices(self) -> Iterator[int]:
        if self.count == len(self.occupations):
            return iter(range(self.count))
        return (i for i, value in enumerate(self.occupations) if value)

    def selected(self) -> OrbitalData:
        if self.count == len(self.occupations):
            return self
        rows = nonzero_rows(self.occupations)
        return replace(
            self,
            coefficients=self.coefficients[rows],
            occupations=self.occupations[rows],
            energies=self.energies[rows],
            spins=[self.spins[i] for i in self.indices()] if self.spins else (),
            symmetries=[self.symmetries[i] for i in self.indices()] if self.symmetries else (),
        )


def nonzero_rows(values: np.ndarray) -> slice | np.ndarray:
    """Use a view for consecutive occupied rows, even with a strided source."""
    indices = np.nonzero(values)[0]
    if not len(indices):
        return slice(0)
    if indices[-1] - indices[0] + 1 == len(indices):
        return slice(indices[0], indices[-1] + 1)
    return indices


def state_title(frame: object, title: str, *flags: str) -> StateTitle:
    charge = getattr(frame, "charge", None)
    multiplicity = getattr(frame, "multiplicity", None)
    if charge is not None:
        charge = integer_index(charge, message="Expected an integer charge")
    if multiplicity is not None:
        multiplicity = integer_index(multiplicity, message="Expected an integer multiplicity")
        if multiplicity < 1:
            raise ValueError("Expected a positive multiplicity")
    return StateTitle(title, charge, multiplicity, flags)


def missing_positions(coords: object) -> bool:
    """Handle an absent conformer before validating the shape and length units."""
    if coords is None or isinstance(coords, (list, tuple)):
        return not coords
    return getattr(coords, "size", None) == 0


def _checked_components(basis: GaussianBasis) -> list[GaussianBasisFunction]:
    """Revalidate native components and let Pydantic check mapping replacements.

    Keep the original list unless normalization changes a component. Passing
    a generator to Pydantic exposes its memory address in failure messages.
    """
    functions = basis.functions
    if not isinstance(functions, list):
        functions = list(functions)
    for index, fn in enumerate(functions):
        if not isinstance(fn, GaussianBasisFunction):
            continue
        checked = GaussianBasisFunction.model_validate(vars(fn))
        if checked != fn:
            if functions is basis.functions:
                functions = list(functions)
            functions[index] = checked
    return functions


def validated_wavefunction(
    source: object, *, mode: WriterMode, extra_hint: str = ""
) -> Wavefunction:
    """Validate compatible attributes, including edits inside existing Gaussian basis models."""
    require_occupations = "occupations" in mode.required_fields
    # Read only the expansion and the metadata used by this output. In
    # particular no orbital writer needs the overlap or density matrices.
    fields = frame_fields(source, record_attributes(mode, "wavefunction"))
    for name in EXPANSION_ARRAYS:
        if name in fields and not np.size(fields[name]):
            del fields[name]
    missing = mode.missing_fields(
        {f"wavefunction.{name}": value for name, value in fields.items()},
        groups=("orbitals", "occupations"),
    )
    # First diagnose an absent expansion. Check per-center charges once
    # the basis and orbital table are present.
    if missing == ("wavefunction.nuclear_charges",):
        raise MissingExportData("Wavefunction export requires one charge per center", *missing)
    if missing:
        missing = tuple(key for key in missing if key != "wavefunction.nuclear_charges")
        hint = "Read a complete FCHK, ORCA JSON, Molden or WFN file, or use sidecars=True with its matching log."
        if extra_hint:
            hint += " " + extra_hint
        requirement = "a Gaussian basis and MO coefficients"
        if require_occupations:
            requirement += " with occupations"
        raise MissingExportData(
            f"Wavefunction export requires {requirement}. Missing: " + ", ".join(missing),
            *missing,
            hint=hint,
        )
    # Origin is bookkeeping, never a condition on usable numerical data.
    fields.setdefault("source_format", "unknown")
    # Alpha alone also labels spatial Molden orbitals. Beta identifies an
    # explicit spin channel even on records lacking a spin_resolved flag.
    spins = fields.get("spins", ())
    if "beta" in spins and fields.get("spin_resolved") in (None, False):
        fields["spin_resolved"] = True
    # A channel assignment cannot be recovered from the occupations. Preserve
    # the expansion and use the no-spin marker when all labels are absent.
    unlabeled_spin_orbitals = fields.get("spin_resolved") is True and not len(spins)
    if unlabeled_spin_orbitals:
        del fields["spin_resolved"]
    # Revalidate edited angular components from raw fields. Passing an existing
    # basis through model_validate first would normalize the source units in place.
    basis = fields["basis"]
    if not isinstance(basis, GaussianBasis):
        basis = GaussianBasis.model_validate(basis, from_attributes=True)
    raw_basis = frame_fields(basis, GaussianBasis.model_fields)
    raw_basis["functions"] = _checked_components(basis)
    fields["basis"] = raw_basis
    wf = Wavefunction.model_validate(fields)
    assert wf.basis is not None
    for values in (
        wf.coefficients,
        wf.occupations,
        wf.nuclear_charges,
        wf.energies.magnitude if wf.energies is not None else None,
        wf.basis.contraction_coefficients,
        wf.basis.exponents.magnitude,
        wf.basis.shell_coordinates.magnitude if wf.basis.shell_coordinates is not None else None,
    ):
        note_array_view(values)
        if values is not None and (values.dtype.kind not in "iuf" or np.ma.is_masked(values)):
            raise ValueError("Wavefunction export requires unmasked real values")
    check_occupations(wf)
    if unlabeled_spin_orbitals and wf.occupations is not None and wf.occupations.max() > 1:
        raise ValueError("A spin orbital cannot have occupation above one")
    return wf


def wavefunction_centers(
    frame: object, wf: Wavefunction, mode: WriterMode
) -> tuple[Sequence[int], OrbitalCenters]:
    """Validate atomic numbers and borrow aligned source coordinates."""
    assert wf.basis is not None
    coords = getattr(frame, "standard_coords" if wf.orientation == "standard" else "coords", None)
    if missing_positions(coords):
        raise MissingExportData(
            f"Missing {wf.orientation} coordinates for wavefunction export",
            "standard_coords" if wf.orientation == "standard" else "coords",
        )
    coords = borrowed_cartesian_positions(coords)
    if (
        wf.orientation == "unknown"
        and not missing_positions(standard := getattr(frame, "standard_coords", None))
        and not same_positions(borrowed_cartesian_positions(standard), coords)
    ):
        raise MissingExportData(
            "Ambiguous wavefunction orientation for different input and standard coordinates",
            "wavefunction.orientation",
        )
    atoms = frame_atom_sequence(frame)
    if mode.missing_fields({"atoms": atoms or None}, groups=("atoms",)):
        raise MissingExportData("Wavefunction export requires atomic centers", "atoms")
    if coords.shape != (len(atoms), 3) or len(wf.nuclear_charges) != len(atoms):
        raise ValueError("Wavefunction centers must match the frame coordinates")
    return atoms, orbital_centers(coords, wf.basis)


def _prepare(
    frame: object,
    occupied_only: bool,
    mode: WriterMode,
    layout: Callable[[GaussianBasis], BasisLayout],
    extra_hint: str,
) -> OrbitalData:
    source = getattr(frame, "wavefunction", None)
    wf = validated_wavefunction(source, mode=mode, extra_hint=extra_hint)
    assert wf.basis is not None and wf.occupations is not None
    atoms, centers = wavefunction_centers(frame, wf, mode)
    count = int(np.count_nonzero(wf.occupations)) if occupied_only else wf.n_orbitals
    if not count:
        raise ValueError("No occupied orbitals to export")
    # Electron counts alone cannot recover the charge of a valence-only
    # wavefunction or the multiplicity of restricted open-shell orbitals.
    flags = []
    if wf.orbital_kind == "natural":
        flags.append("natural")
    # Numeric energy fields are mandatory for interoperability. Identify
    # absent values in the free title so a round-trip never invents data.
    if wf.energies is None:
        flags.append("no-mo-energy")
        energies = np.broadcast_to(0.0, (wf.n_orbitals,))
    else:
        energies = wf.energies.m_as("hartree")
    spin_known = bool(wf.spins) and all(
        spin != "unknown" or (occupied_only and not wf.occupations[i])
        for i, spin in enumerate(wf.spins)
    )
    if not spin_known:
        flags.append("no-spin")
        if wf.energies is not None and getattr(source, "spin_resolved", None) is True:
            flags.append("unassigned")
    total = None
    if "total_energy" in record_attributes(mode, "energies"):
        total = getattr(getattr(frame, "energies", None), "total_energy", None)
    return OrbitalData(
        basis=layout(wf.basis),
        count=count,
        coefficients=np.asarray(wf.coefficients),
        occupations=np.asarray(wf.occupations),
        energies=np.asarray(energies),
        spins=wf.spins if wf.spin_resolved else (),
        spin_known=spin_known,
        symmetries=wf.symmetries,
        atoms=atoms,
        charges=np.asarray(wf.nuclear_charges),
        centers=centers,
        total_energy=float(total.m_as("hartree")) if total is not None else None,
        virial=wf.virial_ratio,
        title=state_title(frame, EXPORT_TITLE, *flags),
    )


def _render_orbitals(writer: Callable[[OrbitalData], str], data: OrbitalData) -> str:
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        try:
            return writer(data.selected())
        except FloatingPointError as exc:
            raise ValueError("Non-finite Gaussian wavefunction transformation") from exc


def prepare_wavefunction(
    frame: object,
    mode: WriterMode,
    occupied_only: bool,
    *,
    layout: Callable[[GaussianBasis], BasisLayout],
    validate: Callable[[OrbitalData], None],
    writer: Callable[[OrbitalData], str],
    extra_hint: str = "",
) -> WriterPlan[str]:
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        try:
            data = _prepare(frame, occupied_only, mode, layout, extra_hint)
            validate(data)
        except FloatingPointError as exc:
            raise ValueError("Non-finite Gaussian wavefunction transformation") from exc
    return WriterPlan(render=partial(_render_orbitals, writer, data))
