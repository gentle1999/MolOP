"""Attach compatible, geometry-bearing properties without changing the main calculation."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, Literal

import numpy as np

from molop.io.base_models.DataClasses import Energies, MolecularOrbitals, Vibrations, Wavefunction
from molop.io.sidecars import SidecarTrace


Orientation = Literal["input", "standard", "source"]


def _check(a: Any, b: Any, name: str, atol: float) -> None:
    if np.shape(a) != np.shape(b) or not np.allclose(a, b, rtol=0, atol=atol):
        raise ValueError(f"inconsistent {name} between log and sidecar")


def _match_geometry(
    fields: dict[str, Any], extra: dict[str, Any], metadata: Mapping[str, Any], trace: SidecarTrace
) -> Orientation:
    if not fields.get("atoms") or fields["atoms"] != extra["atoms"]:
        raise ValueError("inconsistent atom count or order between log and sidecar")
    coords = extra["coords"].m_as("angstrom")
    trace.checked.add("atoms")
    for name in ("charge", "multiplicity"):
        value = metadata.get(name, fields.get(name))
        if value is not None and extra.get(name) is not None:
            if value != extra[name]:
                raise ValueError(f"inconsistent {name} between log and sidecar")
            trace.checked.add(name)
    if fields.get("atomic_masses") is not None and extra.get("atomic_masses") is not None:
        trace.checked.add("atomic_masses")
        _check(
            fields["atomic_masses"].m_as("amu"),
            extra["atomic_masses"].m_as("amu"),
            "atomic masses",
            0.001,
        )
    # Check the two observed frames directly. A free rotation would also
    # require rotating AO components, derivatives and normal modes.
    for key in ("standard_coords", "coords"):
        if (xyz := fields.get(key)) is not None and np.allclose(
            xyz.m_as("angstrom"), coords, rtol=0, atol=1e-5
        ):
            trace.checked.add(key)
            if key == "standard_coords":
                return "standard"
            return "input" if metadata.get("source_format") == "g16log" else "source"
    raise ValueError("inconsistent coordinates between log and sidecar")


def _check_electronic_state(
    fields: dict[str, Any], extra: dict[str, Any], metadata: Mapping[str, Any], trace: SidecarTrace
) -> None:
    keys = ["method", "basis_set", "functional"]
    if metadata.get("source_format") in {"qchemout", "psi4out"}:
        keys.append("spin_treatment")
    for name in keys:
        a = getattr(metadata.get("model_chemistry"), name, None)
        b = getattr(extra.get("model_chemistry"), name, None)
        if a and b:
            if a.casefold() != b.casefold():
                raise ValueError(f"inconsistent {name} between log and sidecar")
            trace.checked.add("model_chemistry." + name)
    if fields.get("energies") is not None and extra.get("energies") is not None:
        main = Energies.model_validate(fields["energies"])
        other = Energies.model_validate(extra["energies"])
        common = main.energy.keys() & other.energy.keys()
        if common or (main.total_energy is not None and other.total_energy is not None):
            trace.checked.add("energies")
        for name in common:
            _check(
                main.energy[name].m_as("hartree"), other.energy[name].m_as("hartree"), name, 1e-6
            )
        if not common and main.total_energy is not None and other.total_energy is not None:
            _check(
                main.total_energy.m_as("hartree"),
                other.total_energy.m_as("hartree"),
                "total energy",
                1e-6,
            )


def check_orbital_levels(
    main: MolecularOrbitals, other: MolecularOrbitals, trace: SidecarTrace, *, atol: float = 1e-5
) -> None:
    """Compare shared observations, allowing occupied-only and spin-padded exports."""
    for spin in ("alpha", "beta"):
        old = getattr(main, spin + "_energies").m_as("hartree")
        new = getattr(other, spin + "_energies").m_as("hartree")
        n = min(len(old), len(new))
        observed = np.isfinite(old[:n]) & np.isfinite(new[:n])
        if observed.any():
            trace.checked.add(f"molecular_orbitals.{spin}_energies")
        _check(old[:n][observed], new[:n][observed], "orbital energies", atol)
    for channel in ("alpha", "beta", "total"):
        before = np.asarray(getattr(main, channel + "_occupancies"), dtype=float)
        after = np.asarray(getattr(other, channel + "_occupancies"), dtype=float)
        n = min(len(before), len(after))
        observed = np.isfinite(before[:n]) & np.isfinite(after[:n])
        if observed.any():
            trace.checked.add(f"molecular_orbitals.{channel}_occupancies")
        _check(before[:n][observed], after[:n][observed], "orbital occupancies", atol)


def _same_basis(first: Wavefunction, second: Wavefunction) -> bool:
    """AO matrices can cross native exports only on demonstrably identical axes."""
    if (
        first.orientation != second.orientation
        or first.n_functions != second.n_functions
        or {first.source_format, second.source_format}
        not in ({"orcaout", "orcajson"}, {"g16log", "g16fchk"})
    ):
        return False
    a, b = first.basis, second.basis
    if a is None or b is None:
        # Without the radial data, check both AO order and observed overlap.
        if first.overlap_matrix is None or second.overlap_matrix is None:
            return False
        if not first.ao_labels or not second.ao_labels:
            return False
        return (
            first.ao_center_indices == second.ao_center_indices
            and first.ao_labels == second.ao_labels
            and np.allclose(first.overlap_matrix, second.overlap_matrix, atol=5.1e-7, rtol=0)
        )
    if (
        a.normalization != b.normalization
        or a.spherical_phase != b.spherical_phase
        or a.functions != b.functions
    ):
        return False
    if first.ao_labels and second.ao_labels and first.ao_labels != second.ao_labels:
        raise ValueError("inconsistent AO labels between log and sidecar")
    if (
        a.n_primitives != b.n_primitives
        or not np.allclose(
            a.exponents.m_as("1/bohr**2"), b.exponents.m_as("1/bohr**2"), rtol=1e-6, atol=1e-10
        )
        or not np.allclose(
            a.contraction_coefficients, b.contraction_coefficients, rtol=1e-6, atol=1e-8
        )
    ):
        raise ValueError("inconsistent basis primitives between log and sidecar")
    return True


def _with_ao_data(
    selected: Wavefunction, other: Wavefunction, trace: SidecarTrace, *, use_incoming: bool
) -> Wavefunction:
    if not _same_basis(selected, other):
        return selected
    data = {
        field: getattr(other, field)
        for field in ("basis", "overlap_matrix", "orthonormal_basis")
        if getattr(selected, field) is None and getattr(other, field) is not None
    }
    trace.checked.add(
        "wavefunction.basis" if selected.basis and other.basis else "wavefunction.overlap_matrix"
    )
    additions = other.density_matrices.keys() - selected.density_matrices.keys()
    if additions:
        data["density_matrices"] = {**other.density_matrices, **selected.density_matrices}
    if data:
        # The selected MO set and the supplemental AO matrices can come
        # from different artifacts. Attribute the components independently.
        if use_incoming:
            trace.provided.discard("wavefunction")
            trace.provided.update(
                "wavefunction." + key
                for key in type(selected).model_fields
                if key not in data and getattr(selected, key) is not None
            )
            if additions:
                trace.provided.update(
                    "wavefunction.density_matrices." + key for key in selected.density_matrices
                )
        else:
            trace.provided.update(
                "wavefunction." + key for key in data if key != "density_matrices"
            )
            if additions and not selected.density_matrices:
                trace.provided.add("wavefunction.density_matrices")
            else:
                trace.provided.update("wavefunction.density_matrices." + key for key in additions)
    return selected.model_copy(update=data) if data else selected


def _merge_orbitals(
    fields: dict[str, Any],
    extra: dict[str, Any],
    orientation: Orientation,
    trace: SidecarTrace,
    *,
    atol: float,
) -> None:
    main = fields.get("molecular_orbitals")
    if main is not None:
        main = MolecularOrbitals.model_validate(main)
    other = extra.get("molecular_orbitals")
    if other is not None and main is not None:
        check_orbital_levels(main, other, trace, atol=atol)
    previous: Wavefunction | None = fields.get("wavefunction")
    incoming: Wavefunction | None = extra.get("wavefunction")
    if incoming is not None:
        incoming.orientation = orientation
        # Keep an explicitly printed natural-orbital set. Canonical FCHK
        # orbitals can still supply the separate energy/occupation table.
        if previous is not None and (
            previous.orbital_kind == "natural"
            or previous.n_orbitals > incoming.n_orbitals
            or (
                previous.n_orbitals == incoming.n_orbitals
                and (previous.basis is not None or incoming.basis is None)
                # The matching Psi4 checkpoint supplies a full-precision
                # normalized basis. Replace the whole set, never individual AO
                # arrays, as the program reorders and rescales components.
                and not (
                    previous.source_format == "psi4out"
                    and incoming.source_format == "psi4fchk"
                    and incoming.basis is not None
                    and previous.n_functions == incoming.n_functions
                    and previous.spin_resolved == incoming.spin_resolved
                )
            )
        ):
            fields["wavefunction"] = _with_ao_data(previous, incoming, trace, use_incoming=False)
            if main is None and other is not None:
                fields["molecular_orbitals"] = other
                trace.provided.add("molecular_orbitals")
            return
        trace.provided.add("wavefunction")
        if previous is not None:
            incoming = _with_ao_data(incoming, previous, trace, use_incoming=True)
        fields["wavefunction"] = incoming
    if other is None:
        return
    # A spin-resolved export can supersede a printed set of shared
    # spatial MOs. Its AO order need not match the previous coefficients.
    replace_spatial = (
        main is not None
        and incoming is not None
        and previous is not None
        and bool(main.coefficients)
        and incoming.spin_resolved
        and other.orbital_basis == "spin_resolved"
        and len(other) == len(main)
    )
    if main is None or len(other) > len(main) or replace_spatial:
        fields["molecular_orbitals"] = other
        trace.provided.add("molecular_orbitals")
    elif other.coefficients and len(other) == len(main):
        fields["molecular_orbitals"] = main.model_copy(update={"coefficients": other.coefficients})
        trace.provided.add("molecular_orbitals.coefficients")


def _merge_vibrations(
    main: Vibrations | None,
    other: Vibrations,
    orientation: Orientation,
    kind: str,
    trace: SidecarTrace,
) -> Vibrations:
    other.orientation = orientation
    if main is None:
        trace.provided.add("vibrations")
        return other
    main = Vibrations.model_validate(main)
    _check(main.frequencies.m_as("cm^-1"), other.frequencies.m_as("cm^-1"), "frequencies", 0.0051)
    trace.checked.add("vibrations.frequencies")
    data = main.model_dump(round_trip=True)
    if kind == "orcahess":
        if main.source_mode_indices != other.source_mode_indices:
            raise ValueError("inconsistent ORCA mode indices")
        for name, tolerance in (
            ("IR_intensities", 0.0051),
            ("raman_activities", 5.1e-5),
            ("raman_depolarization_ratios", 5.1e-5),
        ):
            printed, exported = getattr(main, name), getattr(other, name)
            if len(printed) and len(exported):
                _check(printed.magnitude, exported.m_as(printed.units), name, tolerance)
                trace.checked.add("vibrations." + name)
        # The file retains more digits than the stdout tables.
        data["frequencies"] = other.frequencies
        trace.provided.add("vibrations.frequencies")
        if main.vibration_modes and other.vibration_modes:
            trace.checked.add("vibrations.vibration_modes")
            for a, b in zip(main.vibration_modes, other.vibration_modes, strict=True):
                _check(a.m_as("angstrom"), b.m_as("angstrom"), "normal mode vectors", 5.1e-7)
    if other.vibration_modes and (not main.vibration_modes or kind == "orcahess"):
        for key in (
            "vibration_modes",
            "axis_order",
            "atom_order",
            "orientation",
            "normalization",
            "mass_weighting",
        ):
            data[key] = getattr(other, key)
            trace.provided.add("vibrations." + key)
    for key in Vibrations.default_units:
        if not len(getattr(main, key)) and len(getattr(other, key)):
            data[key] = getattr(other, key)
            trace.provided.add("vibrations." + key)
    return Vibrations.model_validate(data)


def merge_qm_properties(
    fields: dict[str, Any],
    extra: dict[str, Any],
    metadata: Mapping[str, Any],
    kind: str,
    trace: SidecarTrace,
) -> None:
    orientation = _match_geometry(fields, extra, metadata, trace)
    if (grid := extra.get("grid")) is not None:
        if fields.get("grid") is not None:
            raise ValueError("Choose one Cube sidecar per log")
        grid.orientation = orientation
        fields["grid"] = grid
        trace.provided.add("grid")
    _check_electronic_state(fields, extra, metadata, trace)
    # Symmetry-resolved Q-Chem tables print only three decimals in hartree.
    orbital_atol = 5.1e-4 if metadata.get("source_format") == "qchemout" else 1e-5
    _merge_orbitals(fields, extra, orientation, trace, atol=orbital_atol)
    if kind == "orcahess" and (thermal := extra.get("thermal_informations")) is not None:
        main = fields.get("thermal_informations")
        if main is None:
            fields["thermal_informations"] = thermal
            trace.provided.add("thermal_informations")
        elif main.frequency_scale_factor is None:
            trace.provided.add("thermal_informations.frequency_scale_factor")
            fields["thermal_informations"] = main.model_copy(
                update={"frequency_scale_factor": thermal.frequency_scale_factor}
            )
        else:
            trace.checked.add("thermal_informations.frequency_scale_factor")
            _check(
                main.frequency_scale_factor,
                thermal.frequency_scale_factor,
                "frequency scale factor",
                5.1e-7,
            )
    if extra.get("vibrations") is not None:
        fields["vibrations"] = _merge_vibrations(
            fields.get("vibrations"), extra["vibrations"], orientation, kind, trace
        )
    for name, unit in (("forces", "hartree/bohr"), ("hessian", "hartree/bohr**2")):
        if extra.get(name) is None:
            continue
        if fields.get(name) is not None:
            a, b = fields[name].m_as(unit), extra[name].m_as(unit)
            if metadata.get("source_format") == "g16log" and orientation == "standard":
                # Gaussian may print derivatives in input axes and store them
                # in standard axes. Compare norms of each atom or atom pair.
                if name == "hessian":
                    n = len(fields["atoms"])
                    a, b = (v.reshape(n, 3, n, 3).swapaxes(1, 2) for v in (a, b))
                axes = (-2, -1) if name == "hessian" else -1
                a, b = np.linalg.norm(a, axis=axes), np.linalg.norm(b, axis=axes)
            _check(a, b, name, 2e-6)
            trace.checked.add(name)
            continue
        fields[name] = extra[name]
        fields[name + "_orientation"] = orientation
        trace.provided.update((name, name + "_orientation"))
        if name == "forces":
            for key in ("force_source_field", "force_transformation"):
                if key in extra:
                    fields[key] = extra[key]
                    trace.provided.add(key)
    if fields.get("atomic_masses") is None and extra.get("atomic_masses") is not None:
        trace.provided.update(("atomic_masses", "atomic_masses_source"))
        fields["atomic_masses"] = extra["atomic_masses"]
        fields["atomic_masses_source"] = extra["atomic_masses_source"]
    for key in ("energies", "total_spin", "charge_spin_populations", "nmr", "polarizability"):
        if fields.get(key) is None and extra.get(key) is not None:
            fields[key] = extra[key]
            trace.provided.add(key)
