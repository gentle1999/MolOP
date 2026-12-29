from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any

import numpy as np
from rdkit import Chem
from scipy.constants import alpha

from molop.io.base_models.data_classes.vibrations import compatible_mode_count
from molop.io.base_models.DataClasses import (
    NMR,
    ChargeSpinPopulations,
    Energies,
    EnergyObservation,
    GeometryOptimizationStatus,
    ImplicitSolvation,
    MolecularOrbitals,
    Polarizability,
    QMTaskRequest,
    Status,
    ThermalInformations,
    TotalSpin,
    Vibrations,
)
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.gaussian._connectivity import GaussianConnectivity
from molop.io.logic.gaussian.fchk.output.parsers._fchk_patterns import fchk_patterns
from molop.io.logic.gaussian.fchk.output.parsers._fchk_records import (
    FCHKRecord,
    parse_fchk_header,
    parse_fchk_records,
)
from molop.io.logic.gaussian.fchk.output.parsers._fchk_wavefunction import (
    MATRIX_LABELS,
    WAVEFUNCTION_LABELS,
    electron_counts,
    extract_fchk_wavefunction,
    valid_orbital_count,
)
from molop.io.logic.gaussian.input.GaussianRoute import (
    build_gaussian_excited_state_requests,
    build_gaussian_model_chemistry,
    build_gaussian_task_requests,
)
from molop.io.logic.gaussian.input.GaussianRouteParsing import (
    parse_gaussian_route_semantic,
)
from molop.io.sidecars import SidecarTrace
from molop.unit import atom_ureg
from molop.utils.functions import fill_symmetric_matrix


METADATA_LABELS = frozenset(
    {
        "Route",
        "Gaussian Version",
        "Charge",
        "Multiplicity",
        "Job Status",
        "Total Energy",
    }
)

STRUCTURE_LABELS = frozenset(
    {
        "Number of atoms",
        "Atomic numbers",
        "Real atomic weights",
        "Current cartesian coordinates",
        "Charge",
        "Multiplicity",
        "MxBond",
        "NBond",
        "IBond",
        "RBond",
    }
)

FRAME_LABELS = (
    STRUCTURE_LABELS
    | WAVEFUNCTION_LABELS
    | frozenset(
        {
            "SCF Energy",
            "Total Energy",
            "MP2 Energy",
            "MP3 Energy",
            "MP4 Energy",
            "MP4D Energy",
            "MP4DQ Energy",
            "MP4SDQ Energy",
            "Cluster Energy",
            "Cluster Energy with triples",
            "Cartesian Gradient",
            "Cartesian Force Constants",
            "Alpha Orbital Energies",
            "Beta Orbital Energies",
            "Mulliken Charges",
            "Mulliken Spin Densities",
            "APT Charges",
            "Hirshfeld Charges",
            "Hirshfeld Spin Densities",
            "CM5 Charges",
            "ESP Charges",
            "NPA Charges",
            "NPA Spins",
            "NPA Alpha Spin Densities",
            "NPA Beta Spin Densities",
            "S**2",
            "Dipole Moment",
            "Dipole_Data",
            "Polarizability",
            "Quadrupole Moment",
            "NMR shielding",
            "Isotropic Spin-Spin Couplings",
            "Number of Normal Modes",
            "Vib-E2",
            "Vib-Modes",
            "Polarizability Derivatives",
            "Thermal Energy",
            "Thermal Enthalpy",
            "Thermal Free Energy",
            "Temperature",
            "Pressure",
            "Job Status",
        }
    )
)

_FCHK_SHIELDING_AU_TO_PPM = alpha**2 * 1_000_000.0


def _value(records: Mapping[str, FCHKRecord], label: str) -> Any | None:
    record = records.get(label)
    return record.value if record is not None else None


def _int_value(records: Mapping[str, FCHKRecord], label: str) -> int | None:
    record = records.get(label)
    if record is None or record.data_type != "I" or type(record.value) is not int:
        return None
    return record.value


def _float_value(records: Mapping[str, FCHKRecord], label: str) -> float | None:
    record = records.get(label)
    if record is None or record.data_type != "R" or not isinstance(record.value, (int, float)):
        return None
    value = float(record.value)
    return value if math.isfinite(value) else None


def _string_value(records: Mapping[str, FCHKRecord], label: str) -> str:
    value = _value(records, label)
    return value.strip() if isinstance(value, str) else ""


def _int_array(records: Mapping[str, FCHKRecord], label: str) -> list[int]:
    value = _value(records, label)
    if not isinstance(value, list):
        return []
    return [int(item) for item in value]


def _float_array(
    records: Mapping[str, FCHKRecord], label: str, *, allow_nonfinite: bool = False
) -> list[float]:
    record = records.get(label)
    if record is None or record.data_type != "R" or not isinstance(record.value, list):
        return []
    values = [float(item) for item in record.value]
    # Most properties depend on the entire array. The callers that split
    # independently usable blocks validate each block at its original offset.
    if not allow_nonfinite and not np.isfinite(values).all():
        return []
    return values


def _fallback_tasks(job_type: str) -> list[QMTaskRequest]:
    normalized = job_type.lower()
    tasks: list[QMTaskRequest] = []
    if "opt" in normalized:
        tasks.append(QMTaskRequest(task_type="opt", derivative_order=1))
    if "freq" in normalized:
        tasks.append(QMTaskRequest(task_type="freq", derivative_order=2))
    if not tasks:
        tasks.append(QMTaskRequest(task_type="sp", derivative_order=0))
    return tasks


def _enrich_route_model_chemistry_from_header(semantic_route: Any, method: str, basis: str) -> None:
    header_method = method.removesuffix("-FC")
    header_semantic = parse_gaussian_route_semantic(f"# {header_method}")
    target = semantic_route.model_chemistry
    source = header_semantic.model_chemistry
    if target.method_token is None:
        target.method_token = source.method_token
        target.method_family = source.method_family
        target.functional = source.functional
    if target.spin_qualifier is None and source.spin_qualifier is not None:
        target.method_token = source.method_token
        target.method_family = source.method_family
        target.functional = source.functional
        target.spin_qualifier = source.spin_qualifier
    if target.basis_set is None and basis:
        target.basis_set = basis


def extract_fchk_state(records: Mapping[str, FCHKRecord]) -> tuple[int | None, int | None]:
    charge = _int_value(records, "Charge")
    multiplicity = _int_value(records, "Multiplicity")
    if "Charge" in records and charge is None:
        raise FormatMismatchError("FCHK Charge must be an integer.")
    if "Multiplicity" in records and (multiplicity is None or multiplicity < 1):
        raise FormatMismatchError("FCHK Multiplicity must be a positive integer.")
    return charge, multiplicity


def extract_fchk_metadata(
    file_content: str, *, records: Mapping[str, FCHKRecord] | None = None
) -> dict[str, Any]:
    header = parse_fchk_header(file_content)
    if records is None:
        records = parse_fchk_records(file_content, wanted_labels=METADATA_LABELS)
    charge, multiplicity = extract_fchk_state(records)
    route = _string_value(records, "Route")
    semantic_route = parse_gaussian_route_semantic(route)
    header_method = header.method
    if not route and header_method in {"R", "U", "RO"}:
        # A route-free checkpoint may report only the spin treatment.
        semantic_route.model_chemistry.spin_qualifier = header_method
        header_method = ""
    _enrich_route_model_chemistry_from_header(semantic_route, header_method, header.basis_set)
    model_chemistry = build_gaussian_model_chemistry(
        semantic_route,
        keywords=route,
        legacy_method=header_method,
        legacy_basis_set=header.basis_set,
    )
    tasks = build_gaussian_task_requests(semantic_route) or _fallback_tasks(header.job_type)
    status = extract_fchk_status(records)
    metadata: dict[str, Any] = {
        "qm_software": "Gaussian",
        "qm_software_version": _string_value(records, "Gaussian Version"),
        "title_card": header.title,
        "keywords": route,
        "semantic_route": semantic_route,
        "model_chemistry": model_chemistry,
        "task_requests": tasks,
        "excited_state_requests": build_gaussian_excited_state_requests(semantic_route),
        "method": model_chemistry.method or model_chemistry.method_family or "",
        "functional": model_chemistry.functional or "",
        "basis_set": model_chemistry.basis_set or header.basis_set,
        "charge": charge if charge is not None else 0,
        "multiplicity": multiplicity if multiplicity is not None else 1,
        "status": status,
    }
    if model_chemistry.solvation_model or model_chemistry.solvent:
        metadata["solvent"] = ImplicitSolvation(
            solvent_model=model_chemistry.solvation_model,
            solvent=model_chemistry.solvent,
        )
    return metadata


def extract_fchk_structure(
    records: Mapping[str, FCHKRecord],
) -> tuple[list[int], Any]:
    for label, kind in (
        ("Number of atoms", "I"),
        ("Atomic numbers", "I"),
        ("Current cartesian coordinates", "R"),
    ):
        if label not in records or records[label].data_type != kind:
            raise FormatMismatchError(f"Missing or invalid FCHK structure record {label!r}.")
    atoms = _int_array(records, "Atomic numbers")
    coordinate_values = _float_array(records, "Current cartesian coordinates", allow_nonfinite=True)
    declared = _int_value(records, "Number of atoms")
    if not atoms or declared != len(atoms) or len(coordinate_values) != 3 * len(atoms):
        raise FormatMismatchError("FCHK atom count does not match atomic numbers and coordinates.")
    if any(number < 0 or number > 118 for number in atoms):
        raise FormatMismatchError("FCHK atomic numbers must be in the range 0 to 118.")
    if not np.isfinite(coordinate_values).all():
        raise FormatMismatchError("FCHK Cartesian coordinates must be finite.")
    coords = (np.asarray(coordinate_values).reshape(-1, 3) * atom_ureg.bohr).to(atom_ureg.angstrom)
    return atoms, coords


def extract_fchk_connectivity(
    records: Mapping[str, FCHKRecord], atoms: list[int], coords: Any
) -> dict[str, Any]:
    """Read the fixed-size neighbor slots, not a calculated bond-order matrix."""
    if not any(name in records for name in ("NBond", "IBond", "RBond")):
        return {}
    width = _int_value(records, "MxBond")
    if width is None or width < 0:
        raise FormatMismatchError("Missing or invalid FCHK MxBond.")

    def vector(name: str, kind: str, size: int) -> list[Any]:
        record = records.get(name)
        if (
            record is None
            or record.data_type != kind
            or not isinstance(record.value, list)
            or len(record.value) != size
        ):
            raise FormatMismatchError(f"Missing or invalid FCHK {name} connectivity array.")
        return record.value

    counts = vector("NBond", "I", len(atoms))
    targets = vector("IBond", "I", len(atoms) * width)
    orders = vector("RBond", "R", len(targets)) if "RBond" in records else None
    pairs: dict[tuple[int, int], float | None] = {}
    for i, count in enumerate(counts):
        if not 0 <= count <= width:
            raise FormatMismatchError("FCHK NBond is outside the MxBond slot range.")
        for slot in range(width):
            index = i * width + slot
            target = targets[index]
            order = orders[index] if orders is not None else None
            if slot >= count:
                if target or order:
                    raise FormatMismatchError("Nonempty FCHK connectivity padding after NBond.")
                continue
            j = target - 1
            if not 0 <= j < len(atoms) or i == j or (i, j) in pairs:
                raise FormatMismatchError("Invalid or duplicate FCHK IBond neighbor.")
            if order is not None and (not math.isfinite(order) or order < 0):
                raise FormatMismatchError("Invalid FCHK RBond order.")
            pairs[i, j] = order
    for (i, j), order in pairs.items():
        if (j, i) not in pairs or pairs[j, i] != order:
            raise FormatMismatchError("Asymmetric FCHK IBond/RBond connectivity.")
    charge, multiplicity = extract_fchk_state(records)
    table = GaussianConnectivity(
        atoms=tuple(atoms),
        bonds=tuple((i, j, order) for (i, j), order in pairs.items() if i < j),
        state_observed=charge is not None and multiplicity is not None,
    )
    fields: dict[str, Any] = {"gaussian_connectivity": table}
    if (mol := table.topology(coords, charge, multiplicity)) is not None:
        fields.update(provided_topology=mol, charge=charge, multiplicity=multiplicity)
    return fields


def merge_fchk_connectivity(
    fields: dict[str, Any], extra: dict[str, Any], trace: SidecarTrace
) -> None:
    """Transfer an explicitly matched table in the log's atom order and coordinate axes."""
    table = extra.get("gaussian_connectivity")
    if not isinstance(table, GaussianConnectivity) or not table.state_observed:
        return
    if not {"atoms", "charge", "multiplicity"} <= trace.checked or not (
        trace.checked & {"coords", "standard_coords"}
    ):
        return
    if any(
        fields.get(key) is not None
        for key in (
            "gaussian_connectivity",
            "provided_topology",
            "bonds",
            "periodic_bonds",
            "formal_charges",
            "formal_num_radicals",
            "topology_reconstruction_status",
        )
    ):
        return
    table.check_atoms(fields["atoms"])
    fields["gaussian_connectivity"] = table
    trace.provided.add("gaussian_connectivity")
    # The matched checkpoint may be in standard orientation. Retain the
    # original log conformer rather than copying the checkpoint conformer.
    coords = fields.get("coords")
    if (
        coords is not None
        and (mol := table.topology(coords, extra["charge"], extra["multiplicity"])) is not None
    ):
        fields["provided_topology"] = mol
        trace.provided.update(("bonds", "formal_charges", "formal_num_radicals"))


def extract_fchk_atomic_masses(
    records: Mapping[str, FCHKRecord],
    num_atoms: int,
) -> Any | None:
    """Extract Gaussian fchk ``Real atomic weights`` in source atom order."""

    values = _float_array(records, "Real atomic weights")
    if len(values) != num_atoms:
        return None
    return np.asarray(values, dtype=float) * atom_ureg.amu


def extract_fchk_energies(
    records: Mapping[str, FCHKRecord],
    *,
    method: str | None,
    capture_source_evidence: bool,
) -> Energies | None:
    label_fields = (
        ("SCF Energy", "reference_energy"),
        ("MP2 Energy", "mp2_energy"),
        ("MP3 Energy", "mp3_energy"),
        ("MP4 Energy", "mp4_energy"),
        ("MP4D Energy", "mp4_energy"),
        ("MP4DQ Energy", "mp4_energy"),
        ("MP4SDQ Energy", "mp4_energy"),
        ("Cluster Energy", "ccsd_energy"),
        ("Cluster Energy with triples", "ccsd_t_energy"),
        ("Total Energy", "electronic_energy"),
    )
    payload: dict[str, Any] = {}
    observations: list[EnergyObservation] = []
    for label, field in label_fields:
        value = _float_value(records, label)
        if value is None:
            continue
        energy = value * atom_ureg.hartree
        payload[field] = energy
        if capture_source_evidence:
            observations.append(
                EnergyObservation(
                    method=method or "Gaussian",
                    quantity_semantics="total_energy" if label == "Total Energy" else "component",
                    value=energy,
                    source_label=label,
                )
            )
    if observations:
        payload["observations"] = observations
    return Energies.model_validate(payload) if payload else None


def extract_fchk_forces(records: Mapping[str, FCHKRecord], num_atoms: int) -> Any | None:
    values = _float_array(records, "Cartesian Gradient")
    if len(values) != num_atoms * 3:
        return None
    return -np.asarray(values).reshape(num_atoms, 3) * atom_ureg.hartree / atom_ureg.bohr


def extract_fchk_hessian(records: Mapping[str, FCHKRecord], num_atoms: int) -> Any | None:
    values = _float_array(records, "Cartesian Force Constants")
    size = num_atoms * 3
    if len(values) != size * (size + 1) // 2:
        return None
    return (
        fill_symmetric_matrix(np.asarray(values, dtype=float))
        * atom_ureg.hartree
        / atom_ureg.bohr**2
    )


def extract_fchk_orbitals(
    records: Mapping[str, FCHKRecord], *, reference_method: str | None = None
) -> MolecularOrbitals | None:
    alpha = _float_array(records, "Alpha Orbital Energies")
    if not alpha or not valid_orbital_count(records, len(alpha)):
        return None
    beta = _float_array(records, "Beta Orbital Energies")
    counts = electron_counts(records)
    if counts is None:
        return None
    alpha_electrons, beta_electrons = counts
    if "Beta Orbital Energies" in records and len(beta) != len(alpha):
        return None
    for count, energies in ((alpha_electrons, alpha), (beta_electrons, beta or alpha)):
        if count is not None and not 0 <= count <= len(energies):
            return None
    reference = (reference_method or "").upper()
    shared = not beta and reference.startswith("R")
    if shared:
        beta = list(alpha)
    return MolecularOrbitals(
        alpha_energies=np.asarray(alpha) * atom_ureg.hartree,
        beta_energies=np.asarray(beta) * atom_ureg.hartree,
        alpha_occupancies=[
            None if alpha_electrons is None else float(index < alpha_electrons)
            for index in range(len(alpha))
        ],
        beta_occupancies=[
            None if beta_electrons is None else float(index < beta_electrons)
            for index in range(len(beta))
        ],
        orbital_basis="shared_spatial" if shared else "spin_resolved",
        occupancy_origin="electron_counts",
        total_occupancies=[
            float((index < alpha_electrons) + (index < beta_electrons))
            for index in range(len(alpha))
        ]
        if shared and alpha_electrons is not None and beta_electrons is not None
        else [],
    )


def extract_fchk_orbital_fields(
    records: Mapping[str, FCHKRecord],
    atoms: list[int],
    *,
    reference_method: str,
    source_format: str,
) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    if orbitals := extract_fchk_orbitals(records, reference_method=reference_method):
        fields["molecular_orbitals"] = orbitals
    if wavefunction := extract_fchk_wavefunction(
        records, atoms, source_format=source_format, reference_method=reference_method
    ):
        fields["wavefunction"] = wavefunction
        if orbitals and not wavefunction.spin_resolved and len(orbitals) == wavefunction.n_orbitals:
            orbitals.coefficients = list(wavefunction.coefficients)
    if total_spin := extract_fchk_total_spin(records):
        fields["total_spin"] = total_spin
    return fields


def extract_fchk_derivatives(
    records: Mapping[str, FCHKRecord],
    num_atoms: int,
    *,
    capture_source_evidence: bool,
    program: str,
) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    if (forces := extract_fchk_forces(records, num_atoms)) is not None:
        fields.update(
            forces=forces,
            forces_axis_order=("atom", "cartesian"),
            forces_atom_order="source",
            forces_orientation="source",
        )
        if capture_source_evidence:
            fields["force_source_field"] = "Cartesian Gradient"
            fields["force_transformation"] = (
                f"Elementwise negation of the {program + ' ' if program else ''}fchk Cartesian Gradient"
            )
    if (hessian := extract_fchk_hessian(records, num_atoms)) is not None:
        fields.update(
            hessian=hessian,
            hessian_axis_order=("atom_cartesian", "atom_cartesian"),
            hessian_atom_order="source",
            hessian_orientation="source",
        )
    return fields


def extract_fchk_populations(
    records: Mapping[str, FCHKRecord], num_atoms: int
) -> ChargeSpinPopulations | None:
    record_specs = {
        "Mulliken Charges": ("mulliken_charges", "mulliken", "charge", None),
        "Mulliken Spin Densities": (
            "mulliken_spins",
            "mulliken",
            "spin_density",
            "total",
        ),
        "APT Charges": ("apt_charges", "apt", "charge", None),
        "Hirshfeld Charges": ("hirshfeld_charges", "hirshfeld", "charge", None),
        "Hirshfeld Spin Densities": (
            "hirshfeld_spins",
            "hirshfeld",
            "spin_density",
            "total",
        ),
        "CM5 Charges": ("cm5_charges", "cm5", "charge", None),
        "ESP Charges": ("esp_charges", "esp", "charge", None),
        "NPA Charges": ("npa_charges", "npa", "charge", None),
        "NPA Spins": ("npa_spins", "npa", "spin_density", "total"),
        "NPA Alpha Spin Densities": (
            "npa_alpha_spin_densities",
            "npa",
            "spin_density",
            "alpha",
        ),
        "NPA Beta Spin Densities": (
            "npa_beta_spin_densities",
            "npa",
            "spin_density",
            "beta",
        ),
    }
    populations: dict[str, Any] = {}
    for source_label, (key, scheme, quantity, spin_channel) in record_specs.items():
        values = _float_array(records, source_label)
        if len(values) == num_atoms:
            populations[key] = {
                "scheme": scheme,
                "quantity": quantity,
                "values": values,
                "spin_channel": spin_channel,
                "source_label": source_label,
            }
    return (
        ChargeSpinPopulations.model_validate({"populations": populations}) if populations else None
    )


def extract_fchk_total_spin(records: Mapping[str, FCHKRecord]) -> TotalSpin | None:
    spin_square = _float_value(records, "S**2")
    if spin_square is None:
        return None
    return TotalSpin(
        spin_square=spin_square,
        spin_quantum_number=math.sqrt(max(spin_square, 0.0) + 0.25) - 0.5,
    )


def extract_fchk_polarizability(records: Mapping[str, FCHKRecord]) -> Polarizability | None:
    payload: dict[str, Any] = {}
    atomic_charge = atom_ureg.atomic_unit_of_current * atom_ureg.atomic_unit_of_time
    dipole = _float_array(records, "Dipole Moment")
    if len(dipole) == 3:
        payload["dipole"] = np.asarray(dipole) * atomic_charge * atom_ureg.bohr
    elif len(dipole_debye := _float_array(records, "Dipole_Data")) == 3:
        # Q-Chem's Dipole_Data uses the unit of its printed dipole table.
        payload["dipole"] = np.asarray(dipole_debye) * atom_ureg.debye
    tensor = _float_array(records, "Polarizability")
    if len(tensor) == 6:
        payload["polarizability_tensor"] = np.asarray(tensor) * atom_ureg.bohr**3
    quadrupole = _float_array(records, "Quadrupole Moment")
    if len(quadrupole) == 6:
        # The FCHK components match the LOG traceless quadrupole in atomic units.
        payload["traceless_quadrupole"] = np.asarray(quadrupole) * atomic_charge * atom_ureg.bohr**2
    return Polarizability.model_validate(payload) if payload else None


def extract_fchk_nmr(
    records: Mapping[str, FCHKRecord],
    atoms: list[int],
    *,
    route: str,
) -> NMR | None:
    num_atoms = len(atoms)
    shielding_values = _float_array(records, "NMR shielding", allow_nonfinite=True)
    if num_atoms <= 0:
        return None

    route_matches = fchk_patterns.NMR_ROUTE.find_matches(route)
    route_options = route_matches[0].group("options").upper() if route_matches else ""
    gauge = next(
        (
            candidate
            for candidate in ("GIAO", "CSGT", "IGAIM", "SINGLEORIGIN")
            if candidate in route_options
        ),
        None,
    )
    shielding_tensors: list[dict[str, Any]] = []
    if len(shielding_values) == num_atoms * 9:
        periodic_table = Chem.GetPeriodicTable()
        tensors = (
            np.asarray(shielding_values, dtype=float).reshape(num_atoms, 3, 3).transpose(0, 2, 1)
            * _FCHK_SHIELDING_AU_TO_PPM
        )
        for atom_index, (atomic_number, tensor) in enumerate(zip(atoms, tensors, strict=True)):
            if not np.isfinite(tensor).all():
                continue
            principal_values = np.linalg.eigvalsh((tensor + tensor.T) / 2.0)
            shielding_tensors.append(
                {
                    "atom_index": atom_index,
                    "atom_symbol": periodic_table.GetElementSymbol(atomic_number),
                    "shielding_tensor": tensor * atom_ureg.ppm,
                    "isotropic": float(np.trace(tensor) / 3.0) * atom_ureg.ppm,
                    "anisotropy": float(
                        principal_values[2] - (principal_values[0] + principal_values[1]) / 2.0
                    )
                    * atom_ureg.ppm,
                    "principal_values": principal_values * atom_ureg.ppm,
                    "anisotropy_convention": "Gaussian",
                    "orientation": "unknown",
                }
            )
    payload: dict[str, Any] = {"gauge": gauge, "shielding_tensors": shielding_tensors}

    coupling_values = _float_array(records, "Isotropic Spin-Spin Couplings")
    packed_size = num_atoms * (num_atoms + 1) // 2
    if len(coupling_values) == packed_size * 4:
        contributions = np.asarray(coupling_values, dtype=float).reshape(4, packed_size)
        component_matrices = {
            component_name: fill_symmetric_matrix(contribution) * atom_ureg.Hz
            for component_name, contribution in zip(
                ("FC", "SD", "PSO", "DSO"), contributions, strict=True
            )
        }
        payload["coupling_atom_indices"] = list(range(num_atoms))
        payload["spin_spin_coupling_k_components"] = component_matrices
        payload["spin_spin_coupling_k"] = sum(
            component_matrices.values(), start=np.zeros((num_atoms, num_atoms)) * atom_ureg.Hz
        )
    if not shielding_tensors and "spin_spin_coupling_k" not in payload:
        return None
    return NMR.model_validate(payload)


def extract_fchk_vibrations(records: Mapping[str, FCHKRecord], num_atoms: int) -> Vibrations | None:
    """Map Vib-E2 blocks validated against the matching Raman log/fchk fixture.

    Basis and derivative-presence gate: docs/en/reference/formats/g16fchk.md.
    """
    num_modes = _int_value(records, "Number of Normal Modes") or 0
    vib_e2 = _float_array(records, "Vib-E2", allow_nonfinite=True)
    if (
        num_modes <= 0
        or not compatible_mode_count(num_atoms, num_modes)
        or len(vib_e2) < num_modes
        or len(vib_e2) % num_modes
        or not np.isfinite(vib_e2[:num_modes]).all()
    ):
        return None
    payload: dict[str, Any] = {
        "frequencies": np.asarray(vib_e2[:num_modes]) * atom_ureg.cm_1,
        "mode_indices": list(range(num_modes)),
        "source_program": "Gaussian",
    }
    # Vib-E2 blocks 5/6/7 are zero-filled even when Raman was not computed.
    # Require the derivatives before interpreting those blocks as observations.
    has_raman = len(_float_array(records, "Polarizability Derivatives")) == num_atoms * 18
    for block, field, unit in (
        (1, "reduced_masses", "amu"),
        (2, "force_constants", "mdyne/angstrom"),
        (3, "IR_intensities", "km/mol"),
        (4, "raman_activities", "angstrom**4/amu"),
        (5, "raman_depolarization_ratios_polarized", "dimensionless"),
        (6, "raman_depolarization_ratios_unpolarized", "dimensionless"),
    ):
        if block >= 4 and not has_raman:
            break
        values = vib_e2[num_modes * block : num_modes * (block + 1)]
        if len(values) == num_modes and np.isfinite(values).all():
            payload[field] = atom_ureg.Quantity(np.asarray(values), unit)
    mode_values = _float_array(records, "Vib-Modes")
    mode_size = num_atoms * 3
    if mode_size and len(mode_values) == num_modes * mode_size:
        payload["vibration_modes"] = [
            np.asarray(mode_values[index * mode_size : (index + 1) * mode_size]).reshape(
                num_atoms, 3
            )
            * atom_ureg.angstrom
            for index in range(num_modes)
        ]
        payload["axis_order"] = ("mode", "atom", "cartesian")
        payload["atom_order"] = "source"
        payload["normalization"] = "source_program"
        payload["mass_weighting"] = "unknown"
    return Vibrations.model_validate(payload)


def extract_fchk_thermal_information(
    records: Mapping[str, FCHKRecord],
) -> ThermalInformations | None:
    payload: dict[str, Any] = {}
    for label, field in (
        ("Thermal Energy", "U_T"),
        ("Thermal Enthalpy", "H_T"),
        ("Thermal Free Energy", "G_T"),
    ):
        value = _float_value(records, label)
        if value is not None:
            payload[field] = value * atom_ureg.Unit("hartree / particle")
    if not payload:
        return None
    payload["source_program"] = "Gaussian"
    electronic = _float_value(records, "Total Energy")
    if electronic is not None:
        reference = electronic * atom_ureg.Unit("hartree/particle")
        derivations: dict[str, str] = {}
        for total, correction in (("U_T", "TCE"), ("H_T", "TCH"), ("G_T", "TCG")):
            if total in payload:
                payload[correction] = payload[total] - reference
                derivations[correction] = f"{total} - Total Energy"
        payload["derivations"] = derivations
    for label, unit in (("Temperature", atom_ureg.K), ("Pressure", atom_ureg.atm)):
        if (value := _float_value(records, label)) is not None:
            payload[label.lower()] = value * unit
    # FCHK thermal totals do not identify the entropy approximation by themselves.
    return ThermalInformations.model_validate(payload)


def extract_fchk_status(records: Mapping[str, FCHKRecord]) -> Status:
    job_status = _int_value(records, "Job Status")
    has_energy = _float_value(records, "Total Energy") is not None
    return Status(
        scf_converged=True if has_energy else None,
        normal_terminated=(job_status == 1) if job_status is not None else None,
    )


def extract_fchk_optimization_status(
    records: Mapping[str, FCHKRecord], task_requests: list[QMTaskRequest]
) -> GeometryOptimizationStatus | None:
    if not any(task.enabled and task.task_type == "opt" for task in task_requests):
        return None
    status = extract_fchk_status(records)
    return GeometryOptimizationStatus(geometry_optimized=status.normal_terminated)


def parse_fchk_frame_records(
    file_content: str, *, only_extract_structure: bool = False, include_metadata: bool = False
) -> dict[str, FCHKRecord]:
    labels = STRUCTURE_LABELS if only_extract_structure else FRAME_LABELS
    if include_metadata:
        labels |= METADATA_LABELS
    return parse_fchk_records(file_content, wanted_labels=labels, _matrix_labels=MATRIX_LABELS)


__all__ = [
    "extract_fchk_energies",
    "extract_fchk_atomic_masses",
    "extract_fchk_connectivity",
    "extract_fchk_forces",
    "extract_fchk_hessian",
    "extract_fchk_metadata",
    "extract_fchk_state",
    "extract_fchk_derivatives",
    "extract_fchk_orbital_fields",
    "extract_fchk_nmr",
    "extract_fchk_optimization_status",
    "extract_fchk_orbitals",
    "extract_fchk_polarizability",
    "extract_fchk_populations",
    "extract_fchk_status",
    "extract_fchk_structure",
    "extract_fchk_thermal_information",
    "extract_fchk_total_spin",
    "extract_fchk_vibrations",
    "parse_fchk_frame_records",
]
