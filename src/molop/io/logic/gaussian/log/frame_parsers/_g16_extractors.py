from __future__ import annotations

from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np
from pint.facets.numpy.quantity import NumpyQuantity
from pint.facets.plain import PlainUnit

from molop.config import moloplogger
from molop.io.base_models.DataClasses import BondOrderMatrix, BondOrders, EnergyObservation
from molop.io.base_models.SearchPattern import MolOPMatch, MolOPPattern
from molop.io.logic.gaussian.log.frame_parsers._g16_shared import (
    ARCHIVE_TAIL,
    BERNY_STATE_BACKUP_PART,
    BERNY_STATE_MAJOR_PART,
    ELECTRIC_DIPOLE_PART,
    ENERGIES_IN_ARCHIVE_TAIL,
    FORCES_IN_CARTESIAN,
    FREQUENCY_ANALYSIS,
    HESSIAN_IN_ARCHIVE_TAIL,
    HESSIAN_IN_CARTESIAN,
    INPUT_COORDS,
    ISOTROPIC_POLARIZABILITY,
    POPULATION_ANALYSIS,
    SCF_ENERGIES,
    STANDARD_COORDS,
    THERMOCHEMISTRY_IN_ARCHIVE_TAIL,
    THERMOCHEMISTRY_PART,
    _extract_labeled_float_tokens,
    _extract_molecular_orbital_payload_from_text,
    _finite_value,
    _fixed_f10_5_fields,
    _summarize_parse_context,
    _temperature_and_pressure_from_block,
    _trim_molecular_orbital_symmetries,
    extract_coords,
    extract_rotation_constants,
    parse_rotational_constant,
)
from molop.io.logic.gaussian.log.parsers._g16_log_patterns import g16_log_patterns
from molop.io.logic.gaussian.log.parsers._g16log_archive_tail import (
    parse_archive_tail_energies,
    parse_archive_tail_hessian,
    parse_archive_tail_payload,
    parse_archive_tail_polarizability,
    parse_archive_tail_thermal_infos,
)
from molop.structure.utils import pt
from molop.unit import atom_ureg
from molop.utils.functions import fill_symmetric_matrix


@dataclass(slots=True)
class ParseState:
    content: str
    cursor: int = 0
    only_extract_structure: bool = False

    @property
    def remaining_content(self) -> str:
        return self.content[self.cursor :]

    def advance_to(self, next_cursor: int) -> None:
        self.cursor = max(self.cursor, next_cursor)


def _focus_from_state(pattern: MolOPPattern, state: ParseState) -> tuple[str, int]:
    return pattern.split_content_from(state.content, state.cursor)


def _last_population_matches(
    pattern: MolOPPattern, content: str, atoms: Sequence[int] | None
) -> list[MolOPMatch]:
    """Read one complete population column in source atom order."""

    cursor = 0
    latest: list[MolOPMatch] = []
    while located := pattern.locate_content_from(content, cursor):
        start_start, _start_end, _end_start, end_end = located
        latest = pattern.find_matches(content[start_start:end_end])
        if end_end <= cursor:
            break
        cursor = end_end
    if atoms and len(latest) != len(atoms):
        return []
    for index, row in enumerate(latest):
        if int(row.group("index")) != index + 1:
            return []
        if atoms and atoms[index] > 0 and pt.GetElementSymbol(atoms[index]) != row.group("symbol"):
            return []
    return latest


def _npa_populations(content: str, atoms: Sequence[int] | None) -> dict[str, Any]:
    """Keep the total and spin-resolved NBO summaries in separate columns."""
    if "Summary of Natural Population Analysis:" not in content:
        return {}
    # Gaussian prints the same table heading for all three channels. The
    # starred spin banners delimit them within the last NBO calculation.
    content = content.rpartition("Gaussian NBO Version")[2]
    sections = [("total", 0)]
    sections.extend(
        (header.group("spin").lower(), header.start())
        for header in g16_log_patterns.NBO_SPIN_HEADER.find_matches(content)
    )
    populations = {}
    for i, (spin, start) in enumerate(sections):
        end = sections[i + 1][1] if i + 1 < len(sections) else len(content)
        rows = _last_population_matches(g16_log_patterns.NPA_POPULATION, content[start:end], atoms)
        if rows:
            key = "npa_charges" if spin == "total" else f"npa_charges_for_{spin}_spin"
            populations[key] = {
                "scheme": "npa",
                "quantity": "charge",
                "values": [float(row.group("charge")) for row in rows],
                "spin_channel": spin,
                "source_label": "Summary of Natural Population Analysis",
            }
    return populations


def _orientation_from_state(
    state: ParseState,
    pattern: MolOPPattern,
) -> tuple[list[int] | None, NumpyQuantity | None]:
    focus_content, next_cursor = _focus_from_state(pattern, state)
    if focus_content == "":
        # No orientation and an orientation cut off inside its table are
        # distinct. The latter must not produce a frame with zero atoms.
        header = pattern.start_pattern_compiled
        if header is not None and header.search(state.content, state.cursor):
            raise ValueError("Incomplete Gaussian orientation table")
        return None, None
    state.advance_to(next_cursor)
    return extract_coords(focus_content, pattern)


def extract_input_coords_from_state(
    state: ParseState,
) -> tuple[list[int] | None, NumpyQuantity | None]:
    return _orientation_from_state(state, INPUT_COORDS)


def extract_standard_coords_from_state(
    state: ParseState,
) -> tuple[list[int] | None, NumpyQuantity | None]:
    return _orientation_from_state(state, STANDARD_COORDS)


def extract_energies_and_total_spin_from_state(
    state: ParseState,
    *,
    capture_source_evidence: bool = False,
) -> tuple[dict[str, Any] | None, dict[str, Any] | None]:
    scf_energies_dict: dict[str, Any] = {}
    total_spin_dict: dict[str, float | None] = {}
    observations: dict[str, EnergyObservation] = {}

    def record_energy(field: str, method: str, raw_value: str, source_label: str) -> None:
        value = _finite_value(raw_value)
        if value is None:
            return
        energy = value * atom_ureg.hartree
        scf_energies_dict[field] = energy
        if capture_source_evidence:
            observations[method] = EnergyObservation(
                method=method,
                quantity_semantics="total_energy",
                value=energy,
                source_label=source_label,
            )

    focus_content, next_cursor = _focus_from_state(SCF_ENERGIES, state)
    if focus_content:
        state.advance_to(next_cursor)
    else:
        focus_content = state.remaining_content
    # Gaussian can include all displaced calculations of a numerical
    # Hessian in one source frame. Keep the parent geometry's energies.
    focus_content = focus_content.partition("Re-enter D2Numr:")[0]
    # Most closed-shell frames have no spin record. Skip the optional-column
    # pattern entirely when its mandatory marker is absent.
    if "S**2" in focus_content and (
        spin := g16_log_patterns.SPIN_SPIN_SQUERE.search(focus_content)
    ):
        for name in ("spin_square", "spin_quantum_number"):
            raw_value = spin.group(name)
            if raw_value is not None and (value := _finite_value(raw_value)) is not None:
                total_spin_dict[name] = value
        if "spin_square" not in total_spin_dict:
            total_spin_dict.clear()

    if matches := g16_log_patterns.SCF_ENERGY_AND_FUNCTIONAL.find_matches(focus_content):
        record_energy("reference_energy", "reference", matches[0].group("energy"), "SCF Done")
    elif matches := g16_log_patterns.EXTERNAL_ENERGY_RESULT.find_matches(focus_content):
        record_energy(
            "reference_energy", "reference", matches[0].group("energy"), "Gaussian External Energy"
        )
    else:
        return None, total_spin_dict or None

    for matched in g16_log_patterns.ENERGY_MP2_4.find_matches(focus_content):
        method = matched.group("method").upper()
        record_energy(f"{method.lower()}_energy", method, matched.group("energy"), f"EU{method}")
    for pattern, field_name, method, label in (
        (g16_log_patterns.ENERGY_MP5, "mp5_energy", "MP5", "MP5"),
        (
            g16_log_patterns.ENERGY_CCSD,
            "ccsd_energy",
            "CCSD",
            "Wavefunction amplitudes converged. E(Corr)",
        ),
        (g16_log_patterns.ENERGY_CCSD_T, "ccsd_t_energy", "CCSD(T)", "CCSD(T)"),
    ):
        if matches := pattern.find_matches(focus_content):
            record_energy(field_name, method, matches[0].group("energy"), label)
    if observations:
        scf_energies_dict["observations"] = list(observations.values())
    return scf_energies_dict or None, total_spin_dict or None


def extract_polarizability_from_state(state: ParseState) -> dict[str, Any] | None:
    focus_content, next_cursor = _focus_from_state(ISOTROPIC_POLARIZABILITY, state)
    if focus_content == "":
        return None
    state.advance_to(next_cursor)
    if matches := g16_log_patterns.ISOTROPIC_POLARIZABILITY.find_matches(focus_content):
        return {"isotropic_polarizability": float(matches[0].group("value")) * atom_ureg.bohr**3}
    return None


def extract_nmr_from_state(
    state: ParseState, atoms: Sequence[int] | None = None
) -> dict[str, Any] | None:
    focus_content, next_cursor = _focus_from_state(g16_log_patterns.NMR_SHIELDING, state)
    if focus_content == "":
        return None
    state.advance_to(next_cursor)

    header_matches = g16_log_patterns.NMR_SHIELDING_HEADER.find_matches(focus_content)
    gauge = header_matches[0].group("gauge") if header_matches else None
    shielding_tensors: list[dict[str, Any]] = []
    component_names = (("xx", "xy", "xz"), ("yx", "yy", "yz"), ("zx", "zy", "zz"))
    matches = g16_log_patterns.NMR_SHIELDING.find_matches(focus_content)
    counts = Counter(int(match.group("atom_index")) - 1 for match in matches)
    for matched in matches:
        index = int(matched.group("atom_index")) - 1
        symbol = matched.group("atom_symbol")
        if index < 0 or counts[index] != 1:
            continue
        if atoms is not None and (
            index >= len(atoms) or pt.GetElementSymbol(atoms[index]) != symbol
        ):
            continue
        numbers = {
            key: float(value.replace("D", "E").replace("d", "e"))
            for key, value in matched.groupdict().items()
            if key not in ("atom_index", "atom_symbol")
        }
        if not all(np.isfinite(value) for value in numbers.values()):
            continue
        tensor = np.asarray([[numbers[component] for component in row] for row in component_names])
        shielding_tensors.append(
            {
                "atom_index": index,
                "atom_symbol": symbol,
                "shielding_tensor": tensor * atom_ureg.ppm,
                "isotropic": numbers["isotropic"] * atom_ureg.ppm,
                "anisotropy": numbers["anisotropy"] * atom_ureg.ppm,
                "principal_values": np.asarray([numbers[f"eigenvalue_{i}"] for i in (1, 2, 3)])
                * atom_ureg.ppm,
                "anisotropy_convention": "Gaussian",
                "orientation": "unknown",
            }
        )
    payload: dict[str, Any] = {"gauge": gauge, "shielding_tensors": shielding_tensors}
    # Coupling tables have their own axes. A missing or corrupt shielding
    # label cannot supply their dimensions or dictate an allocation size.
    coupling_size = len(atoms) if atoms is not None else len(matches)
    component_patterns = {
        "spin_spin_coupling_k_components": (
            ("FC", g16_log_patterns.NMR_COUPLING_FC_K),
            ("SD", g16_log_patterns.NMR_COUPLING_SD_K),
            ("PSO", g16_log_patterns.NMR_COUPLING_PSO_K),
            ("DSO", g16_log_patterns.NMR_COUPLING_DSO_K),
        ),
        "spin_spin_coupling_j_components": (
            ("FC", g16_log_patterns.NMR_COUPLING_FC_J),
            ("SD", g16_log_patterns.NMR_COUPLING_SD_J),
            ("PSO", g16_log_patterns.NMR_COUPLING_PSO_J),
            ("DSO", g16_log_patterns.NMR_COUPLING_DSO_J),
        ),
    }
    for field_name, patterns in component_patterns.items():
        components: dict[str, Any] = {}
        for component_name, pattern in patterns:
            coupling_content, _ = pattern.split_content(focus_content)
            matrix = _extract_nmr_coupling_matrix(coupling_content, coupling_size)
            if matrix is not None:
                components[component_name] = matrix * atom_ureg.Hz
        if components:
            payload[field_name] = components
    for pattern, field_name in (
        (g16_log_patterns.NMR_TOTAL_COUPLING_K, "spin_spin_coupling_k"),
        (g16_log_patterns.NMR_TOTAL_COUPLING_J, "spin_spin_coupling_j"),
    ):
        coupling_content, _ = pattern.split_content(focus_content)
        matrix = _extract_nmr_coupling_matrix(coupling_content, coupling_size)
        if matrix is not None:
            payload[field_name] = matrix * atom_ureg.Hz
    if any(key.startswith("spin_spin_coupling_") for key in payload):
        payload["coupling_atom_indices"] = list(range(coupling_size))
    elif not shielding_tensors:
        return None
    return payload


def _extract_nmr_coupling_matrix(content: str, size: int) -> np.ndarray | None:
    if not content or size <= 0:
        return None
    matrix = np.full((size, size), np.nan, dtype=float)
    columns: list[int] = []
    for line in content.splitlines():
        if column_match := g16_log_patterns.MATRIX_COLUMN_HEADER.match(line):
            columns = [int(token) - 1 for token in column_match.group("columns").split()]
            if len(set(columns)) != len(columns) or any(not 0 <= c < size for c in columns):
                return None
            continue
        row_match = g16_log_patterns.NMR_COUPLING_ROW.match(line)
        if row_match is None:
            continue
        row_index = int(row_match.group("row")) - 1
        values = [
            float(token.replace("D", "E").replace("d", "e"))
            for token in row_match.group("values").split()
        ]
        if not 0 <= row_index < size or len(values) > len(columns) or not np.isfinite(values).all():
            return None
        for column_index, value in zip(columns, values, strict=False):
            if column_index > row_index or not np.isnan(matrix[row_index, column_index]):
                return None
            matrix[row_index, column_index] = matrix[column_index, row_index] = value
    return matrix if np.isfinite(matrix).any() else None


_QUADRUPOLE_COMPONENTS = ("XX", "YY", "ZZ", "XY", "XZ", "YZ")
_MOMENT_TABLES: tuple[tuple[MolOPPattern, str, tuple[str, ...], PlainUnit], ...] = (
    (g16_log_patterns.DIPOLE_MOMENT, "dipole", ("X", "Y", "Z"), atom_ureg.debye),
    (
        g16_log_patterns.QUADRUPOLE_MOMENT,
        "quadrupole",
        _QUADRUPOLE_COMPONENTS,
        atom_ureg.debye * atom_ureg.angstrom,
    ),
    (
        g16_log_patterns.TRACELESS_QUADRUPOLE_MOMENT,
        "traceless_quadrupole",
        _QUADRUPOLE_COMPONENTS,
        atom_ureg.debye * atom_ureg.angstrom,
    ),
    (
        g16_log_patterns.OCTAPOLE_MOMENT,
        "octapole",
        ("XXX", "YYY", "ZZZ", "XYY", "XXY", "XXZ", "XZZ", "YZZ", "YYZ", "XYZ"),
        atom_ureg.debye * atom_ureg.angstrom**2,
    ),
    (
        g16_log_patterns.HEXADECAPOLE_MOMENT,
        "hexadecapole",
        (
            "XXXX",
            "YYYY",
            "ZZZZ",
            "XXXY",
            "XXXZ",
            "YYYX",
            "YYYZ",
            "ZZZX",
            "ZZZY",
            "XXYY",
            "XXZZ",
            "YYZZ",
            "XXYZ",
            "YYXZ",
            "ZZXY",
        ),
        atom_ureg.debye * atom_ureg.angstrom**3,
    ),
)


def _field_independent_moments(content: str) -> dict[str, NumpyQuantity]:
    """Keep the source component convention without borrowing from later tables."""
    moments: dict[str, NumpyQuantity] = {}
    for pattern, key, labels, unit in _MOMENT_TABLES:
        matches = pattern.match_content(content)
        if not matches or len(matches) != len(labels):
            continue
        values = {m.group("component"): _finite_value(m.group("value")) for m in matches}
        if values.keys() == set(labels) and None not in values.values():
            moments[key] = np.array([values[label] for label in labels], dtype=float) * unit
    return moments


def extract_populations_from_state(
    state: ParseState, atoms: Sequence[int] | None = None
) -> dict[str, Any]:
    infos: dict[str, Any] = {}
    mo: dict[str, Any] = {}
    pops: dict[str, Any] = {}
    polars: dict[str, Any] = {}
    focus_content, next_cursor = _focus_from_state(POPULATION_ANALYSIS, state)
    if focus_content == "":
        # An interrupted Link 601 may already contain the full eigenvalue
        # list and only a window of MO coefficients. Keep the energy indices
        # even if the N-N energy decomposition has not been written yet.
        start = state.content.find("Population analysis using the ", state.cursor)
        if start == -1 or state.content.find("eigenvalues --", start) == -1:
            return infos
        focus_content = state.content[start:]
        next_cursor = state.cursor
    state.advance_to(next_cursor)
    remainder_content = state.remaining_content
    try:
        patterns_and_keys_1: list[tuple[MolOPPattern, str]] = [
            (g16_log_patterns.MOLECULAR_ORBITALS_SYMMETRY_ALPHA, "alpha_symmetries"),
            (g16_log_patterns.MOLECULAR_ORBITALS_SYMMETRY_BETA, "beta_symmetries"),
            (g16_log_patterns.MOLECULAR_ORBITALS_SYMMETRY, "alpha_symmetries"),
        ]
        for pattern, key in patterns_and_keys_1:
            sub_focus_content, focus_content = pattern.split_content(focus_content)
            if matches := pattern.find_matches(sub_focus_content):
                mo[key] = [sym for matched in matches for sym in matched.group("symbols").split()]
        reference = g16_log_patterns.SCF_ENERGY_AND_FUNCTIONAL.find_first_named_group_value(
            state.content, "functional"
        )
        mo.update(
            _extract_molecular_orbital_payload_from_text(
                focus_content,
                reference_method=reference,
            )
        )
        patterns_and_keys_2: list[tuple[MolOPPattern, str, str, str, str, str | None]] = [
            (
                g16_log_patterns.MULLIKEN_SPIN_DENSITY,
                "mulliken_spins",
                "spin",
                "mulliken",
                "spin_density",
                "total",
            ),
            (
                g16_log_patterns.MULLIKEN_POPULATION,
                "mulliken_charges",
                "charge",
                "mulliken",
                "charge",
                None,
            ),
            (
                g16_log_patterns.APT_POPULATION,
                "apt_charges",
                "charge",
                "apt",
                "charge",
                None,
            ),
            (
                g16_log_patterns.LOWDIN_POPULATION,
                "lowdin_charges",
                "charge",
                "lowdin",
                "charge",
                None,
            ),
        ]
        for pattern, key, group_name, scheme, quantity, spin_channel in patterns_and_keys_2:
            if matches := _last_population_matches(pattern, state.content, atoms):
                pops[key] = {
                    "scheme": scheme,
                    "quantity": quantity,
                    "values": [float(matched.group(group_name)) for matched in matches],
                    "spin_channel": spin_channel,
                    "source_label": pattern.description,
                }
        sub_focus_content, focus_content = g16_log_patterns.ELECTRONIC_SPATIAL_EXTENT.split_content(
            focus_content
        )
        if matches := g16_log_patterns.ELECTRONIC_SPATIAL_EXTENT.find_matches(sub_focus_content):
            polars["electronic_spatial_extent"] = (
                float(matches[0].group("value")) * atom_ureg.bohr**2
            )
        polars.update(_field_independent_moments(focus_content))
        if exact_polarizability := _extract_labeled_float_tokens(
            remainder_content, "Exact polarizability:", expected_count=6, decimal_places=3
        ):
            polars["polarizability_tensor"] = np.array(exact_polarizability) * atom_ureg.bohr**3
        elif approx_polarizability := _extract_labeled_float_tokens(
            remainder_content, "Approx polarizability:", expected_count=6, decimal_places=3
        ):
            polars["polarizability_tensor"] = np.array(approx_polarizability) * atom_ureg.bohr**3
        if matches := _last_population_matches(
            g16_log_patterns.HIRSHFELD_POPULATION, state.content, atoms
        ):
            hirshfeld_source = "Hirshfeld charges, spin densities, dipoles, and CM5 charges"
            pops["hirshfeld_charges"] = {
                "scheme": "hirshfeld",
                "quantity": "charge",
                "values": [float(matched.group("charge")) for matched in matches],
                "source_label": hirshfeld_source,
            }
            pops["hirshfeld_spins"] = {
                "scheme": "hirshfeld",
                "quantity": "spin_density",
                "values": [float(matched.group("spin")) for matched in matches],
                "spin_channel": "total",
                "source_label": hirshfeld_source,
            }
            pops["cm5_charges"] = {
                "scheme": "cm5",
                "quantity": "charge",
                "values": [float(matched.group("q_cm5")) for matched in matches],
                "source_label": hirshfeld_source,
            }
        pops.update(_npa_populations(state.content, atoms))
        if matches := _last_population_matches(
            g16_log_patterns.ESP_POPULATION, state.content, atoms
        ):
            pops["esp_charges"] = {
                "scheme": "esp",
                "quantity": "charge",
                "values": [float(matched.group("charge")) for matched in matches],
                "source_label": "ESP charges",
            }
        if dipole_before_force := _extract_labeled_float_tokens(
            remainder_content, "Dipole        =", expected_count=3, decimal_places=8
        ):
            polars["dipole"] = (
                np.array(dipole_before_force)
                * atom_ureg.atomic_unit_of_current
                * atom_ureg.atomic_unit_of_time
                * atom_ureg.bohr
            )
        if polarizability_before_force := _extract_labeled_float_tokens(
            remainder_content, "Polarizability=", expected_count=6, decimal_places=8
        ):
            polars["polarizability_tensor"] = (
                np.array(polarizability_before_force) * atom_ureg.bohr**3
            )
        if "alpha_energies" in mo or "beta_energies" in mo:
            mo = _trim_molecular_orbital_symmetries(mo)
            if (
                mo.get("orbital_basis") == "shared_spatial"
                and mo.get("alpha_symmetries")
                and not mo.get("beta_symmetries")
            ):
                mo["beta_symmetries"] = list(mo["alpha_symmetries"])
            infos["molecular_orbitals"] = mo
        if pops:
            infos["charge_spin_populations"] = {"populations": pops}
        if polars:
            infos["polarizability"] = polars
    except (ValueError, IndexError) as exc:
        moloplogger.warning(
            "Error parsing populations: %s | context=%s",
            exc,
            _summarize_parse_context(remainder_content),
        )
    except Exception as exc:
        moloplogger.error(f"Unexpected error occurred while parsing populations: {exc}")
    return infos


def extract_bond_orders_from_state(
    state: ParseState, num_atoms: int, *, atoms: Sequence[int] | None = None
) -> BondOrders | None:
    """Read NBO atom-pair tables without merging total, alpha and beta channels.

    Basis: NBO BNDIDX tables; see docs/en/reference/formats/g16log.md and the NBO manual linked there. Missing cells stay NaN.
    """
    schemes = {
        "Wiberg bond index matrix in the NAO basis": ("wiberg_bond_order", "wiberg"),
        "Atom-atom overlap-weighted NAO bond order": (
            "atom_atom_overlap_bond_order",
            "overlap_weighted_nao",
        ),
        "MO bond order": ("mo_bond_order", "mo"),
    }
    if num_atoms <= 0 or not any(label in state.content for label in schemes):
        return None
    spin: Literal["alpha", "beta", "total"] = "total"
    records: dict[str, BondOrderMatrix] = {}
    lines = state.content.splitlines()
    for index, line in enumerate(lines):
        if matched := g16_log_patterns.NBO_SPIN_HEADER.match(line):
            spin = "alpha" if matched.group("spin") == "Alpha" else "beta"
        header = g16_log_patterns.NBO_BOND_ORDER_HEADER.match(line)
        if header is None:
            continue
        label = header.group("label")
        name, scheme = schemes[label]
        matrix = np.full((num_atoms, num_atoms), np.nan)
        columns: list[int] = []
        invalid = False
        for table_line in lines[index + 1 :]:
            if matched := g16_log_patterns.NBO_MATRIX_COLUMNS.match(table_line):
                columns = [int(value) - 1 for value in matched.group("columns").split()]
                if len(set(columns)) != len(columns) or any(
                    not 0 <= c < num_atoms for c in columns
                ):
                    invalid = True
                    break
            elif matched := g16_log_patterns.NBO_MATRIX_ROW.match(table_line):
                row = int(matched.group("atom")) - 1
                values = _parse_number_row(matched.group("values"))
                if (
                    not 0 <= row < num_atoms
                    or (
                        atoms is not None
                        and pt.GetElementSymbol(atoms[row]) != matched.group("symbol")
                    )
                    or len(values) > len(columns)
                    or not np.isfinite(values).all()
                    or any(not np.isnan(matrix[row, column]) for column in columns[: len(values)])
                ):
                    invalid = True
                    break
                for column, value in zip(columns[: len(values)], values, strict=True):
                    matrix[row, column] = value
            elif table_line.strip() and set(table_line.strip()) != {"-"}:
                # Column underlines contain spaces between their dash groups.
                if set(table_line.strip()) <= {"-", " "}:
                    continue
                break
        if invalid or not np.isfinite(matrix).any():
            continue
        key = name if spin == "total" else f"{name}_for_{spin}_spin"
        records[key] = BondOrderMatrix(
            scheme=scheme,
            values=matrix,
            spin_channel=spin,
            source_label=f"{label}:",
            missing_reason="cell not printed in source table" if np.isnan(matrix).any() else None,
            metadata={"source_program": "Gaussian", **({"basis": "NAO"} if scheme != "mo" else {})},
        )
    return BondOrders(bond_orders=records) if records else None


def _parse_number_row(values: str) -> list[float]:
    """Convert a validated Gaussian row, including adjacent signed fields."""
    normalized = values.replace("D", "E").replace("d", "e")
    try:
        return list(map(float, normalized.split()))
    except ValueError:
        # Adjacent fixed-width columns can share a boundary at a sign.
        return [
            float(token)
            for token in g16_log_patterns.NUMBER_TOKEN.find_named_group_values(normalized, "value")
        ]


def extract_vibrations_from_state(
    state: ParseState, atoms: Sequence[int] | None = None
) -> dict[str, Any] | None:
    """Read mode groups, IR, Raman activity and independent P/U ratios.

    Basis: Gaussian Freq and locally calculated water/hydrogen Raman fixtures;
    see docs/en/reference/formats/g16log.md.
    """
    focus_content, next_cursor = _focus_from_state(FREQUENCY_ANALYSIS, state)
    if focus_content == "":
        return None
    state.advance_to(next_cursor)
    xtb_g98 = g16_log_patterns.XTB_G98_HEADER.search(state.content) is not None
    vib_dict: dict[str, Any] = {"source_program": "xTB" if xtb_g98 else "Gaussian"}
    labels = g16_log_patterns.FREQUENCY_LABEL.find_matches(focus_content)
    if not labels:
        return vib_dict
    groups: list[tuple[int, str]] = []
    frequencies: list[float] = []
    source_indices: list[int] = []
    for i, label in enumerate(labels):
        # Skipping a malformed group can turn a transition state into a minimum.
        group = g16_log_patterns.FREQUENCIES.match(focus_content, label.start())
        if group is None:
            return None
        values = _parse_number_row(group.group("values"))
        frequencies.extend(values)
        end = labels[i + 1].start() if i + 1 < len(labels) else len(focus_content)
        groups.append((len(values), focus_content[group.end() : end]))
        # Only the two rows immediately before Frequencies can identify modes.
        stop = focus_content.rfind("\n", 0, label.start())
        for _ in range(2):
            if stop < 0:
                break
            start = focus_content.rfind("\n", 0, stop) + 1
            previous = focus_content[start:stop].rstrip("\r")
            stop = start - 1
            if header := g16_log_patterns.MODE_INDEX_ROW.match(previous):
                indices = header.group("indices").split()
                if len(indices) == len(values):
                    source_indices.extend(int(value) for value in indices)
                break
    if not np.isfinite(frequencies).all():
        return None
    vib_dict["frequencies"] = np.asarray(frequencies) * atom_ureg.cm_1
    # fakeG records explicit imaginary markers by its own one-based mode numbers.
    marker = "MolOP imaginary modes:"
    if marker in focus_content:
        marker_rows = [
            line.strip()[len(marker) :].split()
            for line in focus_content.splitlines()
            if line.strip().startswith(marker)
        ]
        if (
            len(marker_rows) != 1
            or not marker_rows[0]
            or any(
                not token.isdecimal() or len(token) > len(str(len(frequencies)))
                for token in marker_rows[0]
            )
        ):
            return None
        marked = {int(token) for token in marker_rows[0]}
        if len(marked) != len(marker_rows[0]) or min(marked) < 1 or max(marked) > len(frequencies):
            return None
        vib_dict["reported_imaginary"] = [i in marked for i in range(1, len(frequencies) + 1)]
    if len(source_indices) == len(frequencies) == len(set(source_indices)):
        vib_dict["source_mode_indices"] = source_indices

    # Validate each printed group independently. Equal totals do not imply
    # alignment if one group is short and another has extra columns.
    for field, pattern, unit, polarization in (
        ("reduced_masses", g16_log_patterns.FREQUENCIES_REDUCED_MASS, "amu", None),
        ("force_constants", g16_log_patterns.FREQUENCIES_FORCE_CONSTANTS, "mdyne/angstrom", None),
        ("IR_intensities", g16_log_patterns.FREQUENCIES_IR_INTENSITIES, "km/mol", None),
        ("raman_activities", g16_log_patterns.RAMAN_ACTIVITIES, "angstrom**4/amu", None),
        ("raman_depolarization_ratios", g16_log_patterns.RAMAN_DEPOLARIZATION, "dimensionless", ""),
        (
            "raman_depolarization_ratios_polarized",
            g16_log_patterns.RAMAN_DEPOLARIZATION,
            "dimensionless",
            "P",
        ),
        (
            "raman_depolarization_ratios_unpolarized",
            g16_log_patterns.RAMAN_DEPOLARIZATION,
            "dimensionless",
            "U",
        ),
    ):
        column: list[float] = []
        for width, body in groups:
            matches = [
                match
                for match in pattern.find_matches(body)
                if polarization is None or (match.group("polarization") or "") == polarization
            ]
            if len(matches) != 1:
                break
            values = _parse_number_row(matches[0].group("values"))
            if len(values) != width:
                break
            column.extend(values)
        if len(column) == len(frequencies) and np.isfinite(column).all():
            # xTB's Gaussian-like frequency export prints zero placeholders
            # for these columns even when stdout reports nonzero activities.
            if (
                xtb_g98
                and field
                in {
                    "reduced_masses",
                    "force_constants",
                    "raman_activities",
                    "raman_depolarization_ratios",
                }
                and not any(column)
            ):
                continue
            vib_dict[field] = atom_ureg.Quantity(np.asarray(column), unit)

    modes: list[NumpyQuantity] = []
    for group_size, body in groups:
        mode_rows = g16_log_patterns.FREQUENCIES_MODE.find_matches(body)
        atom_indices = [int(row.group("atom_index")) for row in mode_rows]
        atomic_numbers = [int(row.group("atomic_number")) for row in mode_rows]
        rows = [_parse_number_row(row.group("values")) for row in mode_rows]
        if (
            not rows
            or atom_indices != list(range(1, len(rows) + 1))
            or (atoms is not None and atomic_numbers != list(atoms))
            or any(len(row) != 3 * group_size for row in rows)
            or not np.isfinite(rows).all()
        ):
            modes.clear()
            break
        vectors = np.asarray(rows).reshape(len(rows), group_size, 3).transpose(1, 0, 2)
        modes.extend(vector * atom_ureg.angstrom for vector in vectors)
    if modes and len(modes) == len(frequencies):
        vib_dict["vibration_modes"] = modes
        vib_dict.update(
            {
                "axis_order": ("mode", "atom", "cartesian"),
                "atom_order": "source",
                "normalization": "unknown",
                "mass_weighting": "unknown",
            }
        )
    return vib_dict or None


def _principal_moments(raw: str) -> list[float] | None:
    # Gaussian prints three F10.5 fields. A four-digit moment or an overflow
    # marker can occupy the full column, leaving no delimiter on its left.
    fields = raw.split()
    if len(fields) != 3:
        fields = _fixed_f10_5_fields(raw)
        if len(fields) != 3:
            return None
    if not all(g16_log_patterns.PRINCIPAL_MOMENT.match(field) for field in fields):
        return None
    return [parse_rotational_constant(field) for field in fields]


def extract_thermal_infos_from_state(state: ParseState) -> dict[str, Any] | None:
    source_content = state.remaining_content
    focus_content, next_cursor = _focus_from_state(THERMOCHEMISTRY_PART, state)
    if focus_content == "":
        return None
    state.advance_to(next_cursor)
    thermal_dict: dict[str, Any] = {"source_program": "Gaussian", "entropy_model": "RRHO"}
    thermal_dict.update(_temperature_and_pressure_from_block(source_content))
    if matches := g16_log_patterns.MOLECULAR_MASS.find_matches(source_content):
        thermal_dict["molecular_mass"] = float(matches[0].group("mass")) * atom_ureg.amu
    if matches := g16_log_patterns.MOMENTS_OF_INERTIA.find_content_matches(source_content):
        values = _principal_moments(matches[0].group("values"))
        if values:
            thermal_dict["moments_of_inertia"] = (
                np.array(values) * atom_ureg.amu * atom_ureg.bohr**2
            )
    if matches := g16_log_patterns.ROTATIONAL_SYMMETRY_NUMBER.find_matches(source_content):
        thermal_dict["rotational_symmetry_number"] = int(matches[0].group("number"))
    if matches := g16_log_patterns.ROTATIONAL_TEMPERATURE.find_matches(source_content):
        thermal_dict["rotational_temperatures"] = (
            np.array(
                [parse_rotational_constant(matches[0].group(axis)) for axis in ("a", "b", "c")]
            )
            * atom_ureg.K
        )
    if matches := g16_log_patterns.ROTATIONAL_CONST_IN_FREQUENCY_ANALYSIS.find_matches(
        source_content
    ):
        thermal_dict["rotational_constants"] = (
            np.array(
                [parse_rotational_constant(matches[0].group(axis)) for axis in ("a", "b", "c")]
            )
            * atom_ureg.gigahertz
        )
    # Only contiguous rows after the temperature label belong to this table.
    if header := g16_log_patterns.VIBRATIONAL_TEMPERATURE.search(source_content):
        numeric_tokens = _parse_number_row(header.group("values"))
        position = header.end() + 1
        while row := g16_log_patterns.VIBRATIONAL_TEMPERATURE_ROW.match(source_content, position):
            numeric_tokens.extend(_parse_number_row(row.group("values")))
            position = row.end() + 1
        thermal_dict["vibrational_temperatures"] = np.array(numeric_tokens) * atom_ureg.K
        frequencies = [
            value
            for matched in g16_log_patterns.FREQUENCIES.find_matches(source_content)
            for value in _parse_number_row(matched.group("values"))
        ]
        positive_mode_indices = [
            mode_index for mode_index, frequency in enumerate(frequencies) if frequency > 0
        ]
        if len(positive_mode_indices) == len(numeric_tokens):
            thermal_dict["vibrational_temperature_mode_indices"] = positive_mode_indices
        elif len(frequencies) == len(numeric_tokens):
            thermal_dict["vibrational_temperature_mode_indices"] = list(range(len(frequencies)))
    if matches := g16_log_patterns.THERMOCHEMISTRY_CORRECTION.find_matches(focus_content):
        correction_mapping: dict[tuple[str, str], str] = {
            ("Zero-point", ""): "ZPVE",
            ("Thermal", " to Energy"): "TCE",
            ("Thermal", " to Enthalpy"): "TCH",
            ("Thermal", " to Gibbs Free Energy"): "TCG",
        }
        for matched in matches:
            key = correction_mapping.get((matched.group("kind"), matched.group("suffix")))
            value = _finite_value(matched.group("value"))
            if key is not None and value is not None:
                thermal_dict[key] = value * atom_ureg.Unit("hartree/particle")
    if matches := g16_log_patterns.THERMOCHEMISTRY_SUM.find_matches(focus_content):
        summary_mapping: dict[str, str] = {
            "zero-point Energies": "U_0",
            "thermal Energies": "U_T",
            "thermal Enthalpies": "H_T",
            "thermal Free Energies": "G_T",
        }
        for matched in matches:
            if (value := _finite_value(matched.group("value"))) is not None:
                thermal_dict[summary_mapping[matched.group("term")]] = value * atom_ureg.Unit(
                    "hartree/particle"
                )
    if matches := g16_log_patterns.THERMOCHEMISTRY_CV_S.find_matches(focus_content):
        for column, field in (("cv", "C_V"), ("entropy", "S")):
            if (value := _finite_value(matches[0].group(column))) is not None:
                thermal_dict[field] = value * atom_ureg.Unit("cal/mol/K")
    return thermal_dict or None


def extract_forces_from_state(
    state: ParseState, atoms: Sequence[int] | None = None
) -> NumpyQuantity | None:
    focus_content, next_cursor = _focus_from_state(FORCES_IN_CARTESIAN, state)
    if focus_content == "":
        return None
    state.advance_to(next_cursor)
    # The header and data are separated by a rule. A partial force table
    # cannot be attached to the source geometry without shifting atom IDs.
    assert FORCES_IN_CARTESIAN.end_pattern_compiled is not None
    body = FORCES_IN_CARTESIAN.end_pattern_compiled.split(focus_content, maxsplit=2)[1]
    rows = FORCES_IN_CARTESIAN.find_matches(body)
    if not rows or len(rows) != sum(bool(line.strip()) for line in body.splitlines()):
        return None
    if any(int(row.group("index")) != i for i, row in enumerate(rows, 1)):
        return None
    if atoms is not None and [int(row.group("atomic_number")) for row in rows] != list(atoms):
        return None
    values = np.asarray(
        [
            [float(row.group(axis).replace("D", "E").replace("d", "e")) for axis in "xyz"]
            for row in rows
        ]
    )
    if not np.isfinite(values).all():
        return None
    return values * atom_ureg.hartree / atom_ureg.bohr


def extract_hessian_from_state(
    state: ParseState, num_atoms: int | None = None
) -> NumpyQuantity | None:
    focus_content, next_cursor = _focus_from_state(HESSIAN_IN_CARTESIAN, state)
    if focus_content == "":
        return None
    state.advance_to(next_cursor)
    # Each lower-triangle block starts at its first printed column. Validate
    # row and column positions before flattening, not just the total count.
    rows: list[list[float]] = []
    first = last = 0
    for line in focus_content.splitlines()[1:-1]:
        if not line.strip():
            continue
        if header := g16_log_patterns.MATRIX_COLUMN_HEADER.match(line):
            columns = [int(value) for value in header.group("columns").split()]
            if columns != list(range(last + 1, last + 1 + len(columns))):
                return None
            first, last = columns[0], columns[-1]
            continue
        matched = HESSIAN_IN_CARTESIAN.match(line)
        if not first or matched is None:
            return None
        row = int(matched.group("row"))
        if not first <= row <= len(rows) + 1:
            return None
        if row == len(rows) + 1:
            rows.append([])
        values = _parse_number_row(matched.group("values"))
        if len(rows[row - 1]) != first - 1 or len(values) != min(row, last) - first + 1:
            return None
        rows[row - 1].extend(values)
    if not rows or last != len(rows) or any(len(row) != i for i, row in enumerate(rows, 1)):
        return None
    if num_atoms is not None and len(rows) != 3 * num_atoms:
        return None
    triangle = np.asarray([value for row in rows for value in row])
    if not np.isfinite(triangle).all():
        return None
    return fill_symmetric_matrix(triangle) * atom_ureg.hartree / atom_ureg.bohr**2


def extract_berny_from_state(
    state: ParseState,
    *,
    capture_source_evidence: bool = False,
) -> dict[str, Any] | None:
    berny_dict: dict[str, Any] = {}
    source_converged: dict[str, bool | None] = {}
    source_labels: dict[str, str] = {}
    start_index = state.content.find(
        "Item               Value     Threshold  Converged?", state.cursor
    )
    end_index = state.content.find(
        "GradGradGradGradGradGradGradGradGradGradGradGradGradGradGradGradGradGrad",
        start_index,
    )
    if start_index == -1 or end_index == -1:
        focus_content, next_cursor = _focus_from_state(BERNY_STATE_MAJOR_PART, state)
        if focus_content == "":
            focus_content, next_cursor = _focus_from_state(BERNY_STATE_BACKUP_PART, state)
    else:
        focus_content = state.content[start_index:end_index]
        next_cursor = end_index
    if focus_content == "":
        return None
    state.advance_to(next_cursor)
    if matches := g16_log_patterns.BERNY_STATE.find_matches(focus_content):
        mapping = {
            "Maximum Force": "max_force",
            "RMS Force": "rms_force",
            "Maximum Displacement": "max_displacement",
            "RMS Displacement": "rms_displacement",
        }
        units = {
            "max_force": atom_ureg.hartree / atom_ureg.bohr,
            "rms_force": atom_ureg.hartree / atom_ureg.bohr,
            "max_displacement": atom_ureg.bohr,
            "rms_displacement": atom_ureg.bohr,
        }
        for matched in matches:
            label = " ".join(matched.group("label").split())
            key = mapping[label]
            value = _finite_value(matched.group("value"))
            if value is None:
                continue
            berny_dict[key] = value * units[key]
            threshold = matched.group("threshold")
            if threshold and (limit := _finite_value(threshold)) is not None:
                berny_dict[f"{key}_threshold"] = limit * units[key]
            if capture_source_evidence:
                source_converged[key] = {"YES": True, "NO": False}.get(matched.group("converged"))
                source_labels[key] = label
    if (change := g16_log_patterns.ENERGY_CHANGE.search(focus_content)) and (
        energy := _finite_value(change["value"])
    ) is not None:
        berny_dict["energy_change"] = energy * atom_ureg.hartree
        if capture_source_evidence:
            source_converged["energy_change"] = None
            source_labels["energy_change"] = "Predicted change in Energy"
    if g16_log_patterns.BERNY_CONCLUSION.find_matches(focus_content):
        berny_dict["geometry_optimized"] = True
    elif "Optimization stopped." in focus_content:
        berny_dict["geometry_optimized"] = False
    if source_converged:
        berny_dict["source_converged"] = source_converged
    if source_labels:
        berny_dict["source_labels"] = source_labels
    return berny_dict or None


def extract_electric_dipole_and_polarizability_from_state(
    state: ParseState,
) -> dict[str, Any] | None:
    focus_content, next_cursor = _focus_from_state(ELECTRIC_DIPOLE_PART, state)
    if focus_content == "":
        return None
    state.advance_to(next_cursor)

    def components(pattern: MolOPPattern, block: str, column: str) -> dict[str, float]:
        values: dict[str, float] = {}
        for matched in pattern.find_matches(block):
            name = matched.group("component")
            value = float(matched.group(column).replace("D", "E").replace("d", "e"))
            if name in values or not np.isfinite(value):
                return {}
            values[name] = value
        return values

    # Link 9999 prints three different units on each row. Later tables can
    # reuse the component labels, so read only the corresponding blocks.
    dipole_block, _, polar_block = focus_content.partition("Dipole polarizability, Alpha")
    polar_block = polar_block.partition("First dipole hyperpolarizability")[0]
    dipole = components(g16_log_patterns.ELECTRIC_DIPOLE_MOMENT, dipole_block, "debye")
    polar = components(g16_log_patterns.DIPOLE_POLARIZABILITY, polar_block, "au")
    response: dict[str, Any] = {}
    if all(axis in dipole for axis in "xyz"):
        response["dipole"] = np.array([dipole[axis] for axis in "xyz"]) * atom_ureg.debye
    for label, key in (
        ("iso", "isotropic_polarizability"),
        ("aniso", "anisotropic_polarizability"),
    ):
        if label in polar:
            response[key] = polar[label] * atom_ureg.bohr**3
    order = ("xx", "yx", "yy", "zx", "zy", "zz")
    if all(axis in polar for axis in order):
        response["polarizability_tensor"] = (
            np.array([polar[axis] for axis in order]) * atom_ureg.bohr**3
        )
    return response or None


def extract_tail_metadata_from_state(state: ParseState) -> dict[str, Any]:
    focus_content, next_cursor = _focus_from_state(ARCHIVE_TAIL, state)
    if focus_content == "":
        return {}
    state.advance_to(next_cursor)
    payload, _tail_remaining = parse_archive_tail_payload(focus_content, include_coords=True)
    return payload.get("metadata", {})


def _energy_observations(payload: Mapping[str, Any]) -> tuple[EnergyObservation, ...]:
    raw_observations = payload.get("observations")
    if raw_observations is None:
        return ()
    if not isinstance(raw_observations, Sequence) or isinstance(raw_observations, (str, bytes)):
        raise TypeError("energy observations must be a sequence")
    return tuple(
        observation
        if isinstance(observation, EnergyObservation)
        else EnergyObservation.model_validate(observation)
        for observation in raw_observations
    )


def _energy_observation_identity(
    observation: EnergyObservation,
) -> tuple[str, str, str, str]:
    """Return the complete observation identity in a canonical energy unit."""

    magnitude = float(observation.value.to("hartree").magnitude)
    return (
        observation.method,
        observation.quantity_semantics,
        observation.source_label,
        magnitude.hex(),
    )


def merge_g16_energy_payloads(
    primary: Mapping[str, Any] | None,
    fallback: Mapping[str, Any] | None,
) -> dict[str, Any]:
    """Merge G16 energies while retaining all distinct typed observations.

    Scalar fields keep the first non-None value, so live frame extraction stays
    authoritative and the archive tail only fills missing values. Observations
    preserve primary-then-fallback order and deduplicate by their full contract
    identity after normalizing values to hartree.
    """

    payloads = tuple(payload for payload in (primary, fallback) if payload is not None)
    merged: dict[str, Any] = {}
    for payload in payloads:
        for key, value in payload.items():
            if key == "observations" or value is None or key in merged:
                continue
            merged[key] = value

    observations: list[EnergyObservation] = []
    seen_observations: set[tuple[str, str, str, str]] = set()
    for payload in payloads:
        for observation in _energy_observations(payload):
            identity = _energy_observation_identity(observation)
            if identity in seen_observations:
                continue
            seen_observations.add(identity)
            observations.append(observation)
    if observations:
        merged["observations"] = observations
    return merged


def _archive_energy_observations(energies: dict[str, Any]) -> list[EnergyObservation]:
    method_by_field = {
        "electronic_energy": "electronic",
        "reference_energy": "reference",
        "mp2_energy": "MP2",
        "mp3_energy": "MP3",
        "mp4_energy": "MP4",
        "mp5_energy": "MP5",
        "ccsd_energy": "CCSD",
        "ccsd_t_energy": "CCSD(T)",
    }
    return [
        EnergyObservation(
            method=method,
            quantity_semantics="total_energy",
            value=energies[field_name],
            source_label=f"Gaussian archive {method}",
        )
        for field_name, method in method_by_field.items()
        if energies.get(field_name) is not None
    ]


def extract_archive_tail_payload_from_state(
    state: ParseState,
    *,
    capture_source_evidence: bool = False,
) -> dict[str, Any]:
    focus_content, next_cursor = _focus_from_state(ARCHIVE_TAIL, state)
    if focus_content == "":
        return {}

    # All archive sub-payloads live inside the same bounded archive block. Parse
    # them before advancing past the block, otherwise energy fallback data can be
    # skipped on terminal frequency frames without a live "SCF Done" line.
    state.advance_to(next_cursor)
    payload, _tail_remaining = parse_archive_tail_payload(focus_content, include_coords=True)
    energies = payload.get("energies")
    if capture_source_evidence and isinstance(energies, dict):
        observations = _archive_energy_observations(energies)
        if observations:
            energies["observations"] = observations
    return payload


def extract_tail_energies_from_state(state: ParseState) -> dict[str, Any] | None:
    focus_content, next_cursor = _focus_from_state(ENERGIES_IN_ARCHIVE_TAIL, state)
    if focus_content == "":
        return None
    state.advance_to(next_cursor)
    return parse_archive_tail_energies(focus_content)


def extract_tail_thermal_infos_from_state(state: ParseState) -> dict[str, Any] | None:
    focus_content, next_cursor = _focus_from_state(THERMOCHEMISTRY_IN_ARCHIVE_TAIL, state)
    if focus_content == "":
        return None
    state.advance_to(next_cursor)
    return parse_archive_tail_thermal_infos(focus_content)


def extract_tail_polarizability_from_state(state: ParseState) -> dict[str, Any] | None:
    return parse_archive_tail_polarizability(state.remaining_content)


def extract_tail_hessian_from_state(state: ParseState) -> NumpyQuantity | None:
    focus_content, next_cursor = _focus_from_state(HESSIAN_IN_ARCHIVE_TAIL, state)
    if focus_content == "":
        return None
    state.advance_to(next_cursor)
    return parse_archive_tail_hessian(focus_content)


def extract_rotation_consts_from_state(state: ParseState) -> NumpyQuantity | None:
    return extract_rotation_constants(state.remaining_content)
