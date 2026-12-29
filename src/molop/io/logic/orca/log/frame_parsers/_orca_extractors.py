"""ORCA result extraction grounded in manual semantics and output fixtures.

Source IDs in docstrings resolve in
``docs/en/reference/formats/orcaout.md`` (Chinese peer under
``docs/zh``). That format page includes official manuals, property mappings and derivations. Fixture paths are relative to
``tests/test_files/orca/output_files``.
"""

from __future__ import annotations

from collections.abc import Iterator
from itertools import islice
from typing import Any, Literal

import numpy as np
from rdkit import Chem

from molop.io.base_models.DataClasses import (
    NMR,
    BondOrderMatrix,
    BondOrders,
    ChargeSpinPopulations,
    ElectronicState,
    ElectronicStates,
    Energies,
    EnergyObservation,
    GeometryOptimizationStatus,
    ImplicitSolvation,
    MolecularOrbitals,
    Polarizability,
    ShieldingTensor,
    ThermalInformations,
    TotalSpin,
    Vibrations,
)
from molop.io.base_models.ParseContainers import TextParseContext
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.orca.log.parsers._orca_log_patterns import orca_log_patterns
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


def _table_rows(text: str, start: int, *, skip_header: bool = False) -> Iterator[str]:
    """Read only the rows consumed by a table, without copying the rest of the job."""
    if start < 0:
        return
    stream = TextParseContext(text)
    stream.cursor = start
    if skip_header:
        stream.readline()
    while stream.cursor < len(text):
        yield stream.readline()


def _as_float(value: str) -> float:
    return float(value.replace("D", "E").replace("d", "e"))


def _last_scalar(pattern: MolOPPattern, text: str) -> float | None:
    matches = pattern.find_matches(text)
    if not matches:
        return None
    value = _as_float(matches[-1].group("value"))
    return value if np.isfinite(value) else None


def _decimal_places(value: str) -> int:
    exponent_positions = [
        position for marker in ("E", "e", "D", "d") if (position := value.find(marker)) >= 0
    ]
    mantissa = value[: min(exponent_positions)] if exponent_positions else value
    return len(mantissa.partition(".")[2])


def _normalized_optional_text(value: Any, *, upper: bool = False) -> str | None:
    if value is None:
        return None
    normalized = str(value).strip()
    if not normalized:
        return None
    return normalized.upper() if upper else normalized


def _orca_concrete_method(model_chemistry: Any) -> str:
    method_family = _normalized_optional_text(
        getattr(model_chemistry, "method_family", None), upper=True
    )
    method = _normalized_optional_text(getattr(model_chemistry, "method", None), upper=True)
    functional = _normalized_optional_text(getattr(model_chemistry, "functional", None))
    dispersion = _normalized_optional_text(
        getattr(model_chemistry, "dispersion_correction", None), upper=True
    )
    if method_family == "DFT" and functional is not None:
        if dispersion is not None and functional.upper().endswith(f"-{dispersion}"):
            functional = functional[: -(len(dispersion) + 1)]
        return functional
    return method or method_family or "electronic"


def _orca_coupled_cluster_methods(model_chemistry: Any) -> tuple[str, str]:
    concrete_method = _orca_concrete_method(model_chemistry)
    upper_method = concrete_method.upper()
    if upper_method == "CCSD(T)" or upper_method.startswith("DLPNO-CCSD(T)"):
        triples_position = upper_method.index("(T)")
        ccsd_method = (
            concrete_method[:triples_position] + concrete_method[triples_position + len("(T)") :]
        )
        return ccsd_method, concrete_method
    if upper_method == "CCSD" or upper_method.startswith("DLPNO-CCSD"):
        return concrete_method, f"{concrete_method}(T)"
    return "CCSD", "CCSD(T)"


def _parse_labeled_charge_block(
    text: str, header: str, atoms: list[int] | None = None
) -> tuple[list[float], list[float]]:
    start = text.rfind(header)
    if start < 0:
        return [], []
    hirshfeld = header == "HIRSHFELD ANALYSIS"
    row = orca_log_patterns.HIRSHFELD_ROW if hirshfeld else orca_log_patterns.MULLIKEN_CHARGE_ROW
    charges: list[float] = []
    spins: list[float] = []
    size = 0
    for line in _table_rows(text, start, skip_header=True):
        matched = row.match(line)
        if matched is None:
            # Only skip this table's preamble. An empty table can immediately
            # precede a different population scheme with the same row layout.
            stripped = line.strip()
            if not size and (
                not stripped.strip("-")
                or (hirshfeld and stripped.startswith(("Total integrated ", "ATOM ")))
            ):
                continue
            if stripped[:1].isdigit():
                return [], []
            break
        if int(matched.group("index")) != size or not _matches_atom(
            atoms, size, matched.group("symbol")
        ):
            return [], []
        for key, values in (("charge", charges), ("spin", spins)):
            token = matched.group(key)
            if token and not token.startswith("*"):
                value = _as_float(token)
                if np.isfinite(value):
                    values.append(value)
        size += 1
    if atoms is not None and size != len(atoms):
        return [], []
    return charges if len(charges) == size else [], spins if len(spins) == size else []


def extract_orca_coords(
    text: str,
    *,
    capture_source_evidence: bool = False,
) -> tuple[list[int] | None, Any | None, int | None]:
    """Read printed Angstrom coordinates in source atom order.

    Basis: ORCA-COORD; ``local/h2o_orca_v5_charges.out`` coordinate headers.
    Selecting the last table and retaining print precision are MolOP policies.
    """
    matches = orca_log_patterns.COORD_HEADER.find_matches(text)
    if not matches:
        return None, None, None
    start = matches[-1].end()
    rows: list[tuple[int, list[float]]] = []
    decimal_places: list[int] | None = [] if capture_source_evidence else None
    pt = Chem.GetPeriodicTable()
    gap = False
    for line in _table_rows(text, start):
        if not line.strip():
            gap = bool(rows)
            continue
        if not line.strip().strip("-"):
            if rows:
                break
            continue
        matched = orca_log_patterns.COORD_ROW.match(line)
        if matched is None:
            # Valid tables may contain a blank between atoms. A damaged
            # continuation must not shorten the molecule at that blank.
            if gap and line.split(maxsplit=1)[0] not in ATOMIC_NUMBERS:
                break
            raise ValueError("Malformed ORCA Cartesian coordinate row")
        gap = False
        symbol = matched.group("symbol")
        try:
            atomic_number = pt.GetAtomicNumber(symbol)
        except RuntimeError as exc:
            raise ValueError(f"Unknown element in ORCA coordinates: {symbol}") from exc
        if atomic_number <= 0:
            raise ValueError(f"Invalid element in ORCA coordinates: {symbol}")
        if decimal_places is not None:
            decimal_places.extend(_decimal_places(matched.group(axis)) for axis in ("x", "y", "z"))
        rows.append(
            (
                atomic_number,
                [
                    _as_float(matched.group("x")),
                    _as_float(matched.group("y")),
                    _as_float(matched.group("z")),
                ],
            )
        )
    if not rows:
        return None, None, None
    atoms = [row[0] for row in rows]
    positions = np.asarray([row[1] for row in rows], dtype=float)
    if not np.isfinite(positions).all():
        raise ValueError("ORCA coordinates must be finite")
    coords = positions * atom_ureg.angstrom
    coordinate_decimal_places = min(decimal_places) if decimal_places else None
    return atoms, coords, coordinate_decimal_places


def extract_orca_atomic_masses(
    text: str,
    *,
    expected_atom_count: int | None = None,
    atoms: list[int] | None = None,
) -> Any | None:
    """Extract the MASS column, not coordinate magnitudes, from the A.U. table.

    Basis: ORCA-COORD / ORCA-UNITS and the column labels in
    ``local/h2o_orca_v5_charges.out``. Printed masses are in amu, not bohr.
    """

    matches = orca_log_patterns.COORD_AU_HEADER.find_matches(text)
    if not matches:
        return None

    masses: list[float] = []
    for line in _table_rows(text, matches[-1].end()):
        matched = orca_log_patterns.COORD_AU_MASS_ROW.match(line)
        if matched is None:
            if not masses and (not line.strip().strip("-") or line.split()[:2] == ["NO", "LB"]):
                continue
            if line.lstrip()[:1].isdigit():
                return None
            break
        index = int(matched.group("index"))
        if index != len(masses) or not _matches_atom(atoms, index, matched.group("symbol")):
            return None
        masses.append(_as_float(matched.group("mass")))
    if not masses or not np.isfinite(masses).all() or min(masses) <= 0:
        return None
    if atoms is not None and len(masses) != len(atoms):
        return None
    if expected_atom_count is not None and len(masses) != expected_atom_count:
        return None
    return np.asarray(masses, dtype=float) * atom_ureg.amu


def extract_orca_energies(
    text: str,
    *,
    capture_source_evidence: bool = False,
    model_chemistry: Any = None,
) -> Energies | None:
    """Map observed total/reference/correlation labels without conflating them.

    Basis: ORCA-ENERGY; ``cclib/basicORCA6.0/water_{mp2,mp3,ccsd,ccsd_t}.out``.
    The spelling and separator distinguish E(MP2) totals from corrections.
    """
    energy_dict: dict[str, Any] = {}
    observations: list[EnergyObservation] = []

    def observe(
        method: str,
        quantity_semantics: Literal["total_energy", "correlation_correction", "component"],
        value: str,
        source_label: str,
        field: str | None = None,
    ) -> None:
        if not orca_log_patterns.NUMBER_TOKEN.match(value):
            return
        number = _as_float(value)
        if not np.isfinite(number):
            return
        energy = number * atom_ureg.hartree
        if field is not None:
            energy_dict[field] = energy
        if capture_source_evidence:
            observations.append(
                EnergyObservation(
                    method=method,
                    quantity_semantics=quantity_semantics,
                    value=energy,
                    source_label=source_label,
                )
            )

    if scf_matches := orca_log_patterns.SCF_ENERGY.find_matches(text):
        observe(
            "reference",
            "total_energy",
            scf_matches[-1].group("energy"),
            "Total Energy",
            "reference_energy",
        )

    if mp2_matches := orca_log_patterns.MP2_ENERGY.find_matches(text):
        matched = mp2_matches[-1]
        value = matched.group("mp2_total") or matched.group("mp2_equation_total")
        label = "MP2 TOTAL ENERGY" if matched.group("mp2_total") is not None else "E(MP2)"
        observe("MP2", "total_energy", value, label, "mp2_energy")

    if capture_source_evidence and (
        matches := orca_log_patterns.MP2_CORRELATION_ENERGY.find_matches(text)
    ):
        matched = matches[-1]
        for group_name, source_label in (
            ("labeled", "MP2 CORRELATION ENERGY"),
            ("equation", "EC(MP2)"),
            ("component", "E(MP2)"),
        ):
            if value := matched.group(group_name):
                observe("MP2", "correlation_correction", value, source_label)
                break

    if mp3_matches := orca_log_patterns.MP3_ENERGY.find_matches(text):
        observe("MP3", "total_energy", mp3_matches[-1].group("energy"), "E(MP3)", "mp3_energy")
    if capture_source_evidence:
        if matches := orca_log_patterns.MP3_CORRELATION_ENERGY.find_matches(text):
            observe(
                "MP3",
                "correlation_correction",
                matches[-1].group("energy"),
                "EC(MP3)",
            )
        if matches := orca_log_patterns.MP3_COMPONENT_ENERGY.find_matches(text):
            observe("MP3", "component", matches[-1].group("energy"), "E3")

    ccsd_method, ccsd_t_method = (
        _orca_coupled_cluster_methods(model_chemistry)
        if capture_source_evidence
        else ("CCSD", "CCSD(T)")
    )
    ccsd_matches = orca_log_patterns.CCSD_ENERGY.find_matches(text)
    ccsd_total_matches = (
        orca_log_patterns.CCSD_TOTAL_ENERGY.find_matches(text)
        if capture_source_evidence or not ccsd_matches
        else []
    )
    if ccsd_matches:
        observe(
            ccsd_method, "total_energy", ccsd_matches[-1].group("energy"), "E(CCSD)", "ccsd_energy"
        )
    if ccsd_total_matches:
        observe(
            ccsd_method,
            "total_energy",
            ccsd_total_matches[-1].group("energy"),
            "E(TOT)",
            None if ccsd_matches else "ccsd_energy",
        )

    if ccsd_t_matches := orca_log_patterns.CCSD_T_ENERGY.find_matches(text):
        observe(
            ccsd_t_method,
            "total_energy",
            ccsd_t_matches[-1].group("energy"),
            "E(CCSD(T))",
            "ccsd_t_energy",
        )

    if capture_source_evidence:
        if matches := orca_log_patterns.CCSD_CORRELATION_ENERGY.find_matches(text):
            observe(
                ccsd_method,
                "correlation_correction",
                matches[-1].group("energy"),
                "E(CORR)",
            )
        if matches := orca_log_patterns.TRIPLES_CORRECTION.find_matches(text):
            observe(
                ccsd_t_method,
                "component",
                matches[-1].group("energy"),
                "Triples Correction (T)",
            )
        if matches := orca_log_patterns.SCALED_TRIPLES_CORRECTION.find_matches(text):
            observe(
                ccsd_t_method,
                "component",
                matches[-1].group("energy"),
                "Scaled triples correction (T)",
            )
        if matches := orca_log_patterns.FINAL_CORRELATION_ENERGY.find_matches(text):
            concrete_method = _orca_concrete_method(model_chemistry).upper()
            observe(
                ccsd_t_method if "CCSD(T)" in concrete_method else ccsd_method,
                "correlation_correction",
                matches[-1].group("energy"),
                "Final correlation energy",
            )

    if final_matches := orca_log_patterns.FINAL_ENERGY.find_matches(text):
        observe(
            _orca_concrete_method(model_chemistry) if capture_source_evidence else "ORCA",
            "total_energy",
            final_matches[-1].group("energy"),
            "FINAL SINGLE POINT ENERGY",
            "electronic_energy",
        )
    if observations:
        energy_dict["observations"] = observations
    if not energy_dict:
        return None
    return Energies.model_validate(energy_dict)


def extract_orca_forces(
    text: str, num_atoms: int | None, atoms: list[int] | None = None
) -> Any | None:
    """Negate the Cartesian gradient: force = -dE/dR, in hartree/bohr.

    Basis: ORCA-ENERGY / ORCA-OPT; ``local/h2_grad_orca.out``,
    ``local/numerical_orca.out`` and the printed MP2 gradient grammar.
    """
    candidates = [
        (matched.start(), matched.end(), orca_log_patterns.GRADIENT_ROW)
        for matched in orca_log_patterns.GRADIENT_HEADER.find_matches(text)
    ]
    candidates.extend(
        (matched.start(), matched.end(), orca_log_patterns.INDEXED_GRADIENT_ROW)
        for matched in orca_log_patterns.INDEXED_GRADIENT_HEADER.find_matches(text)
    )
    if not candidates:
        return None
    _, start, row_pattern = max(candidates, key=lambda candidate: candidate[0])
    rows: list[list[float]] = []
    # ORCA 6.1 analytic AutoCI gradients and the final MP2 gradient use
    # zero-based indices without element symbols.
    indexed = row_pattern is orca_log_patterns.INDEXED_GRADIENT_ROW
    index_base = 0 if indexed else 1
    expected = len(atoms) if atoms is not None else num_atoms
    for line in _table_rows(text, start):
        if not line.strip() and (not rows or (expected is not None and len(rows) < expected)):
            continue
        matched = row_pattern.match(line)
        if matched is None:
            if line.lstrip()[:1].isdigit():
                return None
            break
        if int(matched.group("index")) != len(rows) + index_base:
            return None
        if not indexed and not _matches_atom(atoms, len(rows), matched.group("symbol")):
            return None
        rows.append([_as_float(matched.group(axis)) for axis in ("x", "y", "z")])
    if not rows or not np.isfinite(rows).all():
        return None
    if num_atoms is not None and len(rows) != num_atoms:
        return None
    if atoms is not None and len(rows) != len(atoms):
        return None
    return -np.asarray(rows, dtype=float) * atom_ureg.Unit("hartree / bohr")


def _vibration_table_lines(block: str) -> Iterator[str]:
    """Stop at the next section even when the current table has no rows."""
    for section in orca_log_patterns.SECTION_HEADER.find_iter(block) or ():
        if section.group("title").split()[0] != "MODE":
            block = block[: section.start()]
            break
    for line in block.splitlines():
        # Compact or damaged output may lack the rule under a heading.
        if line.strip().startswith(
            (
                "NORMAL MODES",
                "IR SPECTRUM",
                "RAMAN SPECTRUM",
                "THERMOCHEMISTRY",
                "CARTESIAN HESSIAN",
            )
        ):
            break
        yield line


def orca_mode_offset(leading_zeros: int, row_count: int, num_atoms: int | None) -> int:
    """Remove only the external zero prefix supported by the printed mode indices."""
    if num_atoms == 1 and leading_zeros == row_count == 3:
        return 3
    if num_atoms is not None and num_atoms > 1:
        if leading_zeros >= 5:
            return min(leading_zeros, 5 if num_atoms == 2 else 6)
        if leading_zeros == 3 and row_count == 3 * num_atoms:
            # Translation-only projection requires a full 3N table.
            return 3
    return 0


def extract_orca_vibrations(text: str, num_atoms: int | None) -> Vibrations | None:
    """Align frequency, displacement and spectrum rows by source mode number.

    Basis: ORCA-VIB; ``local/H2O_hess_orca.out`` (legacy) and
    ``cclib/basicORCA6.0/dvb_raman.out`` (modern IR and Raman).
    Leading-zero trimming and complete-array requirements are MolOP policies.
    """
    header = "VIBRATIONAL FREQUENCIES"
    start = text.rfind(header)
    if start < 0:
        return None
    block = text[start + len(header) :].replace("\r\n", "\n").replace("\r", "\n")
    frequencies: list[float] = []
    mode_indices: list[int] = []
    reported_imaginary: list[bool] = []
    leading_zeros = 0
    for line in _vibration_table_lines(block):
        matched = orca_log_patterns.FREQUENCY.match(line)
        if matched is None:
            # An unreadable first or last mode can still leave a plausible
            # number of rows for a molecule with a different linearity.
            head, colon, _ = line.partition(":")
            if (
                (colon and head.strip().isdigit())
                or ("cm**-1" in line.lower() and (colon or line.lstrip()[:1].isdigit()))
                or ("***" in line and "imaginary" in line.lower())
            ):
                return None
            continue
        frequency = _as_float(matched.group("frequency"))
        index = int(matched.group("idx"))
        # A missing row would promote an external zero mode during trimming.
        if not np.isfinite(frequency) or (mode_indices and index != mode_indices[-1] + 1):
            return None
        if index == leading_zeros and frequency == 0 and matched.group("imaginary") is None:
            leading_zeros += 1
        frequencies.append(frequency)
        mode_indices.append(index)
        reported_imaginary.append(matched.group("imaginary") is not None)
    if not frequencies:
        return None
    offset = orca_mode_offset(leading_zeros, len(frequencies), num_atoms)
    if offset:
        if len(frequencies) == offset:
            return None
        frequencies = frequencies[offset:]
        mode_indices = mode_indices[offset:]
        reported_imaginary = reported_imaginary[offset:]
    payload: dict[str, Any] = {
        "frequencies": np.asarray(frequencies, dtype=float) * atom_ureg.cm_1,
        "mode_indices": list(range(len(frequencies))),
        "source_mode_indices": mode_indices,
        "source_program": "ORCA",
        "orientation": "source",
    }
    if any(reported_imaginary):
        payload["reported_imaginary"] = reported_imaginary
    modes = _parse_orca_normal_modes(block, mode_indices, num_atoms)
    if modes:
        payload.update(
            vibration_modes=modes,
            normalization="source_program",
            mass_weighting="not_mass_weighted",
        )
    by_mode = dict(zip(mode_indices, frequencies, strict=True))
    ir_header, ir_rows = _parse_orca_spectrum(block, "IR SPECTRUM", by_mode)
    # ORCA-VIB documents the change after 4.2.1: modern Int is km/mol,
    # modern T**2 is a.u. Legacy H2O_hess_orca.out uses the T**2-labeled
    # third column. Detect the actual header, rather than assuming a version.
    intensity_column = 1 if "eps" in ir_header.lower().split() else 0
    if all(index in ir_rows and len(ir_rows[index]) > intensity_column for index in mode_indices):
        payload["IR_intensities"] = (
            np.asarray([ir_rows[index][intensity_column] for index in mode_indices])
            * atom_ureg.km
            / atom_ureg.mol
        )
    _, raman_rows = _parse_orca_spectrum(block, "RAMAN SPECTRUM", by_mode)
    if all(index in raman_rows and len(raman_rows[index]) == 2 for index in mode_indices):
        payload["raman_activities"] = (
            np.asarray([raman_rows[index][0] for index in mode_indices])
            * atom_ureg.angstrom**4
            / atom_ureg.amu
        )
        payload["raman_depolarization_ratios"] = (
            np.asarray([raman_rows[index][1] for index in mode_indices]) * atom_ureg.dimensionless
        )
    return Vibrations.model_validate(payload)


def _parse_orca_normal_modes(
    text: str, mode_indices: list[int], num_atoms: int | None
) -> list[Any]:
    """Preserve printed Cartesian vectors without another mass transform.

    Basis: NORMAL MODES text explicitly states M(i,i)=1/sqrt(m[i]) in both
    ORCA-VIB fixtures. The common model's displacement unit is a convention
    for these normalized vectors, not an observed absolute amplitude.
    """
    header = "NORMAL MODES"
    start = text.find(header)
    if start < 0 or num_atoms is None:
        return []
    columns: list[int] = []
    pending_rows = False
    displacements: dict[int, dict[int, float]] = {}
    for line in _vibration_table_lines(text[start + len(header) :]):
        # An all-integer displacement (e.g. "0 1 0") can look like a header.
        block_complete = not columns or len(displacements.get(columns[0], {})) == 3 * num_atoms
        if block_complete and (matched := orca_log_patterns.MODE_COLUMNS.match(line)):
            columns = [int(value) for value in matched.group("indices").split()]
            if len(columns) != len(set(columns)) or any(i in displacements for i in columns):
                return []
            pending_rows = True
            continue
        tokens = line.split()
        if (
            pending_rows
            and len(tokens) == len(columns)
            and all(orca_log_patterns.MODE_IRREP.match(token) for token in tokens)
        ):
            # ORCA 6 prints irreps such as Ag or 1-Au below each block header.
            continue
        if columns and (matched := orca_log_patterns.MODE_ROW.match(line)):
            pending_rows = False
            values = [_as_float(value) for value in matched.group("values").split()]
            if len(values) != len(columns) or not np.isfinite(values).all():
                return []
            row = int(matched.group("index"))
            if row in displacements.get(columns[0], {}):
                return []
            for index, value in zip(columns, values, strict=True):
                displacements.setdefault(index, {})[row] = value
        elif columns and line.strip() and set(line.strip()) != {"-"}:
            if pending_rows or line.lstrip()[:1].isdigit():
                return []
            break
    expected_rows = set(range(3 * num_atoms))
    if any(set(displacements.get(index, {})) != expected_rows for index in mode_indices):
        return []
    # Preserve ORCA's normalized Cartesian displacement vectors; do not
    # apply another mass factor or independently normalize each atom.
    return [
        np.asarray([displacements[index][row] for row in range(3 * num_atoms)]).reshape(
            num_atoms, 3
        )
        * atom_ureg.angstrom
        for index in mode_indices
    ]


def _parse_orca_spectrum(
    text: str, header: str, frequencies: dict[int, float]
) -> tuple[str, dict[int, list[float]]]:
    start = text.rfind(header)
    if start < 0:
        return "", {}
    header_lines: list[str] = []
    rows: dict[int, list[float]] = {}
    for line in _vibration_table_lines(text[start + len(header) :]):
        if matched := orca_log_patterns.SPECTRUM_ROW.match(line):
            index = int(matched.group("index"))
            frequency = _as_float(matched.group("frequency"))
            # The spectrum may round to two decimals. A conflicting frequency
            # means this intensity cannot be assigned to the matching index.
            if index in frequencies and not np.isclose(
                frequency, frequencies[index], atol=0.005001, rtol=0
            ):
                return "", {}
            values = [_as_float(value) for value in matched.group("values").split()]
            if index in rows or not np.isfinite(values).all():
                return "", {}
            rows[index] = values
        elif line.partition(":")[0].strip().isdigit():
            return "", {}
        elif rows:
            break
        else:
            header_lines.append(line)
    return "\n".join(header_lines), rows


def extract_orca_orbitals(text: str) -> MolecularOrbitals | None:
    """Read the last printed orbital table, retaining fractional occupations.

    Basis: ORCA-OUTPUT / ORCA-METHOD; ORBITAL ENERGIES in the water, ROCIS
    and ORCA 6.1 coupling fixtures. ``dvb_rocis.out`` explicitly limits virtual
    printing. Spin splitting follows the printed reference type and high-spin
    evidence; NaN/None padding is a MolOP representation policy.
    """
    start = text.rfind("ORBITAL ENERGIES")
    if start < 0:
        return None
    channels: dict[str, list[tuple[float, float | None, str | None]]] = {"alpha": [], "beta": []}
    channel = "alpha"
    spin_resolved = False
    for line in _table_rows(text, start, skip_header=True):
        stripped = line.strip()
        if not stripped or not stripped.strip("-"):
            continue
        fields = stripped.split()
        if fields == ["SPIN", "UP", "ORBITALS"]:
            if spin_resolved or channels["alpha"]:
                return None
            spin_resolved = True
        elif fields == ["SPIN", "DOWN", "ORBITALS"]:
            if not spin_resolved or channel == "beta" or not channels["alpha"]:
                return None
            channel = "beta"
        elif matched := orca_log_patterns.ORBITAL_ROW.match(line):
            if int(matched.group("index")) != len(channels[channel]):
                return None
            energy = _as_float(matched.group("energy"))
            occupancy = _as_float(matched.group("occupancy"))
            if not 0 <= occupancy <= (1 if spin_resolved else 2):
                return None
            if not np.isfinite(energy) or not np.isfinite(_as_float(matched.group("ev"))):
                return None
            channels[channel].append((energy, occupancy, matched.group("symmetry")))
        elif (
            stripped[0].isdigit()
            or stripped[0] in "+-."
            # A standalone overflow marker in the index column is distinct
            # from the "*Only the first ... virtual orbitals" footer.
            or (not fields[0].strip("*") and len(fields) > 1 and fields[1][0] in "0123456789+-.")
        ):
            return None
        elif channels[channel]:
            break
        elif fields[0] != "NO":
            return None
    if not channels["alpha"]:
        return None
    # A single restricted table contains total, rather than per-spin, OCC.
    if not spin_resolved:
        return _split_orca_restricted_orbitals(channels["alpha"], text[:start])
    payload: dict[str, Any] = {"orbital_basis": "spin_resolved", "occupancy_origin": "observed"}
    orbital_count = max(len(rows) for rows in channels.values())
    has_symmetries = any(row[2] is not None for rows in channels.values() for row in rows)
    for spin, rows in channels.items():
        missing_count = orbital_count - len(rows)
        # A limited virtual-orbital printout can leave one spin shorter.
        # Align source indices without inventing energies or occupations.
        payload[f"{spin}_energies"] = (
            np.asarray([row[0] for row in rows] + [np.nan] * missing_count) * atom_ureg.hartree
        )
        payload[f"{spin}_occupancies"] = [row[1] for row in rows] + [None] * missing_count
        if has_symmetries:
            payload[f"{spin}_symmetries"] = [row[2] for row in rows] + [None] * missing_count
    return MolecularOrbitals.model_validate(payload)


def _split_orca_restricted_orbitals(
    rows: list[tuple[float, float | None, str | None]], text: str
) -> MolecularOrbitals:
    """ORCA-METHOD: distinguish half-electron RHF from high-spin ROHF/ROKS.

    General ROHF can also be configuration/spin averaged or a coupled CSF.
    Without high-spin evidence, open-shell spin occupations remain unknown.
    """
    reference = ""
    if matches := orca_log_patterns.HF_TYPE.find_matches(text):
        reference = matches[-1].group("kind").upper()
    case = ""
    if matches := orca_log_patterns.ROHF_CASE.find_matches(text):
        case = matches[-1].group("case").upper()
    multiplicity = None
    if matches := orca_log_patterns.REFERENCE_MULTIPLICITY.find_matches(text):
        multiplicity = int(matches[-1].group("value"))
    singly_occupied = sum(occupancy == 1 for _, occupancy, _ in rows)
    integer_occupations = all(occupancy in (0, 1, 2) for _, occupancy, _ in rows)
    open_shell = reference in {"ROHF", "ROKS"}
    high_spin = (
        open_shell
        and integer_occupations
        and (
            case == "HIGHSPIN"
            or (not case and (reference == "ROKS" or multiplicity == singly_occupied + 1))
        )
    )
    return MolecularOrbitals.from_spatial_orbitals(
        np.asarray([energy for energy, _, _ in rows]) * atom_ureg.hartree,
        [occupancy for _, occupancy, _ in rows],
        closed_shell=reference in {"RHF", "RKS"},
        high_spin=high_spin,
        symmetries=[symmetry for _, _, symmetry in rows] if any(row[2] for row in rows) else None,
    )


def _matches_atom(atoms: list[int] | None, index: int, symbol: str) -> bool:
    return atoms is None or (
        0 <= index < len(atoms) and Chem.GetPeriodicTable().GetElementSymbol(atoms[index]) == symbol
    )


def extract_orca_bond_orders(
    text: str, num_atoms: int | None, *, atoms: list[int] | None = None
) -> BondOrders | None:
    """Read printed Mayer atom-pair entries into a symmetric matrix.

    Basis: ORCA-POP, MAYER_BONDORDERTHRESH; ``local/H2O_hess_orca.out``.
    Unprinted pairs remain NaN; the source print threshold is retained.
    """
    start = text.rfind("Mayer bond orders larger than")
    if start < 0 or num_atoms is None:
        return None
    matrix = np.full((num_atoms, num_atoms), np.nan)
    found = False
    for line in _table_rows(text, start, skip_header=True):
        matches = orca_log_patterns.MAYER_BOND.find_matches(line)
        if len(matches) != line.count("B("):
            return None
        if not matches:
            if found or line.strip():
                break
            continue
        for matched in matches:
            first, second = int(matched.group("first")), int(matched.group("second"))
            value = _as_float(matched.group("value"))
            if (
                first >= num_atoms
                or second >= num_atoms
                or first == second
                or not np.isfinite(value)
                or not np.isnan(matrix[first, second])
                or not _matches_atom(atoms, first, matched.group("first_symbol"))
                or not _matches_atom(atoms, second, matched.group("second_symbol"))
            ):
                return None
            matrix[first, second] = matrix[second, first] = value
            found = True
    if not found:
        return None
    label = next(_table_rows(text, start)).strip()
    thresholds = orca_log_patterns.MAYER_THRESHOLD.find_matches(label)
    return BondOrders(
        bond_orders={
            "mayer_bond_order": BondOrderMatrix(
                scheme="mayer",
                values=matrix,
                source_label=label,
                print_threshold=_as_float(thresholds[0].group("value")) if thresholds else None,
                missing_reason="not printed in thresholded source table",
            ),
        },
    )


def extract_orca_total_spin(text: str) -> TotalSpin | None:
    """Retain observed <S**2> and derive an effective spin quantum number.

    Basis: ORCA-SPIN; ``cclib/basicORCA6.0/dvb_rocis.out`` contamination block.
    sqrt(<S**2> + 1/4) - 1/2 is derived, not the separately printed ideal spin.
    """
    spin_square = _last_scalar(orca_log_patterns.SPIN_SQUARE, text)
    if spin_square is None:
        return None
    return TotalSpin(
        spin_square=spin_square,
        spin_quantum_number=np.sqrt(max(spin_square, 0.0) + 0.25) - 0.5,
    )


def extract_orca_thermochemistry(text: str) -> dict[str, Any]:
    """Project the last temperature block into the shared thermal model.

    Basis: ORCA-THERMO / ORCA-UNITS; ``local/H2O_hess_orca.out``.
    Entropy rows hold T*S, so divide by T. TCE/TCH/TCG are total corrections
    relative to E(el), not ORCA's individual incremental correction rows.
    """
    start = text.rfind("THERMOCHEMISTRY AT")
    if start < 0:
        return {}
    block = text[start:]
    units = {"Eh": "hartree/particle", "AMU": "amu", "K": "K", "atm": "atm"}
    expected_units = {"Temperature": "K", "Pressure": "atm", "Total Mass": "AMU"}
    rows = {}
    for matched in orca_log_patterns.THERMAL_ROW.find_matches(block):
        label = matched.group("label").strip()
        unit = matched.group("unit")
        value = _as_float(matched.group("value"))
        if expected_units.get(label, "Eh") == unit and np.isfinite(value):
            rows[label] = atom_ureg.Quantity(value, units[unit])
    payload: dict[str, Any] = {}
    for label, field in (
        ("Zero point energy", "ZPVE"),
        ("Non-thermal (ZPE) correction", "ZPVE"),
        ("Total correction", "TCE"),
        ("Total thermal energy", "U_T"),
        ("Total Enthalpy", "H_T"),
        ("Final Gibbs free energy", "G_T"),
        ("Total Mass", "molecular_mass"),
    ):
        if label in rows:
            payload[field] = rows[label]
    if "Electronic energy" in rows:
        electronic = rows["Electronic energy"]
        if "ZPVE" in payload:
            payload["U_0"] = electronic + payload["ZPVE"]
        for total, correction in (("U_T", "TCE"), ("H_T", "TCH"), ("G_T", "TCG")):
            if total in payload:
                payload[correction] = payload[total] - electronic
    gibbs = _last_scalar(orca_log_patterns.GIBBS_CORRECTION, block)
    if gibbs is not None:
        payload["TCG"] = gibbs * atom_ureg.Unit("hartree/particle")
    temperature = rows.get("Temperature")
    if temperature is not None and temperature.magnitude > 0 and "Final entropy term" in rows:
        payload["S"] = rows["Final entropy term"] / temperature
    if matches := orca_log_patterns.ROTATIONAL_CONSTANTS.find_matches(block):
        constants = np.asarray([_as_float(matches[-1].group(axis)) for axis in ("x", "y", "z")])
        if np.isfinite(constants).all():
            payload["rotational_constants"] = (
                constants * atom_ureg.cm_1 * atom_ureg.speed_of_light
            ).to("GHz")
    if matches := orca_log_patterns.SYMMETRY_NUMBER.find_matches(block):
        payload["rotational_symmetry_number"] = int(matches[-1].group("value"))
    result: dict[str, Any] = {}
    if payload:
        payload.update(
            source_program="ORCA", temperature=temperature, pressure=rows.get("Pressure")
        )
        if "Vibrational entropy computed according to the QRRHO" in block:
            payload["entropy_model"] = "QRRHO"
        elif "Vibrational entropy computed according to the RRHO" in block:
            payload["entropy_model"] = "RRHO"
        scale = _last_scalar(orca_log_patterns.FREQUENCY_SCALE, text[:start])
        if scale is not None and scale > 0:
            payload["frequency_scale_factor"] = scale
        cutoff = _last_scalar(orca_log_patterns.THERMAL_CUTOFF, block)
        if cutoff is not None:
            payload["low_frequency_cutoff"] = cutoff * atom_ureg.cm_1
        result["thermal_informations"] = ThermalInformations.model_validate(payload)
    for label, field in (("Temperature", "temperature"), ("Pressure", "pressure")):
        if label in rows:
            result[field] = rows[label]
    return result


def extract_orca_nmr(
    text: str, num_atoms: int | None, *, atoms: list[int] | None = None
) -> NMR | None:
    """Read source-order shielding tensors and isotropic J couplings.

    Basis: ORCA-NMR; ``cclib/basicORCA6.0/dvb_nmr.out`` and
    ``cclib/basicORCA6.1/dvb_coupling_nmr.out``. Use zero-based output indices;
    do not import indexing conventions from unrelated eprnmr input options.
    """
    nuclei = orca_log_patterns.NMR_NUCLEUS.find_matches(text)
    shieldings: dict[int, ShieldingTensor] = {}
    summary_start = text.rfind("CHEMICAL SHIELDING SUMMARY (ppm)")
    summary = {}
    for line in _table_rows(text, summary_start):
        if matched := orca_log_patterns.SHIELDING_SUMMARY_ROW.match(line):
            summary[int(matched.group("index"))] = matched
        elif summary:
            break
    for position, nucleus in enumerate(nuclei):
        index = int(nucleus.group("index"))
        if (num_atoms is not None and index >= num_atoms) or not _matches_atom(
            atoms, index, nucleus.group("symbol")
        ):
            continue
        end = nuclei[position + 1].start() if position + 1 < len(nuclei) else len(text)
        block = text[nucleus.end() : end]
        start = block.find("Total shielding tensor (ppm):")
        if start < 0:
            continue
        tensor = []
        for line in _table_rows(block, start, skip_header=True):
            matched = orca_log_patterns.TENSOR_ROW.match(line)
            if matched is None:
                break
            tensor.append([_as_float(matched.group(axis)) for axis in ("x", "y", "z")])
            if len(tensor) == 3:
                break
        if len(tensor) != 3 or not np.isfinite(tensor).all():
            continue
        payload: dict[str, Any] = {
            "atom_index": index,
            "atom_symbol": nucleus.group("symbol"),
            "shielding_tensor": np.asarray(tensor) * atom_ureg.ppm,
            "orientation": "source",
        }
        if values := orca_log_patterns.SHIELDING_PRINCIPAL_VALUES.find_matches(block):
            principal = np.asarray([_as_float(values[0].group(axis)) for axis in ("x", "y", "z")])
            isotropic = _as_float(values[0].group("isotropic"))
            if np.isfinite(principal).all():
                payload["principal_values"] = principal * atom_ureg.ppm
            if np.isfinite(isotropic):
                payload["isotropic"] = isotropic * atom_ureg.ppm
        if index in summary and summary[index].group("symbol") == nucleus.group("symbol"):
            for field in ("isotropic", "anisotropy"):
                value = _as_float(summary[index].group(field))
                if np.isfinite(value):
                    payload[field] = value * atom_ureg.ppm
            if "anisotropy" in payload:
                payload["anisotropy_convention"] = "ORCA printed shielding anisotropy"
        shieldings[index] = ShieldingTensor.model_validate(payload)
    payload = (
        {"shielding_tensors": [shieldings[index] for index in sorted(shieldings)]}
        if shieldings
        else {}
    )
    payload.update(_parse_orca_couplings(text, num_atoms, atoms=atoms))
    if not payload:
        return None
    if matches := orca_log_patterns.NMR_GAUGE.find_matches(text):
        payload["gauge"] = matches[-1].group("gauge")
    return NMR.model_validate(payload)


def _parse_orca_couplings(
    text: str, num_atoms: int | None, *, atoms: list[int] | None = None
) -> dict[str, Any]:
    """Read J[...] iso= rows and the blocked isotropic J summary in Hz.

    Basis: ORCA-NMR and the ORCA 6.1 coupling fixture. FC/SD/PSO/DSO map to
    shared fields; full tensors and SD/FC cross terms remain unrepresented.
    """
    observed: dict[str, dict[tuple[int, int], float]] = {}
    for matched in orca_log_patterns.COUPLING_ISOTROPIC.find_matches(text):
        first, second = int(matched.group("first")), int(matched.group("second"))
        if num_atoms is not None and max(first, second) >= num_atoms:
            continue
        value = _as_float(matched.group("value"))
        if np.isfinite(value):
            pair = (min(first, second), max(first, second))
            observed.setdefault(matched.group("component"), {})[pair] = value
    start = text.rfind("SUMMARY OF ISOTROPIC COUPLING CONSTANTS J (Hz)")
    columns: list[int] = []
    for line in _table_rows(text, start, skip_header=True):
        if matched := orca_log_patterns.COUPLING_ROW.match(line):
            values = [_as_float(value) for value in matched.group("values").split()]
            row = int(matched.group("index"))
            if len(values) == len(columns) and _matches_atom(atoms, row, matched.group("symbol")):
                for column, value in zip(columns, values, strict=True):
                    if (num_atoms is None or max(row, column) < num_atoms) and np.isfinite(value):
                        # The blocked summary is rounded and repeats both triangles.
                        pair = (min(row, column), max(row, column))
                        observed.setdefault("Total", {}).setdefault(pair, value)
        elif matches := orca_log_patterns.COUPLING_COLUMNS.find_matches(line):
            columns = [int(matched.group("index")) for matched in matches]
            if len(set(columns)) != len(columns) or any(
                not _matches_atom(atoms, index, match.group("symbol"))
                for index, match in zip(columns, matches, strict=True)
            ):
                columns = []
        elif columns and line.strip() and set(line.strip()) != {"-"}:
            break
    indices = sorted({index for rows in observed.values() for pair in rows for index in pair})
    if not indices:
        return {}
    positions = {index: position for position, index in enumerate(indices)}
    matrices = {}
    for component, rows in observed.items():
        matrix = np.full((len(indices), len(indices)), np.nan)
        for (first, second), value in rows.items():
            matrix[positions[first], positions[second]] = value
            matrix[positions[second], positions[first]] = value
        matrices[component] = matrix * atom_ureg.Hz
    payload: dict[str, Any] = {"coupling_atom_indices": indices}
    if "Total" in matrices:
        payload["spin_spin_coupling_j"] = matrices.pop("Total")
    if matrices:
        payload["spin_spin_coupling_j_components"] = matrices
    return payload


def extract_orca_populations(
    text: str, atoms: list[int] | None = None
) -> ChargeSpinPopulations | None:
    """Read atomic charge and spin columns, keeping their scheme and labels.

    Basis: ORCA-POP; ``local/h2o_orca_v5_charges.out`` (closed shell) and
    ``cclib/basicORCA6.0/dvb_rocis.out`` (open shell).
    """
    populations: dict[str, Any] = {}

    def add_series(
        key: str,
        values: list[float],
        *,
        scheme: str,
        quantity: str,
        source_label: str,
        spin_channel: str | None = None,
    ) -> None:
        if values:
            populations[key] = {
                "scheme": scheme,
                "quantity": quantity,
                "values": values,
                "spin_channel": spin_channel,
                "source_label": source_label,
            }

    mulliken_charges, mulliken_spins = _parse_labeled_charge_block(
        text, "MULLIKEN ATOMIC CHARGES", atoms
    )
    add_series(
        "mulliken_charges",
        mulliken_charges,
        scheme="mulliken",
        quantity="charge",
        source_label="MULLIKEN ATOMIC CHARGES",
    )
    add_series(
        "mulliken_spins",
        mulliken_spins,
        scheme="mulliken",
        quantity="spin_density",
        spin_channel="total",
        source_label="MULLIKEN ATOMIC CHARGES AND SPIN POPULATIONS",
    )
    lowdin_charges, lowdin_spins = _parse_labeled_charge_block(
        text, "LOEWDIN ATOMIC CHARGES", atoms
    )
    add_series(
        "lowdin_charges",
        lowdin_charges,
        scheme="lowdin",
        quantity="charge",
        source_label="LOEWDIN ATOMIC CHARGES",
    )
    add_series(
        "lowdin_spins",
        lowdin_spins,
        scheme="lowdin",
        quantity="spin_density",
        spin_channel="total",
        source_label="LOEWDIN ATOMIC CHARGES AND SPIN POPULATIONS",
    )
    hirshfeld_charges, hirshfeld_spins = _parse_labeled_charge_block(
        text, "HIRSHFELD ANALYSIS", atoms
    )
    add_series(
        "hirshfeld_charges",
        hirshfeld_charges,
        scheme="hirshfeld",
        quantity="charge",
        source_label="HIRSHFELD ANALYSIS",
    )
    add_series(
        "hirshfeld_spins",
        hirshfeld_spins,
        scheme="hirshfeld",
        quantity="spin_density",
        spin_channel="total",
        source_label="HIRSHFELD ANALYSIS",
    )
    return (
        ChargeSpinPopulations.model_validate({"populations": populations}) if populations else None
    )


def extract_orca_polarizability(text: str) -> Polarizability | None:
    """Read dipoles in e*bohr and polarizabilities in bohr cubed.

    Basis: ORCA-ELECTRIC / ORCA-UNITS; ORCA 5.0/6.0 ``Trp_polar.out`` fixtures.
    """
    polar_dict: dict[str, Any] = {}
    if matches := orca_log_patterns.DIPOLE.find_matches(text):
        matched = matches[-1]
        dipole = np.asarray([_as_float(matched.group(axis)) for axis in ("x", "y", "z")])
        if np.isfinite(dipole).all():
            polar_dict["dipole"] = dipole * atom_ureg.elementary_charge * atom_ureg.bohr
            polar_dict["electric_dipole_moment"] = polar_dict["dipole"]
    value = _last_scalar(orca_log_patterns.POLAR_ISOTROPIC, text)
    if value is not None:
        polar_dict["isotropic_polarizability"] = value * atom_ureg.bohr**3
    tensor = _parse_polarizability_tensor(text)
    if tensor is not None:
        polar_dict["polarizability_tensor"] = tensor
    if not polar_dict:
        return None
    return Polarizability.model_validate(polar_dict)


def _parse_polarizability_tensor(text: str) -> Any | None:
    start = text.rfind("The raw cartesian tensor (atomic units):")
    if start < 0:
        return None
    lines = list(islice(_table_rows(text, start, skip_header=True), 3))
    if len(lines) < 3:
        return None
    tensor: list[list[float]] = []
    for line in lines:
        matched = orca_log_patterns.TENSOR_ROW.match(line)
        if matched is None:
            return None
        tensor.append([_as_float(matched.group(axis)) for axis in ("x", "y", "z")])
    if not np.isfinite(tensor).all():
        return None
    return np.asarray(tensor, dtype=float) * atom_ureg.bohr**3


def extract_orca_geometry_optimization_status(
    text: str,
    *,
    capture_source_evidence: bool = False,
) -> GeometryOptimizationStatus | None:
    """Map printed energy/gradient/step criteria and convergence markers.

    Basis: ORCA-OPT; ``local/opt_orca.out`` and ORCA 6.0 ``dvb_gopt.out``.
    Absolute magnitudes and retaining source YES/NO are model conventions.
    """
    geometry_optimized = "THE OPTIMIZATION HAS CONVERGED" in text or "OPTIMIZATION RUN DONE" in text
    metric_matches = orca_log_patterns.OPTIMIZATION_CONVERGENCE_METRIC.find_matches(text)
    status_dict: dict[str, Any] = {}
    if "THE OPTIMIZATION DID NOT CONVERGE" in text:
        status_dict["geometry_optimized"] = False
    elif geometry_optimized:
        status_dict["geometry_optimized"] = True
    elif "GEOMETRY OPTIMIZATION CYCLE" not in text and not metric_matches:
        return None
    source_converged: dict[str, bool | None] = {}
    source_labels: dict[str, str] = {}
    metric_map = {
        "Energy change": "energy_change",
        "RMS gradient": "rms_force",
        "MAX gradient": "max_force",
        "RMS step": "rms_displacement",
        "MAX step": "max_displacement",
    }
    metric_units = {
        "energy_change": atom_ureg.hartree,
        "rms_force": atom_ureg.hartree / atom_ureg.bohr,
        "max_force": atom_ureg.hartree / atom_ureg.bohr,
        "rms_displacement": atom_ureg.bohr,
        "max_displacement": atom_ureg.bohr,
    }
    for matched in metric_matches:
        label = matched.group("label")
        field = metric_map[label]
        unit = metric_units[field]
        status_dict[field] = abs(_as_float(matched.group("value"))) * unit
        status_dict[f"{field}_threshold"] = abs(_as_float(matched.group("threshold"))) * unit
        if capture_source_evidence:
            source_converged[field] = matched.group("converged") == "YES"
            source_labels[field] = label
    if source_converged:
        status_dict["source_converged"] = source_converged
    if source_labels:
        status_dict["source_labels"] = source_labels
    return GeometryOptimizationStatus.model_validate(status_dict)


def extract_orca_solvent(text: str) -> ImplicitSolvation | None:
    """Read explicit CPCM/SMD headings, solvent names and dielectric constants.

    Basis: ORCA-SOLVENT; ORCA 6.0 ``water_hf_solvent_{cpcm,smd}.log`` fixtures.
    """
    solvent_dict: dict[str, Any] = {}
    if "CPCM SOLVATION MODEL" in text:
        solvent_dict["solvent_model"] = "CPCM"
    if "Your calculation utilizes the SMD solvation module" in text:
        solvent_dict["solvent_model"] = "SMD"
    names = orca_log_patterns.SOLVENT_NAME.find_named_group_values(text, "solvent")
    if names and names[-1]:
        solvent_dict["solvent"] = names[-1].lower()
    if matches := orca_log_patterns.SOLVENT_EPSILON.find_matches(text):
        token = matches[-1].group("epsilon")
        if orca_log_patterns.NUMBER_TOKEN.match(token) and np.isfinite(value := _as_float(token)):
            solvent_dict["solvent_epsilon"] = value
    if not solvent_dict:
        return None
    return ImplicitSolvation.model_validate(solvent_dict)


def extract_orca_electronic_states(text: str, method: str | None) -> ElectronicStates | None:
    """Read STATE rows and a bounded ground-state electric absorption table.

    Basis: ORCA-EXCITED; TD/ADC/EOM/STEOM/ROCIS fixtures. CD, velocity,
    combined multipole and SOC-corrected spectra describe different observables.
    Left-right strengths take precedence over separate left/right CC strengths.
    """
    states: list[ElectronicState] = []
    tolerances: list[float] = []
    for matched in orca_log_patterns.STATE.find_matches(text):
        token = matched.group("ev")
        excitation = _as_float(token)
        if not np.isfinite([excitation, _as_float(matched.group("au"))]).all():
            continue
        root = int(matched.group("root"))
        tail = matched.group("tail")
        multiplicity = None
        if mult_matches := orca_log_patterns.STATE_MULTIPLICITY.find_matches(tail):
            multiplicity = int(mult_matches[-1].group("multiplicity"))
        irrep = None
        if sym_matches := orca_log_patterns.STATE_IRREP.find_matches(tail):
            irrep = sym_matches[-1].group("irrep")
        states.append(
            ElectronicState(
                state_index=len(states),
                is_ground_state=False,
                root=root,
                label=f"STATE {root}",
                multiplicity=multiplicity,
                irrep=irrep,
                method=method,
                excitation_energy=excitation * atom_ureg.eV,
                source="ORCA output",
            )
        )
        # STATE energies have fewer printed decimals than spectrum energies.
        exponent = token.lower().replace("d", "e").partition("e")[2]
        precision = _decimal_places(token) - int(exponent or 0)
        tolerances.append(0.5 * 10.0 ** -max(precision, 0) + 1e-6)

    # Match only against original STATE rows. Two different roots can have
    # exactly the same energy, even at full spectrum precision.
    rows = _parse_orca_electric_absorption(text)
    matches: list[list[int]] = []
    reserved: set[int] = set()
    for row in rows:
        energy = row["energy"]
        candidates = [
            i
            for i, (state, tolerance) in enumerate(zip(states, tolerances, strict=True))
            if state.excitation_energy is not None
            and abs(state.excitation_energy.m_as("eV") - energy) <= tolerance
            and (row["multiplicity"] is None or state.multiplicity in (None, row["multiplicity"]))
            and (row["irrep"] is None or state.irrep in (None, row["irrep"]))
        ]
        # ORCA spectrum root numbers restart in each multiplicity/irrep block.
        # Use the root only to disambiguate already compatible states.
        same_root = [i for i in candidates if states[i].root == row["root"]]
        matches.append(same_root or candidates)
        reserved.update(same_root)

    assigned: set[int] = set()
    for row, indices in zip(rows, matches, strict=True):
        candidates = [
            i
            for i in indices
            if i not in assigned and (i not in reserved or states[i].root == row["root"])
        ]
        if len(candidates) == 1:
            assigned.add(candidates[0])
            state = states[candidates[0]]
        elif candidates:
            continue
        else:
            state = ElectronicState(
                state_index=len(states),
                is_ground_state=False,
                root=row["root"],
                label=row["label"],
                multiplicity=row["multiplicity"],
                irrep=row["irrep"],
                method=method,
                excitation_energy=row["energy"] * atom_ureg.eV,
                source="ORCA absorption spectrum",
            )
            states.append(state)
        state.oscillator_strength = row["oscillator_strength"]
        state.transition_dipole = row["transition_dipole"]
        if state.multiplicity is None:
            state.multiplicity = row["multiplicity"]
        if state.irrep is None:
            state.irrep = row["irrep"]
        state.properties["absorption_root"] = row["root"]
        state.properties["absorption_label"] = row["label"]
        state.properties["absorption_convention"] = row["convention"]
        state.properties["initial_root"] = row["initial_root"]
        state.properties["initial_label"] = row["initial_label"]
    return ElectronicStates(states=states) if states else None


def _parse_orca_electric_absorption(text: str) -> list[dict[str, Any]]:
    """Read contiguous rows under an exact electric-dipole absorption heading.

    ORCA 6 transition labels include multiplicity/irrep; legacy state tables use
    wavenumbers without an eV column. Column units come from the table header.
    """
    if "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS" not in text:
        return []
    tables: dict[str, list[dict[str, Any]]] = {}
    convention = "electric_dipole"
    for marker in orca_log_patterns.ABSORPTION_HEADING.find_iter(text) or ():
        title = marker.group().strip()
        if variant := marker.group("variant"):
            convention = variant.lower()
            continue
        rows: list[dict[str, Any]] = []
        header: list[str] = []
        for data_line in _table_rows(text, marker.start(), skip_header=True):
            header_text = "\n".join(header)
            modern = orca_log_patterns.ABS_TRANSITION.match(data_line)
            numeric_pattern = (
                orca_log_patterns.ROOT_TRANSITION
                if "(eV)" in header_text
                else orca_log_patterns.LEGACY_ROOT_TRANSITION
            )
            matched = modern or numeric_pattern.match(data_line)
            # Require units and oscillator-strength column, not just numbers.
            if matched is not None and "fosc" in header_text and "(nm)" in header_text:
                if modern and "(eV)" not in header_text:
                    break
                ev = matched.group("ev") if modern or "(eV)" in header_text else None
                cm = _as_float(matched.group("cm"))
                oscillator = _as_float(matched.group("fosc"))
                dipole = matched.group("dipole")
                components = [_as_float(value) for value in dipole.split()] if dipole else []
                if not np.isfinite(
                    [cm, _as_float(matched.group("nm")), oscillator, *components]
                ).all():
                    continue
                energy = (
                    _as_float(ev)
                    if ev is not None
                    else atom_ureg.Quantity(cm, "cm_1").to("eV", "spectroscopy").magnitude
                )
                if not np.isfinite(energy):
                    continue
                multiplicity = int(matched.group("multiplicity")) if modern else None
                irrep = matched.group("irrep") if modern else None
                root = int(matched.group("root"))
                vector = None
                if components and "(au)" in header_text:
                    vector = (
                        np.asarray(components[1:]) * atom_ureg.elementary_charge * atom_ureg.bohr
                    )
                rows.append(
                    {
                        "root": root,
                        "initial_root": 0 if modern else None,
                        "initial_label": modern.group("initial_label") if modern else None,
                        "label": matched.group("label") if modern else f"ROOT {root}",
                        "multiplicity": multiplicity,
                        "irrep": irrep,
                        "energy": energy,
                        "oscillator_strength": oscillator,
                        "transition_dipole": vector,
                        "convention": convention,
                    }
                )
            elif (
                rows
                or (title in data_line and header)
                or data_line.strip()
                and not (
                    set(data_line.strip()) == {"-"}
                    or any(
                        token in data_line for token in ("Transition", "State", "Energy", "(nm)")
                    )
                )
            ):
                break
            else:
                header.append(data_line)
        if rows:
            tables[convention] = rows
    for preferred in ("left-right", "electric_dipole", "right", "left"):
        if preferred in tables:
            return tables[preferred]
    return []
