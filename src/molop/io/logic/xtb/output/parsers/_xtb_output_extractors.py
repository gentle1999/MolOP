from __future__ import annotations

import shlex
from collections.abc import Iterable, Iterator
from typing import Any

import numpy as np
from pint.facets.plain import PlainQuantity

from molop.io.base_models.DataClasses import (
    BondOrderMatrix,
    BondOrders,
    ChargeSpinPopulations,
    Energies,
    EnergyObservation,
    GeometryOptimizationStatus,
    ImplicitSolvation,
    MolecularOrbitals,
    Polarizability,
    QMModelChemistry,
    QMResourceRequest,
    QMTaskRequest,
    SinglePointProperties,
    Status,
    ThermalInformations,
    Vibrations,
)
from molop.io.base_models.SearchPattern import MolOPMatch, MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError, UnsupportedVersionError
from molop.io.logic.qm.numeric import integer_token
from molop.io.logic.xtb.output.parsers._xtb_output_patterns import xtb_output_patterns
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


def _to_float(value: str) -> float:
    return float(value.replace("D", "E").replace("d", "e"))


def _finite_number(token: str | None) -> float | None:
    if not token or not token.isascii() or not xtb_output_patterns.NUMBER_TOKEN.match(token):
        return None
    value = _to_float(token)
    return value if np.isfinite(value) else None


def _float_tokens(value: str) -> list[str]:
    return xtb_output_patterns.FLOAT_TOKEN.find_named_group_values(value, "value")


def iter_xtb_version_matches(file_content: str) -> Iterator[MolOPMatch]:
    # GFN-FF prints its own boxed Version under the force-field title.
    # It does not start another xTB run, even in a concatenated file.
    matches = [
        *xtb_output_patterns.MODERN_VERSION.find_matches(file_content),
        *(
            match
            for match in xtb_output_patterns.LEGACY_VERSION.find_matches(file_content)
            if not xtb_output_patterns.GFNFF_METHOD.search(
                file_content[max(0, match.start() - 256) : match.start()]
            )
        ),
    ]
    yield from sorted(matches, key=lambda matched: matched.start())


def extract_xtb_version(file_content: str) -> str | None:
    matches = tuple(iter_xtb_version_matches(file_content))
    if not matches:
        return None
    return " ".join(matches[-1].group("version").split())


def extract_xtb_major_version(file_content: str) -> int | None:
    version = extract_xtb_version(file_content)
    if version is None:
        return None
    major = version.split(".", 1)[0]
    return int(major) if major.isdigit() else None


def ensure_xtb_output_content(file_content: str) -> None:
    prefix = file_content[:20_000]
    if not xtb_output_patterns.BANNER.find_matches(prefix):
        raise FormatMismatchError("Not an xTB output file: missing xTB banner.")
    ensure_supported_xtb_version(extract_xtb_major_version(prefix))


def ensure_supported_xtb_version(major_version: int | None) -> None:
    if major_version is None:
        raise FormatMismatchError("Not an xTB output file: missing version declaration.")
    if major_version < 5:
        raise UnsupportedVersionError(
            f"xTB output major version {major_version} is below the supported minimum 5."
        )


def _last_row(patterns: tuple[MolOPPattern, ...], text: str) -> MolOPMatch | None:
    return max(
        (row for pattern in patterns for row in pattern.find_iter(text) or ()),
        key=lambda row: row.start(),
        default=None,
    )


def _last_group(
    pattern: MolOPPattern | tuple[MolOPPattern, ...], text: str, group: str = "value"
) -> str | None:
    if isinstance(pattern, tuple):
        row = _last_row(pattern, text)
        return row.group(group).strip() if row is not None else None
    values = pattern.find_named_group_values(text, group)
    if not values:
        return None
    return values[-1].strip()


def _last_number(pattern: MolOPPattern | tuple[MolOPPattern, ...], text: str) -> float | None:
    # Select the final record before checking it, otherwise a damaged value
    # may silently fall back to an earlier step.
    return _finite_number(_last_group(pattern, text))


def extract_xtb_program_call(file_content: str) -> str:
    return _last_group(xtb_output_patterns.PROGRAM_CALL, file_content) or ""


def extract_xtb_input_file_name(file_content: str) -> str:
    return _last_group(xtb_output_patterns.COORDINATE_FILE, file_content) or ""


def _command_tokens(program_call: str | list[str]) -> list[str]:
    if isinstance(program_call, list):
        return program_call
    if not program_call:
        return []
    try:
        return shlex.split(program_call)
    except ValueError:
        return program_call.split()


def _option_value(tokens: list[str], *names: str) -> str | None:
    lowered_names = tuple(name.lower() for name in names)
    for index, token in enumerate(tokens):
        lowered = token.lower()
        for name in lowered_names:
            if lowered == name:
                return tokens[index + 1] if index + 1 < len(tokens) else ""
            if lowered.startswith(f"{name}="):
                return token.split("=", 1)[1]
    return None


def resolve_xtb_method(reported: str | None, tokens: list[str]) -> str | None:
    """Resolve the method from a printed identifier or an explicit invocation."""
    name = (reported or "").strip()
    if name.lower() in {"g-xtb", "gxtb"}:
        return "g-xTB"
    if name and name.upper() != "SEMIEMPIRICAL":
        return name
    flags = {token.lower() for token in tokens}
    if flags & {"--gfnff", "-gfnff"}:
        return "GFN-FF"
    driver = (_option_value(tokens, "--driver") or "").strip()
    if flags & {"--gxtb", "--g-xtb", "-gxtb", "-g-xtb"} or (
        driver and driver.split()[0].rsplit("/", 1)[-1].lower() == "gxtb"
    ):
        return "g-xTB"
    level = _option_value(tokens, "--gfn", "-gfn")
    if level in {"0", "1", "2"}:
        return f"GFN{level}-xTB"
    return None


def extract_xtb_method(file_content: str, tokens: list[str] | None = None) -> str | None:
    if tokens is None:
        tokens = _command_tokens(extract_xtb_program_call(file_content))
    if reported := _last_group(xtb_output_patterns.HAMILTONIAN, file_content):
        return resolve_xtb_method(reported, tokens)
    if xtb_output_patterns.GFNFF_METHOD.search(file_content):
        return "GFN-FF"
    if xtb_output_patterns.GXTB_METHOD.search(file_content):
        return "g-xTB"
    if method := resolve_xtb_method(None, tokens):
        return method
    spaced_matches = xtb_output_patterns.SPACED_HAMILTONIAN.find_matches(file_content)
    if spaced_matches:
        level = "".join((spaced_matches[-1].group("level") or "").split())
        return f"GFN{level}-xTB" if level else "GFN-xTB"
    # The modified executable cites g-xTB even on ordinary GFN runs.
    # If setup was suppressed, require the characteristic numerical record.
    if xtb_output_patterns.GXTB_CORE_INCREMENT.search(
        file_content
    ) and xtb_output_patterns.WAVEFUNCTION.search(file_content):
        return "g-xTB"
    return None


def _state_integer(token: str | None, label: str, *, tolerance: float = 0.0) -> int:
    if token is None:
        return 0
    value = _finite_number(token)
    if value is None or abs(value - round(value)) > tolerance:
        raise ValueError(f"xTB {label} must be an integer, got {token!r}")
    return round(value)


def extract_xtb_charge(file_content: str, program_call: str | list[str]) -> int:
    token = _option_value(_command_tokens(program_call), "--charge", "--chrg", "-c")
    if token is None:
        token = _last_group(xtb_output_patterns.SETUP_CHARGE, file_content)
    if token is not None:
        return _state_integer(token, "charge")
    # Summing the density can leave small residuals such as 1.000000000137 e.
    return _state_integer(
        _last_group(xtb_output_patterns.TOTAL_CHARGE, file_content), "charge", tolerance=1e-6
    )


def extract_xtb_multiplicity(file_content: str, program_call: str | list[str]) -> int:
    token = _option_value(_command_tokens(program_call), "--uhf", "-u")
    if token is None:
        token = _last_group(xtb_output_patterns.SETUP_SPIN, file_content)
    unpaired = _state_integer(token, "unpaired electron count")
    if unpaired < 0:
        raise ValueError("xTB unpaired electron count cannot be negative")
    return unpaired + 1


def extract_xtb_tasks(program_call: str | list[str]) -> list[QMTaskRequest]:
    tokens = _command_tokens(program_call)

    def keywords(*options: str) -> list[str]:
        return [token for token in tokens if token.partition("=")[0].lower() in options]

    tasks: list[QMTaskRequest] = []
    if source := keywords("-o", "--opt", "--ohess", "--bhess"):
        tasks.append(QMTaskRequest(task_type="opt", derivative_order=1, source_keywords=source))
    if keywords("--hess", "--ohess", "--bhess"):
        tasks.append(
            QMTaskRequest(
                task_type="freq",
                derivative_order=2,
                properties=["raman"] if keywords("--raman") else [],
                source_keywords=keywords("--hess", "--ohess", "--bhess", "--raman"),
            )
        )
    if source := keywords("--grad"):
        tasks.append(
            QMTaskRequest(task_type="gradient", derivative_order=1, source_keywords=source)
        )
    source = keywords("--vip", "--vea", "--vipea", "--vfukui", "--fukui")
    if not tasks or source:
        tasks.append(
            QMTaskRequest(
                task_type="sp",
                derivative_order=0,
                properties=list(
                    dict.fromkeys(token[2:].partition("=")[0].lower() for token in source)
                ),
                source_keywords=source,
            )
        )
    return tasks


def extract_xtb_solvent(file_content: str, tokens: list[str]) -> ImplicitSolvation | None:
    model = _last_group(xtb_output_patterns.SOLVATION_MODEL, file_content)
    solvent = _last_group(xtb_output_patterns.SOLVENT, file_content)
    if model is None and solvent is None:
        for option in ("--gbe", "--cosmo", "--alpb", "--gbsa"):
            if value := _option_value(tokens, option):
                return ImplicitSolvation(solvent_model=option[2:].upper(), solvent=value)
        return None
    return ImplicitSolvation(solvent_model=model, solvent=solvent)


def extract_xtb_temperature(file_content: str):
    token = _last_group(xtb_output_patterns.VIB_TEMPERATURE, file_content)
    if token is None:
        token = _last_group(xtb_output_patterns.SOLVENT_TEMPERATURE, file_content)
    value = _finite_number(token)
    return value * atom_ureg.kelvin if value is not None else None


def extract_xtb_electron_temperature(file_content: str):
    value = _last_number(xtb_output_patterns.ELECTRON_TEMPERATURE, file_content)
    return value * atom_ureg.kelvin if value is not None else None


def split_xtb_vertical_sections(text: str) -> tuple[str, dict[str, str]]:
    """Separate the reference SCF from explicit vertical IP and EA stages.

    Basis: the GFN1 --vip and --vipea stdout fixtures in tests/test_files/xtbout.
    The final property printout belongs to the last ion in these runs.
    """
    headers = xtb_output_patterns.VERTICAL_CALCULATION.find_matches(text)
    if not headers:
        return text, {}
    ions = {}
    for i, header in enumerate(headers):
        end = headers[i + 1].start() if i + 1 < len(headers) else len(text)
        ions[header.group("kind").lower()] = text[header.start() : end]
    return text[: headers[0].start()], ions


def extract_xtb_metadata(file_content: str, *, reference: str | None = None) -> dict[str, Any]:
    program_call = extract_xtb_program_call(file_content)
    if reference is None:
        reference, _ = split_xtb_vertical_sections(file_content)
    input_file_name = extract_xtb_input_file_name(file_content)
    tokens = _command_tokens(program_call)
    method = extract_xtb_method(reference, tokens)
    solvent = extract_xtb_solvent(file_content, tokens)
    model_chemistry = QMModelChemistry(
        method_family="MM" if method == "GFN-FF" else "SEMIEMPIRICAL",
        method=method,
        spin_treatment=_last_group(xtb_output_patterns.WAVEFUNCTION, reference),
        solvation_model=solvent.solvent_model if solvent else None,
        solvent=solvent.solvent if solvent else None,
        raw_keywords=program_call,
    )
    metadata: dict[str, Any] = {
        "qm_software": "xTB",
        "qm_software_version": extract_xtb_version(file_content) or "",
        "input_file_name": input_file_name,
        "keywords": program_call,
        "method": method or "",
        "model_chemistry": model_chemistry,
        "task_requests": extract_xtb_tasks(tokens),
        "charge": extract_xtb_charge(reference, tokens),
        "multiplicity": extract_xtb_multiplicity(reference, tokens),
    }
    if solvent is not None:
        metadata["solvent"] = solvent
    if (temperature := extract_xtb_temperature(reference)) is not None:
        metadata["temperature"] = temperature
    if (electron_temperature := extract_xtb_electron_temperature(reference)) is not None:
        metadata["electron_temperature"] = electron_temperature
    if threads := _last_group(xtb_output_patterns.OMP_THREADS, file_content):
        num_cpu = int(threads)
        metadata["request_num_cpu"] = num_cpu
        metadata["resource_request"] = QMResourceRequest(
            num_cpu=num_cpu,
            raw=f"omp threads: {num_cpu}",
            options={"omp_threads": num_cpu},
        )
    return metadata


def _decimal_places(token: str) -> int:
    mantissa = token.upper().replace("D", "E").partition("E")[0]
    return len(mantissa.partition(".")[2])


def _atoms_and_coords(
    rows: list[tuple[str, str, str, str]],
    *,
    unit,
) -> tuple[list[int], Any, int] | tuple[None, None, None]:
    if not rows:
        return None, None, None
    atoms: list[int] = []
    values: list[tuple[float, float, float]] = []
    precision = 0
    for symbol, x, y, z in rows:
        if not all(
            v.isascii() and xtb_output_patterns.COORDINATE_VALUE.match(v) for v in (x, y, z)
        ):
            raise ValueError("Malformed xTB coordinate row")
        atomic_number = ATOMIC_NUMBERS.get(symbol.capitalize())
        if not atomic_number:
            raise ValueError(f"Invalid element in xTB coordinates: {symbol}")
        atoms.append(atomic_number)
        values.append((_to_float(x), _to_float(y), _to_float(z)))
        precision = max(precision, *(_decimal_places(token) for token in (x, y, z)))
    if not np.isfinite(values).all():
        raise ValueError("xTB coordinates must be finite")
    coords = (np.asarray(values, dtype=float) * unit).to(atom_ureg.angstrom)
    return atoms, coords, precision


def _read_coord_block(source: Iterable[str], *, standalone: bool) -> tuple[list[int], Any, int]:
    """Apply the same units, flags and row checks to printed and standalone $coord."""
    lines = (line.partition("#")[0].strip() for line in source)
    rows = filter(None, lines)
    header = next(rows, "").lower().split()
    if header[:1] != ["$coord"]:
        raise ValueError("Missing xTB $coord header")
    if header[1:] in ([], ["bohr"]):
        unit = atom_ureg.bohr
    elif header[1:] in (["angs"], ["angstrom"]):
        unit = atom_ureg.angstrom
    else:
        raise ValueError("Unsupported xTB $coord unit")
    coordinates = []
    for line in rows:
        if line.lower() == "$end":
            if standalone and next(rows, None) is not None:
                raise ValueError("Unexpected data after xTB $coord block")
            break
        tokens = line.split()
        if len(tokens) < 4:
            raise ValueError("Malformed xTB $coord row")
        x, y, z, symbol, *flags = tokens
        if flags and [v.lower() for v in flags] != ["f"]:
            raise ValueError("Unexpected extra fields in xTB $coord row")
        coordinates.append((symbol, x, y, z))
    else:
        raise ValueError("Incomplete xTB $coord block")
    atoms, coords, precision = _atoms_and_coords(coordinates, unit=unit)
    if not atoms or coords is None or precision is None:
        raise ValueError("Empty xTB $coord block")
    return atoms, coords, precision


def _next_record(lines: list[str], start: int) -> list[str]:
    for index in range(start, len(lines)):
        if tokens := lines[index].partition("#")[0].split():
            return tokens
    return []


def _extract_final_structure(file_content: str):
    matches = xtb_output_patterns.FINAL_STRUCTURE.find_matches(file_content)
    if not matches:
        return None, None, None
    block = file_content[matches[-1].end() :]
    end_markers = [
        position
        for marker in ("Bond Distances", "FINAL SINGLEPOINT CALCULATION")
        if (position := block.find(marker)) >= 0
    ]
    if end_markers:
        block = block[: min(end_markers)]

    lines = block.splitlines()
    groups = [i for i, line in enumerate(lines) if line.lower().split()[:1] == ["$coord"]]
    if len(groups) > 1:
        raise ValueError("Multiple xTB $coord groups in the final structure")
    if groups:
        return _read_coord_block(lines[groups[0] :], standalone=False)

    for index, line in enumerate(lines):
        if "V2000" not in line:
            continue
        tokens = line.split()
        if not tokens or not tokens[0].isdigit():
            continue
        # V2000 uses I3 counts and F10.4 coordinates. Adjacent fields can
        # fill the columns completely, leaving no whitespace to split on.
        fixed_width = line[:3].strip().isdigit() and line[3:6].strip().isdigit()
        atom_count = int(line[:3] if fixed_width else tokens[0])
        rows = []
        for atom_line in lines[index + 1 : index + 1 + atom_count]:
            if fixed_width and len(atom_line) >= 32 and atom_line[30] == " ":
                xyz = [atom_line[n : n + 10].strip() for n in (0, 10, 20)]
                rows.append((atom_line[31:34].strip(), xyz[0], xyz[1], xyz[2]))
                continue
            atom_tokens = atom_line.split()
            if len(atom_tokens) < 4:
                break
            rows.append((atom_tokens[3], atom_tokens[0], atom_tokens[1], atom_tokens[2]))
        if not rows or len(rows) != atom_count:
            raise ValueError("Incomplete xTB V2000 final structure")
        extra = _next_record(lines, index + 1 + atom_count)
        if (
            len(extra) >= 4
            and extra[3].capitalize() in ATOMIC_NUMBERS
            and all(xtb_output_patterns.COORDINATE_VALUE.match(v) for v in extra[:3])
        ):
            raise ValueError("Unexpected extra xTB V2000 atom row")
        return _atoms_and_coords(rows, unit=atom_ureg.angstrom)

    for index, line in enumerate(lines):
        stripped = line.strip()
        if not stripped.isdigit():
            continue
        atom_count = int(stripped)
        rows = []
        for atom_line in lines[index + 2 : index + 2 + atom_count]:
            tokens = atom_line.partition("#")[0].split()
            if len(tokens) != 4 or not tokens[0].isalpha() or len(tokens[0]) > 3:
                break
            rows.append((tokens[0], tokens[1], tokens[2], tokens[3]))
        if not rows or len(rows) != atom_count:
            raise ValueError("Incomplete xTB XYZ final structure")
        extra = _next_record(lines, index + 2 + atom_count)
        if (
            len(extra) >= 4
            and extra[0].capitalize() in ATOMIC_NUMBERS
            and sum(bool(xtb_output_patterns.COORDINATE_VALUE.match(v)) for v in extra[1:4]) >= 2
        ):
            raise ValueError("Unexpected extra xTB XYZ atom row")
        return _atoms_and_coords(rows, unit=atom_ureg.angstrom)
    raise ValueError("Missing or unsupported xTB final structure")


def _extract_legacy_setup_structure(file_content: str):
    headers = xtb_output_patterns.LEGACY_COORDINATE_HEADER.find_matches(file_content)
    if not headers:
        return None, None, None
    has_raes = "raes" in headers[-1].group().lower()
    rows: list[tuple[str, str, str, str]] = []
    for line in file_content[headers[-1].end() :].splitlines():
        tokens = line.split()
        if not tokens:
            if rows:
                break
            continue
        if not tokens[0].isdigit():
            if len(tokens) >= 8 and tokens[1].capitalize() in ATOMIC_NUMBERS:
                raise ValueError("Malformed xTB setup coordinate row")
            break
        if (len(tokens) != 9 if has_raes else len(tokens) < 8) or int(tokens[0]) != len(rows) + 1:
            raise ValueError("Malformed xTB setup coordinate row")
        rows.append((tokens[1], tokens[-3], tokens[-2], tokens[-1]))
    if not rows:
        raise ValueError("Empty xTB setup coordinate table")
    return _atoms_and_coords(rows, unit=atom_ureg.bohr)


def xtb_atom_count(file_content: str) -> int | None:
    value = _last_group(xtb_output_patterns.ATOM_COUNT, file_content, "count")
    return integer_token(value, "xTB number of atoms", minimum=1) if value is not None else None


def _setup_atoms(text: str) -> list[int]:
    """Expand a complete ID/Z/sym. table in atom-index order, not species order."""
    header = xtb_output_patterns.ATOM_GROUPS.search(text)
    if not header:
        return []
    spans: list[tuple[int, int, int]] = []
    group = number = 0
    wrapped = False
    for line in text[header.end() :].splitlines():
        body = line.strip()
        if not body or not body.strip("-"):
            if wrapped:
                return []
            break
        if not wrapped:
            fields = body.split(maxsplit=3)
            if len(fields) != 4:
                return []
            index, z, symbol, body = fields
            group += 1
            number = integer_token(z, "xTB atomic number", minimum=1)
            if (
                integer_token(index, "xTB species index") != group
                or ATOMIC_NUMBERS.get(symbol.capitalize()) != number
            ):
                return []
        wrapped = body.endswith(",")
        for interval in body.removesuffix(",").split(","):
            start, sep, stop = interval.strip().partition("-")
            first = integer_token(start.strip(), "xTB atom index", minimum=1)
            last = integer_token(stop.strip(), "xTB atom index", minimum=first) if sep else first
            # Never allocate an arbitrarily large array from a compact range
            # in a damaged header. An ordinary output contains many rows per atom.
            if last > len(text):
                return []
            spans.append((first, last, number))
    else:
        # EOF after a valid prefix does not establish the end of the table.
        return []
    atoms: list[int] = []
    for first, last, number in sorted(spans):
        if first != len(atoms) + 1:
            return []
        atoms.extend([number] * (last - first + 1))
    return atoms


def _source_atom_order(primary: list[int], charges: list[int]) -> list[int]:
    """Reconcile independently indexed tables without trusting a truncated tail."""
    if len(primary) == len(charges) and primary != charges:
        raise ValueError("inconsistent atom order in xTB source tables")
    return primary if len(primary) >= len(charges) else charges


def xtb_source_atoms(text: str) -> tuple[list[int], int | None]:
    """Keep independently printed atom identities when positions are external."""
    count = xtb_atom_count(text)
    try:
        atoms = _setup_atoms(text)
    except ValueError:
        # A damaged optional index must not hide valid scalar results.
        atoms = []
    if count is not None and len(atoms) != count:
        atoms = []
    charges = _xtb_charge_table(text, require_end=count is None and not atoms)[0]
    atoms = _source_atom_order(atoms, charges)
    return atoms, count or len(atoms) or None


def extract_xtb_coords(file_content: str):
    atoms, coords, precision = _extract_final_structure(file_content)
    source = "final structure"
    if atoms is None:
        atoms, coords, precision = _extract_legacy_setup_structure(file_content)
        source = "legacy calculation setup"
    if atoms is None:
        return None, None, None, None
    if (count := xtb_atom_count(file_content)) is not None and len(atoms) != count:
        raise ValueError("xTB coordinate table does not match the number of atoms")
    return atoms, coords, precision, source


def extract_xtb_final_energy(
    file_content: str,
    *,
    method: str | None,
    capture_source_evidence: bool,
) -> Energies | None:
    last = _last_row(xtb_output_patterns.FINAL_ENERGIES, file_content)
    if last is None or (value := _finite_number(last.group("value"))) is None:
        return None
    return xtb_energy(value, last.group().strip(), method, capture_source_evidence)


def xtb_energy(
    value: float, label: str, method: str | None, capture_source_evidence: bool
) -> Energies:
    energy = value * atom_ureg.hartree
    observations = []
    if capture_source_evidence:
        observations.append(
            EnergyObservation(
                method=method or "xTB",
                quantity_semantics="total_energy",
                value=energy,
                source_label=label,
            )
        )
    return Energies(electronic_energy=energy, observations=observations)


def extract_xtb_timings(file_content: str) -> dict[str, Any]:
    """Read CPU and wall durations independently, preferring total over module rows."""
    timings: dict[str, PlainQuantity | None] = {"cpu_time": None, "wall_time": None}
    total_headers = xtb_output_patterns.TOTAL_TIME_HEADER.find_matches(file_content)
    timing_content = file_content[total_headers[-1].start() :] if total_headers else file_content
    for field, total_pattern, fallback_pattern in (
        ("wall_time", xtb_output_patterns.TOTAL_WALL_TIME, xtb_output_patterns.ANY_WALL_TIME),
        ("cpu_time", xtb_output_patterns.TOTAL_CPU_TIME, xtb_output_patterns.ANY_CPU_TIME),
    ):
        pattern = total_pattern if total_headers else fallback_pattern
        matches = pattern.find_matches(timing_content)
        if not matches:
            continue
        matched = xtb_output_patterns.TIME_VALUE.match(matches[-1].group("duration"))
        if matched is None:
            continue
        fraction = _to_float(matched.group("seconds"))
        if fraction < 0:
            continue
        seconds = (
            float(matched.group("days")) * 86_400
            + float(matched.group("hours")) * 3_600
            + float(matched.group("minutes")) * 60
            + fraction
        )
        if np.isfinite(seconds):
            timings[field] = seconds * atom_ureg.second
    timings["running_time"] = timings["wall_time"]
    return timings | {"cpu_time_source": "observed" if timings["cpu_time"] is not None else None}


def extract_xtb_running_time(file_content: str) -> PlainQuantity | None:
    return extract_xtb_timings(file_content)["wall_time"]


def extract_xtb_status(file_content: str, *, include_termination: bool = True) -> Status:
    lower = file_content.lower()
    failure_markers = (
        "scc is not converged",
        "scc failed",
        "scf not converged",
        "convergence criteria cannot be satisfied",
    )
    if any(marker in lower for marker in failure_markers):
        scf_converged = False
    elif (
        "convergence criteria satisfied" in lower
        or extract_xtb_final_energy(file_content, method=None, capture_source_evidence=False)
        is not None
    ):
        scf_converged = True
    else:
        scf_converged = None
    normal_terminated = None
    if include_termination:
        if "abnormal termination of xtb" in lower or "error stop" in lower:
            normal_terminated = False
        elif "* finished run on" in lower or "normal termination of xtb" in lower:
            normal_terminated = True
    return Status(scf_converged=scf_converged, normal_terminated=normal_terminated)


def extract_xtb_final_gradient_norm(file_content: str) -> PlainQuantity | None:
    value = _last_number(xtb_output_patterns.FINAL_GRADIENT_NORM, file_content)
    return abs(value) * atom_ureg.Unit("hartree / bohr") if value is not None else None


def extract_xtb_optimization_status(file_content: str, *, requested: bool | None = None):
    lower = file_content.lower()
    if requested is None:
        requested = any(
            task.task_type == "opt"
            for task in extract_xtb_tasks(extract_xtb_program_call(file_content))
        )
    requested = requested or "geometry optimization" in lower
    converged = "geometry optimization converged" in lower
    failed = "geometry optimization failed" in lower or "ancopt failed" in lower
    if not requested and not converged and not failed:
        return None, None, None

    values: dict[str, Any] = {
        "geometry_optimized": True if converged else False if failed else None
    }
    # tblite repeats the SCF energy threshold at the final single point.
    # The optimizer's separate criterion precedes its gradient threshold.
    limits = xtb_output_patterns.GRADIENT_CONVERGENCE.find_matches(file_content)
    setup = file_content[: limits[-1].start()] if limits else file_content
    if (value := _last_number(xtb_output_patterns.ENERGY_CONVERGENCE, setup)) is not None:
        values["energy_change_threshold"] = abs(value) * atom_ureg.hartree
    if (value := _last_number(xtb_output_patterns.ENERGY_CHANGE, file_content)) is not None:
        values["energy_change"] = abs(value) * atom_ureg.hartree
    gradient_threshold = None
    if limits and (value := _finite_number(limits[-1].group("value"))) is not None:
        gradient_threshold = abs(value) * atom_ureg.Unit("hartree / bohr")
    gradient_norm = None
    if (value := _last_number(xtb_output_patterns.GRADIENT_NORM, file_content)) is not None:
        gradient_norm = abs(value) * atom_ureg.Unit("hartree / bohr")
    return GeometryOptimizationStatus.model_validate(values), gradient_norm, gradient_threshold


def _extract_indexed_values(block: str, modes: range) -> list[float]:
    """Keep only complete, unambiguous values in physical mode order."""
    indexed: dict[int, float] = {}
    for line in block.splitlines():
        if not line.strip():
            continue
        if ":" not in line:
            break
        end = 0
        for matched in xtb_output_patterns.INDEXED_VALUE.find_matches(line):
            index = int(matched.group("index"))
            if (
                line[end : matched.start()].strip()
                or not 1 <= index < modes.stop
                or index in indexed
            ):
                return []
            indexed[index] = _to_float(matched.group("value"))
            end = matched.end()
        if line[end:].strip():
            return []
    if not all(index in indexed and np.isfinite(indexed[index]) for index in modes):
        return []
    return [indexed[index] for index in modes]


def external_mode_count(frequencies: list[float], *, tolerance: float = 0.0) -> int:
    """Only full sets of leading projected translations and rotations can be dropped."""
    count = 0
    for frequency in frequencies[:6]:
        if abs(frequency) > tolerance:
            break
        count += 1
    return count if count >= 5 else 0


def extract_xtb_vibrations(
    file_content: str,
    *,
    standalone: bool = False,
    method: str | None = None,
    atom_count: int | None = None,
) -> Vibrations | None:
    """Read projected modes and unit-qualified Raman activities from stdout.

    Basis: xTB v6.7.1 hessian.F90 and the locally calculated PTB water fixture;
    see docs/en/reference/formats/xtbout.md for units and companion-file limits.
    """
    starts = xtb_output_patterns.FREQUENCY_HEADER.find_matches(file_content)
    if not starts:
        return None
    block = file_content[starts[-1].end() :].split("output can be read", 1)[0]
    reduced_start = xtb_output_patterns.REDUCED_MASS_HEADER.search(block)
    ir_start = xtb_output_patterns.IR_HEADER.search(block)
    raman_start = xtb_output_patterns.RAMAN_HEADER.search(block)
    headers = [header for header in (reduced_start, ir_start, raman_start) if header]

    def section(start: int) -> str:
        end = min(
            (header.start() for header in headers if header.start() >= start), default=len(block)
        )
        return block[start:end]

    frequencies: list[float] = []
    for row in xtb_output_patterns.FREQUENCY_ROW.find_named_group_values(section(0), "values"):
        if not xtb_output_patterns.FREQUENCY_VALUES.match(row):
            return None
        frequencies.extend(_to_float(token) for token in _float_tokens(row))
    if not frequencies or not np.isfinite(frequencies).all():
        return None

    # The projected external modes print as signed zeros. Preserve every
    # nonzero eigenvalue, even a soft mode at the output precision limit.
    offset = external_mode_count(frequencies)
    # A linear 3N-5 table truncated by one mode can look like a complete
    # nonlinear 3N-6 table. Check the printed projections before slicing.
    count = atom_count or xtb_atom_count(file_content)
    if len(frequencies) == offset or (offset and count and len(frequencies) != 3 * count):
        return None
    modes = range(offset + 1, len(frequencies) + 1)
    frequencies = frequencies[offset:]
    reduced_masses = (
        _extract_indexed_values(section(reduced_start.end()), modes) if reduced_start else []
    )
    intensities = _extract_indexed_values(section(ir_start.end()), modes) if ir_start else []
    if standalone and ir_start:
        # The development gxtb code prints the intensities as a second
        # unnumbered eigval block. Require one entry for every frequency.
        rows = xtb_output_patterns.FREQUENCY_ROW.find_named_group_values(
            section(ir_start.end()), "values"
        )
        raw_ir = [_finite_number(token) for row in rows for token in row.split()]
        if len(raw_ir) == modes.stop - 1 and None not in raw_ir:
            intensities = [value for value in raw_ir[offset:] if value is not None]
    payload: dict[str, Any] = {
        "frequencies": np.asarray(frequencies) * atom_ureg.cm_1,
        "mode_indices": list(range(len(frequencies))),
        "source_program": "g-xTB" if standalone else "xTB",
    }
    if not standalone and (reduced_masses or intensities):
        payload["source_mode_indices"] = list(modes)
    if standalone or (method or extract_xtb_method(file_content)) == "g-xTB":
        payload["frequency_method"] = "g-xTB"
    if matches := xtb_output_patterns.HESSIAN_METHOD.find_matches(
        file_content[: starts[-1].start()]
    ):
        payload["frequency_method"] = matches[-1].group("method")
    if reduced_masses:
        payload["reduced_masses"] = np.asarray(reduced_masses) * atom_ureg.amu
    if intensities:
        payload["IR_intensities"] = np.asarray(intensities) * atom_ureg.Unit("km/mol")
    # v6.7.1 calls this "intensities", but hessian.F90 computes activities.
    # Older "(amu)" zero-filled tables have no established activity unit.
    if raman_start is not None and raman_start.group("unit") in {
        "Ä⁴*amu⁻¹",
        "Å⁴*amu⁻¹",
        "A**4/amu",
        "Å^4/amu",
    }:
        values = _extract_indexed_values(section(raman_start.end()), modes)
        if values and (any(values) or "--raman" in extract_xtb_program_call(file_content).lower()):
            payload["source_mode_indices"] = list(modes)
            payload["raman_activities"] = np.asarray(values) * atom_ureg.Unit("angstrom**4/amu")
            if matches := xtb_output_patterns.VIB_INTENSITY_METHOD.find_matches(
                file_content[: starts[-1].start()]
            ):
                payload["raman_activity_method"] = matches[-1].group("method")
    return Vibrations.model_validate(payload)


def _is_symmetry_message(text: str) -> bool:
    # xTB occasionally interleaves point-group diagnostics with atom rows.
    return text.startswith(
        (
            "Molecule has no symmetry elements",
            "Molecule has the following symmetry elements:",
            "It seems to be the",
        )
    )


def extract_xtb_bond_orders(
    file_content: str, num_atoms: int, *, atoms: list[int] | None = None
) -> BondOrders | None:
    """Read thresholded WBO neighbors in legacy and modern stdout layouts.

    Basis: xTB v6.7.1 printout; see docs/en/reference/formats/xtbout.md.
    Reciprocal entries can differ in the last printed decimal. Keep the first
    observed value symmetrically, without averaging or filling unprinted zeros.
    """
    header = _last_row(xtb_output_patterns.WBO_HEADERS, file_content)
    if header is None:
        return None
    threshold = _finite_number(header.group("threshold"))
    if threshold is None or threshold < 0:
        return None

    # First collect the row axes. A wrapped line in the modern layout can
    # look like a complete legacy row, so retain the layout across lines.
    numbers: list[int] = []
    pairs: dict[tuple[int, int], tuple[str, float]] = {}
    modern: bool | None = None
    for line in file_content[header.end() :].splitlines():
        text = line.strip()
        if _is_symmetry_message(text):
            continue
        if (
            not text
            or not text.strip("-")
            or text.startswith(("molecular ", "Topologies ", "Writing topology", "dipole moment"))
        ):
            if numbers:
                break
            continue
        if not numbers and text.startswith(("#", "total WBO")):
            continue
        row = xtb_output_patterns.WBO_MODERN_ROW.match(line)
        if row is not None:
            if modern is False:
                return None
            modern = True
        elif not modern:
            row = xtb_output_patterns.WBO_LEGACY_ROW.match(line)
            modern = False
        if row is not None:
            number = ATOMIC_NUMBERS.get(row.group("symbol"))
            if (
                number is None
                or int(row.group("atom")) != len(numbers) + 1
                or (modern and int(row.group("atomic_number")) != number)
                or not np.isfinite(_to_float(row.group("total")))
            ):
                return None
            numbers.append(number)
            text = row.group("pairs").strip()
        elif not numbers:
            return None

        atom = len(numbers) - 1
        pattern = (
            xtb_output_patterns.WBO_MODERN_PAIR if modern else xtb_output_patterns.WBO_LEGACY_PAIR
        )
        pos = 0
        while pos < len(text):
            pair = pattern.match(text, pos)
            if pair is None:
                return None
            pos = pair.end()
            neighbor = int(pair.group("atom")) - 1
            value = _to_float(pair.group("value"))
            if atom == neighbor or (atom, neighbor) in pairs or not np.isfinite(value):
                return None
            pairs[atom, neighbor] = pair.group("symbol"), value

    expected = atoms or _xtb_charge_table(file_content)[0]
    expected_count = num_atoms or xtb_atom_count(file_content)
    if (
        not pairs
        or (expected_count is not None and len(numbers) != expected_count)
        or (expected and numbers != expected)
    ):
        return None
    atom_count_source = "frame atoms" if num_atoms > 0 else "source WBO row indices"
    matrix = np.full((len(numbers), len(numbers)), np.nan)
    for (atom, neighbor), (symbol, value) in pairs.items():
        if not 0 <= neighbor < len(numbers) or ATOMIC_NUMBERS.get(symbol) != numbers[neighbor]:
            return None
        if np.isnan(matrix[atom, neighbor]):
            matrix[atom, neighbor] = matrix[neighbor, atom] = value
    return BondOrders(
        bond_orders={
            "wiberg_bond_order": BondOrderMatrix(
                scheme="wiberg",
                values=matrix,
                source_label="Wiberg/Mayer (AO) data: Wiberg bond orders",
                print_threshold=threshold,
                missing_reason="pair not printed in thresholded source table",
                metadata={
                    "source_program": "xTB",
                    "basis": "AO",
                    "reciprocal_value_policy": "first_printed",
                    "atom_count_source": atom_count_source,
                },
            )
        }
    )


def extract_xtb_thermal_information(file_content: str) -> ThermalInformations | None:
    payload: dict[str, Any] = {}
    patterns = {
        "ZPVE": xtb_output_patterns.ZPVE,
        "H_T": xtb_output_patterns.TOTAL_ENTHALPY,
        "G_T": xtb_output_patterns.TOTAL_FREE_ENERGY,
    }
    for field, pattern in patterns.items():
        if (value := _last_number(pattern, file_content)) is not None:
            payload[field] = value * atom_ureg.Unit("hartree / particle")
    tot_lines = xtb_output_patterns.THERMO_TOTAL_ROW.find_named_group_values(file_content, "values")
    if tot_lines:
        # TOT prints enthalpy, heat capacity, entropy in cal and entropy in J.
        # Keep overflow tokens in place so later columns cannot shift left.
        values = tot_lines[-1].split()
        if len(values) == 4:
            for field, token in zip(("C_V", "S"), values[1:3], strict=True):
                if (value := _finite_number(token)) is not None:
                    payload[field] = value * atom_ureg.Unit("cal/mol/K")
    if (
        payload
        and (value := _last_number(xtb_output_patterns.MOLECULAR_MASS, file_content)) is not None
    ):
        payload["molecular_mass"] = value * atom_ureg.amu
    if payload:
        payload.update(source_program="xTB", temperature=extract_xtb_temperature(file_content))
        settings = {
            m.group("label"): m.group("value")
            for m in xtb_output_patterns.THERMO_SETTING.find_matches(file_content)
        }
        for label, token in settings.items():
            setting_value = _finite_number(token)
            if setting_value is None:
                continue
            if label == "scaling factor":
                payload["frequency_scale_factor"] = setting_value
            elif label == "rotor cutoff":
                payload["rotor_reference_frequency"] = setting_value * atom_ureg.cm_1
            elif label == "imag. cutoff":
                payload["imaginary_frequency_cutoff"] = setting_value * atom_ureg.cm_1
        if "T·S(HO)" in file_content and "T·S(FR)" in file_content:
            payload["entropy_model"] = "QRRHO"
    return ThermalInformations.model_validate(payload) if payload else None


def extract_xtb_rotation_constants(file_content: str):
    matches = xtb_output_patterns.ROTATION_CONSTANTS.find_matches(file_content)
    if not matches:
        return None
    values = [_finite_number(token) for token in matches[-1].group("values").split()]
    if len(values) != 3 or None in values:
        return None
    with np.errstate(over="ignore"):
        constants = np.asarray(values, dtype=float) * 29.9792458
    return constants * atom_ureg.gigahertz if np.isfinite(constants).all() else None


def _xtb_atomic_table(
    block: str,
    pattern: MolOPPattern,
    shells: list[list[float]] | None = None,
    *,
    require_end: bool = False,
) -> tuple[list[int], dict[str, list[float]]]:
    """Read a contiguous one-based table without shifting missing atom rows."""
    atoms: list[int] = []
    columns: dict[str, list[float]] = {}
    for line in block.splitlines():
        row = pattern.match(line)
        if not row:
            if _is_symmetry_message(line.strip()):
                continue
            if line.lstrip()[:1].isdigit():
                return [], {}
            if atoms:
                if require_end and line.strip(" \t-"):
                    return [], {}
                break
            continue
        fields = row.groupdict()
        if (shell_values := fields.pop("shells", None)) and shells is not None:
            entries = [_to_float(v) for v in shell_values.split()]
            if not np.isfinite(entries).all():
                return [], {}
            shells.append(entries)
        number = ATOMIC_NUMBERS.get(fields.pop("symbol"))
        if number is None or int(fields.pop("index")) != len(atoms) + 1:
            return [], {}
        if "atomic_number" in fields and int(fields.pop("atomic_number")) != number:
            return [], {}
        atoms.append(number)
        for key, raw in fields.items():
            value = _to_float(raw)
            if not np.isfinite(value):
                return [], {}
            columns.setdefault(key, []).append(value)
    else:
        if require_end:
            return [], {}
    return atoms, columns


def _xtb_charge_table(
    file_content: str,
    shells: list[list[float]] | None = None,
    *,
    require_end: bool = False,
) -> tuple[list[int], dict[str, list[float]]]:
    headers = (
        (xtb_output_patterns.GFN1_CHARGE_HEADER, xtb_output_patterns.GFN1_CHARGE_ROW),
        (xtb_output_patterns.GFN2_CHARGE_HEADER, xtb_output_patterns.GFN2_CHARGE_ROW),
        (xtb_output_patterns.TBLITE_CHARGE_HEADER, xtb_output_patterns.TBLITE_ATOM_ROW),
        (xtb_output_patterns.PTB_CHARGE_HEADER, xtb_output_patterns.PTB_CHARGE_ROW),
    )
    tables = [
        (match.end(), pattern)
        for header, pattern in headers
        for match in header.find_matches(file_content)
    ]
    if not tables:
        return [], {}
    start, row_pattern = max(tables, key=lambda table: table[0])
    stop = xtb_output_patterns.TBLITE_SPIN_HEADER.search(file_content, start)
    atoms, values = _xtb_atomic_table(
        file_content[start : stop.start() if stop else None],
        row_pattern,
        shells,
        require_end=require_end,
    )
    if (count := xtb_atom_count(file_content)) is not None and count != len(atoms):
        return [], {}
    return atoms, values


def extract_xtb_populations(
    file_content: str, atoms: list[int] | None = None
) -> ChargeSpinPopulations | None:
    """Read the last native or tblite charge table and any aligned magnetization."""
    shells: list[list[float]] = []
    table_atoms, columns = _xtb_charge_table(file_content, shells)
    if not columns or (atoms and table_atoms != atoms):
        return None
    populations = {}
    for key, values in columns.items():
        scheme = "mulliken" if key in ("charge", "value", "ptb") else key
        populations[f"{scheme}_charges"] = {
            "scheme": scheme,
            "quantity": "charge",
            "values": values,
            "source_label": {
                "charge": "GFN2 atom-resolved q column",
                "value": "tblite atomic charges and shell populations: q",
                "ptb": "PTB atomic partial charges: q",
            }.get(key, "Mulliken/CM5 charges"),
            "metadata": {"shell_populations": shells} if shells else {},
        }
    if "value" in columns:
        headers = xtb_output_patterns.TBLITE_SPIN_HEADER.find_matches(file_content)
        if (
            headers
            and headers[-1].start()
            > xtb_output_patterns.TBLITE_CHARGE_HEADER.find_matches(file_content)[-1].end()
        ):
            magnetizations: list[list[float]] = []
            spin_atoms, spins = _xtb_atomic_table(
                file_content[headers[-1].end() :],
                xtb_output_patterns.TBLITE_ATOM_ROW,
                magnetizations,
            )
            if spin_atoms == table_atoms:
                populations["mulliken_spins"] = {
                    "scheme": "mulliken",
                    "quantity": "spin_density",
                    "values": spins["value"],
                    "source_label": "tblite atomic and shell magnetization: m",
                    "metadata": {"shell_magnetizations": magnetizations},
                }
    return ChargeSpinPopulations.model_validate({"populations": populations})


def _shared_xtb_orbitals(
    file_content: str,
    energies: Any,
    occupancies: list[float | None],
    *,
    multiplicity: int | None,
    **frontiers: Any,
) -> MolecularOrbitals:
    if xtb_output_patterns.VERTICAL_CALCULATION.match(file_content):
        # The original --uhf value gives no spin assignment for the ion.
        return MolecularOrbitals.from_spatial_orbitals(energies, occupancies, **frontiers)
    if multiplicity is None:
        multiplicity = extract_xtb_multiplicity(
            file_content, extract_xtb_program_call(file_content)
        )
    high_spin = (
        multiplicity > 1
        and all(value in (0, 1, 2) for value in occupancies)
        and sum(value == 1 for value in occupancies) == multiplicity - 1
    )
    return MolecularOrbitals.from_spatial_orbitals(
        energies, occupancies, closed_shell=multiplicity == 1, high_spin=high_spin, **frontiers
    )


def _modern_orbital_table(
    block: str, expected: int | None, *, spin_resolved: bool = False
) -> tuple[Any, list[float | None], dict[str, int]] | None:
    ends = xtb_output_patterns.HL_GAP.find_matches(block)
    if ends:
        block = block[: ends[0].start()]

    energies: list[float] = []
    occupancies: list[float | None] = []
    frontiers: dict[str, int] = {}
    omitted = False
    for line in block.splitlines():
        stripped = line.strip()
        if not stripped or _is_symmetry_message(stripped):
            continue
        if set(stripped) == {"-"}:
            if energies:
                break
            continue
        if stripped.startswith("..."):
            if omitted or any(field != "..." for field in stripped.split()):
                return None
            omitted = True
            continue
        row = xtb_output_patterns.MODERN_ORBITAL_ROW.match(line)
        if row is None:
            return None
        index = int(row.group("index"))
        if expected is not None and index > expected:
            return None
        gap = index - 1 - len(energies)
        if gap < 0 or (gap and not omitted):
            return None
        occupancy = _to_float(row.group("occupancy") or "0")
        energy = _to_float(row.group("hartree"))
        if (
            not 0 <= occupancy <= (1 if spin_resolved else 2)
            or not np.isfinite([energy, _to_float(row.group("ev"))]).all()
        ):
            return None
        if marker := row.group("frontier"):
            field = f"reported_{marker.lower()}_index"
            if field in frontiers:
                return None
            frontiers[field] = index - 1
        energies.extend([np.nan] * gap)
        occupancies.extend([None] * gap)
        energies.append(energy)
        occupancies.append(occupancy)
        omitted = False
    if omitted or not energies or (expected is not None and len(energies) != expected):
        return None
    if frontiers.get("reported_homo_index", -1) >= frontiers.get(
        "reported_lumo_index", len(energies)
    ):
        return None
    energy_array = np.asarray(energies) * atom_ureg.hartree
    return energy_array, occupancies, frontiers


def spin_orbitals(
    alpha: tuple[Any, list[float | None]],
    beta: tuple[Any, list[float | None]],
    **frontiers: Any,
) -> MolecularOrbitals | None:
    if len(alpha[0]) != len(beta[0]) or any(
        value is not None and not 0 <= value <= 1
        for channel in (alpha, beta)
        for value in channel[1]
    ):
        return None
    return MolecularOrbitals(
        orbital_basis="spin_resolved",
        alpha_energies=alpha[0],
        beta_energies=beta[0],
        alpha_occupancies=alpha[1],
        beta_occupancies=beta[1],
        **frontiers,
    )


def _extract_modern_orbitals(
    file_content: str, multiplicity: int | None
) -> MolecularOrbitals | None:
    starts = xtb_output_patterns.MODERN_ORBITAL_HEADER.find_matches(file_content)
    block = file_content[starts[-1].end() :] if starts else file_content
    count = _last_group(xtb_output_patterns.ATOMIC_ORBITAL_COUNT, file_content)
    expected = int(count) if count else None
    spins = xtb_output_patterns.SPIN_ORBITAL_HEADER.find_matches(block)
    if spins:
        if [row.group("spin").lower() for row in spins] != ["alpha", "beta"]:
            return None
        alpha = _modern_orbital_table(
            block[spins[0].end() : spins[1].start()], expected, spin_resolved=True
        )
        beta = _modern_orbital_table(block[spins[1].end() :], expected, spin_resolved=True)
        if alpha is None or beta is None:
            return None
        return spin_orbitals((alpha[0], alpha[1]), (beta[0], beta[1]), **alpha[2])
    if not starts or (table := _modern_orbital_table(block, expected)) is None:
        return None
    return _shared_xtb_orbitals(
        file_content, table[0], table[1], multiplicity=multiplicity, **table[2]
    )


def legacy_orbital_table(block: str) -> tuple[Any, list[float | None]] | None:
    ends = xtb_output_patterns.SCC_ENERGY_HEADER.find_matches(block)
    if ends:
        block = block[: ends[0].start()]
    occupancies: list[float | None] = []
    energies_ev: list[float] = []
    width: int | None = None
    for row in xtb_output_patterns.LEGACY_ORBITAL_ROW.find_matches(block):
        label = row.group("label").lower()
        values = row.group("values").strip()
        if not xtb_output_patterns.LEGACY_ORBITAL_VALUES.match(values):
            return None
        fields = values.split()
        if label == "#":
            if width is not None or any(
                field != str(index) for index, field in enumerate(fields, len(energies_ev) + 1)
            ):
                return None
            width = len(fields)
        elif label == "occ.":
            if len(occupancies) != len(energies_ev) or width not in (None, len(fields)):
                return None
            occupations = [_to_float(field) for field in fields]
            if not all(0 <= occ <= 2 for occ in occupations):
                return None
            occupancies.extend(occupations)
            width = len(fields)
        else:
            if width != len(fields) or len(occupancies) != len(energies_ev) + len(fields):
                return None
            energies_ev.extend(_to_float(field) for field in fields)
            width = None
    if not energies_ev or width is not None or not np.isfinite(energies_ev).all():
        return None
    energy_array = (np.asarray(energies_ev) * atom_ureg.electron_volt).to(atom_ureg.hartree)
    return energy_array, occupancies


def extract_xtb_orbitals(
    file_content: str, *, multiplicity: int | None = None
) -> MolecularOrbitals | None:
    starts = xtb_output_patterns.LEGACY_ORBITAL_HEADER.find_matches(file_content)
    if starts:
        table = legacy_orbital_table(file_content[starts[-1].end() :])
        return (
            _shared_xtb_orbitals(file_content, *table, multiplicity=multiplicity)
            if table is not None
            else None
        )
    return _extract_modern_orbitals(file_content, multiplicity)


def _ptb_response(block: str) -> Polarizability | None:
    """Dipole, lower-triangular quadrupole and optional full --alpha tensor."""
    lines = [line.strip() for line in block.splitlines()]
    if len(lines) < 4 or lines[1].split() != ["X", "Y", "Z"]:
        return None
    components = [_finite_number(v) for v in lines[3].split()]
    if len(components) != 3 or None in components:
        return None
    result: dict[str, Any] = {
        "dipole": np.asarray(components, dtype=float) * atom_ureg.elementary_charge * atom_ureg.bohr
    }
    for name, widths in (
        ("Molecular quadrupole tensor: (a.u.)", (1, 2, 3)),
        ("Numerical polarizability tensor: (a.u.)", (3, 3, 3)),
    ):
        if name not in lines:
            continue
        start = lines.index(name) + 2
        rows = [line.split() for line in lines[start : start + 3]]
        if len(rows) != 3 or any(
            len(row) != width + 1 or row[0] != axis
            for row, width, axis in zip(rows, widths, "XYZ", strict=True)
        ):
            continue
        values = [_finite_number(v) for row in rows for v in row[1:]]
        if None in values:
            continue
        array = np.asarray(values, dtype=float)
        if len(array) == 6:
            result["traceless_quadrupole"] = (
                array[[0, 2, 5, 1, 3, 4]] * atom_ureg.elementary_charge * atom_ureg.bohr**2
            )
        else:
            result["polarizability_tensor"] = array.reshape(3, 3) * atom_ureg.bohr**3
    for index, line in enumerate(lines[:-1]):
        if line.startswith("Total isotropic dipole polarizability (a.u."):
            tokens = lines[index + 1].split()
            if tokens and (value := _finite_number(tokens[0])) is not None:
                result["isotropic_polarizability"] = value * atom_ureg.bohr**3
    return Polarizability.model_validate(result)


def extract_xtb_dipole(file_content: str) -> Polarizability | None:
    # The dipole and quadrupole tables both end in "full:" rows. Locate
    # the last dipole table before looking for components, even if truncated.
    header = _last_row(xtb_output_patterns.DIPOLE_HEADERS, file_content)
    block = file_content[header.start() :] if header else file_content
    if block.lstrip().lower().startswith("molecular dipole moment (a.u.)"):
        return _ptb_response(block)
    traceless = None
    if quadrupole := xtb_output_patterns.QUADRUPOLE_HEADER.search(block):
        tail = block[quadrupole.start() :]
        block = block[: quadrupole.start()]
        if tail.lstrip().lower().startswith("molecular quadrupole (traceless)"):
            rows = xtb_output_patterns.DIPOLE.find_matches(tail)
            if rows:
                packed = [_finite_number(v) for v in rows[0].group("values").split()]
                if len(packed) == 6 and None not in packed:
                    # xTB prints xx, xy, yy, xz, yz, zz. MolOP groups the
                    # three diagonal components before the off-diagonals.
                    traceless = (
                        np.asarray(packed, dtype=float)[[0, 2, 5, 1, 3, 4]]
                        * atom_ureg.elementary_charge
                        * atom_ureg.bohr**2
                    )
    if block.lstrip().lower().startswith("atomic dipole moments"):
        row = xtb_output_patterns.TBLITE_DIPOLE.search(block)
        if row is None or len(tokens := row.group("values").split()) != 3:
            return None
    elif density := xtb_output_patterns.DENSITY_DIPOLE.search(block):
        tokens = [density.group(axis) for axis in ("x", "y", "z")]
    elif matches := xtb_output_patterns.DIPOLE.find_matches(block):
        tokens = matches[-1].group("values").split()
        if len(tokens) != 4 and (len(tokens) != 3 or "tot (debye)" in block.lower()):
            return None
    else:
        return None
    # Only the printed norm is in Debye. The Cartesian components are in e a0.
    values = [_finite_number(token) for token in tokens[:3]]
    if None in values:
        return None
    vector = np.asarray(values, dtype=float)
    return Polarizability(
        dipole=vector * atom_ureg.elementary_charge * atom_ureg.bohr, traceless_quadrupole=traceless
    )


def extract_xtb_single_point_properties(
    file_content: str, atoms: list[int] | None = None
) -> SinglePointProperties | None:
    payload: dict[str, Any] = {}
    scalar_patterns = {
        "vip": xtb_output_patterns.VIP,
        "vea": xtb_output_patterns.VEA,
        "gei": xtb_output_patterns.GEI,
    }
    for field, pattern in scalar_patterns.items():
        if (value := _last_number(pattern, file_content)) is not None:
            payload[field] = value * atom_ureg.Unit("eV / particle")

    fukui_headers = xtb_output_patterns.FUKUI_HEADER.find_matches(file_content)
    if fukui_headers:
        table_atoms, columns = _xtb_atomic_table(
            file_content[fukui_headers[-1].end() :], xtb_output_patterns.FUKUI_ROW
        )
        # Single-point jobs can omit coordinates but still print a separate
        # element- and index-resolved charge table.
        expected = atoms or _xtb_charge_table(file_content)[0]
        if columns and (not expected or table_atoms == expected):
            payload.update({f"fukui_{key}": values for key, values in columns.items()})
    return SinglePointProperties.model_validate(payload) if payload else None


__all__ = [
    "ensure_xtb_output_content",
    "ensure_supported_xtb_version",
    "extract_xtb_bond_orders",
    "extract_xtb_coords",
    "extract_xtb_dipole",
    "extract_xtb_final_energy",
    "extract_xtb_final_gradient_norm",
    "extract_xtb_major_version",
    "extract_xtb_metadata",
    "extract_xtb_optimization_status",
    "extract_xtb_orbitals",
    "extract_xtb_populations",
    "extract_xtb_rotation_constants",
    "extract_xtb_running_time",
    "extract_xtb_single_point_properties",
    "extract_xtb_status",
    "extract_xtb_thermal_information",
    "extract_xtb_timings",
    "extract_xtb_version",
    "extract_xtb_vibrations",
    "iter_xtb_version_matches",
]
