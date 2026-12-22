from __future__ import annotations

from dataclasses import dataclass
from typing import TypeAlias

from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.gaussian.fchk.output.parsers._fchk_patterns import fchk_patterns


FCHKScalar: TypeAlias = int | float | str | bool
FCHKValue: TypeAlias = FCHKScalar | list[int] | list[float] | list[str] | list[bool]


@dataclass(frozen=True, slots=True)
class FCHKHeader:
    title: str
    job_type: str
    method: str
    basis_set: str


@dataclass(frozen=True, slots=True)
class FCHKRecord:
    label: str
    data_type: str
    value: FCHKValue
    count: int | None = None


def _to_int(value: str) -> int:
    # Python additionally accepts underscores and non-ASCII decimal digits.
    if "_" in value or not value.isascii():
        raise ValueError(value)
    return int(value)


def _to_float(value: str) -> float:
    if "_" in value or not value.isascii():
        raise ValueError(value)
    if value and not value.strip("*"):
        # Preserve the position of a Fortran overflow in a packed array.
        return float("nan")
    return float(value.replace("D", "E").replace("d", "e"))


def _to_logical(value: str) -> bool:
    token = value.upper()
    if token in {"1", "T", "TRUE", ".TRUE."}:
        return True
    if token in {"0", "F", "FALSE", ".FALSE."}:
        return False
    raise ValueError(value)


def parse_fchk_header(file_content: str) -> FCHKHeader:
    match = fchk_patterns.HEADER.match(file_content)
    if match is None or match.end() == len(file_content):
        raise FormatMismatchError("Not a Gaussian formatted checkpoint: missing header.")
    tokens = match.group("method_line").split()
    if len(tokens) < 2:
        raise FormatMismatchError("Not a Gaussian formatted checkpoint: invalid method header.")
    return FCHKHeader(
        title=match.group("title").rstrip(),
        job_type=tokens[0],
        method=tokens[1],
        basis_set=tokens[2] if len(tokens) >= 3 else "",
    )


def fchk_producer(text: str) -> str:
    """Identify the producer using program-specific records, never the file suffix."""

    def has(label: str) -> bool:
        return f"\n{label:<40}   " in text or f"\r{label:<40}   " in text

    if has("Gaussian Version") or has("Route"):
        return "Gaussian"
    if has("Pure Switching") and (has("Dipole_Data") or has("Core Hamiltonian Matrix")):
        return "Q-Chem"
    return ""


def ensure_fchk_content(file_content: str, *, partial: bool = False) -> None:
    parse_fchk_header(file_content)
    # A large atom array can push coordinates beyond the disk probe window.
    # Always require the coordinate record when parsing the full source.
    required = ("Number of atoms", "Atomic numbers", "Current cartesian coordinates")
    for label in required[:2] if partial else required:
        if f"\n{label:<40}" not in file_content and f"\r{label:<40}" not in file_content:
            raise FormatMismatchError(
                "Not a Gaussian formatted checkpoint: missing required structure records."
            )


def _parse_scalar(data_type: str, value: str) -> FCHKScalar:
    if data_type == "I":
        return _to_int(value)
    if data_type == "R":
        return _to_float(value)
    if data_type == "L":
        return _to_logical(value)
    return value.rstrip()


def _parse_array_tokens(data_type: str, tokens: list[str]) -> FCHKValue:
    if data_type == "I":
        return [_to_int(token) for token in tokens]
    if data_type == "R":
        return [_to_float(token) for token in tokens]
    if data_type == "L":
        return [_to_logical(token) for token in tokens]
    return tokens


def _record_header(line: str) -> bool:
    return len(line) >= 44 and line[40:43] == "   " and line[43] in "IRCLH"


def _ends_character_array(line: str) -> bool:
    # Free text can contain the letter I, R, C, L or H in column 44. Require
    # an array declaration or a complete numeric scalar at a record boundary.
    if not _record_header(line):
        return False
    value = line[44:].strip()
    if value.startswith("N="):
        return True
    if line[43] not in "IR":
        return False
    try:
        _parse_scalar(line[43], value)
    except ValueError:
        return False
    return True


def parse_fchk_records(
    file_content: str,
    *,
    wanted_labels: set[str] | frozenset[str] | None = None,
) -> dict[str, FCHKRecord]:
    lines = file_content.splitlines()
    records: dict[str, FCHKRecord] = {}
    identity: set[str] = set()
    index = 2
    while index < len(lines):
        line = lines[index]
        index += 1
        if not _record_header(line):
            continue
        data_type = line[43]
        label = line[:40].rstrip()
        if not label:
            continue
        # FCHK describes one snapshot. Some other labels (e.g. Force Field)
        # can repeat, but a second geometry would silently mix calculations.
        if label in {
            "Number of atoms",
            "Atomic numbers",
            "Current cartesian coordinates",
            "Charge",
            "Multiplicity",
        }:
            if label in identity:
                raise FormatMismatchError(f"Duplicate FCHK record {label!r}.")
            identity.add(label)
        remainder = line[44:].strip()
        if not remainder.startswith("N="):
            if wanted_labels is None or label in wanted_labels:
                try:
                    value = _parse_scalar(data_type, remainder)
                except ValueError as exc:
                    raise FormatMismatchError(f"Invalid FCHK scalar {label!r}.") from exc
                records[label] = FCHKRecord(
                    label=label,
                    data_type=data_type,
                    value=value,
                )
            continue

        try:
            count = _to_int(remainder.split("=", 1)[1])
        except ValueError as exc:
            raise FormatMismatchError(f"Invalid fchk array count for {label!r}.") from exc
        if count < 0:
            raise FormatMismatchError(f"Invalid fchk array count for {label!r}.")

        keep = wanted_labels is None or label in wanted_labels
        if data_type in {"C", "H"}:
            chunks: list[str] = []
            while len(chunks) < count and index < len(lines):
                data_line = lines[index]
                if _ends_character_array(data_line):
                    raise FormatMismatchError(f"Truncated fchk character array {label!r}.")
                index += 1
                padded_length = max(12, ((len(data_line) + 11) // 12) * 12)
                padded = data_line.ljust(padded_length)
                chunks.extend(padded[offset : offset + 12] for offset in range(0, len(padded), 12))
            if len(chunks) < count:
                raise FormatMismatchError(f"Truncated fchk character array {label!r}.")
            if any(chunk.strip() for chunk in chunks[count:]):
                raise FormatMismatchError(f"Too many values for fchk character array {label!r}.")
            if keep:
                records[label] = FCHKRecord(
                    label=label,
                    data_type=data_type,
                    value="".join(chunks[:count]).rstrip(),
                    count=count,
                )
            continue

        tokens: list[str] = []
        remaining = count
        while remaining > 0 and index < len(lines):
            if _record_header(lines[index]):
                raise FormatMismatchError(f"Truncated fchk numeric array {label!r}.")
            row = lines[index].split()
            if data_type == "L":
                # Fortran L1 arrays have no spaces between adjacent flags.
                compact = "".join(row).upper()
                if set(compact) <= set("TF01"):
                    row = list(compact)
            index += 1
            remaining -= len(row)
            if keep:
                tokens.extend(row)
        if remaining > 0:
            raise FormatMismatchError(f"Truncated fchk numeric array {label!r}.")
        if remaining < 0:
            raise FormatMismatchError(f"Too many values for fchk numeric array {label!r}.")
        if keep:
            try:
                values = _parse_array_tokens(data_type, tokens)
            except ValueError as exc:
                raise FormatMismatchError(f"Invalid FCHK numeric array {label!r}.") from exc
            records[label] = FCHKRecord(
                label=label,
                data_type=data_type,
                value=values,
                count=count,
            )
    return records


__all__ = [
    "FCHKHeader",
    "FCHKRecord",
    "FCHKScalar",
    "FCHKValue",
    "ensure_fchk_content",
    "parse_fchk_header",
    "parse_fchk_records",
]
