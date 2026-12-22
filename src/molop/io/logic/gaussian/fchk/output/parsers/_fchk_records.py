from __future__ import annotations

from dataclasses import dataclass
from typing import Any, TypeAlias

from molop.io.base_models.source import normalize_parser_line_endings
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


_IDENTITY = frozenset(
    {"Number of atoms", "Atomic numbers", "Current cartesian coordinates", "Charge", "Multiplicity"}
)
# Bound temporary token storage even when the orbital matrix spans many MB.
_CHUNK_SIZE = 64 * 1024


def _read_character_array(text: str, start: int, label: str, count: int) -> tuple[str, int]:
    chunks: list[str] = []
    remaining = count
    while remaining and start < len(text):
        end = text.find("\n", start)
        if end == -1:
            end = len(text)
        line = text[start:end]
        if _ends_character_array(line):
            raise FormatMismatchError(f"Truncated fchk character array {label!r}.")
        # C and H payloads have fixed-width fields, including blank fields.
        fields = min(remaining, max(1, (len(line) + 11) // 12))
        if line[12 * fields :].strip():
            raise FormatMismatchError(f"Too many values for fchk character array {label!r}.")
        chunks.append(line[: 12 * fields].ljust(12 * fields))
        remaining -= fields
        start = end + 1
    if remaining:
        raise FormatMismatchError(f"Truncated fchk character array {label!r}.")
    return "".join(chunks).rstrip(), start


def _logical_tokens(chunk: str) -> list[str]:
    tokens: list[str] = []
    for line in chunk.splitlines():
        # Fortran L1 records pack flags. Other producers print whole words.
        row = line.split()
        compact = "".join(row).upper()
        tokens.extend(compact if not compact.strip("TF01") else row)
    return tokens


def _read_numeric_array(
    text: str, start: int, end: int, label: str, kind: str, count: int, *, keep: bool
) -> FCHKValue:
    values: list[Any] = []
    remaining = count
    while start < end:
        # Split only on complete rows so a D exponent or packed flag cannot
        # straddle chunks. Skipped arrays still have to match the declared N.
        stop = text.find("\n", start + _CHUNK_SIZE, end) + 1 or end
        chunk = text[start:stop]
        start = stop
        if kind == "R" and keep:
            chunk = chunk.replace("D", "E").replace("d", "e")
        tokens = _logical_tokens(chunk) if kind == "L" else chunk.split()
        remaining -= len(tokens)
        if remaining < 0:
            raise FormatMismatchError(f"Too many values for fchk numeric array {label!r}.")
        if not keep:
            continue
        try:
            if kind == "L":
                values.extend(map(_to_logical, tokens))
            elif kind == "R" and "*" in chunk:
                values.extend(map(_to_float, tokens))
            else:
                if "_" in chunk or not chunk.isascii():
                    raise ValueError("Expected Fortran numeric tokens")
                values.extend(map(float if kind == "R" else int, tokens))
        except ValueError as exc:
            raise FormatMismatchError(f"Invalid FCHK numeric array {label!r}.") from exc
    if remaining:
        raise FormatMismatchError(f"Truncated fchk numeric array {label!r}.")
    return values


def parse_fchk_records(
    file_content: str,
    *,
    wanted_labels: set[str] | frozenset[str] | None = None,
) -> dict[str, FCHKRecord]:
    """Advance between record headers, consuming free text by its declared width."""
    text = normalize_parser_line_endings(file_content)
    records: dict[str, FCHKRecord] = {}
    identity: set[str] = set()
    header = fchk_patterns.HEADER.match(text)
    if header is None:
        return records
    record = fchk_patterns.RECORD.search(text, header.end())
    while record is not None:
        label = record["label"].rstrip()
        kind = record["kind"]
        remainder = record["value"].strip()
        start = record.end()
        if not label:
            record = fchk_patterns.RECORD.search(text, start)
            continue
        # Force Field can repeat. A second geometry would mix calculations.
        if label in _IDENTITY:
            if label in identity:
                raise FormatMismatchError(f"Duplicate FCHK record {label!r}.")
            identity.add(label)
        keep = wanted_labels is None or label in wanted_labels
        if not remainder.startswith("N="):
            if keep:
                try:
                    value = _parse_scalar(kind, remainder)
                except ValueError as exc:
                    raise FormatMismatchError(f"Invalid FCHK scalar {label!r}.") from exc
                records[label] = FCHKRecord(label, kind, value)
            record = fchk_patterns.RECORD.search(text, start)
            continue
        try:
            count = _to_int(remainder[2:])
        except ValueError as exc:
            raise FormatMismatchError(f"Invalid fchk array count for {label!r}.") from exc
        if count < 0:
            raise FormatMismatchError(f"Invalid fchk array count for {label!r}.")
        data: FCHKValue
        if kind in {"C", "H"}:
            data, start = _read_character_array(text, start, label, count)
            record = fchk_patterns.RECORD.search(text, start)
        else:
            record = fchk_patterns.RECORD.search(text, start)
            end = record.start() if record is not None else len(text)
            data = _read_numeric_array(text, start, end, label, kind, count, keep=keep)
        if keep:
            records[label] = FCHKRecord(label, kind, data, count)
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
