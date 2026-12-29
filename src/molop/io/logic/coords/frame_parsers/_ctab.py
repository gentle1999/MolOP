"""Check connection-table fields that RDKit can silently truncate or narrow."""

from __future__ import annotations

from math import isfinite

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError


_V30_FIELD = MolOPPattern(content_pattern=r'(?:"(?:[^"]|"")*"|[^"\s]+)+', content_repeat=0)
_LIMITS = {
    "CHG": (-128, 127),
    "MASS": (0, 65535),
    "RAD": (0, 3),
    "mass difference": (-3, 4),
    "charge code": (0, 7),
    "V2000 bond type": (0, 9),
    "V3000 bond type": (0, 10),
}


def _integer(value: str, field: str) -> int:
    digits = value[1:] if value.startswith(("+", "-")) else value
    if not digits.isascii() or not digits.isdecimal() or len(digits) > 10:
        raise FormatMismatchError(f"Invalid SDF {field} integer.")
    number = int(value)
    lo, hi = _LIMITS.get(field, (0, 2**31 - 1))
    if not lo <= number <= hi:
        raise FormatMismatchError(f"SDF {field} exceeds the supported range.")
    return number


def _v2000_properties(lines: list[str], start: int, atoms: int, singlets: set[int] | None) -> bool:
    explicit_charge_or_radical = False
    assigned: dict[tuple[str, int], int] = {}
    # Each entry is a pair of four-character fields. An adjacent sign
    # need not be separated by whitespace from the atom index.
    for index in range(start, len(lines)):
        row = lines[index]
        if not row.startswith(("M  CHG", "M  ISO", "M  RAD")):
            continue
        if index and lines[index - 1].startswith(("A  ", "G  ")):
            continue  # Literal alias or group abbreviation.
        field = row[3:6]
        explicit_charge_or_radical |= field in {"CHG", "RAD"}
        count = _integer(row[6:9].strip(), f"{field} count")
        if len(row.rstrip()) > 9 + 8 * count:
            raise FormatMismatchError(f"Extra SDF {field} entries after the declared count.")
        normalized = [f"M  {field}{count:3d}"]
        for pos in range(9, 9 + 8 * count, 8):
            site = _integer(row[pos : pos + 4].strip(), "atom index")
            if not 1 <= site <= atoms:
                raise FormatMismatchError(f"Invalid SDF atom index in {field}.")
            value = _integer(row[pos + 4 : pos + 8].strip(), "MASS" if field == "ISO" else field)
            if assigned.setdefault((field, site), value) != value:
                raise FormatMismatchError(f"Conflicting SDF {field} records for atom {site}.")
            if field == "RAD" and value == 1 and singlets is not None:
                singlets.add(site - 1)
            normalized.append(f"{site:4d}{value:4d}")
        # RDKit reads a leading '+' as a blank field in the fixed-width format.
        lines[index] = "".join(normalized)
    return explicit_charge_or_radical


def _checked_v2000(lines: list[str], singlets: set[int] | None) -> None:
    atoms = _integer(lines[3][:3].strip(), "atom count")
    bonds = _integer(lines[3][3:6].strip(), "bond count")
    if len(lines) < atoms + bonds + 5:
        raise FormatMismatchError("Incomplete V2000 connection table.")
    lines[3] = f"{atoms:3d}{bonds:3d}" + lines[3][6:]
    charges, radicals = [], []
    for index in range(4, 4 + atoms):
        row = lines[index]
        # Some producers print map numbers above 999 into the following
        # inversion/retention field. SDMolSupplier then keeps only the first
        # three digits. A zero-padded reaction flag is still a valid field.
        if (
            row[60:64].isdecimal()
            and len(row) > 63
            and (row[63:66] not in ("000", "001", "002") or row[69:].strip())
        ):
            raise FormatMismatchError("SDF atom map exceeds the V2000 field width. Use V3000.")
        for pos in (0, 10, 20):
            value = row[pos : pos + 10].strip()
            if value:
                _coordinate(value)
        for start, end, name in (
            (34, 36, "mass difference"),
            (36, 39, "charge code"),
            (60, 63, "atom map"),
        ):
            raw = row[start:end].strip()
            if raw and raw != "0":
                number = _integer(raw, name)
                if raw.startswith("+"):
                    row = row[:start] + str(number).rjust(end - start) + row[end:]
                if name == "charge code" and number:
                    if number == 4:
                        radicals.append(f"{index - 3:4d}   2")
                    else:
                        charges.append(f"{index - 3:4d}{4 - number:4d}")
        lines[index] = row
    for index in range(4 + atoms, 4 + atoms + bonds):
        row = lines[index]
        first = _integer(row[:3].strip(), "bond start")
        second = _integer(row[3:6].strip(), "bond end")
        kind = _integer(row[6:9].strip(), "V2000 bond type")
        if first == second or not (1 <= first <= atoms and 1 <= second <= atoms):
            raise FormatMismatchError("Invalid V2000 bond atom index.")
        lines[index] = f"{first:3d}{second:3d}{kind:3d}" + row[9:]
    explicit = _v2000_properties(lines, 4 + atoms + bonds, atoms, singlets)
    if radicals and not explicit:
        # RDKit ignores inline doublet code 4. Adding an M  RAD record also
        # supersedes *all* inline charges, so carry those over in M  CHG.
        for field, pairs in (("CHG", charges), ("RAD", radicals)):
            for start in range(0, len(pairs), 8):
                group = pairs[start : start + 8]
                lines.insert(-1, f"M  {field}{len(group):3d}{''.join(group)}")


def _coordinate(value: str) -> None:
    try:
        number = float(value)
    except ValueError as exc:
        raise FormatMismatchError("Invalid SDF atom coordinate.") from exc
    if not isfinite(number) or not value.isascii() or "_" in value:
        raise FormatMismatchError("SDF atom coordinates must be finite decimal numbers.")


def _v3000_index(value: str, field: str, indices: set[int]) -> str:
    index = _integer(value, field)
    if not index or index in indices:
        raise FormatMismatchError(f"Invalid or duplicate V3000 {field} {index}.")
    indices.add(index)
    return str(index)


def _v3000_bond(row: str, atoms: set[int], bonds: set[int]) -> str:
    fields = row.split(maxsplit=4)
    if len(fields) < 4:
        raise FormatMismatchError("Incomplete V3000 bond row.")
    fields[0] = _v3000_index(fields[0], "bond index", bonds)
    fields[1] = str(_integer(fields[1], "V3000 bond type"))
    first = _integer(fields[2], "bond start")
    second = _integer(fields[3], "bond end")
    if first == second or first not in atoms or second not in atoms:
        raise FormatMismatchError("Invalid V3000 bond atom index.")
    fields[2:4] = [str(first), str(second)]
    return " ".join(fields)


def _v3000_atom(row: str, atoms: set[int], singlets: set[int] | None) -> str:
    # Quoted labels can contain spaces or text resembling another keyword.
    fields = [m.group() for m in _V30_FIELD.find_iter(row) or ()] if '"' in row else row.split()
    pos = 3 if fields[1:2] == ["NOT"] else 2
    if len(fields) < pos + 4:
        raise FormatMismatchError("Incomplete V3000 atom row.")
    fields[0] = _v3000_index(fields[0], "atom index", atoms)
    for k in range(pos, pos + 3):
        value = fields[k].replace("D", "E").replace("d", "e")
        _coordinate(value)
        fields[k] = value
    fields[pos + 3] = str(_integer(fields[pos + 3], "atom map"))
    assigned: set[str] = set()
    for k in range(pos + 4, len(fields)):
        key, _, value = fields[k].partition("=")
        key = key.upper()
        if key not in {"CHG", "MASS", "RAD"}:
            continue
        if key in assigned:
            raise FormatMismatchError(f"Duplicate V3000 {key} assignment.")
        assigned.add(key)
        if key == "MASS":
            whole, _, fraction = value.partition(".")
            if fraction and not fraction.strip("0"):
                value = whole
        # A leading plus in CHG=+1 or MASS=+13 can be ignored by RDKit.
        number = _integer(value, key)
        if key == "RAD" and number == 1 and singlets is not None:
            # The CTAB atom identifier need not match the RDKit row index.
            singlets.add(len(atoms) - 1)
        fields[k] = f"{key}={number}"
    return " ".join(fields)


def checked_ctab(block: str, *, singlets: set[int] | None = None) -> str:
    """Validate just the CTAB, keeping free-form titles and SD data separate."""
    lines = block.split("\n")
    if not lines[3].rstrip().endswith("V3000"):
        _checked_v2000(lines, singlets)
        return "\n".join(lines)

    section = ""
    atoms: set[int] = set()
    bonds: set[int] = set()
    declared = None
    i = 4
    while i < len(lines):
        start = i
        row = lines[i].removeprefix("M  V30 ")
        i += 1
        if row == "BEGIN CTAB" and declared is not None:
            break  # Optional nested templates have their own counts.
        if row.startswith("COUNTS "):
            fields = row.split()
            if len(fields) < 3 or declared is not None:
                raise FormatMismatchError("Incomplete or duplicate V3000 counts.")
            declared = _integer(fields[1], "atom count"), _integer(fields[2], "bond count")
            fields[1:3] = map(str, declared)
            lines[start] = "M  V30 " + " ".join(fields)
        elif row.startswith("BEGIN "):
            section = row[6:].strip()
        elif row.startswith("END "):
            section = ""
        elif section in {"ATOM", "BOND"}:
            while row.endswith("-"):
                if i >= len(lines) or not lines[i].startswith("M  V30 "):
                    raise FormatMismatchError("Incomplete V3000 continuation.")
                row = row[:-1] + lines[i][7:]
                i += 1
            normalized = (
                _v3000_atom(row, atoms, singlets)
                if section == "ATOM"
                else _v3000_bond(row, atoms, bonds)
            )
            if normalized != row:
                lines[start:i] = ["M  V30 " + normalized]
                i = start + 1
    if declared != (len(atoms), len(bonds)):
        raise FormatMismatchError("V3000 atom or bond count does not match the connection table.")
    return "\n".join(lines)
