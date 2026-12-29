"""ORCA lexical conversion and comments.

Basis: ORCA-INPUT. See
``docs/en/reference/formats/orcainp.md`` for verified
official manuals and tutorials. For field mappings and MolOP conventions, see
``docs/en/reference/data_model.md``.
"""

from __future__ import annotations

from molop.io.logic.qm.numeric import number


CARTESIAN_TYPES = {"xyz", "cart", "cartesian"}
INTERNAL_TYPES = {"int", "internal", "gzmt"}
EXTERNAL_TYPES = {"xyzfile", "gzmtfile", "pdbfile"}
INLINE_TYPES = CARTESIAN_TYPES | INTERNAL_TYPES
GEOMETRY_TYPES = INLINE_TYPES | EXTERNAL_TYPES
GEOMETRY_CLOSE_TOKENS = {"*", "end", "edn"}


def is_coords_open_line(line: str) -> bool:
    """Both subblocks have their own end marker inside %coords."""
    tokens = line.lower().split(maxsplit=1)
    return bool(tokens) and tokens[0] in {"coords", "pardef"}


def _numeric_token(token: str) -> str:
    cleaned = token.strip().removesuffix(",")
    if len(cleaned) >= 2 and cleaned[0] in {"'", '"'} and cleaned[-1] == cleaned[0]:
        cleaned = cleaned[1:-1]
    return "" if "_" in cleaned else cleaned


def parse_orca_float(token: str) -> float | None:
    cleaned = _numeric_token(token)
    if not cleaned:
        return None
    try:
        return number(cleaned)
    except ValueError:
        return None


def parse_orca_int(token: str) -> int | None:
    cleaned = _numeric_token(token)
    if not cleaned:
        return None
    try:
        return int(cleaned)
    except ValueError:
        try:
            as_float = float(cleaned)
        except ValueError:
            return None
        if not as_float.is_integer():
            return None
        return int(as_float)


def strip_orca_inline_comment(line: str, *, preserve_width: bool = False) -> str:
    """ORCA-INPUT: # comments end at a second # or the end of the line.

    Quoted filenames retain literal # characters. A removed comment separates
    tokens, so text on its two sides cannot accidentally become one keyword.
    Preserve offsets when editing tokens in the original input.
    """
    if "#" not in line:
        return line
    result: list[str] = []
    quote: str | None = None
    in_comment = False
    for character in line:
        if in_comment:
            if preserve_width and character not in "\r\n":
                result.append(" ")
            if character == "#":
                in_comment = False
            elif character in "\r\n":
                in_comment = False
                result.append(character)
        elif quote is not None:
            result.append(character)
            if character == quote:
                quote = None
        elif character == "#":
            in_comment = True
            result.append(" ")
        else:
            result.append(character)
            if character in {"'", '"'}:
                quote = character
    return "".join(result)


def parse_percent_header(line: str) -> tuple[str, str] | None:
    stripped = strip_orca_inline_comment(line).strip()
    if not stripped.startswith("%"):
        return None
    rest = stripped[1:].strip()
    if not rest:
        return None
    tokens = rest.split(maxsplit=1)
    if "=" in tokens[0]:
        key, value = rest.split("=", 1)
        return key.lower(), value.strip()
    return tokens[0].lower(), tokens[1].strip() if len(tokens) > 1 else ""


def split_orca_key_value(line: str) -> tuple[str, str]:
    content = strip_orca_inline_comment(line).strip()
    if "=" in content:
        key, value = content.split("=", 1)
        return key.strip(), value.strip()
    tokens = content.split(maxsplit=1)
    if not tokens:
        return "", ""
    if len(tokens) == 1:
        return tokens[0], ""
    return tokens[0], tokens[1]
