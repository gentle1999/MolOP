"""ORCA inline and external geometry.

Basis: ORCA-COORD. See
``docs/en/reference/formats/orcainp.md`` for verified
official manuals and tutorials. For field mappings and MolOP conventions, see
``docs/en/reference/data_model.md``.
"""

from __future__ import annotations

import ast
import math
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from typing import Literal, cast

from rdkit import Chem

from molop.io.base_models.DataClasses import (
    AtomInInternalCoords,
    CoordinateParameter,
    CoordinateParameters,
    InternalCoords,
)
from molop.io.logic.orca.common import (
    ORCAAtomBasisOverride,
    ORCABlock,
    ORCAGeometry,
    ORCAGeometryAtom,
)
from molop.io.logic.orca.input._orca_inp_tokens import (
    CARTESIAN_TYPES,
    EXTERNAL_TYPES,
    GEOMETRY_CLOSE_TOKENS,
    GEOMETRY_TYPES,
    INTERNAL_TYPES,
    is_coords_open_line,
    parse_orca_float,
    parse_orca_int,
    split_orca_key_value,
    strip_orca_inline_comment,
)
from molop.io.logic.orca.input.frame_parsers._orca_inp_blocks import (
    ORCABlockSpan,
    build_line_spans,
)
from molop.io.logic.orca.input.frame_parsers._orca_inp_patterns import orca_inp_patterns
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


pt = Chem.GetPeriodicTable()
BOHR_IN_ANGSTROM = 0.529177210903

_DUMMY_SYMBOLS = {"DA", "X", "XX"}


@dataclass(slots=True)
class ORCAGeometrySection:
    ctype: Literal[
        "xyz", "cart", "cartesian", "int", "internal", "gzmt", "xyzfile", "gzmtfile", "pdbfile"
    ]
    charge: int
    multiplicity: int
    units: str | None
    external_path: str | None
    coordinate_lines: list[str]
    line_start: int
    line_end: int
    source: Literal["star", "percent_coords"]


def _strip_balanced_braces(token: str) -> str:
    cleaned = token.strip()
    if cleaned.startswith("{") and cleaned.endswith("}"):
        return cleaned[1:-1].strip()
    return cleaned


def _parameter_definitions(blocks: Sequence[ORCABlock]) -> Iterator[str]:
    """Read %paras and %coords pardef statements, including multiline scan lists."""
    for block in blocks:
        name = block.name.lower()
        if name not in {"paras", "coords"}:
            continue
        active = name == "paras"
        pending = ""
        for line in block.lines:
            text = strip_orca_inline_comment(line.text).strip()
            if not text:
                continue
            if name == "coords":
                if text.lower() == "end":
                    active = False
                    continue
                if text.lower().split()[0] == "pardef":
                    active = True
                    text = text[len("pardef") :].strip()
            if not active:
                continue
            for statement in text.split(";"):
                pending = f"{pending} {statement}".strip()
                if pending and pending.count("[") == pending.count("]"):
                    yield pending
                    pending = ""
        if pending:
            raise ValueError("Unterminated ORCA parameter list")


def parse_parameter_blocks(blocks: Sequence[ORCABlock]) -> CoordinateParameters:
    parameters: list[CoordinateParameter] = []
    values: dict[str, float] = {}
    for statement in _parameter_definitions(blocks):
        key, value = split_orca_key_value(statement)
        if not key or not value:
            raise ValueError(f"Incomplete ORCA parameter definition {statement!r}")
        start: float | None
        stop: float | None
        steps: int | None
        if value.startswith("[") and value.endswith("]"):
            entries = value[1:-1].replace(",", " ").split()
            points = [_coordinate_value(entry, values) for entry in entries]
            if not points:
                raise ValueError(f"Empty ORCA scan list for {key}")
            start, stop, steps = points[0], points[-1], len(points)
        else:
            parts = [part.strip() for part in value.split(",")]
            start = _resolve_float_expression(parts[0], values)
            stop = parse_orca_float(parts[1]) if len(parts) > 1 else None
            steps = parse_orca_int(parts[2]) if len(parts) > 2 else None
            if len(parts) > 1 and (
                len(parts) != 3
                or start is None
                or stop is None
                or not math.isfinite(stop)
                or steps is None
                or steps <= 0
            ):
                raise ValueError(f"Invalid ORCA scan range for {key}")
        if start is not None:
            if not math.isfinite(start):
                raise ValueError(f"Non-finite ORCA parameter {key}")
            values[key] = start
        parameters.append(
            CoordinateParameter(name=key, raw_value=value, start=start, stop=stop, steps=steps)
        )
    return CoordinateParameters(items=parameters)


def _numeric_expression(node: ast.AST, parameters: Mapping[str, float]) -> float:
    """Interpret only numeric operators and parameter names, never execute input text."""
    if (
        isinstance(node, ast.Constant)
        and isinstance(node.value, (int, float))
        and not isinstance(node.value, bool)
    ):
        return float(node.value)
    if isinstance(node, ast.Name):
        return parameters[node.id]
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        value = _numeric_expression(node.operand, parameters)
        return -value if isinstance(node.op, ast.USub) else value
    if isinstance(node, ast.BinOp):
        left = _numeric_expression(node.left, parameters)
        right = _numeric_expression(node.right, parameters)
        if isinstance(node.op, ast.Add):
            return left + right
        if isinstance(node.op, ast.Sub):
            return left - right
        if isinstance(node.op, ast.Mult):
            return left * right
        if isinstance(node.op, ast.Div):
            return left / right
    if (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and len(node.args) == 1
        and not node.keywords
    ):
        trig = {"sin": math.sin, "cos": math.cos, "tan": math.tan}
        return trig[node.func.id.lower()](
            math.radians(_numeric_expression(node.args[0], parameters))
        )
    raise ValueError("Unsupported ORCA coordinate expression")


def _resolve_float_expression(token: str, parameters: Mapping[str, float]) -> float | None:
    expression = _strip_balanced_braces(token)
    parsed = parse_orca_float(expression)
    if parsed is not None:
        return parsed
    if expression in parameters:
        return parameters[expression]

    if len(expression) > 512 or (not token.startswith("{") and not parameters):
        return None
    # Python's expression syntax also accepts digit separators in numbers.
    if "_" in expression and orca_inp_patterns.NUMERIC_SEPARATOR.search(expression):
        return None
    try:
        return _numeric_expression(ast.parse(expression, mode="eval").body, parameters)
    except (SyntaxError, ValueError, KeyError, ArithmeticError):
        return None


def _coordinate_value(token: str, parameters: Mapping[str, float]) -> float:
    value = _resolve_float_expression(token, parameters)
    if value is None or not math.isfinite(value):
        raise ValueError(f"Invalid or unresolved ORCA coordinate {token!r}")
    return value


def _parse_symbol_token(token: str) -> tuple[str | None, int | None, bool, bool]:
    cleaned = token.strip()
    is_ghost = cleaned.endswith(":")
    if is_ghost:
        cleaned = cleaned[:-1]

    if cleaned.isdecimal():
        atomic_number = int(cleaned)
        if 1 <= atomic_number <= 118:
            return pt.GetElementSymbol(atomic_number), None, is_ghost, False
        return None, None, is_ghost, False

    matched = orca_inp_patterns.ATOM_TOKEN.match(cleaned)
    if matched is None:
        return None, None, is_ghost, False

    raw_symbol = matched.group("symbol")
    is_ghost = is_ghost or bool(matched.group("ghost"))
    fragment_text = matched.group("fragment")
    symbol_upper = raw_symbol.upper()
    is_dummy = symbol_upper in _DUMMY_SYMBOLS
    if symbol_upper == "DA":
        symbol = "DA"
    elif symbol_upper == "XX":
        symbol = "Xx"
    elif len(raw_symbol) == 1:
        symbol = raw_symbol.upper()
    else:
        symbol = raw_symbol[0].upper() + raw_symbol[1:].lower()

    if not is_dummy and symbol not in ATOMIC_NUMBERS:
        return None, None, is_ghost, False
    fragment_id = int(fragment_text) if fragment_text is not None else None
    return symbol, fragment_id, is_ghost, is_dummy


def _coordinate_tokens(line: str) -> list[str]:
    tokens = [match.group("token") for match in orca_inp_patterns.COORD_TOKEN.find_matches(line)]
    if len(tokens) > 1 and tokens[1] == ":":
        tokens[0] += tokens.pop(1)
    return tokens


def _resolve_coordinates(
    names: Sequence[str], tokens: Sequence[str], parameters: Mapping[str, float]
) -> tuple[list[float], dict[str, str]]:
    values = []
    expressions = {}
    for name, token in zip(names, tokens, strict=True):
        values.append(_coordinate_value(token, parameters))
        if parse_orca_float(token) is None:
            expressions[name] = token
    return values, expressions


def _clean_quoted_token(token: str) -> str:
    text = token.strip()
    if text and text[0] in {"'", '"'}:
        if len(text) < 2 or text[-1] != text[0] or text[0] in text[1:-1]:
            raise ValueError(f"Invalid quoted ORCA token {token!r}")
        return text[1:-1]
    if text.endswith(("'", '"')):
        raise ValueError(f"Unmatched quote in ORCA token {token!r}")
    return text


def _parse_atom_options(
    tokens: Sequence[str],
) -> tuple[dict[str, str], list[ORCAAtomBasisOverride]]:
    """Consume the entire row so a second atom or damaged suffix cannot disappear."""
    overrides: list[ORCAAtomBasisOverride] = []
    attributes: dict[str, str] = {}
    idx = 0
    while idx < len(tokens):
        token_lower = tokens[idx].lower()
        if token_lower not in {"newgto", "newauxgto"}:
            # M and Z assignments occupy one to three tokens depending on spaces.
            assignment = orca_inp_patterns.ATOM_PROPERTY.match(" ".join(tokens[idx : idx + 3]))
            if assignment is None:
                raise ValueError(f"Invalid ORCA coordinate suffix {tokens[idx]!r}")
            key = assignment["key"].upper()
            value = assignment["value"]
            parsed = parse_orca_float(value)
            if key in attributes or parsed is None or not math.isfinite(parsed):
                raise ValueError(f"Invalid or repeated ORCA atom property {key}={value}")
            attributes[key] = value
            idx += len(assignment[0].split())
            continue

        directive_tokens: list[str] = []
        scan_idx = idx + 1
        while scan_idx < len(tokens):
            if tokens[scan_idx].lower() in {"newgto", "newauxgto"}:
                raise ValueError(f"Unterminated ORCA {token_lower} directive")
            directive_tokens.append(tokens[scan_idx])
            if tokens[scan_idx].lower() == "end":
                scan_idx += 1
                break
            scan_idx += 1
        else:
            raise ValueError(f"Unterminated ORCA {token_lower} directive")

        directive_tokens = [_clean_quoted_token(token) for token in directive_tokens]
        if len(directive_tokens) < 2 or not directive_tokens[0].strip():
            raise ValueError(f"Empty ORCA {token_lower} directive")
        overrides.append(
            ORCAAtomBasisOverride(
                kind=cast(Literal["newgto", "newauxgto"], token_lower),
                basis_set=directive_tokens[0] if len(directive_tokens) == 2 else None,
                tokens=directive_tokens,
            )
        )
        idx = scan_idx
    return attributes, overrides


def _normalize_ctype(
    ctype: str | None,
) -> Literal[
    "xyz", "cart", "cartesian", "int", "internal", "gzmt", "xyzfile", "gzmtfile", "pdbfile"
]:
    normalized = (ctype or "xyz").strip().strip('"').strip("'").lower()
    if normalized in GEOMETRY_TYPES:
        return cast(
            Literal[
                "xyz",
                "cart",
                "cartesian",
                "int",
                "internal",
                "gzmt",
                "xyzfile",
                "gzmtfile",
                "pdbfile",
            ],
            normalized,
        )
    raise ValueError(f"Unknown ORCA coordinate type {ctype!r}")


def _geometry_integer(value: str, field: str) -> int:
    parsed = parse_orca_int(value)
    if parsed is None or (field == "multiplicity" and parsed < 1):
        raise ValueError(f"Invalid ORCA {field} {value!r}")
    return parsed


def extract_star_geometry(block: str, *, printed: bool = False) -> ORCAGeometrySection | None:
    spans = build_line_spans(block)
    if not spans:
        return None

    for idx, span in enumerate(spans):
        stripped = strip_orca_inline_comment(span.line).strip()
        if not stripped.startswith("*"):
            continue

        header = stripped[1:].strip()
        if not header:
            continue

        # Preserve whitespace inside a quoted external path.
        header_tokens = header.split(maxsplit=3)
        if header_tokens[0].lower() not in GEOMETRY_TYPES:
            continue
        ctype = _normalize_ctype(header_tokens[0])

        if len(header_tokens) < 3:
            raise ValueError("ORCA geometry header requires charge and multiplicity")
        charge = _geometry_integer(header_tokens[1], "charge")
        multiplicity = _geometry_integer(header_tokens[2], "multiplicity")
        external_path = (
            _clean_quoted_token(header_tokens[3])
            if ctype in EXTERNAL_TYPES and len(header_tokens) > 3
            else None
        )
        if (
            ctype in EXTERNAL_TYPES
            and not (external_path or "").strip()
            and (ctype != "xyzfile" or len(header_tokens) > 3)
        ):
            raise ValueError(f"Missing ORCA {ctype} path")
        units = None
        if ctype not in EXTERNAL_TYPES and len(header_tokens) > 3:
            units = _clean_quoted_token(header_tokens[3])
            if not units:
                raise ValueError("Empty ORCA coordinate units")

        end_idx = idx + 1
        coordinate_lines: list[str] = []
        if ctype not in EXTERNAL_TYPES:
            for close_idx in range(idx + 1, len(spans)):
                candidate = strip_orca_inline_comment(spans[close_idx].line).strip().lower()
                if candidate in GEOMETRY_CLOSE_TOKENS:
                    end_idx = close_idx + 1
                    break
            else:
                if not printed:
                    raise ValueError("Unterminated ORCA geometry")
                end_idx = len(spans)
                close_idx = end_idx
            coordinate_lines = [row.line.rstrip("\r\n") for row in spans[idx + 1 : close_idx]]

        return ORCAGeometrySection(
            ctype=ctype,
            charge=charge,
            multiplicity=multiplicity,
            units=units,
            external_path=external_path,
            coordinate_lines=coordinate_lines,
            line_start=idx,
            line_end=end_idx,
            source="star",
        )

    return None


def extract_percent_coords_geometry(spans: Sequence[ORCABlockSpan]) -> ORCAGeometrySection | None:
    # Use the same outer block and nested ends as the keyword parser, including
    # the fields on the %coords line itself.
    for span in spans:
        if span.block.name != "coords":
            continue
        options: dict[str, str] = {}
        coordinate_lines: list[str] = []
        nested = ""
        for line in span.block.lines:
            code = strip_orca_inline_comment(line.text).strip()
            if not code:
                continue
            if code.lower() == "end":
                nested = ""
                continue
            if nested == "pardef":
                continue
            if nested == "coords":
                coordinate_lines.append(line.text)
                continue
            if is_coords_open_line(code):
                tokens = code.split(maxsplit=1)
                nested = tokens[0].lower()
                if nested == "coords" and len(tokens) > 1:
                    coordinate_lines.append(tokens[1])
                continue
            fields = code.replace("=", " ").replace(";", " ").split()
            for i, token in enumerate(fields):
                key = token.lower()
                if key in {"ctyp", "charge", "mult", "units"}:
                    if i + 1 >= len(fields):
                        raise ValueError(f"Missing ORCA %coords {key} value")
                    options[key] = _clean_quoted_token(fields[i + 1])

        if nested or not span.closed:
            raise ValueError("Unterminated ORCA %coords block")
        ctype = _normalize_ctype(options.get("ctyp"))
        if ctype in EXTERNAL_TYPES:
            raise ValueError("ORCA external coordinates require a star geometry header")
        return ORCAGeometrySection(
            ctype=ctype,
            charge=_geometry_integer(options.get("charge", "0"), "charge"),
            multiplicity=_geometry_integer(options.get("mult", "1"), "multiplicity"),
            units=options.get("units"),
            external_path=None,
            coordinate_lines=coordinate_lines,
            line_start=span.line_start,
            line_end=span.line_end,
            source="percent_coords",
        )
    return None


def simple_coordinate_unit(keywords: str) -> str | None:
    """Find the last coordinate unit in comment-free ORCA simple input."""
    for token in reversed(keywords.lower().split()):
        if token in {"bohrs", "angs"}:
            return token
    return None


def is_bohr_unit(unit_hint: str | None) -> bool:
    if unit_hint is None:
        return False
    normalized = unit_hint.strip().strip('"').strip("'").lower()
    return normalized in {
        "bohr",
        "bohrs",
        "a0",
        "au",
        "atomic",
        "atomicunit",
        "atomicunits",
    }


def _convert_length_to_angstrom(value: float, unit_hint: str | None) -> float:
    if is_bohr_unit(unit_hint):
        return value * BOHR_IN_ANGSTROM
    return value


def _parse_cartesian_coordinate_lines(
    lines: Sequence[str], parameters: Mapping[str, float], unit_hint: str | None
) -> tuple[list[ORCAGeometryAtom], list[dict[str, float]], dict[int, dict[str, str]]]:
    atoms: list[ORCAGeometryAtom] = []
    point_charges: list[dict[str, float]] = []
    charge_expressions: dict[int, dict[str, str]] = {}

    for raw_line in lines:
        parse_line = strip_orca_inline_comment(raw_line).strip()
        if not parse_line:
            continue
        tokens = _coordinate_tokens(parse_line)
        if tokens[0] == "...":
            # Some manual examples contain a placeholder instead of a molecule.
            continue
        if tokens[0].upper() == "Q":
            if len(tokens) != 5:
                raise ValueError("ORCA point charge requires one charge and three coordinates")
            (charge, x, y, z), expressions = _resolve_coordinates(
                ("charge", "x", "y", "z"), tokens[1:5], parameters
            )
            if expressions:
                charge_expressions[len(point_charges)] = expressions
            point_charges.append(
                {
                    "charge": charge,
                    "x": _convert_length_to_angstrom(x, unit_hint),
                    "y": _convert_length_to_angstrom(y, unit_hint),
                    "z": _convert_length_to_angstrom(z, unit_hint),
                }
            )
            continue

        symbol, fragment_id, is_ghost, is_dummy = _parse_symbol_token(tokens[0])
        if symbol is None:
            raise ValueError(f"Invalid ORCA atom label {tokens[0]!r}")
        freeze_marker = any("$" in token for token in tokens[1:])
        fields = [token.removeprefix("$") for token in tokens[1:] if token != "$"]
        if len(fields) < 3:
            raise ValueError(f"Incomplete ORCA Cartesian coordinates for {symbol}")
        coord_triplet, expressions = _resolve_coordinates(("x", "y", "z"), fields[:3], parameters)
        tails = fields[3:]
        atomic_number = 0 if is_dummy else pt.GetAtomicNumber(symbol)
        attributes, basis_overrides = _parse_atom_options(tails)
        atom_basis_set = next(
            (
                override.basis_set
                for override in basis_overrides
                if override.kind == "newgto" and override.basis_set is not None
            ),
            None,
        )
        atom_auxiliary_basis_set = next(
            (
                override.basis_set
                for override in basis_overrides
                if override.kind == "newauxgto" and override.basis_set is not None
            ),
            None,
        )

        atoms.append(
            ORCAGeometryAtom(
                symbol=symbol,
                atomic_number=atomic_number or None,
                x=_convert_length_to_angstrom(coord_triplet[0], unit_hint),
                y=_convert_length_to_angstrom(coord_triplet[1], unit_hint),
                z=_convert_length_to_angstrom(coord_triplet[2], unit_hint),
                is_dummy=is_dummy,
                is_ghost=is_ghost,
                fragment_id=fragment_id,
                frozen=freeze_marker,
                coordinate_expressions=expressions,
                isotope=attributes.get("M"),
                nuclear_charge=attributes.get("Z"),
                basis_set=atom_basis_set,
                auxiliary_basis_set=atom_auxiliary_basis_set,
                basis_overrides=basis_overrides,
            )
        )

    return atoms, point_charges, charge_expressions


def _parse_internal_coordinate_lines(
    lines: Sequence[str], parameters: Mapping[str, float], unit_hint: str | None, *, gzmt: bool
) -> tuple[list[ORCAGeometryAtom], InternalCoords]:
    """Normalize the two ORCA layouts to zero-based distance, angle and dihedral references."""
    atoms: list[ORCAGeometryAtom] = []
    internal_atoms: list[AtomInInternalCoords] = []
    for raw_line in lines:
        parse_line = strip_orca_inline_comment(raw_line).strip()
        if not parse_line:
            continue
        tokens = _coordinate_tokens(parse_line)
        symbol, fragment_id, is_ghost, is_dummy = _parse_symbol_token(tokens[0])
        if symbol is None:
            raise ValueError(f"Invalid ORCA atom label {tokens[0]!r}")
        atomic_number = 0 if is_dummy else pt.GetAtomicNumber(symbol)
        count = min(len(atoms), 3)
        if gzmt:
            if len(tokens) != 1 + 2 * count:
                raise ValueError(f"Invalid ORCA gzmt row for atom {len(atoms) + 1}")
            ref_tokens = tokens[1::2]
            value_tokens = tokens[2::2] + ["0"] * (3 - count)
        else:
            if len(tokens) != 7:
                raise ValueError(
                    f"Expected three references and three values for ORCA atom {len(atoms) + 1}"
                )
            ref_tokens = tokens[1 : 1 + count]
            value_tokens = tokens[4:]
        references: list[int] = []
        for token in ref_tokens:
            index = parse_orca_int(token)
            if index is None or not 1 <= index <= len(atoms) or index - 1 in references:
                raise ValueError(
                    f"Invalid ORCA internal coordinate reference {token!r} on atom {len(atoms) + 1}"
                )
            references.append(index - 1)
        references.extend([0] * (3 - count))
        values, expressions = _resolve_coordinates(
            ("distance", "angle", "dihedral"), value_tokens, parameters
        )
        distance, angle, dihedral = values
        if count and distance <= 0:
            raise ValueError("ORCA internal coordinate distance must be positive")
        if count >= 2 and not 0 <= angle <= 180:
            raise ValueError("ORCA internal coordinate angle must be between 0 and 180 degrees")
        atom_internal = AtomInInternalCoords(
            symbol=symbol,
            distance_to_index=references[0],
            angle_to_index=references[1],
            dihedral_to_index=references[2],
            distance=_convert_length_to_angstrom(distance, unit_hint) * atom_ureg.angstrom,
            angle=angle * atom_ureg.degree,
            dihedral=dihedral * atom_ureg.degree,
            is_dummy=is_dummy,
            is_ghost=is_ghost,
        )
        internal_atoms.append(atom_internal)
        atoms.append(
            ORCAGeometryAtom(
                symbol=symbol,
                atomic_number=atomic_number or None,
                is_dummy=is_dummy,
                is_ghost=is_ghost,
                fragment_id=fragment_id,
                internal_coord=atom_internal,
                coordinate_expressions=expressions,
            )
        )
    return atoms, InternalCoords(items=internal_atoms)


def geometry_from_section(
    section: ORCAGeometrySection | None, blocks: Sequence[ORCABlock], *, keywords: str = ""
) -> ORCAGeometry | None:
    if section is None:
        return None
    if section.ctype not in EXTERNAL_TYPES and not any(
        strip_orca_inline_comment(line).strip() for line in section.coordinate_lines
    ):
        raise ValueError("Empty ORCA coordinate section")
    units = section.units or simple_coordinate_unit(keywords)
    if (
        units
        and not is_bohr_unit(units)
        and _clean_quoted_token(units).lower() not in {"ang", "angs", "angstrom", "angstroms"}
    ):
        raise ValueError(f"Invalid ORCA coordinate units {units!r}")
    atoms: list[ORCAGeometryAtom] = []
    point_charges: list[dict[str, float]] = []
    charge_expressions: dict[int, dict[str, str]] = {}
    internal_coords: InternalCoords | None = None
    coordinate_parameters = parse_parameter_blocks(blocks)
    parameter_values = coordinate_parameters.as_value_map()
    if section.ctype in CARTESIAN_TYPES and section.coordinate_lines:
        atoms, point_charges, charge_expressions = _parse_cartesian_coordinate_lines(
            section.coordinate_lines, parameter_values, units
        )
    elif section.ctype in INTERNAL_TYPES and section.coordinate_lines:
        atoms, internal_coords = _parse_internal_coordinate_lines(
            section.coordinate_lines, parameter_values, units, gzmt=section.ctype == "gzmt"
        )
    return ORCAGeometry(
        ctype=section.ctype,
        charge=section.charge,
        multiplicity=section.multiplicity,
        units=units,
        external_path=section.external_path,
        items=atoms,
        internal_coords=internal_coords,
        coordinate_parameters=coordinate_parameters if len(coordinate_parameters) > 0 else None,
        point_charges=point_charges,
        point_charge_expressions=charge_expressions,
        source=section.source,
    )
