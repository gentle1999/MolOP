"""Render ORCA geometry and block fragments for the input writer."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from math import isfinite
from typing import Any, cast

import numpy as np
from rdkit import Chem

from molop.io.base_models.DataClasses import CoordinateParameter
from molop.io.codec_types import WriterPlan
from molop.io.logic.orca.common import (
    ORCABlock,
    ORCABlockLine,
    ORCAGeometry,
    ORCAGeometryAtom,
)
from molop.io.logic.orca.input._orca_inp_tokens import (
    EXTERNAL_TYPES,
    INTERNAL_TYPES,
    strip_orca_inline_comment,
)
from molop.io.logic.orca.input._source import input_keywords as input_keywords
from molop.io.logic.orca.input.frame_models.ORCAInpFileFrame import ORCAInpFileFrameMixin
from molop.io.logic.orca.input.frame_parsers._orca_inp_blocks import (
    extract_block_spans,
)
from molop.io.logic.orca.input.frame_parsers._orca_inp_geometry import (
    BOHR_IN_ANGSTROM,
    is_bohr_unit,
    parse_parameter_blocks,
    simple_coordinate_unit,
)
from molop.io.logic.orca.input.frame_parsers._orca_inp_resources import (
    pal_process_count_token,
    remove_pal_keywords,
)
from molop.io.logic.qm.render_geometry import position_values
from molop.unit import atom_ureg
from molop.utils.arrays import all_finite
from molop.utils.types import PintArrayNx3


_SINGLE_LINE_DIRECTIVES = {"base", "id", "maxcore", "moinp", "pointcharges"}


# Compatibility entry points use the same checks as frame exports.
adapt_orca_writer_payload = ORCAInpFileFrameMixin.adapt_writer_payload
prepare_orca = ORCAInpFileFrameMixin._prepare_export
prepare_orca_input_frame = ORCAInpFileFrameMixin._prepare_input


def _validate_integer(name: str, value: Any, *, positive: bool = False) -> None:
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)):
        raise ValueError(f"{name} must be an integer.")
    if positive and value <= 0:
        raise ValueError(f"{name} must be greater than zero.")


def build_orca_geometry_from_frame_payload(
    payload: Mapping[str, Any],
) -> ORCAGeometry | None:
    geometry = payload.get("geometry")
    if isinstance(geometry, ORCAGeometry):
        return geometry
    if isinstance(geometry, Mapping):
        return ORCAGeometry.model_validate(geometry)

    atoms = payload.get("atoms")
    coords = payload.get("coords")
    if not isinstance(atoms, (list, tuple)) or not atoms or coords is None:
        return None

    if hasattr(coords, "to"):
        coord_values = np.asarray(cast(Any, coords).to(atom_ureg.angstrom).magnitude)
    elif hasattr(coords, "magnitude"):
        coord_values = np.asarray(cast(Any, coords).magnitude)
    else:
        coord_values = np.asarray(coords)
    if coord_values.shape != (len(atoms), 3):
        return None

    periodic_table = Chem.GetPeriodicTable()
    geometry_atoms: list[ORCAGeometryAtom] = []
    for atom, (x, y, z) in zip(atoms, coord_values, strict=True):
        if isinstance(atom, str):
            symbol = atom
            atomic_number = periodic_table.GetAtomicNumber(symbol)
        else:
            atomic_number = int(atom)
            symbol = periodic_table.GetElementSymbol(atomic_number)
        if atomic_number == 0:
            raise ValueError("Replace wildcard atoms before generating ORCA input")
        geometry_atoms.append(
            ORCAGeometryAtom(
                symbol=symbol,
                atomic_number=atomic_number,
                x=float(x),
                y=float(y),
                z=float(z),
            )
        )

    return ORCAGeometry(
        items=geometry_atoms,
        charge=int(payload.get("charge", 0) or 0),
        multiplicity=int(payload.get("multiplicity", 1) or 1),
        source="unknown",
    )


def geometry_payload(
    data: Mapping[str, Any],
    *,
    geometry_edits: Mapping[str, Any] | None = None,
    defer_render: bool = False,
) -> dict[str, Any]:
    payload = dict(data)
    # For a plain Cartesian frame keep the dense array through preflight.
    # Native atom records are needed only when a geometry was actually supplied.
    geometry = (
        None
        if defer_render and payload.get("geometry") is None
        else build_orca_geometry_from_frame_payload(payload)
    )
    if geometry is not None:
        if geometry_edits and payload.get("geometry") is not None:
            if geometry is payload["geometry"]:
                geometry = geometry.model_copy(deep=not defer_render and "coords" in geometry_edits)
            geometry.charge = geometry_edits.get("charge", geometry.charge)
            geometry.multiplicity = geometry_edits.get("multiplicity", geometry.multiplicity)
            if "atoms" in geometry_edits and geometry_edits["atoms"] != [
                atom.atomic_number for atom in geometry.iter_real_atoms()
            ]:
                raise ValueError("Edited atom identities require updated ORCA geometry")
            if "coords" in geometry_edits:
                coords = geometry_edits["coords"]
                count = sum(1 for _ in geometry.iter_real_atoms())
                if coords.shape != (count, 3) or not (defer_render or all_finite(coords.m)):
                    raise ValueError(
                        "Edited coordinates must contain three finite values per ORCA atom"
                    )
                if geometry.ctype in INTERNAL_TYPES:
                    if count != len(geometry) or any(
                        atom.coordinate_expressions for atom in geometry
                    ):
                        raise ValueError(
                            "Edited Cartesian coordinates cannot replace ORCA internal references to special centers or parameters"
                        )
                    geometry.ctype = "xyz"
                    geometry.internal_coords = None
                for index, atom in enumerate(geometry.iter_real_atoms()):
                    if defer_render and not atom.coordinate_expressions:
                        continue
                    row = coords[index].m_as("angstrom")
                    for axis, value in zip(("x", "y", "z"), row, strict=True):
                        if axis in atom.coordinate_expressions and not np.isclose(
                            getattr(atom, axis), value, rtol=1e-12, atol=1e-12
                        ):
                            raise ValueError(
                                "Edit the ORCA parameter instead of overriding a bound coordinate"
                            )
                    if not defer_render:
                        atom.x, atom.y, atom.z = map(float, row)
        payload["geometry"] = geometry
        if defer_render and not (geometry_edits and "coords" in geometry_edits):
            # The native block is authoritative. A second, possibly stale
            # projection must not overwrite its atoms or expressions.
            payload.pop("atoms", None)
            payload.pop("coords", None)
    return payload


def resource_blocks(raw: str) -> list[ORCABlock]:
    """Extract only process and memory directives from an echoed request."""
    return [
        span.block
        for span in extract_block_spans(raw)
        if span.block.name.lower() in {"pal", "maxcore"}
    ]


def process_keywords(
    lines: list[str], blocks: Sequence[ORCABlock], *, replacing: bool
) -> list[str]:
    """Keep simple PALn tokens only when no explicit count takes precedence."""
    if not replacing and pal_process_count_token(blocks) is None:
        return lines
    return [clean for line in lines if (clean := remove_pal_keywords(line))]


def length_unit_keyword(geometry: ORCAGeometry) -> str:
    return "Bohrs" if is_bohr_unit(geometry.units) else "Angs"


def coordinate_scale(geometry: ORCAGeometry, keyword_lines: list[str], *, explicit: bool) -> float:
    """Keep the native unit keyword for bound expressions and scale literal values."""
    units = simple_coordinate_unit(strip_orca_inline_comment("\n".join(keyword_lines)))
    # Literal coordinates can be rescaled. Expressions still refer to the
    # original parameter definitions, so keep their length unit explicit.
    bound_lengths = any(
        {"x", "y", "z", "distance"}.intersection(atom.coordinate_expressions) for atom in geometry
    ) or any(
        {"x", "y", "z"}.intersection(fields)
        for fields in geometry.point_charge_expressions.values()
    )
    if bound_lengths and is_bohr_unit(geometry.units) != is_bohr_unit(units):
        if explicit and units is not None:
            raise ValueError("Cannot change ORCA length units with parameter-bound coordinates")
        keyword_lines.append(length_unit_keyword(geometry))
        units = keyword_lines[-1].lower()
    return 1 / BOHR_IN_ANGSTROM if units == "bohrs" else 1.0


def coordinate_parameters(
    geometry: ORCAGeometry, resolved_blocks: list[ORCABlock]
) -> tuple[Sequence[CoordinateParameter], list[ORCABlock]]:
    """Preserve named definitions when replacing a %coords block with star syntax."""
    parameters = list(geometry.coordinate_parameters or ())
    paras = [block for block in resolved_blocks if block.name.lower() == "paras"]
    if parameters and paras and geometry.source == "percent_coords":
        # %coords pardef may extend an existing %paras block. Keep the original
        # dependency order and let explicit %paras overrides replace named entries.
        current = {p.name: p for p in parse_parameter_blocks(paras)}
        if any(p.name not in current for p in parameters):
            parameters = [current.pop(p.name, p) for p in parameters]
            parameters.extend(current.values())
            resolved_blocks = [block for block in resolved_blocks if block.name.lower() != "paras"]
            paras = []
    return (() if paras else parameters), resolved_blocks


def render_orca_input_frame(**kwargs: Any) -> str:
    return prepare_orca_input_frame(**kwargs).render()


def render_sections(
    *,
    fallback_comments: Sequence[Any],
    keyword_lines: Sequence[str],
    nprocs: int | None,
    maxcore: int | None,
    parameters: Sequence[CoordinateParameter],
    resolved_blocks: Sequence[ORCABlock],
    coordinates: WriterPlan[str],
    fallback_trailing_lines: Sequence[str],
) -> str:
    parts: list[str] = []
    parts.extend(f"# {line.text}" if line.text.strip() else "#" for line in fallback_comments)
    parts.extend(f"! {line}" for line in keyword_lines)
    if nprocs is not None:
        parts.append(f"%pal\n  nprocs {nprocs}\nend")
    if maxcore is not None:
        parts.append(f"%maxcore {maxcore}")
    if parameters:
        definitions = [
            f"  {param.name} {'' if param.raw_value.startswith('[') else '= '}{param.raw_value}"
            for param in parameters
        ]
        parts.append("\n".join(["%paras", *definitions, "end"]))
    parts.extend(
        _render_block(block) for block in resolved_blocks if block.name.lower() != "compound"
    )
    parts.append(coordinates.render())
    parts.extend(
        _render_block(block) for block in resolved_blocks if block.name.lower() == "compound"
    )
    parts.extend(line.rstrip("\r\n") for line in fallback_trailing_lines if line.strip())
    return "\n\n".join(part for part in parts if part.strip())


def _resolve_keyword_lines(
    keywords: str | Sequence[str] | None,
    fallback_keywords: str,
    fallback_keyword_lines: Sequence[Any],
) -> list[str]:
    if keywords is None:
        lines = [str(line.text) for line in fallback_keyword_lines if line.text.strip()]
        if not lines:
            lines = fallback_keywords.splitlines()
    elif isinstance(keywords, str):
        lines = keywords.splitlines()
    else:
        lines = list(keywords)
    return [text for line in lines if (text := line.strip().removeprefix("!").strip())]


def _merge_blocks(
    fallback_blocks: list[ORCABlock],
    overrides: str | Mapping[str, Any] | Sequence[ORCABlock] | None,
) -> list[ORCABlock]:
    if overrides is None:
        return fallback_blocks
    override_blocks = _coerce_blocks(overrides)
    override_names = {block.name.lower() for block in override_blocks}
    return [
        block for block in fallback_blocks if block.name.lower() not in override_names
    ] + override_blocks


def _coerce_blocks(
    value: str | Mapping[str, Any] | Sequence[ORCABlock],
) -> list[ORCABlock]:
    if isinstance(value, str):
        spans = extract_block_spans(value)
        if not spans and value.strip():
            raise ValueError("blocks must contain one or more valid ORCA % blocks.")
        return [span.block for span in spans]
    if isinstance(value, Mapping):
        return [_block_from_value(str(name), body) for name, body in value.items()]
    return [ORCABlock.model_validate(block) for block in value]


def _block_from_value(name: str, body: Any) -> ORCABlock:
    name = name.strip().removeprefix("%").strip()
    if not name or any(char.isspace() for char in name):
        raise ValueError("ORCA block names must be non-empty single tokens")
    if isinstance(body, Mapping):
        lines = [
            ORCABlockLine(text=f"  {key} {_render_scalar(value)}") for key, value in body.items()
        ]
    elif isinstance(body, str):
        lines = [ORCABlockLine(text=line) for line in body.splitlines() if line.strip()]
    elif isinstance(body, Sequence):
        lines = [ORCABlockLine(text=str(line)) for line in body]
    else:
        lines = [ORCABlockLine(text=str(body))]
    return ORCABlock(name=name, lines=lines)


def _render_scalar(value: Any) -> str:
    if isinstance(value, bool):
        return str(value).lower()
    return str(value)


def _check_block(block: ORCABlock) -> None:
    if block.raw_text.strip():
        return
    name = block.name.lower()
    if name in _SINGLE_LINE_DIRECTIVES:
        body = "\n".join(line.text.rstrip("\r\n") for line in block.lines)
        if not body.strip() or len(body.splitlines()) != 1:
            raise ValueError(f"%{block.name} requires a single value")
        if name == "maxcore":
            _validate_resource_token(name, strip_orca_inline_comment(body).strip())
    if name == "pal" and (count := pal_process_count_token([block])) is not None:
        _validate_resource_token("nprocs", count)


def _render_block(block: ORCABlock) -> str:
    if block.raw_text.strip():
        return block.raw_text.strip("\r\n")
    body = "\n".join(line.text.rstrip("\r\n") for line in block.lines)
    if block.name.lower() in _SINGLE_LINE_DIRECTIVES:
        return f"%{block.name} {body.strip()}"
    if not body:
        return f"%{block.name}"
    return f"%{block.name}\n{body}\nend"


def _validate_resource_token(name: str, token: str) -> None:
    value = token.removeprefix("=").strip().removesuffix(";")
    if not value.isdecimal() or int(value) == 0:
        raise ValueError(f"{name} must be a positive integer.")


def _atom_label(atom: ORCAGeometryAtom) -> str:
    symbol = atom.symbol + (":" if atom.is_ghost else "")
    return symbol if atom.fragment_id is None else f"{symbol}({atom.fragment_id})"


def _prepare_internal_geometry(
    geometry: ORCAGeometry, decimal_places: int, length_scale: float
) -> WriterPlan[list[str]]:
    if not geometry.internal_coords or len(geometry.internal_coords) != len(geometry):
        raise ValueError("Incomplete ORCA internal coordinates")
    internal = geometry.internal_coords
    for i, (atom, row) in enumerate(zip(geometry, geometry.internal_coords, strict=True)):
        row._validate_row(i)
        values = (
            row.distance.m_as("angstrom") * length_scale,
            row.angle.m_as("degree"),
            row.dihedral.m_as("degree"),
        )
        if not np.isfinite(values).all():
            raise ValueError("ORCA internal coordinates must be finite")
        if (
            i
            and "distance" not in atom.coordinate_expressions
            and round(float(values[0]), decimal_places) <= 0
        ):
            raise ValueError("ORCA internal coordinate distance would round to zero")

    def render() -> list[str]:
        lines: list[str] = []
        for i, (atom, row) in enumerate(zip(geometry, internal, strict=True)):
            refs = (row.distance_to_index, row.angle_to_index, row.dihedral_to_index)
            values = (
                row.distance.m_as("angstrom") * length_scale,
                row.angle.m_as("degree"),
                row.dihedral.m_as("degree"),
            )
            indices = [str(ref + 1) if j < i else "0" for j, ref in enumerate(refs)]
            numbers = [
                atom.coordinate_expressions.get(name, f"{value:.{decimal_places}f}")
                for name, value in zip(("distance", "angle", "dihedral"), values, strict=True)
            ]
            fields = (
                [item for pair in zip(indices[:i], numbers[:i], strict=True) for item in pair]
                if geometry.ctype == "gzmt"
                else indices + numbers
            )
            lines.append(" ".join([_atom_label(atom), *fields]))
        return lines

    return WriterPlan(render)


def _literal_token(value: str, *, quoted: bool = False) -> str:
    if not value.strip() or value.splitlines() != [value]:
        raise ValueError("ORCA paths and basis names require a non-empty single line")
    if quoted or any(char.isspace() or char in "'\"#" for char in value):
        quote = "'" if '"' in value else '"'
        if quote in value:
            raise ValueError("ORCA token cannot contain both quote characters")
        return f"{quote}{value}{quote}"
    return value


def _prepare_geometry(
    geometry: ORCAGeometry,
    *,
    sites: tuple[Sequence[int], PintArrayNx3] | None,
    charge: int | None,
    multiplicity: int | None,
    decimal_places: int,
    length_scale: float,
) -> WriterPlan[str]:
    final_charge = geometry.charge if charge is None else charge
    final_multiplicity = geometry.multiplicity if multiplicity is None else multiplicity
    if final_multiplicity <= 0:
        raise ValueError("multiplicity must be greater than zero.")

    if geometry.ctype in EXTERNAL_TYPES:
        if not geometry.external_path and geometry.ctype != "xyzfile":
            raise ValueError(f"{geometry.ctype} geometry requires external_path.")
        path = " " + _literal_token(geometry.external_path) if geometry.external_path else ""
        return WriterPlan(lambda: f"* {geometry.ctype} {final_charge} {final_multiplicity}{path}")
    if geometry.ctype in INTERNAL_TYPES:
        internal = _prepare_internal_geometry(geometry, decimal_places, length_scale)
        return WriterPlan(
            lambda: "\n".join(
                [f"* {geometry.ctype} {final_charge} {final_multiplicity}", *internal.render(), "*"]
            )
        )

    overrides: dict[int, list[str]] = {}
    for index, atom in enumerate(geometry):
        if sites is None or atom.is_ghost or atom.is_dummy:
            if atom.x is None or atom.y is None or atom.z is None:
                raise ValueError(f"ORCA Cartesian atom {atom.symbol!r} has incomplete coordinates.")
            if not all_finite([atom.x, atom.y, atom.z]):
                raise ValueError("ORCA coordinates must be finite")
        if atom.basis_overrides:
            overrides[index] = [
                f"{override.kind} {_literal_token(override.basis_set, quoted=True)} end"
                if override.basis_set is not None
                else " ".join([override.kind, *(_literal_token(t) for t in override.tokens)])
                for override in atom.basis_overrides
            ]
    for point_charge in geometry.point_charges:
        if not all(np.isfinite(point_charge[key]) for key in ("charge", "x", "y", "z")):
            raise ValueError("ORCA point charges and positions must be finite")
    return WriterPlan(
        lambda: _render_geometry(
            geometry,
            final_charge,
            final_multiplicity,
            decimal_places,
            length_scale,
            overrides,
            sites,
        )
    )


def _render_geometry(
    geometry: ORCAGeometry,
    final_charge: int,
    final_multiplicity: int,
    decimal_places: int,
    length_scale: float,
    overrides: dict[int, list[str]],
    sites: tuple[Sequence[int], PintArrayNx3] | None = None,
) -> str:
    coordinate_lines: list[str] = []
    width = decimal_places + 6
    positions = iter(position_values(sites[1])) if sites is not None else None
    if sites is not None and positions is not None and not len(geometry):
        table = Chem.GetPeriodicTable()
        for number, row in zip(sites[0], positions, strict=True):
            if not all(map(isfinite, row)):
                raise ValueError("ORCA coordinates must be finite")
            xyz = " ".join(f"{float(v) * length_scale:{width}.{decimal_places}f}" for v in row)
            coordinate_lines.append(f"{table.GetElementSymbol(number):<2} {xyz}")
    for index, atom in enumerate(geometry):
        symbol = _atom_label(atom)
        prefix = "$" if atom.frozen else ""
        values = (
            list(map(float, next(positions)))
            if positions is not None and not atom.is_dummy and not atom.is_ghost
            else cast(list[float], [atom.x, atom.y, atom.z])
        )
        if not all(map(isfinite, values)):
            raise ValueError("ORCA coordinates must be finite")
        fields = [
            atom.coordinate_expressions.get(
                axis, f"{value * length_scale:{width}.{decimal_places}f}"
            )
            for axis, value in zip(("x", "y", "z"), values, strict=True)
        ]
        line = f"{symbol:<2} {prefix}" + " ".join(fields)
        if atom.isotope is not None:
            line += f" M={atom.isotope}"
        if atom.nuclear_charge is not None:
            line += f" Z={atom.nuclear_charge}"
        if index in overrides:
            line = f"{line} {' '.join(overrides[index])}"
        coordinate_lines.append(line)
    for index, point_charge in enumerate(geometry.point_charges):
        expressions = geometry.point_charge_expressions.get(index, {})
        charge_text = expressions.get("charge", str(point_charge["charge"]))
        fields = [
            expressions.get(axis, f"{point_charge[axis] * length_scale:{width}.{decimal_places}f}")
            for axis in ("x", "y", "z")
        ]
        coordinate_lines.append(f"Q  {charge_text} " + " ".join(fields))

    header = f"* xyz {final_charge} {final_multiplicity}"
    # Manual examples may explicitly use an ellipsis in place of a molecule.
    body = "\n".join(coordinate_lines) or "..."
    return f"{header}\n{body}\n*"


__all__ = [
    "adapt_orca_writer_payload",
    "build_orca_geometry_from_frame_payload",
    "prepare_orca",
    "prepare_orca_input_frame",
    "render_orca_input_frame",
]
