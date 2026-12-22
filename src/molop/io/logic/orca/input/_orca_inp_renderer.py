from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any, cast

import numpy as np
from rdkit import Chem

from molop.io.codec_exceptions import MissingExportData
from molop.io.logic.orca.common import (
    ORCABlock,
    ORCABlockLine,
    ORCAGeometry,
    ORCAGeometryAtom,
)
from molop.io.logic.orca.input._orca_inp_tokens import INTERNAL_TYPES, strip_orca_inline_comment
from molop.io.logic.orca.input.frame_parsers._orca_inp_blocks import (
    extract_block_spans,
)
from molop.io.logic.orca.input.frame_parsers._orca_inp_geometry import (
    BOHR_IN_ANGSTROM,
    is_bohr_unit,
    simple_coordinate_unit,
)
from molop.io.logic.orca.input.frame_parsers._orca_inp_resources import (
    pal_process_count_token,
    remove_pal_keywords,
)
from molop.unit import atom_ureg


_SINGLE_LINE_DIRECTIVES = {"base", "id", "maxcore", "moinp", "pointcharges"}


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
    if not isinstance(atoms, list) or not atoms or coords is None:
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


def adapt_orca_writer_payload(
    data: Mapping[str, Any], *, geometry_edits: Mapping[str, Any] | None = None
) -> dict[str, Any]:
    payload = dict(data)
    geometry = build_orca_geometry_from_frame_payload(payload)
    if geometry is not None:
        if geometry_edits and payload.get("geometry") is not None:
            if geometry is payload["geometry"]:
                geometry = geometry.model_copy(deep=True)
            geometry.charge = geometry_edits.get("charge", geometry.charge)
            geometry.multiplicity = geometry_edits.get("multiplicity", geometry.multiplicity)
            atoms = geometry.real_atoms()
            if "atoms" in geometry_edits and geometry_edits["atoms"] != [
                atom.atomic_number for atom in atoms
            ]:
                raise ValueError("Edited atom identities require updated ORCA geometry")
            if "coords" in geometry_edits:
                coords = geometry_edits["coords"].m_as("angstrom")
                if coords.shape != (len(atoms), 3) or not np.isfinite(coords).all():
                    raise ValueError(
                        "Edited coordinates must contain three finite values per ORCA atom"
                    )
                if geometry.ctype in INTERNAL_TYPES:
                    if len(atoms) != len(geometry) or any(
                        atom.coordinate_expressions for atom in atoms
                    ):
                        raise ValueError(
                            "Edited Cartesian coordinates cannot replace ORCA internal references to special centers or parameters"
                        )
                    geometry.ctype = "xyz"
                    geometry.internal_coords = None
                for atom, row in zip(atoms, coords, strict=True):
                    for axis, value in zip(("x", "y", "z"), row, strict=True):
                        if axis in atom.coordinate_expressions and not np.isclose(
                            getattr(atom, axis), value, rtol=1e-12, atol=1e-12
                        ):
                            raise ValueError(
                                "Edit the ORCA parameter instead of overriding a bound coordinate"
                            )
                    atom.x, atom.y, atom.z = map(float, row)
        payload["geometry"] = geometry

    # Keywords from another program are not valid ORCA input keywords. Cross-format
    # callers must provide them explicitly to the renderer.
    qm_software = str(payload.get("qm_software", "")).strip().lower()
    if qm_software != "orca":
        # Common QM validation reprojects raw_keywords from this container
        # onto the compatibility field during construction of the writer frame.
        payload.pop("model_chemistry", None)
        payload["keywords"] = ""
        payload["comment_lines"] = []
        payload["keyword_lines"] = []
        payload["blocks"] = []
        payload["trailing_lines"] = []
    elif not payload.get("blocks") and isinstance(raw := payload.get("resources_raw"), str):
        # Output frames retain the echoed blocks as text.
        payload["blocks"] = [
            span.block
            for span in extract_block_spans(raw)
            if span.block.name.lower() in {"pal", "maxcore"}
        ]
    return payload


def render_orca_input_frame(
    *,
    fallback_keywords: str,
    fallback_keyword_lines: Sequence[Any],
    fallback_blocks: Sequence[ORCABlock],
    fallback_comments: Sequence[Any],
    fallback_trailing_lines: Sequence[str],
    geometry: ORCAGeometry | None,
    keywords: str | Sequence[str] | None = None,
    nprocs: int | None = None,
    maxcore: int | None = None,
    blocks: str | Mapping[str, Any] | Sequence[ORCABlock] | None = None,
    charge: int | None = None,
    multiplicity: int | None = None,
    coordinate_decimal_places: int = 10,
) -> str:
    keyword_lines = _resolve_keyword_lines(keywords, fallback_keywords, fallback_keyword_lines)
    if geometry is None:
        raise MissingExportData("ORCA input rendering requires molecular geometry.", "coords")
    for key, value in (("nprocs", nprocs), ("maxcore", maxcore), ("multiplicity", multiplicity)):
        if value is not None:
            _validate_integer(key, value, positive=True)
    if charge is not None:
        _validate_integer("charge", charge)
    _validate_integer("coordinate_decimal_places", coordinate_decimal_places)
    if not 0 <= coordinate_decimal_places <= 18:
        raise ValueError("coordinate_decimal_places must be between 0 and 18.")

    resolved_blocks = [
        block
        for block in _merge_blocks(list(fallback_blocks), blocks)
        if block.name.lower() != "coords"
    ]
    if (
        not keyword_lines
        and not (keywords is None and fallback_blocks)
        and not any(block.name.lower() == "compound" for block in resolved_blocks)
    ):
        raise MissingExportData(
            "ORCA input rendering requires at least one keyword line.",
            "keywords",
            hint="Pass method and basis_set, or keywords with the desired ORCA settings.",
        )
    if nprocs is not None or pal_process_count_token(resolved_blocks) is not None:
        keyword_lines = [clean for line in keyword_lines if (clean := remove_pal_keywords(line))]
    if nprocs is not None:
        resolved_blocks = [block for block in resolved_blocks if block.name.lower() != "pal"]
    if maxcore is not None:
        resolved_blocks = [block for block in resolved_blocks if block.name.lower() != "maxcore"]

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
        if keywords is not None and units is not None:
            raise ValueError("Cannot change ORCA length units with parameter-bound coordinates")
        units = "bohrs" if is_bohr_unit(geometry.units) else "angs"
        keyword_lines.append(units.capitalize())
    parts: list[str] = []
    parts.extend(f"# {line.text}" if line.text.strip() else "#" for line in fallback_comments)
    parts.extend(f"! {line}" for line in keyword_lines)
    if nprocs is not None:
        parts.append(f"%pal\n  nprocs {nprocs}\nend")
    if maxcore is not None:
        parts.append(f"%maxcore {maxcore}")
    if geometry.coordinate_parameters and not any(
        block.name.lower() == "paras" for block in resolved_blocks
    ):
        # A %coords pardef subblock must survive conversion to a star geometry.
        definitions = [
            f"  {param.name} {'' if param.raw_value.startswith('[') else '= '}{param.raw_value}"
            for param in geometry.coordinate_parameters
        ]
        parts.append("\n".join(["%paras", *definitions, "end"]))
    parts.extend(
        _render_block(block) for block in resolved_blocks if block.name.lower() != "compound"
    )
    parts.append(
        _render_geometry(
            geometry,
            charge=charge,
            multiplicity=multiplicity,
            decimal_places=coordinate_decimal_places,
            length_scale=1 / BOHR_IN_ANGSTROM if units == "bohrs" else 1.0,
        )
    )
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
    return [
        block if isinstance(block, ORCABlock) else ORCABlock.model_validate(block)
        for block in value
    ]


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


def _render_block(block: ORCABlock) -> str:
    if block.raw_text.strip():
        return block.raw_text.strip("\r\n")
    body = "\n".join(line.text.rstrip("\r\n") for line in block.lines)
    name = block.name.lower()
    if name in _SINGLE_LINE_DIRECTIVES:
        if not body.strip() or len(body.splitlines()) != 1:
            raise ValueError(f"%{block.name} requires a single value")
        if name == "maxcore":
            _validate_resource_token(name, strip_orca_inline_comment(body).strip())
        return f"%{block.name} {body.strip()}"
    if name == "pal" and (count := pal_process_count_token([block])) is not None:
        _validate_resource_token("nprocs", count)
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


def _render_internal_geometry(
    geometry: ORCAGeometry, decimal_places: int, length_scale: float
) -> list[str]:
    if not geometry.internal_coords or len(geometry.internal_coords) != len(geometry):
        raise ValueError("Incomplete ORCA internal coordinates")
    lines: list[str] = []
    for i, (atom, row) in enumerate(zip(geometry, geometry.internal_coords, strict=True)):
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


def _render_geometry(
    geometry: ORCAGeometry,
    *,
    charge: int | None,
    multiplicity: int | None,
    decimal_places: int,
    length_scale: float,
) -> str:
    final_charge = geometry.charge if charge is None else charge
    final_multiplicity = geometry.multiplicity if multiplicity is None else multiplicity
    if final_multiplicity <= 0:
        raise ValueError("multiplicity must be greater than zero.")

    if geometry.ctype in {"xyzfile", "gzmtfile", "pdbfile"}:
        if not geometry.external_path:
            if geometry.ctype == "xyzfile":
                return f"* xyzfile {final_charge} {final_multiplicity}"
            raise ValueError(f"{geometry.ctype} geometry requires external_path.")
        path = geometry.external_path
        if "#" in path or any(char.isspace() for char in path):
            quote = "'" if '"' in path else '"'
            path = f"{quote}{path}{quote}"
        return f"* {geometry.ctype} {final_charge} {final_multiplicity} {path}"
    if geometry.ctype in INTERNAL_TYPES:
        header = f"* {geometry.ctype} {final_charge} {final_multiplicity}"
        return "\n".join(
            [header, *_render_internal_geometry(geometry, decimal_places, length_scale), "*"]
        )

    coordinate_lines: list[str] = []
    width = decimal_places + 6
    for atom in geometry:
        if atom.x is None or atom.y is None or atom.z is None:
            raise ValueError(f"ORCA Cartesian atom {atom.symbol!r} has incomplete coordinates.")
        symbol = _atom_label(atom)
        prefix = "$" if atom.frozen else ""
        values = [atom.x, atom.y, atom.z]
        if not np.isfinite(values).all():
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
        if atom.basis_overrides:
            override_tokens = [
                " ".join([override.kind, *override.tokens]) for override in atom.basis_overrides
            ]
            line = f"{line} {' '.join(override_tokens)}"
        coordinate_lines.append(line)
    for index, point_charge in enumerate(geometry.point_charges):
        expressions = geometry.point_charge_expressions.get(index, {})
        if not all(np.isfinite(point_charge[key]) for key in ("charge", "x", "y", "z")):
            raise ValueError("ORCA point charges and positions must be finite")
        charge_text = expressions.get("charge", str(point_charge["charge"]))
        fields = [
            expressions.get(axis, f"{point_charge[axis] * length_scale:{width}.{decimal_places}f}")
            for axis in ("x", "y", "z")
        ]
        coordinate_lines.append(f"Q  {charge_text} " + " ".join(fields))

    header = f"* xyz {final_charge} {final_multiplicity}"
    body = "\n".join(coordinate_lines)
    return f"{header}\n{body}\n*" if body else f"{header}\n*"


__all__ = [
    "adapt_orca_writer_payload",
    "build_orca_geometry_from_frame_payload",
    "render_orca_input_frame",
]
