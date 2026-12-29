"""Associate CP2K position trajectories by evaluation order and energy."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import normalize_parser_line_endings
from molop.io.codec_exceptions import ParseError
from molop.io.codec_types import ParseOptions
from molop.io.logic.coords.frame_parsers._coords_extractors import extract_xyz_frame_payload
from molop.io.logic.coords.parsers._coords_file_extractors import locate_xyz_frames
from molop.io.logic.cp2k.output._shared import energy_value
from molop.io.logic.cp2k.output.frame_parsers._tables import geometry
from molop.io.logic.qm.derivatives import finite_number
from molop.io.logic.qm.numeric import NUMBER
from molop.io.sidecars import SidecarTrace, discoverable, read_sidecar, select_sidecars


_COMMENT = MolOPPattern(
    content_pattern=rf"^\s*i\s*=\s*(?P<index>\d+)\s*,(?:\s*time\s*=\s*{NUMBER}\s*,)?\s*E\s*=\s*(?P<energy>{NUMBER})\s*$"
)
_STEP = MolOPPattern(
    content_pattern=r"^[ \t]*(?:OPTIMIZATION STEP:|MD\| +Step number) +(?P<index>\d+)\b"
)


def attach_trajectory(
    path: str | None,
    project: str | None,
    options: ParseOptions,
    blocks: Sequence[str],
    records: list[dict[str, Any]],
) -> None:
    def discover(log: Path) -> list[Path]:
        if not project or Path(project).name != project:
            return []
        candidate = log.parent / f"{project}-pos-1.xyz"
        return [candidate] if discoverable(candidate) else []

    paths = select_sidecars(path, options.sidecars, discover)
    if not paths:
        return
    if len(paths) != 1 or "-pos-" not in paths[0].name.lower() or paths[0].suffix.lower() != ".xyz":
        raise ParseError("Expected one CP2K -pos-*.xyz position trajectory")
    source = read_sidecar(paths[0], options)
    text = normalize_parser_line_endings(source.parser_text())
    frames = locate_xyz_frames(text)
    # A GEO_OPT trajectory commonly omits the initial evaluation (step 0).
    offset = len(records) - len(frames)
    if offset not in (0, 1):
        raise ParseError("CP2K position trajectory length does not match force evaluations")
    first = geometry(blocks[0], records[0]["count"], structure_only=True, evidence=False)
    atoms = first.get("atoms")
    trace = SidecarTrace(
        provided={"atoms", "coords", "energies"},
        checked={"atoms", "energies"},
        merged={"atoms", "coords"},
    )
    origin = trace.source(paths[0], "cp2k_positions", source, options)
    previous = 0
    step_number = None
    for i, frame in enumerate(frames, offset):
        if text[previous : frame.start_char].strip():
            raise ParseError("Unexpected text in CP2K position trajectory")
        previous = frame.end_char
        xyz = frame.text(text)
        comment = _COMMENT.match(xyz.split("\n", 2)[1])
        if comment is None:
            raise ParseError("Missing CP2K position trajectory step and energy")
        step = int(comment["index"])
        if step_number is not None and step != step_number + 1:
            raise ParseError("Nonconsecutive CP2K position trajectory steps")
        printed_step = _STEP.search(blocks[i])
        if printed_step and int(printed_step["index"]) != step:
            raise ParseError(f"CP2K position trajectory step {step} does not match the log")
        step_number = step
        energy = energy_value(blocks[i])
        if energy is None or abs(energy.m_as("hartree") - finite_number(comment["energy"])) > 1e-8:
            raise ParseError(f"CP2K position trajectory energy mismatch at step {step}")
        data = extract_xyz_frame_payload(xyz)
        if atoms is None:
            atoms = data["atoms"]
        if data["atoms"] != atoms or len(atoms) != (records[i]["count"] or len(atoms)):
            raise ParseError("Inconsistent CP2K trajectory atom order or count")
        printed = (
            first
            if i == 0
            else geometry(blocks[i], records[i]["count"], structure_only=True, evidence=False)
        )
        if printed and (
            printed["atoms"] != atoms
            or not np.allclose(
                data["coords"].m_as("angstrom"),
                printed["coords"].m_as("angstrom"),
                atol=1e-6,
                rtol=0,
            )
        ):
            raise ParseError("Inconsistent CP2K position trajectory and printed geometry")
        if options.only_last_frame and i != len(records) - 1:
            continue
        positions = {
            "atoms": atoms.copy(),
            "coords": data["coords"],
            "sidecar_sources": [origin],
        }
        if options.capture_source_evidence:
            positions.update(
                coordinate_source="sidecar",
                coordinate_provenance=f"CP2K position trajectory step {step}",
            )
        records[i]["trajectory"] = positions
    if text[previous:].strip():
        raise ParseError("Trailing text in CP2K position trajectory")
