"""Render static Psithon sections and reuse a preceding molecule by name."""

from collections.abc import Sequence

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_types import WriterPlan
from molop.io.logic.psi4.input.driver import identifier
from molop.io.logic.psi4.input.frame_models.Psi4InpFileFrame import (
    Declarations,
    Psi4InpFileFrameMixin,
    Psi4Job,
    Psi4Sections,
)
from molop.io.logic.psi4.input.models.Psi4InpFile import Psi4InpFileMixin
from molop.io.logic.qm.render_geometry import prepare_geometry


# Retain the original import paths for callers preparing jobs directly.
prepare_psi4 = Psi4InpFileFrameMixin._prepare_job
prepare_psi4_file = Psi4InpFileMixin._prepare_jobs


__all__ = [
    "Declarations",
    "Psi4Job",
    "Psi4Sections",
    "prepare_geometry",
    "prepare_psi4",
    "prepare_psi4_file",
    "render_sections",
]


_BASIS = MolOPPattern(
    content_pattern=r"(?i)(?:assign\s+(?:\w+\s+)?[-+*():,.\w]+|\[\s*[-+*()\w]+\s*\]|"
    r"spherical|cartesian|\*{4}|(?:(?:[a-z]+|L=\d+)\s+)?[-+.\ded]+(?:\s+[-+.\ded]+)*)\Z"
)
_PCM = MolOPPattern(content_pattern=r"[\w \t.,+\-=()\[\]{}]+\Z")


def _block_title(key: str, body: str) -> str:
    """Allow literal basis assignments, Gaussian shells and balanced PCM data."""
    if key == "pcm":
        depth = 0
        for line in body.splitlines():
            if not line.strip():
                continue
            if not _PCM.match(line):
                raise ValueError("Invalid Psi4 PCM data")
            for char in line:
                if char == "{":
                    depth += 1
                elif char == "}":
                    depth -= 1
                    if depth < 0:
                        raise ValueError("Unbalanced Psi4 PCM data")
        if depth:
            raise ValueError("Unbalanced Psi4 PCM data")
        return "pcm = "
    prefix, _, label = key.partition(" ")
    if prefix != "basis" or not all(
        _BASIS.match(x.strip()) for x in body.splitlines() if x.strip()
    ):
        raise ValueError("Expected Psi4 basis assignments or Gaussian shell data")
    return "basis " + (identifier(label) + " " if label else "")


def render_sections(
    resources: tuple[str, ...],
    name: str,
    start: int | None,
    molecule: str,
    prepared_blocks: dict[str, tuple[str, str]],
    settings: Sequence[tuple[str | None, str]],
    calls: Sequence[WriterPlan[str]],
) -> Psi4Sections:
    parts = [
        title + "{\n" + body + "\n}"
        for key, (title, body) in prepared_blocks.items()
        if key != "pcm"
    ]
    for setting, value in settings:
        if setting is None:
            parts.append(f"psi4.set_options({value})")
        else:
            parts.append(f"set {setting} {value}")
    if "pcm" in prepared_blocks:
        title, body = prepared_blocks["pcm"]
        parts.append(title + "{\n" + body + "\n}")
    parts.extend(call.render() for call in calls)
    return Psi4Sections(resources, name, start, molecule, tuple(parts))
