"""Associate OptKing path points with the evaluations that produced them."""

from __future__ import annotations

from collections.abc import Sequence
from math import isfinite
from typing import Literal

from molop.io.base_models.DataClasses import IRCPoint
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedTextBlock
from molop.io.logic.psi4.output._shared import LINE
from molop.io.logic.qm.numeric import NUMBER, number
from molop.unit import atom_ureg


_POINT = MolOPPattern(
    content_pattern=LINE
    + r"@IRC +\*+ +Point +(?P<step>[+-]?\d+) on IRC path is optimized \*+"
    + rf"\s+@IRC +Final energy: +(?P<energy>{NUMBER})"
    + rf"\s+@IRC +Arc path distance: +(?P<arc>{NUMBER})"
    + rf"\s+@IRC +Linear path distance: +(?P<line>{NUMBER})(?=\s|$)"
)
_SPHERE = MolOPPattern(
    content_pattern=LINE + rf"(?P<step>\d+)[ \t]+(?P<sphere>\d+)[ \t]+"
    rf"(?P<energy>{NUMBER})[ \t]+{NUMBER}[ \t]+[*o]?[ \t]*{NUMBER}(?=\s|$)"
)


def irc_points(
    text: str,
    frames: Sequence[LocatedTextBlock],
    direction: Literal[-1, 1] | None,
    *,
    last_only: bool,
) -> dict[int, IRCPoint]:
    """The initial TS and constrained trial geometries have no path step."""
    points: dict[int, IRCPoint] = {}
    previous: IRCPoint | None = None
    for index in range(max(0, len(frames) - 1) if last_only else 0, len(frames)):
        block = frames[index]
        start, end = block.start_char, block.end_char
        if point := _POINT.search(text, start, end):
            step = int(point["step"])
            energy, arc, line = (number(point[k]) for k in ("energy", "arc", "line"))
            if step and all(map(isfinite, (energy, arc, line))):
                points[index] = IRCPoint(
                    step=abs(step),
                    direction=1 if step > 0 else -1,
                    energy=energy * atom_ureg.hartree,
                    path_length=abs(arc),
                    displacement=abs(line),
                    converged=True,
                )
            previous = None
            continue
        # OptKing 3 prints one convergence row per evaluation. A reset of
        # the sphere counter at the next path step confirms the preceding
        # evaluation. EOF alone does not confirm a pending point.
        header = text.rfind("Sphere Step", start, end)
        row = _SPHERE.search(text, header, end) if header >= 0 else None
        if not row:
            previous = None
            continue
        step = int(row["step"])
        energy = number(row["energy"])
        if int(row["sphere"]) == 0:
            if previous and step == previous.step + 1:
                points[index - 1] = previous
            previous = None
        elif step > 0 and isfinite(energy):
            previous = IRCPoint(
                step=step, direction=direction, energy=energy * atom_ureg.hartree, converged=True
            )
            if (
                text.find("Final optimized geometry and variables:", row.end(), end) >= 0
                or text.find("Optimization is complete", row.end(), end) >= 0
            ):
                points[index] = previous
        else:
            previous = None
    return points
