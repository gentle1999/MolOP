"""Q-Chem manual sections 9.6 and 9.7. Match path reports to actual evaluations."""

from __future__ import annotations

from bisect import bisect_right
from math import isfinite
from typing import Literal

from molop.io.base_models.DataClasses import (
    IRCPoint,
    PathPoint,
    QMTaskRequest,
    ScanCoordinate,
    ScanPoint,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedTextBlock
from molop.io.logic.qchem.output._shared import NUMBER, number
from molop.io.logic.qchem.output.locators import SCAN_REPORT
from molop.unit import atom_ureg


# Keyword, internal-coordinate type, number of source atom numbers.
_AXES = {
    "stre": ("distance", 2),
    "bend": ("angle", 3),
    "tors": ("dihedral", 4),
    "r12": ("distance", 2),
    "rbend": ("angle", 3),
    "rtors": ("dihedral", 4),
    "r1to23": ("distance_to_center_of_mass", 3),
    "r1toset": ("distance_to_group", 3),
    "r12mr34": ("distance_difference", 4),
    "r12pr34": ("distance_sum", 4),
}
_IRC_DIRECTION = MolOPPattern(
    content_pattern=r"(?i)(?<=^[ \t]*)(?:Starting direction for rxn path|In first_irc_step:[ \t]*ISign)[ \t]*=[ \t]*(?P<sign>[+-]?1)\b"
)
_IRC_COORDS = MolOPPattern(
    content_pattern=r"(?i)(?<=^[ \t]*)Reaction path following\.[ \t]*The coordinates are[ \t]+(?P<system>[^\n\r]+)"
)
_IRC_STEP = MolOPPattern(
    content_pattern=(
        rf"(?i)(?<=^[ \t]*)Step[ \t]+(?P<step>\d+)[ \t]+E\s*=\s*(?P<energy>{NUMBER})"
        rf"[ \t]+\|G\|\s*=\s*(?P<gradient>{NUMBER})[ \t]+S_lin\s*=\s*(?P<linear>{NUMBER})"
        rf"[ \t]+S_tot\s*=\s*(?P<total>{NUMBER})(?=[ \t\r\n]|$)"
    ),
    content_repeat=0,
)
_CONSTRAINT = MolOPPattern(
    content_pattern=(
        r"(?i)(?<=^[ \t]*)(?P<name>Distance(?:\(Angs\))?|Angle|Dihedral):"
        rf"(?P<atoms>(?:[ \t]+\d+){{2,4}})[ \t]+(?P<actual>{NUMBER})[ \t]+(?P<target>{NUMBER})[ \t]*\r?$"
    ),
    content_repeat=0,
)
_FINAL = MolOPPattern(
    content_pattern=rf"(?i)(?<=^[ \t]*)Final energy is[ \t]+(?P<energy>{NUMBER})(?=[ \t\r\n]|$)",
    content_repeat=0,
)
_FROZEN_TOTAL = MolOPPattern(
    content_pattern=rf"(?i)(?<=^[ \t]*)Total energy in the final basis set[ \t]*=[ \t]*(?P<energy>{NUMBER})(?=[ \t\r\n]|$)",
    content_repeat=0,
)
_SUMMARY = MolOPPattern(content_pattern=r"(?i)(?<=^[ \t-]*)Summary of potential scan[ \t:=-]*\r?$")


def _axis(tokens: list[str]) -> ScanCoordinate | None:
    code = tokens[0].lower()
    if code not in _AXES:
        return None
    kind, count = _AXES[code]
    restrained = code.startswith("r")
    if len(tokens) != 1 + count + 3 + int(restrained):
        return None
    try:
        atoms = tuple(int(v) - 1 for v in tokens[1 : count + 1])
        amounts = [number(v) for v in tokens[count + 1 :]]
    except ValueError:
        return None
    if min(atoms) < 0 or not all(map(isfinite, amounts)) or amounts[2] == 0:
        return None
    unit = atom_ureg.degree if kind in {"angle", "dihedral"} else atom_ureg.angstrom
    return ScanCoordinate(
        kind=kind,
        atom_indices=atoms,
        source_keyword=code,
        start=amounts[0] * unit,
        stop=amounts[1] * unit,
        increment=amounts[2] * unit,
        force_constant=amounts[3] if restrained else None,
    )


def path_settings(task: QMTaskRequest, rem: dict[str, str], scan: str) -> None:
    if task.task_type == "irc":
        task.derivative_order = 1
        for key in (
            "rpath_coords",
            "rpath_direction",
            "rpath_max_cycles",
            "rpath_max_stepsize",
            "rpath_tol_displacement",
            "rpath_print",
        ):
            if key in rem:
                try:
                    task.options[key] = int(rem[key])
                except ValueError:
                    continue
    elif task.scan:
        frozen = rem.get("frozen_scan", "").lower() in {"true", ".true.", "1", "yes"}
        task.derivative_order = 0 if frozen else 1
        task.options["frozen_scan"] = frozen
        if scan:
            task.source_blocks.append("$scan")
            axes: list[ScanCoordinate] = []
            for line in scan.splitlines():
                tokens = line.partition("!")[0].partition("#")[0].split()
                if not tokens:
                    continue
                axis = _axis(tokens)
                if axis is None or len(axes) == 2:
                    # Never shift axis units after an unrecognized variable.
                    task.options["scan"] = scan
                    return
                axes.append(axis)
            task.scan_coordinates = axes


def reported_path_type(text: str, segment: LocatedTextBlock) -> str | None:
    """Some logs suppress the input echo but still print path reports."""
    start, stop = segment.start_char, segment.end_char
    if text.find("Reaction path following.", start, stop) >= 0:
        return "rpath"
    if (
        text.find("PES scan", start, stop) >= 0
        or text.find("Summary of potential scan", start, stop) >= 0
    ):
        return "pes_scan"
    return None


def _block(text: str, starts: list[int], index: int) -> str:
    end = starts[index + 1] if index + 1 < len(starts) else len(text)
    return text[starts[index] : end]


def _irc(
    text: str, starts: list[int], task: QMTaskRequest, last_only: bool
) -> dict[int, PathPoint]:
    points: dict[int, PathPoint] = {}
    direction: Literal[-1, 1] | None = None
    previous_end = 0
    system = {0: "mass_weighted", 1: "cartesian", 2: "z_matrix"}.get(
        task.options.get("rpath_coords", 1)
    )
    for match in _IRC_STEP.find_iter(text) or ():
        index = bisect_right(starts, match.start()) - 1
        end = starts[index + 1] if index + 1 < len(starts) else len(text)
        block = text[previous_end:end]
        previous_end = end
        branch_start = False
        # Direction can be printed on a separate trial before the first step.
        if sign := _IRC_DIRECTION.search(block):
            direction = -1 if sign.group("sign") == "-1" else 1
            branch_start = True
        if marker := _IRC_COORDS.search(block):
            printed = marker.group("system").strip().lower()
            if "mass" in printed:
                system = "mass_weighted"
            elif "matrix" in printed:
                system = "z_matrix"
            else:
                system = printed
        step = int(match.group("step"))
        energy = number(match.group("energy"))
        metrics = [number(match.group(key)) for key in ("gradient", "linear", "total")]
        if step < 1 or not isfinite(energy) or any(x < 0 or not isfinite(x) for x in metrics):
            continue
        if step == 1 and not branch_start:
            # RPATH_DIRECTION only specifies the first of the two branches.
            if direction is None:
                direction = -1 if task.options.get("rpath_direction") == -1 else 1
            else:
                direction = 1 if direction == -1 else -1
        if last_only and index != len(starts) - 1:
            continue
        converged = None
        lower = text[match.end() : end].lower()
        if "irc -- convergence criterion reached" in lower:
            converged = True
        elif "irc -- initial gradient exceeds" in lower or "maximum number of irc steps" in lower:
            converged = False
        points[index] = IRCPoint(
            step=step,
            direction=direction,
            coordinate_system=system,
            energy=energy * atom_ureg.hartree,
            gradient_norm=metrics[0],
            displacement=metrics[1],
            path_length=metrics[2],
            converged=converged,
        )
    return points


def _summary_rows(text: str) -> list[list[float]]:
    header = _SUMMARY.search(text)
    rows: list[list[float]] = []
    if header:
        for line in text[header.end() :].splitlines():
            if not line.strip() and not rows:
                continue
            values = line.split()
            if len(values) not in (2, 3):
                break
            try:
                row = [number(value) for value in values]
            except ValueError:
                break
            if not all(map(isfinite, row)):
                break
            rows.append(row)
    return rows


def _scan_point(step: int, row: list[float], block: str, task: QMTaskRequest) -> ScanPoint:
    axes = task.scan_coordinates
    values, energy = row[:-1], row[-1]
    actual = ()
    if len(axes) == len(values):
        values = [value * axis.start.units for axis, value in zip(axes, values, strict=True)]
        constraints = {}
        for match in _CONSTRAINT.find_iter(block) or ():
            key = match.group("name").split("(")[0].lower()
            atoms = tuple(int(value) - 1 for value in match.group("atoms").split())
            value = number(match.group("actual"))
            if isfinite(value):
                constraints[key, atoms] = value
        if all((axis.kind, axis.atom_indices) in constraints for axis in axes):
            actual = tuple(
                constraints[axis.kind, axis.atom_indices] * axis.start.units for axis in axes
            )
    converged = None
    upper = block.upper()
    if "OPTIMIZATION CONVERGED" in upper:
        converged = True
    elif "MAXIMUM OPTIMIZATION CYCLES REACHED" in upper or "OPTIMIZATION FAILED" in upper:
        converged = False
    return ScanPoint(
        step=step,
        values=tuple(values),
        actual_values=actual,
        energy=energy * atom_ureg.hartree,
        converged=converged,
    )


def _scan(
    text: str, starts: list[int], task: QMTaskRequest, last_only: bool
) -> dict[int, PathPoint]:
    reports: dict[int, list[float]] = {}
    for report in SCAN_REPORT.find_iter(text) or ():
        row = [number(token) for token in report.group("values").split()]
        row.append(number(report.group("energy")))
        if all(map(isfinite, row)):
            reports[bisect_right(starts, report.start()) - 1] = row

    # A condensed scan can omit individual reports. Recover them only when
    # the entire summary agrees with the final energies in source order.
    rows = _summary_rows(text)
    if len(rows) > len(reports):
        total = _FROZEN_TOTAL if task.options.get("frozen_scan") else _FINAL
        finals = {
            bisect_right(starts, match.start()) - 1: number(match.group("energy"))
            for match in total.find_iter(text) or ()
        }
        if (
            len(rows) == len(finals)
            and reports.keys() <= finals.keys()
            and all(
                abs(row[-1] - energy) <= 1e-6
                and (index not in reports or reports[index][:-1] == row[:-1])
                for (index, energy), row in zip(finals.items(), rows, strict=True)
            )
        ):
            reports = {i: reports.get(i, row) for i, row in zip(finals, rows, strict=True)}

    return {
        index: _scan_point(step, row, _block(text, starts, index), task)
        for step, (index, row) in enumerate(reports.items(), 1)
        if not last_only or index == len(starts) - 1
    }


def path_points(
    text: str, starts: list[int], task: QMTaskRequest, *, last_only: bool
) -> dict[int, PathPoint]:
    if task.task_type == "irc":
        return _irc(text, starts, task, last_only)
    return _scan(text, starts, task, last_only)
