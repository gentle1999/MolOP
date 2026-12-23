"""Cartesian gradients and optimizer-reported convergence tests."""

from math import isfinite
from typing import Any

from molop.io.base_models.DataClasses import GeometryOptimizationStatus
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.pyscf.output.frame_parsers._geometry import atom_number
from molop.io.logic.qm.derivatives import finite_array, numeric_columns
from molop.io.logic.qm.numeric import NUMBER, number
from molop.io.logic.qm.sections import QMSections
from molop.unit import atom_ureg


# geomeTRIC colors individual values even in redirected stdout.
_COLOR = r"(?:\x1b\[[0-9;]*m)*"
_PAIR = MolOPPattern(
    content_pattern=rf"(?P<label>Displace|Grad(?:ient)?) = +{_COLOR}(?P<rms>{NUMBER}){_COLOR}/"
    rf"{_COLOR}(?P<max>{NUMBER}){_COLOR} +\(rms/max\)",
    content_repeat=0,
)
_CHANGE = MolOPPattern(
    content_pattern=rf"E \(change\) = +{NUMBER} +\( *{_COLOR}(?P<delta>{NUMBER}){_COLOR}\)"
)
_BERNY = MolOPPattern(
    content_pattern=rf"^\d+ \* (?P<label>(?:Gradient|Step) (?:maximum|RMS)): +{NUMBER} [<>] +"
    rf"{NUMBER} => (?P<result>OK|no)",
    content_repeat=0,
)
_TESTS = {
    "RMS-Grad": "rms_force",
    "Max-Grad": "max_force",
    "RMS-Disp": "rms_displacement",
    "Max-Disp": "max_displacement",
    "|Delta-E|": "energy_change",
}


def _forces(lines: list[str], atoms: list[int], *, evidence: bool) -> dict[str, Any]:
    if not atoms or len(lines) < len(atoms) + 2 or lines[1].split() != ["x", "y", "z"]:
        return {}
    try:
        indices, symbols, *columns = numeric_columns(lines[2 : 2 + len(atoms)])
        if (
            len(columns) != 3
            or list(indices) != list(map(str, range(len(atoms))))
            or list(map(atom_number, symbols)) != atoms
        ):
            return {}
        gradient = finite_array(columns).T
    except ValueError:
        return {}
    fields: dict[str, Any] = {
        "forces": -gradient * atom_ureg.hartree / atom_ureg.bohr,
        "forces_axis_order": ("atom", "cartesian"),
        "forces_orientation": "source",
        "forces_atom_order": "source",
    }
    if evidence:
        fields.update(
            force_source_field=lines[0], force_transformation="Negated Cartesian gradient"
        )
    return fields


def _optimization(block: str, limits: dict[str, float]) -> GeometryOptimizationStatus | None:
    values: dict[str, Any] = {}
    labels = {}
    if block.startswith("Step"):
        line = block.partition("\n")[0]
        tests = {}
        for pair in _PAIR.find_iter(line) or ():
            tag = "Disp" if pair["label"] == "Displace" else "Grad"
            tests[f"RMS-{tag}"] = number(pair["rms"])
            tests[f"Max-{tag}"] = number(pair["max"])
        if delta := _CHANGE.search(line):
            tests["|Delta-E|"] = number(delta["delta"])
        for label, key in _TESTS.items():
            unit: Any = (
                atom_ureg.angstrom
                if label.endswith("Disp")
                else GeometryOptimizationStatus.default_units[key]
            )
            if label in tests and isfinite(tests[label]):
                values[key] = tests[label] * unit
                labels[key] = label
            if label in limits and isfinite(limits[label]):
                values[key + "_threshold"] = limits[label] * unit
    else:
        # PyBerny combines distances and angles in internal coordinates.
        # Preserve its decisions without assigning Cartesian units to them.
        decisions = {}
        for test in _BERNY.find_iter(block) or ():
            label = test["label"]
            metric = "rms_" if label.endswith("RMS") else "max_"
            metric += "force" if label.startswith("Gradient") else "displacement"
            labels[metric] = label
            decisions[metric] = test["result"] == "OK"
        if decisions:
            values["source_converged"] = decisions
    if "Converged!" in block or "All criteria matched" in block:
        values["geometry_optimized"] = True
    elif (
        "Maximum iterations reached" in block
        or "Maximum number of steps reached" in block
        or "Geometry optimization failed to converge" in block
        or "=> no" in block
    ):
        values["geometry_optimized"] = False
    if not values:
        return None
    if "geometry_optimized" not in values:
        # A reported violation rules out convergence. Passing even all printed
        # tests does not imply that the optimizer accepted a truncated step.
        violated = any(
            key in values
            and key + "_threshold" in values
            and abs(values[key]) > values[key + "_threshold"]
            for key in labels
        )
        values["geometry_optimized"] = False if violated else None
    return GeometryOptimizationStatus(**values, source_labels=labels, convergence_multiplier=1)


def derivatives(
    sections: QMSections, atoms: list[int], thresholds: dict[str, float], *, evidence: bool
) -> dict[str, Any]:
    fields = _forces(sections.last_table("gradient"), atoms, evidence=evidence)
    if "opt" in sections.spans:
        start = sections.spans["opt"][0][0]
        if status := _optimization(sections.text[start:], thresholds):
            fields["geometry_optimization_status"] = status
    return fields
