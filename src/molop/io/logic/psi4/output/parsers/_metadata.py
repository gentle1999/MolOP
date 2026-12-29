"""Read reported Psi4 settings without executing the echoed Psithon script."""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from typing import Any, Literal

from molop.io.base_models.DataClasses import (
    ExcitedStateRequest,
    ImplicitSolvation,
    QMBasisSet,
    QMModelChemistry,
    QMResourceRequest,
    QMTaskRequest,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment
from molop.io.codec_exceptions import ParseError
from molop.io.logic.psi4.output._methods import correlated_method, requested_correlation
from molop.io.logic.psi4.output._shared import EOM_CURRENT, EOM_STATE_ROW, LINE
from molop.io.logic.psi4.output.locators import (
    GEOMETRY,
    SCF_REFERENCE,
    VERSION,
    input_bounds,
    principal_output,
)
from molop.io.logic.qm.numeric import NUMBER, number
from molop.unit import atom_ureg


_DRIVER = MolOPPattern(
    # Ignore multiline strings and indented calls in loops, branches and
    # functions. A literal at top level can be paired with an evaluated job.
    content_pattern=r"(?P<quote>\"{3}|'{3})(?s:.*?)(?P=quote)|"
    r"^(?:\w[\w, \t]*=[ \t]*)?(?:psi4\.)?"
    r"(?P<driver>energy|properties|optimize|opt|gradient|frequency|frequencies|freq|hessian)"
    r"\([ \t]*(?:['\"](?P<method>[\w()+*/.-]+)['\"])?",
    content_repeat=0,
)
_OPT_TYPE = MolOPPattern(
    content_pattern=r"(?i)" + LINE + r"(?:set +(?:optking +)?)?opt_type +(?P<kind>ts|irc|min)\b",
    content_repeat=0,
)
_DIRECTION = MolOPPattern(
    content_pattern=r"(?i)"
    + LINE
    + r"(?:set +(?:optking +)?)?irc_direction +(?P<direction>backward|forward)\b",
    content_repeat=0,
)
_RESOURCES = MolOPPattern(
    content_pattern=rf"(?P<n>\d+) Threads?, +(?P<size>{NUMBER}) (?P<unit>[kKMGT]i?B) Core"
)
_DEFAULTS = MolOPPattern(
    content_pattern=rf"Memory: +(?P<size>{NUMBER}) (?P<unit>[kKMGT]i?B)\s+Threads: +(?P<n>\d+)"
)
_BASIS = MolOPPattern(
    content_pattern=r"==> Primary Basis <==\s+(?:Basis Set:|-AO BASIS SET INFORMATION:\s+Name +=) +(?P<name>[^\r\n]+)"
)
_LOADING = MolOPPattern(
    content_pattern=LINE + r"Name: +(?P<name>[^\r\n]+)\s+Role: +(?P<role>ORBITAL|JKFIT|RIFIT)\b",
    content_repeat=0,
)
_ALGORITHM = MolOPPattern(content_pattern=r"SCF Algorithm Type is (?P<type>[\w-]+)")
_FUNCTIONAL = MolOPPattern(
    content_pattern=r"=> (?:Composite Functional: +(?P<new>[^\r\n]+?)|"
    r"(?P<old>[^\r\n]+?) Composite Functional) +<="
)
_PCM_SOLVER = MolOPPattern(content_pattern=LINE + r"Solver Type: +(?P<model>[\w()-]+)")
_PCM_NAME = MolOPPattern(content_pattern=LINE + r"Solvent name: +(?P<name>[^\r\n]+)")
_PERMITTIVITY = MolOPPattern(
    content_pattern=LINE + rf"(?P<kind>Static|Optical) +permittivity += +(?P<value>{NUMBER})",
    content_repeat=0,
)
_EOM_ROOTS = MolOPPattern(content_pattern=r"States sought per irrep += +(?P<states>[^\n]+)")
_EOM_PROPERTIES = MolOPPattern(
    content_pattern=LINE + r"Root for properties += +(?P<local>\d+)\s+"
    r"Sym of state for properties += +(?P<sym>\S+)"
)
_EOM_STATE = MolOPPattern(content_pattern=EOM_STATE_ROW + r"[ \t]*$")
_SOLVER = MolOPPattern(content_pattern=r"Solver type +: +(?P<solver>RPA|TDA)\b")
_STATES = MolOPPattern(
    content_pattern=LINE + r"(?P<count>\d+) (?P<spin>singlet|triplet) states? with ",
    content_repeat=0,
)


def _eom_target(text: str) -> int | None:
    """Return the printed state number only when Psi4 identifies its energy."""
    # PROP_ROOT is local to an irrep. Summing requested roots fails for
    # partially converged runs and non-totally-symmetric ground states.
    if current := EOM_CURRENT.search(text):
        start = text.rfind("EOM State ", 0, current.start())
        if start >= 0 and (row := _EOM_STATE.match(text, start)):
            # CURRENT ENERGY and the state table carry 10 and 12 decimals.
            difference = abs(number(current["value"]) - number(row["total"]))
            if difference <= 5.1e-11:
                return int(row["root"])
    return None


@dataclass
class Psi4Metadata:
    first: str
    last: str
    source: str
    layout: LocatedSourceSegment
    direction: Literal[-1, 1] | None = None
    opt_type: str = ""
    driver: str = ""
    method: str = ""

    def read_run(self) -> dict[str, Any]:
        first = self.first
        start, end = input_bounds(first)
        header = first[:start] if start else first
        fields: dict[str, Any] = {"qm_software": "Psi4"}
        fields["_new_run"] = bool(
            start or "Psi4 started on:" in header or "Psi4: An Open-Source" in header
        )
        if version := VERSION.search(header):
            fields["qm_software_version"] = version["version"]
        # Only an unambiguous literal can distinguish a scaled variant from
        # the additional totals printed by a conventional MP2 calculation.
        calls = [
            (c["driver"], (c["method"] or "").upper().partition("/")[0])
            for c in _DRIVER.find_iter(first[start:end]) or ()
            if c["driver"]
        ]
        if calls:
            fields["_calls"] = calls
        if len(calls) == 1:
            self.driver, self.method = calls[0]
        if self.driver in {"opt", "optimize"}:
            options = _OPT_TYPE.find_matches(first[start:end])
            if len(options) == 1:
                self.opt_type = options[0]["kind"].lower()
            directions = _DIRECTION.find_matches(first[start:end])
            if len(directions) == 1:
                self.direction = -1 if directions[0]["direction"].lower() == "backward" else 1
        self.first = principal_output(first)
        self.last = self.first if self.last is first else principal_output(self.last)
        if geometry := GEOMETRY.search(self.first):
            if int(geometry["mult"]) < 1:
                raise ParseError("Invalid Psi4 geometry multiplicity")
            fields.update(charge=int(geometry["charge"]), multiplicity=int(geometry["mult"]))
        resources = _RESOURCES.search(self.first) or _DEFAULTS.search(header)
        if resources:
            size = number(resources["size"])
            fields["resource_request"] = QMResourceRequest(
                num_cpu=int(resources["n"]) or None,
                memory=size * atom_ureg.Unit(resources["unit"])
                if isfinite(size) and size > 0
                else None,
                raw=resources.group(),
            )
        return fields

    def solvation(self) -> ImplicitSolvation | None:
        _, marker, tail = self.first.partition("~~~ PCMSolver ")
        if not marker:
            return None
        block = tail.partition("==>")[0]
        if not (solver := _PCM_SOLVER.search(block)):
            return None
        name = _PCM_NAME.search(block)
        values = {
            row["kind"]: value
            for row in _PERMITTIVITY.find_iter(block) or ()
            if isfinite(value := number(row["value"]))
        }
        return ImplicitSolvation(
            solvent_model=solver["model"],
            solvent=name["name"].strip() if name else None,
            solvent_epsilon=values.get("Static"),
            solvent_epsilon_infinite=values.get("Optical"),
        )

    def model(self, solvent: ImplicitSolvation | None = None) -> QMModelChemistry:
        text = self.first
        loaded = {m["role"]: m["name"].strip() for m in _LOADING.find_iter(text) or ()}
        basis = _BASIS.search(text)
        orbital = basis["name"].strip() if basis else loaded.get("ORBITAL")
        assignments = [QMBasisSet(name=orbital)] if orbital else []
        assignments.extend(
            QMBasisSet(name=name, role=role.lower())
            for role, name in loaded.items()
            if role != "ORBITAL"
        )
        ref = SCF_REFERENCE.search(text)
        reference = ref["reference"] if ref else None
        func = _FUNCTIONAL.search(text)
        functional = (func["new"] or func["old"]).strip().upper() if func else None
        family = method = None
        if functional or (reference and reference.endswith("KS")):
            family = "DFT"
            method = functional
        elif reference:
            family = method = "HF"
        if family != "DFT" and (correlated := correlated_method(text)):
            method, family = correlated
        options = {}
        if algorithm := _ALGORITHM.search(text):
            options["scf_type"] = algorithm["type"]
        return QMModelChemistry(
            method=method,
            method_family=family,
            functional=functional,
            reference_method=reference,
            spin_treatment=reference[:-2] if reference else None,
            basis_set=orbital,
            basis_sets=assignments,
            auxiliary_basis_set=loaded.get("RIFIT") or loaded.get("JKFIT"),
            solvation_model=solvent.solvent_model if solvent else None,
            solvent=solvent.solvent if solvent else None,
            options=options,
        )

    def requests(self, model: QMModelChemistry) -> dict[str, Any]:
        text = self.first
        if (
            self.opt_type == "irc"
            or "Sphere Step" in text
            or "IRC data object created" in text
            or "on IRC path" in text
        ):
            task = "irc"
        elif (
            "==> Convergence Check <==" in text
            or "OPTKING " in text
            or self.driver in {"optimize", "opt"}
        ):
            task = "opt"
        elif (
            "Thermochemistry" in text
            or "Harmonic Frequency" in text
            or "Freq [cm^-1]" in text
            or "## Total Hessian" in text
            or "hessian() will perform" in text
            or self.driver in {"frequency", "frequencies", "freq", "hessian"}
        ):
            task = "freq"
        elif (
            any(
                label in text
                for label in (
                    "-Total Gradient:",
                    "-Total gradient:",
                    "Gradient written.",
                    "Computing gradient from energies.",
                    "gradient() will perform",
                )
            )
            or self.driver == "gradient"
        ):
            task = "gradient"
        elif model.reference_method or self.driver:
            task = "sp"
        else:
            return {}
        request = QMTaskRequest(
            task_type=task,
            derivative_order={"sp": 0, "gradient": 1, "opt": 1, "freq": 2, "irc": 1}[task],
            transition_state=task == "opt" and self.opt_type == "ts",
            options={"irc_direction": self.direction} if task == "irc" and self.direction else {},
            source_keywords=[self.driver] if self.driver else [],
        )
        fields: dict[str, Any] = {"task_requests": [request]}
        if eom := _EOM_ROOTS.search(text):
            counts = {}
            for rule in eom["states"].split(","):
                pair = rule.split()
                if len(pair) == 2 and pair[1].isdecimal():
                    counts[pair[0]] = int(pair[1])
            options: dict[str, Any] = {"roots_per_irrep": counts}
            if prop := _EOM_PROPERTIES.search(text):
                options.update(prop_root=int(prop["local"]), prop_sym=prop["sym"])
            request.target_state = _eom_target(text)
            fields["excited_state_requests"] = [
                ExcitedStateRequest(
                    enabled=True,
                    family="EOM-CCSD"
                    if "EOM CCSD R0" in text or self.method == "EOM-CCSD"
                    else "EOM",
                    reference_method=model.method,
                    nroots=sum(counts.values()) or None,
                    root=request.target_state,
                    roots=[request.target_state] if request.target_state else [],
                    options=options,
                )
            ]
        elif solver := _SOLVER.search(text):
            roots = _STATES.find_matches(text)
            fields["excited_state_requests"] = [
                ExcitedStateRequest(
                    enabled=True,
                    family="TDDFT" if model.functional else "TDHF",
                    reference_method=model.method,
                    nroots=sum(int(r["count"]) for r in roots) or None,
                    singlets=any(r["spin"] == "singlet" for r in roots),
                    triplets=any(r["spin"] == "triplet" for r in roots),
                    options={"tda": solver["solver"] == "TDA"},
                )
            ]
        return fields


def apply_driver_calls(run: list[dict[str, Any]]) -> None:
    """Only match explicit input calls when the run has one evaluated job per call."""
    calls: list[tuple[str, str]] = run[0].pop("_calls", [])
    if len(calls) != len(run):
        return
    for job, (driver, method) in zip(run, calls, strict=True):
        model: QMModelChemistry = job["model_chemistry"]
        model.raw_keywords = method
        if model.method_family != "DFT" and (correlated := requested_correlation(method)):
            model.method, model.method_family = correlated
        for request in job.get("task_requests", ()):
            request.source_keywords = [driver]
