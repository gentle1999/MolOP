"""Read Mole attributes and method flags, never the user's Python source."""

from dataclasses import dataclass
from math import isfinite
from typing import Any

from molop.io.base_models.DataClasses import (
    ExcitedStateRequest,
    ImplicitSolvation,
    QMBasisSet,
    QMModelChemistry,
    QMResourceRequest,
    QMTaskRequest,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.pyscf.output._shared import POST_HF, POST_TOTAL, TD_DRIVER, TRIPLES
from molop.io.logic.qm.numeric import NUMBER, integer_token, number
from molop.unit import atom_ureg


_MOLE = MolOPPattern(
    content_pattern=r"^(?:PySCF version +(?P<version>\S+)|System: [^\n]+ Threads +(?P<threads>\d+)"
    r"|\[INPUT\] (?:num\. atoms =[ \t]*(?P<atoms>\S*)|num\. electrons =[ \t]*(?P<electrons>\S*)"
    r"|charge =[ \t]*(?P<charge>\S*)|spin (?:\([^\n]*\) )?=[ \t]*(?P<spin>\S*))"
    r"|number of NR cGTOs =[ \t]*(?P<nao>\S*)|basis = *(?P<basis>[^\n]+)"
    r"|ecp = *(?P<ecp>[^\n]+)"
    r"|point group symmetry = *(?P<group>\S+))",
    content_repeat=0,
)
_LOCAL_BASIS = MolOPPattern(
    content_pattern=r"'(?P<element>[A-Z][a-z]?)': *'(?P<name>[^'\n]+)'", content_repeat=0
)
_MEMORY = MolOPPattern(content_pattern=rf"^max_memory +(?P<size>{NUMBER}) +MB\b")
_METHOD = MolOPPattern(content_pattern=r"^method = *(?P<name>[\w.-]+)")
_REFERENCE = MolOPPattern(content_pattern=r"(?P<reference>(?:RO|R|U|G)(?:HF|KS))(?:_Scanner)?$")
_AUX = MolOPPattern(content_pattern=r"^auxbasis = *(?P<name>[^\n]+)")
_FUNCTIONAL = MolOPPattern(content_pattern=r"^XC functionals? = *(?P<xc>[^\n]+)")
_SOLVENT = MolOPPattern(
    content_pattern=r"^\*+ <class 'pyscf\.solvent\.[\w.]+\.(?P<solv>PCM|ddCOSMO|ddPCM|SMD)'>"
)
_EPS = MolOPPattern(content_pattern=rf"^eps = *(?P<epsilon>{NUMBER})")
_CORRELATED = MolOPPattern(
    content_pattern=rf"^\*+ <class 'pyscf\.(?:mp|cc|ci|mcscf)\.[\w.]+\.(?P<post>{POST_HF}|U?CASCI|U?CASSCF)(?:_Scanner)?'>"
    rf"|{POST_TOTAL}|{TRIPLES}",
    content_repeat=0,
)
_CC_STATUS = MolOPPattern(
    content_pattern=r"^(?:[RUG]?CCSD|[RUG]?CISD) (?P<failed>not )?converged\b"
)
_THRESHOLD = MolOPPattern(
    content_pattern=rf"^> +(?P<name>\|Delta-E\||(?:RMS|Max)-(?:Grad|Disp)) +< +(?P<value>{NUMBER})",
    content_repeat=0,
)


def _post_method(text: str) -> str | None:
    result = None
    for match in _CORRELATED.find_iter(text) or ():
        name = match["post"] or match["method"]
        if not name.startswith("SCS-"):
            result = name.removeprefix("DF").lstrip("RUG")
    return result


def _basis_sets(label: str | None, role: str) -> list[QMBasisSet]:
    if not label or label in {"{}", "None"}:
        return []
    # Keep custom shell specifications opaque. Only expand complete, named
    # element assignments, without evaluating the Python representation.
    if label.startswith("{"):
        pairs = list(_LOCAL_BASIS.find_iter(label) or ())
        if pairs and "{" + ", ".join(p.group() for p in pairs) + "}" == label:
            return [
                QMBasisSet(
                    name=p["name"],
                    role=role,
                    scope="element",
                    element_symbols=[p["element"]],
                    raw=label,
                )
                for p in pairs
            ]
    return [QMBasisSet(name=label, role=role)]


@dataclass
class PySCFMetadata:
    header: str
    first: str
    last: str
    geometry: str
    optimization: bool
    inherited: bool

    def molecule(self) -> dict[str, Any]:
        fields: dict[str, Any] = {"qm_software": "PySCF"}
        records: dict[str, Any] = {
            "geometry": self.geometry,
            "optimization": self.optimization,
            "inherited": self.inherited,
        }
        if self.optimization:
            records["thresholds"] = {
                limit["name"]: number(limit["value"])
                for limit in _THRESHOLD.find_iter(self.first) or ()
            }
        for marker in _MOLE.find_iter(self.header) or ():
            key = marker.lastgroup
            if key:
                value = marker[key].strip()
                if key in {"basis", "version", "group", "ecp"}:
                    records[key] = value
                else:
                    records[key] = integer_token(
                        value, f"PySCF {key}", minimum=None if key in {"charge", "spin"} else 0
                    )
        if "version" in records:
            fields["qm_software_version"] = records["version"]
        if "charge" in records:
            fields["charge"] = records["charge"]
        if "spin" in records:
            fields["multiplicity"] = abs(records["spin"]) + 1
        mem = _MEMORY.search(self.first)
        if "threads" in records or mem:
            size = number(mem["size"]) if mem else 0
            fields["resource_request"] = QMResourceRequest(
                num_cpu=records.get("threads") or None,
                memory=size * atom_ureg.megabyte if isfinite(size) and size > 0 else None,
            )
        fields["_source_records"] = records
        return fields

    def model(self, records: dict[str, Any]) -> dict[str, Any]:
        text = self.first
        method = _METHOD.search(text)
        raw = method["name"] if method else ""
        ref = _REFERENCE.search(raw)
        reference = ref["reference"] if ref else None
        func = _FUNCTIONAL.search(text)
        functional = func["xc"].strip().upper() if func else None
        family = name = None
        if post := _post_method(text):
            family, name = post.removesuffix("(T)"), post
        elif functional or (reference and reference.endswith("KS")):
            family, name = "DFT", functional
        elif reference:
            family = name = "HF"
        elif "SCF energy =" in text or "1 electron system" in text:
            family = name = "SCF"

        solvent = None
        if env := _SOLVENT.search(text):
            epsilon = _EPS.search(text, env.end())
            solvent = ImplicitSolvation(
                solvent_model=env["solv"],
                solvent_epsilon=value
                if epsilon and isfinite(value := number(epsilon["epsilon"]))
                else None,
            )
        basis = records.get("basis")
        bases = _basis_sets(basis, "orbital") + _basis_sets(records.get("ecp"), "ecp")
        aux = _AUX.search(text)
        auxiliary = aux["name"].strip() if aux and aux["name"].strip() != "None" else None
        if auxiliary:
            bases.append(QMBasisSet(name=auxiliary, role="jkfit"))
        options: dict[str, Any] = {}
        if raw:
            options["scf_method"] = raw
        if "group" in records:
            options["point_group"] = records["group"].rstrip(",")
        if "Cartesian GTO integrals" in self.header:
            options["cartesian"] = True
        if cc := _CC_STATUS.search(text):
            options["post_scf_converged"] = not cc["failed"]
        model = QMModelChemistry(
            method_family=family,
            method=name,
            reference_method=reference,
            functional=functional,
            basis_set=basis,
            basis_sets=bases,
            auxiliary_basis_set=auxiliary,
            spin_treatment=reference[:-2] if reference else None,
            solvation_model=solvent.solvent_model if solvent else None,
            raw_keywords=raw,
            options=options,
        )
        fields: dict[str, Any] = {"model_chemistry": model}
        if solvent is not None:
            fields["solvent"] = solvent
        return fields

    def requests(self, model: QMModelChemistry) -> dict[str, Any]:
        text = self.first
        if self.optimization:
            task = "opt"
        elif (
            "Freq [cm^-1]" in text
            or "Zero-point energy (ZPE)" in text
            or "harmonic_analysis:" in text
        ):
            task = "freq"
        elif " gradients ---" in text or "******** <class 'pyscf.grad." in text:
            task = "gradient"
        elif model.method_family:
            task = "sp"
        else:
            return {}
        fields: dict[str, Any] = {
            "task_requests": [
                QMTaskRequest(
                    task_type=task,
                    derivative_order={"sp": 0, "gradient": 1, "freq": 2, "opt": 1}[task],
                )
            ]
        }
        requests = []
        for driver in TD_DRIVER.find_iter(text) or ():
            requests.append(
                ExcitedStateRequest(
                    enabled=True,
                    family="TDDFT" if model.functional else "TDHF",
                    reference_method=model.method,
                    nroots=int(driver["n"]),
                    singlets=driver["spin"] == "singlet",
                    triplets=driver["spin"] == "triplet",
                    options={"tda": driver["method"] == "TDA"},
                )
            )
        if requests:
            fields["excited_state_requests"] = requests
        return fields
