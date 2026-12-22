"""Map an echoed Q-Chem input and the reported calculation to shared QM fields."""

from __future__ import annotations

from typing import Any

from molop.io.base_models.DataClasses import (
    ImplicitSolvation,
    QMBasisSet,
    QMModelChemistry,
    QMTaskRequest,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qchem.output._shared import NUMBER, job_status, number, timing
from molop.io.logic.qchem.output.locators import VERSION, orientations, principal_output


_BLOCK = MolOPPattern(
    content_pattern=r"(?is)^[ \t]*\$(?P<name>\w+)\b(?P<body>.*?)^[ \t]*\$end\b",
    content_repeat=0,
)
_STATE = MolOPPattern(content_pattern=r"(?P<charge>[+-]?\d+)[,\s]+(?P<mult>[1-9]\d*)\b")
_BASIS = MolOPPattern(content_pattern=r"(?i)^[ \t]*Requested basis set is +(?P<name>\S+)")
_REFERENCE = MolOPPattern(
    content_pattern=r"(?i)\b(?:An? )?(?P<spin>unrestricted|restricted(?: open.shell)?) (?:Hartree-Fock )?SCF calculation"
)
_PCM = MolOPPattern(content_pattern=r"(?i)^[ \t]*(?P<model>C-PCM|IEF-PCM|SS\(V\)PE) solvent model")
_EPSILON = MolOPPattern(
    content_pattern=rf"(?i)^[ \t]*(?:Solvent dielectric constant *=|Set epsilon to)\s*(?P<epsilon>{NUMBER})"
)
_FUNCTIONALS = {
    "B3LYP",
    "BLYP",
    "PBE",
    "PBE0",
    "PBE1PBE",
    "BP86",
    "B97-D",
    "M06",
    "M06-2X",
    "M06-L",
    "B97M-V",
    "WB97X",
    "WB97XD",
    "WB97X-D",
    "WB97X-V",
    "WB97M-V",
    "CAM-B3LYP",
}


def _settings(body: str) -> dict[str, str]:
    settings = {}
    for line in body.splitlines():
        pair = line.partition("!")[0].partition("#")[0].replace("=", " ", 1).split()
        if len(pair) >= 2:
            settings[pair[0].lower()] = pair[1]
    return settings


def tasks(request: str) -> list[QMTaskRequest]:
    if not request:
        return []
    key = request.lower()
    kind = {
        "optimization": "opt",
        "frequency": "freq",
        "ts": "opt",
        "rpath": "irc",
        "force": "gradient",
        "single_point": "sp",
        "pes_scan": "scan",
    }.get(key, key)
    return [
        QMTaskRequest(
            task_type=kind,
            derivative_order={"sp": 0, "opt": 1, "gradient": 1, "freq": 2}.get(kind),
            transition_state=key == "ts",
            scan=kind == "scan",
            source_keywords=[request],
        )
    ]


def model_chemistry(
    method: str,
    basis: str,
    *,
    spin: str | None = None,
    output: str = "",
    raw: str = "",
    solvent: ImplicitSolvation | None = None,
) -> QMModelChemistry:
    rem = _settings(raw)
    method = method.upper()
    if method in {"R", "U", "RO"}:
        # In a Q-Chem checkpoint this slot may contain only the spin treatment.
        spin, method = method, ""
    if method in {"RHF", "UHF", "ROHF"}:
        spin, method = method[:-2], "HF"
    family = None
    if method == "HF":
        family = "HF"
    elif method.replace("-", "") in {"MOSMP2", "SOSMP2", "SCSMP2"}:
        family = "MP2"
    elif method.startswith(("MP2", "MP3", "MP4", "RI-MP", "RIMP")):
        family = method
    elif method.startswith("CCSD"):
        family = "CCSD"
    elif method == "CCD":
        family = "CCD"
    elif method in _FUNCTIONALS or (method and "Exchange:" in output and "Correlation:" in output):
        family = "DFT"
    aux = rem.get("aux_basis")
    assignments = [QMBasisSet(name=basis)] if basis else []
    if aux:
        assignments.append(QMBasisSet(name=aux, role="auxiliary"))
    return QMModelChemistry(
        method=method or None,
        method_family=family,
        functional=method if family == "DFT" else None,
        basis_set=basis or None,
        basis_sets=assignments,
        auxiliary_basis_set=aux,
        reference_method="HF" if family and family.startswith(("MP", "RI", "CC")) else None,
        dispersion_correction=rem.get("dft_d"),
        spin_treatment=spin,
        raw_keywords=raw,
        solvation_model=solvent.solvent_model if solvent else None,
        solvent=solvent.solvent if solvent else None,
    )


def _solvation(blocks: dict[str, str], rem: dict[str, str], text: str) -> ImplicitSolvation | None:
    model = rem.get("solvent_method", "").upper()
    settings = _settings(blocks.get("solvent", ""))
    name = _settings(blocks.get("smx", "")).get("solvent") or settings.get("solvent")
    if model in ("", "PCM"):
        if match := _PCM.search(text):
            model = match.group("model")
        elif theory := _settings(blocks.get("pcm", "")).get("theory"):
            model = theory.upper()
    epsilon = settings.get("dielectric")
    if not epsilon and (match := _EPSILON.search(text)):
        epsilon = match.group("epsilon")
    if not (model or name or epsilon):
        return None
    return ImplicitSolvation(
        solvent_model=model or None,
        solvent=name,
        solvent_epsilon=number(epsilon) if epsilon else None,
    )


def output_metadata(text: str, *, structure_only: bool) -> dict[str, Any]:
    principal = principal_output(text)
    geometries = orientations(principal)
    header = principal[: geometries[0].start()] if geometries else principal
    output = principal[len(header) :] if geometries else principal
    data: dict[str, Any] = {"qm_software": "Q-Chem"}
    versions = VERSION.find_named_group_values(header, "version")
    if versions:
        data["qm_software_version"] = max(versions, key=len)
    blocks = {
        item.group("name").lower(): item.group("body").strip()
        for item in _BLOCK.find_iter(header) or ()
    }
    molecule = blocks.get("molecule", "")
    if state := _STATE.match(molecule):
        data["charge"] = int(state.group("charge"))
        data["multiplicity"] = int(state.group("mult"))
    elif molecule.lower().startswith("read"):
        data["_read_molecule"] = True
    raw = blocks.get("rem", "")
    rem = _settings(raw)
    request = rem.get("jobtype") or rem.get("job_type") or ("sp" if raw else "")
    data["task_requests"] = tasks(request)
    method = rem.get("method", "")
    if not method:
        exchange = rem.get("exchange", "")
        correlation = rem.get("correlation", "")
        if not correlation or correlation.lower() == "none":
            method = exchange
        elif not exchange or exchange.lower() == "hf":
            method = correlation
        else:
            method = exchange + "+" + correlation
    basis = rem.get("basis", "")
    if (basis_match := _BASIS.search(principal)) and basis_match.group("name") != "non-standard":
        basis = basis_match.group("name")
    spin = None
    if ref := _REFERENCE.search(output):
        treatment = ref.group("spin").lower()
        spin = "RO" if "open" in treatment else treatment[0].upper()
    elif "unrestricted" in rem:
        spin = "U" if rem["unrestricted"].lower() in {"1", "true", "yes"} else "R"
    solvent = _solvation(blocks, rem, output)
    if solvent:
        data["solvent"] = solvent
    data["model_chemistry"] = model_chemistry(
        method,
        basis,
        spin=spin,
        raw=raw,
        output=output,
        solvent=solvent,
    )
    if not structure_only:
        # A truncated final step must not inherit SCF convergence from an earlier geometry.
        last = principal[geometries[-1].start() :] if geometries else principal
        data["status"] = job_status(last)
        data.update(timing(last))
    return data
