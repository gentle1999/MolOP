"""Project Psithon settings onto the same request classes as Psi4 outputs."""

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
from molop.io.logic.psi4.input.driver import DRIVERS, memory_spec
from molop.io.logic.psi4.input.locators import Request
from molop.io.logic.psi4.output._methods import requested_correlation
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_PCM = MolOPPattern(
    content_pattern=r"(?i)\b(?P<key>solvertype|solvent)\s*=\s*(?P<val>[\w.-]+)", content_repeat=0
)
_DFT = {
    "B3LYP",
    "BLYP",
    "BP86",
    "PBE",
    "PBE0",
    "PBE1PBE",
    "B3LYP5",
    "B2PLYP",
    "B97-3C",
    "B97-D",
    "M06",
    "M06-L",
    "M06-2X",
    "M062X",
    "TPSS",
    "WB97X",
    "WB97X-D",
    "WB97X-V",
    "WB97M-V",
    "CAM-B3LYP",
    "SVWN",
    "LDA",
}


def _option(job: Request, module: str, key: str, default: Any = None) -> Any:
    return job.options.get(f"{module}__{key}", job.options.get(key, default))


def _theory(job: Request) -> tuple[str, str]:
    value = job.drivers[0].method if job.drivers else ""
    label, _, inline = value.partition("/")
    return label.upper(), inline or str(job.options.get("basis", ""))


def resources(job: Request) -> QMResourceRequest:
    raw = []
    memory = None
    if isinstance(job.memory, int):
        raw.append(f"psi4.core.set_memory_bytes({job.memory})")
        memory = job.memory * atom_ureg.byte
    elif job.memory:
        n, u = memory_spec(job.memory)
        memory = float(n) * atom_ureg.Unit("kB" if u == "KB" else u)
        raw.append(f"memory {job.memory}")
    if job.threads is not None:
        raw.append(f"set_num_threads({job.threads})")
    return QMResourceRequest(memory=memory, num_cpu=job.threads, raw="\n".join(raw))


def _basis(job: Request, basis: str) -> tuple[str, list[QMBasisSet]]:
    # The most recent declaration is active until SET or an inline basis
    # selects another one. A block can also define a label for later use.
    definitions = {
        key.removeprefix("basis").strip().lower(): (key, body)
        for key, body in job.blocks.items()
        if key.startswith("basis")
    }
    selected = (
        definitions.get(basis.lower()) if basis else next(reversed(definitions.values()), None)
    )
    body = ""
    if selected is not None:
        block_name, body = selected
        basis = block_name.removeprefix("basis").strip()
    assignments = [QMBasisSet(name=basis)] if basis else []
    for line in body.splitlines():
        tokens = line.split()
        if len(tokens) == 2 and tokens[0].lower() == "assign":
            basis = tokens[1]
            assignments.append(QMBasisSet(name=basis, raw=line))
        elif len(tokens) == 3 and tokens[0].lower() == "assign":
            symbol = tokens[1].capitalize()
            elem = symbol in ATOMIC_NUMBERS
            assignments.append(
                QMBasisSet(
                    name=tokens[2],
                    raw=line,
                    scope="element" if elem else "label",
                    element_symbols=[symbol] if elem else [],
                )
            )
    for opt, role in (
        ("df_basis_scf", "jkfit"),
        ("df_basis_mp2", "rifit"),
        ("df_basis_cc", "rifit"),
    ):
        if item := job.options.get(opt):
            assignments.append(QMBasisSet(name=str(item), role=role))
    return basis, assignments


def model_fields(job: Request) -> dict[str, Any]:
    label, basis = _theory(job)
    basis, assignments = _basis(job, basis)
    ref = str(_option(job, "scf", "reference", "")).upper()
    method = label.removeprefix("TD-").removeprefix("EOM-")
    functional = family = dispersion = None
    if method in {"RHF", "ROHF", "UHF"}:
        ref, method = method, "HF"
    if method in {"SCF", "HF"}:
        method = family = "HF"
    elif correlated := requested_correlation(method):
        method, family = correlated
    elif method:
        for suffix in ("-D3BJ", "-D3ZERO", "-D3", "-D4"):
            if method.endswith(suffix):
                method, dispersion = method.removesuffix(suffix), suffix[1:]
                break
        if method in _DFT or ref in {"RKS", "UKS"}:
            functional = method
            family = "DFT"

    pcm = {
        row["key"].lower(): row["val"] for row in _PCM.find_iter(job.blocks.get("pcm", "")) or ()
    }
    solvent = pcm.get("solvent")
    dielectric = pcm.get("solvertype", "PCM") if pcm or job.options.get("pcm") else None
    raw = [f"{key} {value}" for key, value in job.options.items()]
    raw.extend(f"{driver.name}({driver.method!r})" for driver in job.drivers)
    model = QMModelChemistry(
        method=method or None,
        method_family=family,
        reference_method=ref or None,
        functional=functional,
        spin_treatment=ref[:-2] if ref.endswith(("HF", "KS")) else None,
        dispersion_correction=dispersion,
        basis_set=basis or None,
        basis_sets=assignments,
        auxiliary_basis_set=next((b.name for b in assignments if b.role != "orbital"), None),
        solvation_model=dielectric,
        solvent=solvent,
        options=job.options,
        raw_keywords="\n".join(raw),
    )
    result: dict[str, Any] = {"model_chemistry": model, "resource_request": resources(job)}
    if dielectric:
        result["solvent"] = ImplicitSolvation(solvent_model=dielectric, solvent=solvent)
    return result


def request_fields(job: Request, model: QMModelChemistry) -> dict[str, Any]:
    tasks = []
    for call in job.drivers:
        task = DRIVERS[call.name]
        kind = str(_option(job, "optking", "opt_type", "")).lower()
        if task == "opt" and kind == "irc":
            task = "irc"
        options = call.keywords.copy()
        if task == "irc":
            direction = str(_option(job, "optking", "irc_direction", "")).lower()
            if direction in {"forward", "backward"}:
                options["irc_direction"] = 1 if direction == "forward" else -1
        properties = options.get("properties", [])
        tasks.append(
            QMTaskRequest(
                task_type=task,
                source_keywords=[call.name],
                transition_state=kind == "ts" and task == "opt",
                derivative_order={"sp": 0, "opt": 1, "gradient": 1, "freq": 2, "irc": 1}[task],
                properties=properties if isinstance(properties, list) else [str(properties)],
                options=options,
            )
        )
    result: dict[str, Any] = {"task_requests": tasks}
    name, _ = _theory(job)
    if name.startswith(("TD-", "EOM-")):
        eom = name.startswith("EOM-")
        module, key = ("cceom", "roots_per_irrep") if eom else ("scf", "tdscf_states")
        roots = _option(job, module, key)
        counts = roots if isinstance(roots, list) else [roots]
        nroots = sum(int(n) for n in counts if str(n).isdecimal())
        family = name if eom else "TDHF" if model.method == "HF" else "TDDFT"
        result["excited_state_requests"] = [
            ExcitedStateRequest(
                enabled=True,
                family=family,
                reference_method=model.method,
                nroots=nroots or None,
                options=job.options,
            )
        ]
    return result
