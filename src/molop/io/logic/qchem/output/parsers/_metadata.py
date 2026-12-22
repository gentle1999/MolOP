"""Map an echoed Q-Chem input and the reported calculation to shared QM fields."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from molop.io.base_models.DataClasses import (
    ExcitedStateRequest,
    ImplicitSolvation,
    QMBasisSet,
    QMModelChemistry,
    QMTaskRequest,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import (
    LocatedSourceSegment,
    normalize_locator_line_endings,
    normalize_parser_line_endings,
)
from molop.io.logic.qchem.output._shared import ELECTRONS, NUMBER, number
from molop.io.logic.qchem.output.locators import ORIENTATION, VERSION, principal_output
from molop.io.logic.qchem.output.parsers._paths import path_settings, reported_path_type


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
    "WB97XV",
    "WB97M-V",
    "WB97MV",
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


def _excited_request(
    rem: dict[str, str], model: QMModelChemistry, *, open_shell: bool
) -> ExcitedStateRequest | None:
    """Read the request independently of how many roots the solver prints."""
    roots = rem.get("cis_n_roots", "")
    if not roots.isdecimal() or int(roots) < 1:
        return None

    def flag(name: str, default: bool = False) -> bool:
        if name not in rem:
            return default
        return rem[name].lower() in {"true", ".true.", "yes", "1"}

    target = rem.get("cis_state_deriv", "")
    root = int(target) if target.isdecimal() and int(target) > 0 else None
    # Q-Chem 7.2.4 and 7.3.5. RPA=2 skips the preliminary CIS/TDA solve.
    rpa = 2 if rem.get("rpa") == "2" else int(flag("rpa"))
    spin_flip = flag("spin_flip")
    restricted = model.spin_treatment not in {"U", "RO"} and not open_shell and not spin_flip
    family = "TDDFT"
    if model.method in {"HF", "CIS", "TDHF", "RPA"}:
        family = "TDHF" if rpa or model.method in {"TDHF", "RPA"} else "CIS"
    properties = [
        name
        for name in (
            "sts_mom",
            "cis_moments",
            "cis_relaxed_density",
            "cis_ct_metrics",
            "state_analysis",
        )
        if flag(name)
    ]
    if not rpa and family == "TDDFT":
        properties.append("tda")
    return ExcitedStateRequest(
        enabled=True,
        family=family,
        reference_method="HF" if family in {"CIS", "TDHF"} else model.method,
        nroots=int(roots),
        root=root,
        roots=[root] if root is not None else [],
        singlets=restricted and flag("cis_singlets", True),
        triplets=restricted and flag("cis_triplets", True),
        spin_flip=spin_flip,
        follow_root=flag("state_follow"),
        source_blocks=["$rem"],
        properties=properties,
        options={
            "rpa": rpa,
            **{key: value for key, value in rem.items() if key.startswith("cis_")},
        },
    )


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


@dataclass(slots=True)
class QChemMetadataState:
    """Job-local input, reference output and already located source frames."""

    source: str
    layout: LocatedSourceSegment
    first_output: str = ""
    blocks: dict[str, str] = field(default_factory=dict)
    rem: dict[str, str] = field(default_factory=dict)

    def reference(self, index: int) -> str:
        frame = self.layout.frames[index] if self.layout.frames else self.layout.segment
        return principal_output(normalize_parser_line_endings(frame.text(self.source)))

    def path_source(self) -> tuple[str, list[int]]:
        # Preserve CRLF offsets until path reports have been matched to frames.
        segment = self.layout.segment
        text = normalize_locator_line_endings(segment.text(self.source))
        return text, [frame.start_char - segment.start_char for frame in self.layout.frames]


def read_input(state: QChemMetadataState) -> dict[str, Any]:
    first = state.reference(0)
    orientation = ORIENTATION.search(first)
    header = first[: orientation.start()] if orientation else first
    state.first_output = first[len(header) :]
    data: dict[str, Any] = {"qm_software": "Q-Chem"}
    versions = VERSION.find_named_group_values(header, "version")
    if versions:
        data["qm_software_version"] = max(versions, key=len)
    blocks = {
        item.group("name").lower(): item.group("body").strip()
        for item in _BLOCK.find_iter(header) or ()
    }
    state.blocks = blocks
    state.rem = _settings(blocks.get("rem", ""))
    molecule = blocks.get("molecule", "")
    if molecule_state := _STATE.match(molecule):
        data["charge"] = int(molecule_state.group("charge"))
        data["multiplicity"] = int(molecule_state.group("mult"))
    elif molecule.lower().startswith("read"):
        data["_read_molecule"] = True
    return data


def read_model(state: QChemMetadataState) -> dict[str, Any]:
    blocks, rem, output = state.blocks, state.rem, state.first_output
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
    if (basis_match := _BASIS.search(output)) and basis_match.group("name") != "non-standard":
        basis = basis_match.group("name")
    spin = None
    ref = _REFERENCE.search(output)
    if ref is None and "SCF" not in output:
        # A setup geometry (e.g. FSM interpolation) can precede the first SCF.
        # Stop at the first evaluation, without borrowing a later job's spin.
        for index in range(1, len(state.layout.frames)):
            evaluation = state.reference(index)
            if (ref := _REFERENCE.search(evaluation)) or "SCF" in evaluation:
                break
    if ref is not None:
        treatment = ref.group("spin").lower()
        spin = "RO" if "open" in treatment else treatment[0].upper()
    elif "unrestricted" in rem:
        spin = "U" if rem["unrestricted"].lower() in {"1", "true", "yes"} else "R"
    data: dict[str, Any] = {}
    solvent = _solvation(blocks, rem, output)
    if solvent:
        data["solvent"] = solvent
    data["model_chemistry"] = model_chemistry(
        method,
        basis,
        spin=spin,
        raw=blocks.get("rem", ""),
        output=output,
        solvent=solvent,
    )
    return data


def read_requests(
    state: QChemMetadataState, model: QMModelChemistry, multiplicity: int | None
) -> dict[str, Any]:
    rem = state.rem
    request = rem.get("jobtype") or rem.get("job_type")
    if not request:
        request = reported_path_type(state.source, state.layout.segment) or ("sp" if rem else "")
    requests = tasks(request)
    if requests:
        path_settings(requests[0], rem, state.blocks.get("scan", ""))
    data: dict[str, Any] = {"task_requests": requests}
    open_shell = multiplicity not in {None, 1}
    if multiplicity is None and (counts := ELECTRONS.search(state.first_output)):
        open_shell = counts.group("a") != counts.group("b")
    if excited := _excited_request(rem, model, open_shell=open_shell):
        data["excited_state_requests"] = [excited]
        if requests:
            requests[0].target_state = excited.root
    return data
