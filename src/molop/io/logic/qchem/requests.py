"""Q-Chem settings used by input decks, echoed $rem sections and checkpoints."""

from __future__ import annotations

from itertools import chain
from math import isfinite
from typing import Any

from molop.io.base_models.DataClasses import (
    ExcitedStateRequest,
    ImplicitSolvation,
    QMBasisSet,
    QMModelChemistry,
    QMTaskRequest,
    ScanCoordinate,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.qm.numeric import NUMBER, number
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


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


def settings(body: str, *, strict: bool = False) -> dict[str, str]:
    settings = {}
    for line in body.splitlines():
        pair = line.partition("!")[0].partition("#")[0].replace("=", " ", 1).split()
        if not pair:
            continue
        key = pair[0].lower()
        if strict:
            if key == "job_type":
                key = "jobtype"
            if len(pair) < 2 or not key.isidentifier() or "=" in pair[1]:
                raise ParseError(f"Invalid Q-Chem $rem entry {line!r}")
            if key in settings:
                raise ParseError(f"Duplicate Q-Chem $rem entry {key!r}")
        if len(pair) >= 2:
            settings[key] = pair[1]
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


def _local_bases(body: str, role: str) -> list[QMBasisSet]:
    """Read element or one-based center headers in $basis, $aux_basis and $ecp."""
    rows = []
    records = []
    for raw in chain(body.splitlines(), ("****",)):
        line = raw.partition("!")[0].partition("#")[0].strip()
        if not line:
            continue
        if line != "****":
            rows.append(line)
            continue
        if len(rows) >= 2:
            header = rows[0].split()
            symbol = header[0].capitalize()
            if symbol in ATOMIC_NUMBERS and (
                len(header) == 1 or (len(header) == 2 and header[1].isdecimal())
            ):
                index = int(header[1]) if len(header) == 2 else 0
                # Explicit shells have no library name. Preserve their full text.
                name = rows[1] if len(rows) == 2 and len(rows[1].split()) == 1 else ""
                records.append(
                    QMBasisSet(
                        name=name,
                        role=role,
                        scope="atom" if index else "element",
                        atom_indices=[index - 1] if index else [],
                        element_symbols=[symbol],
                        raw="\n".join(rows),
                    )
                )
        rows = []
    return records


def _basis_sets(basis: str, rem: dict[str, str], blocks: dict[str, str]) -> list[QMBasisSet]:
    result = []
    for key, role in (("basis", "orbital"), ("aux_basis", "auxiliary"), ("ecp", "ecp")):
        name = basis if key == "basis" else rem.get(key, "")
        if key in blocks and (local := _local_bases(blocks[key], role)):
            result.extend(local)
        elif name and name.lower() not in {"none", "false"}:
            result.append(QMBasisSet(name=name, role=role))
    return result


def model_chemistry(
    method: str,
    basis: str,
    *,
    spin: str | None = None,
    output: str = "",
    raw: str = "",
    solvent: ImplicitSolvation | None = None,
    rem: dict[str, str] | None = None,
    blocks: dict[str, str] | None = None,
) -> QMModelChemistry:
    rem = settings(raw) if rem is None else rem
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
    return QMModelChemistry(
        method=method or None,
        method_family=family,
        functional=method if family == "DFT" else None,
        basis_set=basis or None,
        basis_sets=_basis_sets(basis, rem, blocks or {}),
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
    solvent_settings = settings(blocks.get("solvent", ""))
    name = settings(blocks.get("smx", "")).get("solvent") or solvent_settings.get("solvent")
    if model in ("", "PCM"):
        if match := _PCM.search(text):
            model = match.group("model")
        elif theory := settings(blocks.get("pcm", "")).get("theory"):
            model = theory.upper()
    epsilon = solvent_settings.get("dielectric")
    if not epsilon and (match := _EPSILON.search(text)):
        epsilon = match.group("epsilon")
    if not (model or name or epsilon):
        return None
    return ImplicitSolvation(
        solvent_model=model or None,
        solvent=name,
        solvent_epsilon=number(epsilon) if epsilon else None,
    )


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
    if task.task_type == "fsm":
        task.derivative_order = 1
        task.transition_state = True
        task.options.update({key: value for key, value in rem.items() if key.startswith("fsm_")})
    elif task.task_type == "irc":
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


def model_fields(
    blocks: dict[str, str],
    rem: dict[str, str],
    *,
    spin: str | None = None,
    output: str = "",
    reported_basis: str | None = None,
    open_shell: bool = False,
) -> dict[str, Any]:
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
    basis = reported_basis or rem.get("basis", "")
    if spin is None and "unrestricted" in rem:
        spin = (
            "U"
            if rem["unrestricted"].lower() in {"1", "true", ".true.", "yes"}
            else "RO"
            if open_shell
            else "R"
        )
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
        rem=rem,
        blocks=blocks,
    )
    return data


def request_fields(
    request: str,
    rem: dict[str, str],
    blocks: dict[str, str],
    model: QMModelChemistry,
    *,
    open_shell: bool,
) -> dict[str, Any]:
    requests = tasks(request)
    if requests:
        path_settings(requests[0], rem, blocks.get("scan", ""))
    data: dict[str, Any] = {"task_requests": requests}
    if excited := _excited_request(rem, model, open_shell=open_shell):
        data["excited_state_requests"] = [excited]
        if requests:
            requests[0].target_state = excited.root
    return data
