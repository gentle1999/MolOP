"""Translate explicit, portable calculation settings to native input requests."""

from __future__ import annotations

from typing import Any, Literal, NamedTuple, cast, get_args

from molop.io.codec_exceptions import MissingExportData
from molop.io.frame_selection import FrameSelector, normalize_frame_selector


InputTask = Literal["sp", "gradient", "opt", "freq", "opt+freq"]

InputFormat = Literal["gjf", "orcainp", "qcheminp", "psi4inp"]
INPUT_FORMATS = frozenset(get_args(InputFormat))


class InputRequest(NamedTuple):
    method: str
    basis_set: str
    task: InputTask


# Left and right columns are Gaussian and ORCA spellings. Native defaults
# (notably the B3LYP correlation variant) still belong to the target program.
_METHODS = {
    "HF": ("HF", "HF"),
    "RHF": ("RHF", "RHF"),
    "UHF": ("UHF", "UHF"),
    "B3LYP": ("B3LYP", "B3LYP"),
    "B3LYP/G": ("B3LYP", "B3LYP/G"),
    "BLYP": ("BLYP", "BLYP"),
    "BP86": ("BP86", "BP86"),
    "PBE": ("PBEPBE", "PBE"),
    "PBE0": ("PBE1PBE", "PBE0"),
    "M06": ("M06", "M06"),
    "M06-2X": ("M062X", "M06-2X"),
    "MP2": ("MP2", "MP2"),
}
_EXTRA_METHODS = {
    "ROHF",
    "CCSD",
    "CCSD(T)",
    "MP3",
    "SCS-MP2",
    "CAM-B3LYP",
    "WB97X",
    "WB97X-D",
    "WB97X-V",
    "WB97M-V",
    "M06-L",
}
_PROGRAM_METHODS = {
    "qcheminp": _EXTRA_METHODS | {"RI-MP2", "SOS-MP2", "CIS", "TDHF"},
    "psi4inp": _EXTRA_METHODS
    | {"SCF", "DF-MP2", "TD-HF", "TD-B3LYP", "TD-PBE0", "TD-CAM-B3LYP", "EOM-CCSD"},
}
_TASKS = {
    "sp": ("SP", "SP"),
    "gradient": ("Force", "EnGrad"),
    "opt": ("Opt", "Opt"),
    "freq": ("Freq", "Freq"),
    "opt+freq": ("Opt Freq", "Opt Freq"),
}
_POPLE = {
    f"{base}{diffuse}G{polarization}"
    for base in ("6-31", "6-311")
    for diffuse in ("", "+", "++")
    for polarization in ("", "*", "**", "(d)", "(d,p)")
    if (not diffuse or polarization) and (diffuse != "++" or polarization in {"**", "(d,p)"})
}
_BASES = {
    value.lower(): value
    for value in (
        "STO-3G",
        "3-21G",
        *_POPLE,
        "cc-pVDZ",
        "cc-pVTZ",
        "cc-pVQZ",
        "aug-cc-pVDZ",
        "aug-cc-pVTZ",
        "aug-cc-pVQZ",
    )
}
_DEF2 = ("SVP", "TZVP", "TZVPP", "QZVP", "QZVPP")


def validate_request_geometry(
    source: Any, target: str, options: dict[str, Any], frame: FrameSelector = -1
) -> None:
    """Check native centers before a cross-program adapter reduces them to atoms."""
    if target not in INPUT_FORMATS:
        return
    frames = getattr(source, "frames", (source,))
    for i in normalize_frame_selector(frame, len(frames), validate_range=True):
        original = frames[i]
        molecule = getattr(original, "input_geometry", None)
        if (
            molecule is not None
            and molecule.dialect != target
            and molecule.requires_native_geometry
        ):
            raise ValueError("Cross-program input cannot preserve special centers or fragments")
        if options.get("method") is None and target in {"gjf", "orcainp"}:
            continue
        if target != "gjf":
            spec = getattr(original, "molecule_specifications", None)
            if spec is not None and (
                len(spec.molecule_fragments) > 1
                or any(
                    atom.is_ghost
                    or atom.is_dummy
                    or atom.params
                    or atom.frozen_tag == "-1"
                    or atom.atom_type is not None
                    or atom.charge is not None
                    for part in spec.molecule_fragments
                    for atom in part.atom_specifications
                )
            ):
                raise ValueError(
                    "Gaussian special centers, fragments or atom settings need explicit geometry"
                )
        if target != "orcainp":
            geometry = getattr(original, "geometry", None)
            if geometry is None:
                continue
            if geometry.point_charges or any(
                atom.is_dummy
                or atom.is_ghost
                or atom.frozen
                or atom.basis_overrides
                or atom.isotope
                or atom.nuclear_charge
                or atom.fragment_id is not None
                or atom.charge is not None
                for atom in geometry
            ):
                raise ValueError("ORCA special centers or atom settings need explicit geometry")


def input_request(
    target: InputFormat,
    *,
    method: str | None,
    basis_set: str | None,
    task: InputTask | None,
    **native: object,
) -> InputRequest | None:
    """Start a fresh request only when a common option is present.

    Avoid guessing a basis from a job that may use local overrides or carrying
    over a previous job's solvent, constraints, or excited-state settings.
    """
    if method is None and basis_set is None and task is None:
        if native and target in {"qcheminp", "psi4inp"}:
            raise ValueError(f"Unsupported {target} options: {', '.join(native)}")
        return None
    option = {
        "gjf": "route_section",
        "orcainp": "keywords",
        "qcheminp": "rem",
        "psi4inp": "a Psithon input",
    }[target]
    for key, value in native.items():
        if value is not None:
            raise ValueError(
                f"Cannot combine {key} with method, basis_set or task. "
                f"Use {option} for a program-specific request."
            )
    missing = [name for name, value in (("method", method), ("basis_set", basis_set)) if not value]
    if missing:
        raise MissingExportData(
            "A common input request requires method and basis_set",
            *missing,
            hint=f"Supply both method and basis_set, or use {option}.",
        )
    if not isinstance(method, str) or not isinstance(basis_set, str):
        raise TypeError("method and basis_set must be strings")
    column = 0 if target == "gjf" else 1
    method_key = method.strip().upper()
    method_key = {"PBE1PBE": "PBE0", "PBEPBE": "PBE", "M062X": "M06-2X"}.get(method_key, method_key)
    if method_key in _PROGRAM_METHODS.get(target, set()):
        model = method_key
    elif method_key in _METHODS and not (
        target in {"qcheminp", "psi4inp"} and method_key == "B3LYP/G"
    ):
        model = _METHODS[method_key][column]
    else:
        raise ValueError(f"Unsupported common method {method!r}. Use {option} for native keywords.")
    basis = basis_set.strip()
    if basis.lower().startswith("def2"):
        suffix = basis[4:].removeprefix("-").upper()
        if suffix in _DEF2:
            basis = ("Def2" if target == "gjf" else "def2-") + suffix
        else:
            raise ValueError(
                f"Unsupported def2 basis_set {basis!r}. Use {option} for native keywords."
            )
    elif basis.lower() in _BASES:
        basis = _BASES[basis.lower()]
    else:
        raise ValueError(
            f"Unsupported common basis_set {basis!r}. Use {option} for native keywords."
        )
    task_key = task.strip().lower() if isinstance(task, str) else "sp" if task is None else ""
    if task_key not in _TASKS:
        raise ValueError(f"Unsupported task {task!r}. Choose {', '.join(_TASKS)} or use {option}.")
    return InputRequest(model, basis, cast(InputTask, task_key))


def input_keywords(
    target: Literal["gjf", "orcainp"],
    *,
    method: str | None,
    basis_set: str | None,
    task: InputTask | None,
    **native: object,
) -> str | None:
    request = input_request(target, method=method, basis_set=basis_set, task=task, **native)
    if request is None:
        return None
    model, basis, task_key = request
    action = _TASKS[task_key][0 if target == "gjf" else 1]
    if target == "gjf":
        return f"#p {model}/{basis} {action}"
    return f"{model} {basis} {action}"
