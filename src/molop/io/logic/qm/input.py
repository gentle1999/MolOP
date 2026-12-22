"""Translate explicit, portable calculation settings to one native keyword line."""

from __future__ import annotations

from typing import Any, Literal

from molop.io.codec_exceptions import MissingExportData
from molop.io.frame_selection import FrameSelector, normalize_frame_selector


InputTask = Literal["sp", "gradient", "opt", "freq", "opt+freq"]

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
    if target not in {"gjf", "orcainp"} or options.get("method") is None:
        return
    frames = getattr(source, "frames", (source,))
    for i in normalize_frame_selector(frame, len(frames), validate_range=True):
        if target == "orcainp":
            spec = getattr(frames[i], "molecule_specifications", None)
            if spec is None:
                continue
            if len(spec.molecule_fragments) > 1 or any(
                atom.is_ghost
                or atom.is_dummy
                or atom.params
                or atom.frozen_tag == "-1"
                or atom.atom_type is not None
                or atom.charge is not None
                for part in spec.molecule_fragments
                for atom in part.atom_specifications
            ):
                raise ValueError(
                    "Gaussian special centers, fragments or atom settings need explicit ORCA geometry"
                )
        else:
            geometry = getattr(frames[i], "geometry", None)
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
                raise ValueError(
                    "ORCA special centers or atom settings need explicit Gaussian geometry"
                )


def input_keywords(
    target: Literal["gjf", "orcainp"],
    *,
    method: str | None,
    basis_set: str | None,
    task: InputTask | None,
    **native: object,
) -> str | None:
    """Start a fresh request only when a common option is present.

    Avoid guessing a basis from a job that may use local overrides or carrying
    over a previous job's solvent, constraints, or excited-state settings.
    """
    if method is None and basis_set is None and task is None:
        return None
    option = "route_section" if target == "gjf" else "keywords"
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
    if method_key not in _METHODS:
        raise ValueError(f"Unsupported common method {method!r}. Use {option} for native keywords.")
    model = _METHODS[method_key][column]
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
    action = _TASKS[task_key][column]
    if target == "gjf":
        return f"#p {model}/{basis} {action}"
    return f"{model} {basis} {action}"
