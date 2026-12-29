"""Common checks for a requested calculation and a transfer of molecular geometry."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any, Literal, NamedTuple, cast, get_args

from molop.io.codec_exceptions import MissingExportData
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.frame_selection import FrameSelector, normalize_frame_selector
from molop.io.logic.qm._writer_data import MODEL_CHEMISTRY


InputTask = Literal["sp", "gradient", "opt", "freq", "opt+freq"]


class InputRequest(NamedTuple):
    method: str
    basis_set: str
    task: InputTask


COMMON_METHODS = frozenset(
    {
        "HF",
        "RHF",
        "UHF",
        "B3LYP",
        "BLYP",
        "BP86",
        "PBE",
        "PBE0",
        "M06",
        "M06-2X",
        "MP2",
    }
)
EXTENDED_METHODS = COMMON_METHODS | {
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
    """Reject a transfer that would lose centers before projecting a Cartesian geometry."""
    from molop.io.codecs.input_sources import INPUT_SOURCES
    from molop.io.logic.qm.input_geometry import InputGeometry

    destination = next((item for item in INPUT_SOURCES if item.format_id == target), None)
    if destination and not destination.uses_source_geometry(options):
        return
    frames = getattr(source, "frames", (source,))
    for i in normalize_frame_selector(frame, len(frames), validate_range=True):
        original = frames[i]
        molecule = getattr(original, "input_geometry", None)
        if isinstance(molecule, Mapping):
            molecule = InputGeometry.model_validate(molecule)
        if (
            molecule is not None
            and molecule.dialect != target
            and molecule.requires_native_geometry
        ):
            raise ValueError("Cross-program input cannot preserve special centers or fragments")
        if destination and not destination.uses_source_positions(options):
            continue
        for item in INPUT_SOURCES:
            if item.format_id != target:
                item.validate_cartesian_export(original)


def request_geometry_paths(
    target: str, options: Mapping[str, Any], *, source: StoredFields | None = None
) -> frozenset[str]:
    """Source records inspected by the transfer checks, including currently absent ones."""
    from molop.io.codecs.input_sources import INPUT_SOURCES
    from molop.io.logic.qm.input_geometry import InputGeometry

    destination = next((item for item in INPUT_SOURCES if item.format_id == target), None)
    if destination and not destination.uses_source_geometry(options):
        return frozenset()
    # InputGeometry.requires_native_geometry reads center flags and fragment
    # counts. A raw mapping must first pass validation of the entire record.
    if isinstance(getattr(source, "input_geometry", None), InputGeometry):
        paths = frozenset(
            {
                "input_geometry.dialect",
                "input_geometry.read",
                "input_geometry.fragments.centers.atomic_number",
                "input_geometry.fragments.centers.is_ghost",
                "input_geometry.fragments.centers.label",
            }
        )
    else:
        paths = frozenset({"input_geometry"})
    if destination and not destination.uses_source_positions(options, validating=False):
        return paths
    return paths.union(
        *(item.cartesian_paths(source) for item in INPUT_SOURCES if item.format_id != target)
    )


@dataclass(frozen=True, slots=True)
class InputVocabulary:
    """Native spellings and accepted methods declared by a molecular input renderer."""

    native_option: str
    methods: frozenset[str]
    spellings: Mapping[str, str] = field(default_factory=dict)
    def2_prefix: str = "def2-"


def input_request(
    vocabulary: InputVocabulary,
    *,
    method: str | None,
    basis_set: str | None,
    task: InputTask | None,
    **native: object,
) -> InputRequest | None:
    """Keep native directives distinct from a new, complete calculation request."""
    if method is None and basis_set is None and task is None:
        return None
    option = vocabulary.native_option
    for key, value in native.items():
        if value is not None:
            raise ValueError(
                f"Cannot combine {key} with method, basis_set or task. "
                f"Use {option} for a program-specific request."
            )
    missing = MODEL_CHEMISTRY.missing({"method": method, "basis_set": basis_set})
    if missing:
        raise MissingExportData(
            "A common input request requires method and basis_set",
            *missing,
            hint=f"Supply both method and basis_set, or use {option}.",
        )
    if not isinstance(method, str) or not isinstance(basis_set, str):
        raise TypeError("method and basis_set must be strings")

    from molop.io.codecs.input_sources import METHOD_ALIASES

    method_key = method.strip().upper()
    method_key = METHOD_ALIASES.get(method_key, method_key)
    if method_key not in vocabulary.methods:
        raise ValueError(f"Unsupported common method {method!r}. Use {option} for native keywords.")
    model = vocabulary.spellings.get(method_key, method_key)
    basis = basis_set.strip()
    if basis.lower().startswith("def2"):
        suffix = basis[4:].removeprefix("-").upper()
        if suffix in _DEF2:
            basis = vocabulary.def2_prefix + suffix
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
    tasks = get_args(InputTask)
    if task_key not in tasks:
        raise ValueError(f"Unsupported task {task!r}. Choose {', '.join(tasks)} or use {option}.")
    return InputRequest(model, basis, cast(InputTask, task_key))
