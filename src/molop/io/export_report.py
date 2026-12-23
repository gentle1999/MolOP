"""Structured, opt-in outcomes shared by export checks and real conversions."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from typing import Any, Literal

from molop.io.codec_exceptions import (
    MissingExportData,
    MissingOptionalDependencyError,
    UnsupportedFormatError,
)
from molop.io.codec_types import ConversionWarning
from molop.io.logic.qm.input import INPUT_FORMATS


@dataclass(frozen=True, slots=True)
class ExportFailure:
    code: str
    message: str
    missing: tuple[str, ...] = ()
    hint: str | None = None
    exception_type: str | None = None


@dataclass(frozen=True, slots=True)
class ExportOutcome:
    """The selected frames of one input form a single export operation."""

    format: str
    file_path: str | None
    status: Literal["ready", "rendered", "written", "failed"]
    frame_indices: tuple[int, ...] = ()
    output_paths: tuple[str, ...] = ()
    warnings: tuple[ConversionWarning, ...] = ()
    failure: ExportFailure | None = None
    value: str | list[str] | None = field(default=None, repr=False)

    @property
    def ok(self) -> bool:
        return self.failure is None

    @property
    def missing(self) -> tuple[str, ...]:
        return self.failure.missing if self.failure else ()

    def to_dict(self) -> dict[str, Any]:
        """Return metadata without copying or serializing the rendered payload."""
        return {
            "format": self.format,
            "file_path": self.file_path,
            "status": self.status,
            "frame_indices": self.frame_indices,
            "output_paths": self.output_paths,
            "warnings": [asdict(item) for item in self.warnings],
            "failure": asdict(self.failure) if self.failure else None,
        }


@dataclass(frozen=True, slots=True)
class ExportReport:
    """One outcome per input file, in batch order."""

    outcomes: tuple[ExportOutcome, ...]

    @property
    def ok(self) -> bool:
        return all(o.ok for o in self.outcomes)

    @property
    def failures(self) -> tuple[ExportOutcome, ...]:
        return tuple(o for o in self.outcomes if not o.ok)

    @property
    def succeeded(self) -> tuple[ExportOutcome, ...]:
        return tuple(o for o in self.outcomes if o.ok)

    @property
    def outputs(self) -> dict[str, str | list[str]]:
        """Rendered content for successful conversions. Checks retain no content."""
        return {
            o.file_path: o.value
            for o in self.outcomes
            if o.file_path is not None and o.value is not None and o.ok
        }

    def to_dict(self) -> dict[str, Any]:
        return {
            "summary": {
                "total": len(self.outcomes),
                "succeeded": len(self.succeeded),
                "failed": len(self.failures),
            },
            "outcomes": [o.to_dict() for o in self.outcomes],
        }


def export_failure(exc: Exception) -> ExportFailure:
    """Record the original failure without keeping an exception or traceback alive."""
    name = type(exc).__name__
    if isinstance(exc, MissingExportData):
        return ExportFailure("missing_data", str(exc), exc.fields, exc.hint, name)
    if isinstance(exc, UnsupportedFormatError):
        code = "unsupported_format"
    elif isinstance(exc, MissingOptionalDependencyError):
        code = "missing_dependency"
    elif isinstance(exc, FileExistsError):
        code = "output_conflict"
    elif isinstance(exc, OSError):
        code = "output_error"
    elif isinstance(exc, IndexError):
        code = "invalid_frame"
    else:
        code = "writer_error"
    return ExportFailure(code, str(exc), exception_type=name)


_STRUCTURE_WRITERS = frozenset({"xyz", "smi", *INPUT_FORMATS, "sdf", "cml", "cube"})
_ORBITAL_WRITERS = frozenset({"molden", "wfn"})
_OMITTED_RESULTS = (
    "hessian",
    "forces",
    "vibrations",
    "thermal_informations",
    "polarizability",
    "electronic_states",
    "multireference_result",
)


def export_warnings(
    target: str, frames: Sequence[Any], options: dict[str, Any]
) -> tuple[ConversionWarning, ...]:
    """Describe known data losses without probing a graph or dumping any arrays."""
    if target not in _STRUCTURE_WRITERS | _ORBITAL_WRITERS | {"fakeg"}:
        return ()
    notes = []
    omitted: set[str] = set()
    placeholders: set[str] = set()
    new_request = target in INPUT_FORMATS and options.get("method") is not None
    if new_request and str(options["method"]).strip().upper() == "B3LYP":
        detail = "B3LYP defaults can vary between programs."
        if target in {"gjf", "orcainp"}:
            detail += " Use B3LYP/G for the Gaussian variant in ORCA."
        notes.append(ConversionWarning("method_variant", detail, ("method",)))
    for frame in frames:
        wf = getattr(frame, "wavefunction", None)
        if new_request:
            for name in (
                "keywords",
                "resources_raw",
                "additional_sections",
                "sections",
                "psi4_options",
                "psi4_blocks",
                "blocks",
                "trailing_lines",
            ):
                if getattr(frame, name, None):
                    omitted.add(name)
            if getattr(frame, "product_coords", None) is not None:
                omitted.add("product_coords")
            chemistry = getattr(frame, "model_chemistry", None)
            for name in (
                "dispersion_correction",
                "solvation_model",
                "solvent",
                "relativistic",
                "auxiliary_basis_set",
            ):
                if getattr(chemistry, name, None):
                    omitted.add("model_chemistry." + name)
            for name in ("excited_state_requests", "multireference_requests"):
                if getattr(frame, name, None):
                    omitted.add(name)
        if target != "cube" and getattr(frame, "grid", None) is not None:
            omitted.add("grid")
        if target == "fakeg":
            if wf is not None:
                omitted.add("wavefunction")
            continue
        omitted.update(k for k in _OMITTED_RESULTS if getattr(frame, k, None) is not None)
        if target == "smi" and getattr(frame, "atoms", None):
            omitted.add("coords")
        if target == "xyz" and getattr(frame, "topology_reconstruction_status", None) in {
            "provided",
            "succeeded",
        }:
            omitted.add("bonds")
        energies = getattr(frame, "energies", None)
        if target != "wfn" and energies is not None:
            omitted.add("energies")
        if target in _STRUCTURE_WRITERS:
            if getattr(frame, "molecular_orbitals", None) is not None:
                omitted.add("molecular_orbitals")
            if wf is not None:
                omitted.add("wavefunction")
            continue
        if wf is None:
            continue
        if wf.energies is None:
            placeholders.add("wavefunction.energies")
        if wf.density_matrices:
            omitted.add("wavefunction.density_matrices")
        for field_name in ("overlap_matrix", "orthonormal_basis", "post_scf_norm"):
            if getattr(wf, field_name) is not None:
                omitted.add("wavefunction." + field_name)
        if (
            options.get("occupied_only")
            and wf.occupations is not None
            and (wf.occupations <= 0).any()
        ):
            omitted.add("virtual_orbitals")
        if target == "molden" and wf.virial_ratio is not None:
            omitted.add("wavefunction.virial_ratio")
        if target == "wfn":
            if any(wf.symmetries):
                omitted.add("wavefunction.symmetries")
            if wf.basis is not None and any(fn.primitive_count > 1 for fn in wf.basis.functions):
                omitted.add("wavefunction.basis.contractions")
            if wf.virial_ratio is None:
                placeholders.add("wavefunction.virial_ratio")
            if energies is None or energies.total_energy is None:
                placeholders.add("energies.total_energy")
    if omitted:
        names = tuple(sorted(omitted))
        notes.append(
            ConversionWarning("information_loss", "Not preserved: " + ", ".join(names), names)
        )
    if placeholders:
        names = tuple(sorted(placeholders))
        notes.append(
            ConversionWarning(
                "zero_placeholder",
                "Missing values written as flagged zeros: " + ", ".join(names),
                names,
            )
        )
    return tuple(notes)
