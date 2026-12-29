"""ORCA derivative and orbital files associated with a single output geometry."""

from __future__ import annotations

from typing import Any

from molop.io.base_models.DataClasses import Vibrations
from molop.io.base_models.source import DecodedSource, normalize_parser_line_endings
from molop.io.codec_types import ParseOptions
from molop.io.logic.orca.hessian.frame_parsers._orca_hessian import extract_orca_hessian
from molop.io.logic.orca.hessian.parsers.ORCAHessianFileParser import ORCAHessianFileParserDisk
from molop.io.logic.qm._merge import Orientation, check_property, merge_vibrations
from molop.io.logic.qm.frame_parsers._engrad import extract_engrad
from molop.io.logic.qm.parsers.EngradFileParser import EngradFileParserDisk
from molop.io.logic.qm.sidecars import CompanionReader, QMSidecars
from molop.io.logic.wavefunction.parsers.WavefunctionFileParser import (
    CUBE,
    MOLDEN,
    WFN,
    ORCAJSONFileParserDisk,
)
from molop.io.sidecars import SidecarTrace


def _merge_hess(
    fields: dict[str, Any],
    extra: dict[str, Any],
    orientation: Orientation,
    trace: SidecarTrace,
) -> None:
    """Validate ORCA's printed mode labels and use its more precise Hessian records."""
    if (thermal := extra.get("thermal_informations")) is not None:
        main = fields.get("thermal_informations")
        if main is None:
            fields["thermal_informations"] = thermal
            trace.provided.add("thermal_informations")
        elif main.frequency_scale_factor is None:
            trace.provided.add("thermal_informations.frequency_scale_factor")
            fields["thermal_informations"] = main.model_copy(
                update={"frequency_scale_factor": thermal.frequency_scale_factor}
            )
        else:
            trace.checked.add("thermal_informations.frequency_scale_factor")
            check_property(
                main.frequency_scale_factor,
                thermal.frequency_scale_factor,
                "frequency scale factor",
                5.1e-7,
            )

    merge_vibrations(
        fields, extra, orientation, trace, prefer_incoming=True, validate_modes=_check_modes
    )


def _check_modes(main: Vibrations, other: Vibrations, trace: SidecarTrace) -> None:
    if main.source_mode_indices != other.source_mode_indices:
        raise ValueError("inconsistent ORCA mode indices")
    for name, tolerance in (
        ("IR_intensities", 0.0051),
        ("raman_activities", 5.1e-5),
        ("raman_depolarization_ratios", 5.1e-5),
    ):
        printed, exported = getattr(main, name), getattr(other, name)
        if len(printed) and len(exported):
            check_property(printed.magnitude, exported.m_as(printed.units), name, tolerance)
            trace.checked.add("vibrations." + name)
    if main.vibration_modes and other.vibration_modes:
        trace.checked.add("vibrations.vibration_modes")
        for a, b in zip(main.vibration_modes, other.vibration_modes, strict=True):
            check_property(a.m_as("angstrom"), b.m_as("angstrom"), "normal mode vectors", 5.1e-7)


def _hess(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
    return extract_orca_hessian(normalize_parser_line_endings(source.parser_text()))


def _engrad(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
    return extract_engrad(
        source.parser_text(),
        structure_only=False,
        evidence=options.capture_source_evidence,
        program="ORCA",
    )


ORCA_SIDECARS = QMSidecars(
    (
        (
            CompanionReader(
                ORCAHessianFileParserDisk.format_id,
                ORCAHessianFileParserDisk.allowed_formats,
                _hess,
                merge_vibrations=_merge_hess,
            ),
        ),
        (
            CompanionReader(
                EngradFileParserDisk.format_id, EngradFileParserDisk.allowed_formats, _engrad
            ),
        ),
        (
            CompanionReader(
                ORCAJSONFileParserDisk.format_id,
                ORCAJSONFileParserDisk.allowed_formats,
                ORCAJSONFileParserDisk.read_sidecar,
                probe=ORCAJSONFileParserDisk.probe_file_format,
                share_ao_data=True,
            ),
            MOLDEN,
            WFN,
        ),
        (CUBE,),
    )
)
