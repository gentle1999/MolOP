"""Decode one OUTCAR ionic step."""

from __future__ import annotations

from collections.abc import Mapping
from enum import Enum, auto
from typing import Any, cast

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext, _HasParseMethod
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.vasp.output._shared import job_status
from molop.io.logic.vasp.output.frame_models.VASPOutputFileFrame import (
    VASPOutputFileFrameDisk,
    VASPOutputFileFrameMemory,
)
from molop.io.logic.vasp.output.frame_parsers._geometry import geometry
from molop.io.logic.vasp.output.frame_parsers._properties import (
    ionic_energies,
    optimization,
    response,
)
from molop.io.logic.vasp.output.locators import ITERATION, ionic_step_end


class VASPOutputParsePhase(Enum):
    GEOMETRY = auto()
    ENERGIES = auto()
    RESPONSE = auto()
    STATUS = auto()
    DONE = auto()


class VASPOutputFileFrameParserMixin:
    def _parse_block_to_result(self, block: str, context: FrameParseContext) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        evidence = parser.capture_source_evidence
        result = ModelParseResult()
        phase = VASPOutputParsePhase.GEOMETRY
        options = context.additional_data["model_chemistry"].options
        offset = 0
        while phase is not VASPOutputParsePhase.DONE:
            if phase is VASPOutputParsePhase.GEOMETRY:
                fields, offset = geometry(
                    block,
                    context.source_records or {},
                    structure_only=parser.only_extract_structure,
                    evidence=evidence,
                )
                result.update(fields)
                phase = (
                    VASPOutputParsePhase.DONE
                    if parser.only_extract_structure
                    else VASPOutputParsePhase.ENERGIES
                )
            elif phase is VASPOutputParsePhase.ENERGIES:
                # Keep a trailing, incomplete electronic loop in the raw
                # source and file status but out of the last evaluated step.
                if "forces" in result.fields:
                    block = block[: ionic_step_end(block, offset, len(block))]
                elif ITERATION.search(block, offset):
                    phase = VASPOutputParsePhase.STATUS
                    continue
                result.update(ionic_energies(block, offset, evidence=evidence))
                phase = VASPOutputParsePhase.RESPONSE
            elif phase is VASPOutputParsePhase.RESPONSE:
                result.update(response(block, isif=options.get("ISIF")))
                phase = VASPOutputParsePhase.STATUS
            elif phase is VASPOutputParsePhase.STATUS:
                result.set("status", job_status(block))
                if any(
                    task.task_type == "opt" for task in context.additional_data["task_requests"]
                ):
                    result.set(
                        "geometry_optimization_status",
                        optimization(block, result.fields.get("forces"), options.get("EDIFFG")),
                    )
                phase = VASPOutputParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected VASP ionic step phase {phase!r}")
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class VASPOutputFileFrameParserMemory(
    VASPOutputFileFrameParserMixin, BaseFrameParser[VASPOutputFileFrameMemory]
):
    _file_frame_class_ = VASPOutputFileFrameMemory


class VASPOutputFileFrameParserDisk(
    VASPOutputFileFrameParserMixin, BaseFrameParser[VASPOutputFileFrameDisk]
):
    _file_frame_class_ = VASPOutputFileFrameDisk
