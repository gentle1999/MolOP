"""Decode one CP2K FORCE_EVAL using the file's shared GLOBAL settings."""

from __future__ import annotations

from collections.abc import Mapping
from enum import Enum, auto
from typing import Any, cast

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext, _HasParseMethod
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.codec_exceptions import ParseError
from molop.io.logic.cp2k.input._settings import chemistry
from molop.io.logic.cp2k.input.frame_models.CP2KInpFileFrame import (
    CP2KInpFileFrameDisk,
    CP2KInpFileFrameMemory,
)
from molop.io.logic.cp2k.input.frame_parsers._geometry import geometry_fields
from molop.io.logic.cp2k.input.locators import CP2KInputJob, locate_jobs


class CP2KInpParsePhase(Enum):
    GEOMETRY = auto()
    SETTINGS = auto()
    DONE = auto()


class CP2KInpFileFrameParserMixin:
    def _run_geometry_phase(self, job: CP2KInputJob, result: ModelParseResult) -> CP2KInpParsePhase:
        parser = cast(_HasParseMethod, self)
        result.update(geometry_fields(job.force_eval, evidence=parser.capture_source_evidence))
        return (
            CP2KInpParsePhase.DONE if parser.only_extract_structure else CP2KInpParsePhase.SETTINGS
        )

    @staticmethod
    def _run_settings_phase(job: CP2KInputJob, result: ModelParseResult) -> CP2KInpParsePhase:
        result.set("cp2k_sections", job.controls())
        result.set(
            "model_chemistry",
            chemistry(job.force_eval, result.fields["kind_labels"], result.fields["atoms"]),
        )
        return CP2KInpParsePhase.DONE

    def _parse_block_to_result(self, block: str, context: FrameParseContext) -> ModelParseResult:
        result = ModelParseResult()
        if context.source_records:
            job = context.source_records["job"]
        else:
            jobs = locate_jobs(block)
            if len(jobs) != 1:
                raise ParseError("Expected one CP2K FORCE_EVAL per input frame")
            job = jobs[0]
            result.update(job.metadata(cast(_HasParseMethod, self).only_extract_structure))
        phase = CP2KInpParsePhase.GEOMETRY
        while phase is not CP2KInpParsePhase.DONE:
            if phase is CP2KInpParsePhase.GEOMETRY:
                phase = self._run_geometry_phase(job, result)
            elif phase is CP2KInpParsePhase.SETTINGS:
                phase = self._run_settings_phase(job, result)
            else:
                raise AssertionError(f"Unexpected CP2K input phase {phase!r}")
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class CP2KInpFileFrameParserMemory(
    CP2KInpFileFrameParserMixin, BaseFrameParser[CP2KInpFileFrameMemory]
):
    _file_frame_class_ = CP2KInpFileFrameMemory


class CP2KInpFileFrameParserDisk(
    CP2KInpFileFrameParserMixin, BaseFrameParser[CP2KInpFileFrameDisk]
):
    _file_frame_class_ = CP2KInpFileFrameDisk
