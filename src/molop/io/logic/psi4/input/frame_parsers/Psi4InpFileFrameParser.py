"""Materialize just the selected Psithon requests."""

from collections.abc import Mapping
from enum import Enum, auto
from typing import Any, cast

from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext, _HasParseMethod
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.psi4.input.frame_models.Psi4InpFileFrame import (
    Psi4InpFileFrameDisk,
    Psi4InpFileFrameMemory,
)
from molop.io.logic.psi4.input.frame_parsers._semantics import model_fields, request_fields
from molop.io.logic.psi4.input.locators import Request, locate_jobs
from molop.io.logic.qm.molecular_input import geometry_fields, read_geometry


class Psi4InpParsePhase(Enum):
    GEOMETRY = auto()
    SETTINGS = auto()
    MODEL = auto()
    DRIVERS = auto()
    DONE = auto()


class Psi4InpFileFrameParserMixin:
    def _run_geometry_phase(
        self, job: Request, inherited: bool, result: ModelParseResult
    ) -> Psi4InpParsePhase:
        parser = cast(_HasParseMethod, self)
        geometry = read_geometry(job.molecule.body, "psi4inp")
        result.update(geometry_fields(geometry, evidence=parser.capture_source_evidence))
        if parser.capture_source_evidence and inherited:
            result.set("coordinate_source", "inherited")
        result.set("molecule_name", job.molecule.name)
        result.set("molecule_start", job.molecule.start)
        return (
            Psi4InpParsePhase.DONE if parser.only_extract_structure else Psi4InpParsePhase.SETTINGS
        )

    @staticmethod
    def _run_settings_phase(job: Request, result: ModelParseResult) -> Psi4InpParsePhase:
        result.update(
            {
                "psi4_options": job.options,
                "psi4_blocks": job.blocks,
                "memory_spec": job.memory,
                "drivers": job.drivers,
            }
        )
        return Psi4InpParsePhase.MODEL

    def _parse_block_to_result(self, block: str, context: FrameParseContext) -> ModelParseResult:
        if records := context.source_records:
            job = records["request"]
            inherited = records["inherited"]
        else:
            (layout,) = locate_jobs(block)
            job = layout.request
            inherited = False
        result = ModelParseResult()
        phase = Psi4InpParsePhase.GEOMETRY
        while phase is not Psi4InpParsePhase.DONE:
            if phase is Psi4InpParsePhase.GEOMETRY:
                phase = self._run_geometry_phase(job, inherited, result)
            elif phase is Psi4InpParsePhase.SETTINGS:
                phase = self._run_settings_phase(job, result)
            elif phase is Psi4InpParsePhase.MODEL:
                result.update(model_fields(job))
                phase = Psi4InpParsePhase.DRIVERS
            elif phase is Psi4InpParsePhase.DRIVERS:
                result.update(request_fields(job, result.fields["model_chemistry"]))
                phase = Psi4InpParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected Psi4 input phase {phase!r}")
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class Psi4InpFileFrameParserMemory(
    Psi4InpFileFrameParserMixin, BaseFrameParser[Psi4InpFileFrameMemory]
):
    _file_frame_class_ = Psi4InpFileFrameMemory


class Psi4InpFileFrameParserDisk(
    Psi4InpFileFrameParserMixin, BaseFrameParser[Psi4InpFileFrameDisk]
):
    _file_frame_class_ = Psi4InpFileFrameDisk
