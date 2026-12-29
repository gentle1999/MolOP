"""Read a single evaluated geometry and its printed results."""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from enum import Enum, auto
from typing import Any, ClassVar, cast

from molop.io.base_models.DataClasses import QMModelChemistry
from molop.io.base_models.FrameParser import (
    BaseFrameParser,
    FrameParseContext,
    SidecarHandler,
    _HasParseMethod,
)
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.pyscf.output._shared import job_status
from molop.io.logic.pyscf.output.frame_models.PySCFFileFrame import (
    PySCFFileFrameDisk,
    PySCFFileFrameMemory,
)
from molop.io.logic.pyscf.output.frame_parsers._derivatives import derivatives
from molop.io.logic.pyscf.output.frame_parsers._energies import energies
from molop.io.logic.pyscf.output.frame_parsers._excited import excited
from molop.io.logic.pyscf.output.frame_parsers._geometry import geometry
from molop.io.logic.pyscf.output.frame_parsers._orbitals import orbitals
from molop.io.logic.pyscf.output.frame_parsers._properties import properties
from molop.io.logic.pyscf.output.frame_parsers._sections import PySCFSections
from molop.io.logic.pyscf.output.frame_parsers._vibrations import vibrations
from molop.io.logic.pyscf.output.locators import output_start
from molop.io.logic.qm.sidecars import QMSidecars
from molop.io.logic.wavefunction.parsers.WavefunctionFileParser import CUBE, MOLDEN, WFN


class PySCFParsePhase(Enum):
    GEOMETRY = auto()
    INDEX = auto()
    ENERGY = auto()
    ORBITALS = auto()
    PROPERTIES = auto()
    DERIVATIVES = auto()
    VIBRATIONS = auto()
    EXCITED = auto()
    STATUS = auto()
    DONE = auto()


_TABLE_PHASES = (
    (PySCFParsePhase.ENERGY, {"energy", "summary"}),
    (PySCFParsePhase.ORBITALS, {"levels"}),
    (PySCFParsePhase.PROPERTIES, {"charges", "spins", "moment"}),
    (PySCFParsePhase.DERIVATIVES, {"gradient", "opt"}),
    (PySCFParsePhase.VIBRATIONS, {"modes", "thermo"}),
    (PySCFParsePhase.EXCITED, {"excitation", "eom"}),
)


class PySCFFileFrameParserMixin:
    sidecar_handler: ClassVar[SidecarHandler | None] = QMSidecars(((MOLDEN, WFN), (CUBE,)))

    def _run_geometry_phase(
        self, state: PySCFSections, records: Mapping[str, Any], result: ModelParseResult
    ) -> PySCFParsePhase:
        parser = cast(_HasParseMethod, self)
        result.update(geometry(state.text, records, evidence=parser.capture_source_evidence))
        return PySCFParsePhase.DONE if parser.only_extract_structure else PySCFParsePhase.INDEX

    @staticmethod
    def _run_index_phase(state: PySCFSections) -> Iterator[PySCFParsePhase]:
        state.locate()
        for phase, headers in _TABLE_PHASES:
            if not headers.isdisjoint(state.spans):
                yield phase
        yield PySCFParsePhase.STATUS
        yield PySCFParsePhase.DONE

    def _parse_block_to_result(self, text: str, context: FrameParseContext) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        result = ModelParseResult()
        evidence = parser.capture_source_evidence
        model = context.additional_data.get("model_chemistry") or QMModelChemistry()
        records = context.source_records or {}
        state = PySCFSections(text[output_start(text, 0, len(text)) :])
        phase = PySCFParsePhase.GEOMETRY
        phases: Iterator[PySCFParsePhase] = iter(())
        while phase is not PySCFParsePhase.DONE:
            if phase is PySCFParsePhase.GEOMETRY:
                phase = self._run_geometry_phase(state, records, result)
                continue
            atoms = result.fields.get("atoms", [])
            if phase is PySCFParsePhase.INDEX:
                phases = self._run_index_phase(state)
            elif phase is PySCFParsePhase.ENERGY:
                result.update(energies(state, model, evidence=evidence))
            elif phase is PySCFParsePhase.ORBITALS:
                result.update(orbitals(state, model, records.get("nao"), atoms))
            elif phase is PySCFParsePhase.PROPERTIES:
                result.update(properties(state, atoms))
            elif phase is PySCFParsePhase.DERIVATIVES:
                result.update(
                    derivatives(
                        state,
                        atoms,
                        records.get("thresholds", {}),
                        evidence=evidence,
                    )
                )
            elif phase is PySCFParsePhase.VIBRATIONS:
                result.update(vibrations(state, atoms))
            elif phase is PySCFParsePhase.EXCITED:
                result.update(excited(state))
            elif phase is PySCFParsePhase.STATUS:
                result.set("status", job_status(state.text))
            else:
                raise AssertionError(f"Unexpected PySCF frame phase {phase!r}")
            phase = next(phases)
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class PySCFFileFrameParserMemory(PySCFFileFrameParserMixin, BaseFrameParser[PySCFFileFrameMemory]):
    _file_frame_class_ = PySCFFileFrameMemory


class PySCFFileFrameParserDisk(PySCFFileFrameParserMixin, BaseFrameParser[PySCFFileFrameDisk]):
    _file_frame_class_ = PySCFFileFrameDisk
