from __future__ import annotations

from collections.abc import Iterator, Mapping
from enum import Enum, auto
from typing import Any, ClassVar, cast

from molop.io.base_models.FrameParser import (
    BaseFrameParser,
    FrameParseContext,
    SidecarHandler,
    _HasParseMethod,
)
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.qchem.output._shared import job_status, timing
from molop.io.logic.qchem.output.frame_models.QChemFileFrame import (
    QChemFileFrameDisk,
    QChemFileFrameMemory,
)
from molop.io.logic.qchem.output.frame_parsers._energies import energies
from molop.io.logic.qchem.output.frame_parsers._excited import electronic_states
from molop.io.logic.qchem.output.frame_parsers._geometry import derivatives, geometry, optimization
from molop.io.logic.qchem.output.frame_parsers._orbitals import orbital_fields
from molop.io.logic.qchem.output.frame_parsers._properties import properties
from molop.io.logic.qchem.output.frame_parsers._sections import QChemSections
from molop.io.logic.qchem.output.frame_parsers._vibrations import thermochemistry, vibrations
from molop.io.logic.qchem.output.locators import principal_output
from molop.io.logic.qchem.output.parsers._checkpoint import QCHEM_CHECKPOINT
from molop.io.logic.qm.sidecars import QMSidecars
from molop.io.logic.wavefunction.parsers.WavefunctionFileParser import CUBE, MOLDEN, WFN


class QChemParsePhase(Enum):
    CHECKPOINT = auto()
    ORIENTATION = auto()
    INDEX = auto()
    ENERGIES = auto()
    ORBITALS = auto()
    EXCITED = auto()
    PROPERTIES = auto()
    DERIVATIVES = auto()
    VIBRATIONS = auto()
    THERMOCHEM = auto()
    OPTIMIZATION = auto()
    STATUS = auto()
    DONE = auto()


_TABLE_PHASES = (
    (QChemParsePhase.ENERGIES, {"energy"}),
    (QChemParsePhase.ORBITALS, {"levels"}),
    (QChemParsePhase.EXCITED, {"excited"}),
    (QChemParsePhase.PROPERTIES, {"analysis", "population", "solvent", "spin", "dipole"}),
    (QChemParsePhase.DERIVATIVES, {"derivative"}),
    (QChemParsePhase.VIBRATIONS, {"mode"}),
    (QChemParsePhase.THERMOCHEM, {"thermo"}),
    (QChemParsePhase.OPTIMIZATION, {"metric", "decision"}),
)


class QChemFileFrameParserMixin:
    sidecar_handler: ClassVar[SidecarHandler | None] = QMSidecars(
        ((QCHEM_CHECKPOINT.companion(), MOLDEN, WFN), (CUBE,)),
        compare_spin=True,
        # Symmetry-resolved levels are printed to three decimals in hartree.
        orbital_atol=5.1e-4,
    )

    def _run_orientation_phase(
        self, state: QChemSections, result: ModelParseResult
    ) -> QChemParsePhase:
        parser = cast(_HasParseMethod, self)
        fields, state.text = geometry(
            principal_output(state.text), evidence=parser.capture_source_evidence
        )
        result.update(fields)
        if parser.only_extract_structure:
            return QChemParsePhase.DONE
        return QChemParsePhase.INDEX

    @staticmethod
    def _run_index_phase(state: QChemSections) -> Iterator[QChemParsePhase]:
        """Resolve dependencies independently of print order and skip missing tables."""
        state.locate()
        for phase, names in _TABLE_PHASES:
            if not names.isdisjoint(state.spans):
                yield phase
        yield QChemParsePhase.STATUS
        yield QChemParsePhase.DONE

    def _run_checkpoint_phase(
        self, text: str, context: FrameParseContext, result: ModelParseResult
    ) -> QChemParsePhase:
        parser = cast(_HasParseMethod, self)
        assert context.source_records is not None
        result.update(
            QCHEM_CHECKPOINT.results(
                text,
                context.source_records,
                structure_only=parser.only_extract_structure,
                evidence=parser.capture_source_evidence,
            )
        )
        return QChemParsePhase.DONE

    def _parse_block_to_result(self, text: str, context: FrameParseContext) -> ModelParseResult:
        result = ModelParseResult()
        evidence = cast(_HasParseMethod, self).capture_source_evidence
        model = context.additional_data.get("model_chemistry")
        state = QChemSections(text)
        phases: Iterator[QChemParsePhase] = iter(())
        phase = (
            QChemParsePhase.CHECKPOINT
            if context.source_records is not None
            else QChemParsePhase.ORIENTATION
        )
        while phase is not QChemParsePhase.DONE:
            if phase is QChemParsePhase.CHECKPOINT:
                phase = self._run_checkpoint_phase(text, context, result)
                continue
            if phase is QChemParsePhase.ORIENTATION:
                phase = self._run_orientation_phase(state, result)
                continue

            atoms = result.fields["atoms"]
            if phase is QChemParsePhase.INDEX:
                phases = self._run_index_phase(state)
            elif phase is QChemParsePhase.ENERGIES:
                if values := energies(state, getattr(model, "method", None), evidence=evidence):
                    result.set("energies", values)
            elif phase is QChemParsePhase.ORBITALS:
                result.update(orbital_fields(state, atoms, getattr(model, "spin_treatment", None)))
            elif phase is QChemParsePhase.EXCITED:
                requested = context.additional_data.get("excited_state_requests", ())
                full_response = any(r.options.get("rpa") for r in requested)
                if (states := electronic_states(state, full_response=full_response)) is not None:
                    result.set("electronic_states", states)
            elif phase is QChemParsePhase.PROPERTIES:
                result.update(properties(state, atoms, result.fields.get("electronic_states")))
            elif phase is QChemParsePhase.DERIVATIVES:
                result.update(derivatives(state, len(atoms), evidence=evidence))
            elif phase is QChemParsePhase.VIBRATIONS:
                if spectrum := vibrations(state, atoms):
                    result.set("vibrations", spectrum)
            elif phase is QChemParsePhase.THERMOCHEM:
                result.update(thermochemistry(state, atoms))
            elif phase is QChemParsePhase.OPTIMIZATION:
                if opt := optimization(state):
                    result.set("geometry_optimization_status", opt)
            elif phase is QChemParsePhase.STATUS:
                result.set("status", job_status(state.text))
                if "timing" in state.spans:
                    result.update(timing(state.text))
            else:
                raise AssertionError(f"Unexpected Q-Chem frame parse phase: {phase!r}")
            phase = next(phases)
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class QChemFileFrameParserMemory(QChemFileFrameParserMixin, BaseFrameParser[QChemFileFrameMemory]):
    _file_frame_class_ = QChemFileFrameMemory


class QChemFileFrameParserDisk(QChemFileFrameParserMixin, BaseFrameParser[QChemFileFrameDisk]):
    _file_frame_class_ = QChemFileFrameDisk


class QChemFchkFileFrameParserMemory(QChemFileFrameParserMemory):
    sidecar_handler: ClassVar[SidecarHandler | None] = None


class QChemFchkFileFrameParserDisk(QChemFileFrameParserDisk):
    sidecar_handler: ClassVar[SidecarHandler | None] = None
