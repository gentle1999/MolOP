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
from molop.io.logic.psi4.output._shared import job_status, timing
from molop.io.logic.psi4.output.frame_models.Psi4FileFrame import (
    Psi4FileFrameDisk,
    Psi4FileFrameMemory,
)
from molop.io.logic.psi4.output.frame_parsers._energies import energies
from molop.io.logic.psi4.output.frame_parsers._excited import electronic_states
from molop.io.logic.psi4.output.frame_parsers._geometry import derivatives, geometry, optimization
from molop.io.logic.psi4.output.frame_parsers._orbitals import orbital_levels
from molop.io.logic.psi4.output.frame_parsers._printed_orbitals import printed_orbitals
from molop.io.logic.psi4.output.frame_parsers._properties import properties
from molop.io.logic.psi4.output.frame_parsers._sections import Psi4Sections
from molop.io.logic.psi4.output.frame_parsers._vibrations import thermochemistry, vibrations
from molop.io.logic.psi4.output.locators import principal_output
from molop.io.logic.psi4.output.parsers._checkpoint import (
    PSI4_CHECKPOINT,
    prefer_checkpoint_orbitals,
)
from molop.io.logic.qm.sidecars import QMSidecars
from molop.io.logic.wavefunction.parsers._tables import attach_wavefunction
from molop.io.logic.wavefunction.parsers.WavefunctionFileParser import CUBE, MOLDEN, WFN


class Psi4ParsePhase(Enum):
    CHECKPOINT = auto()
    GEOMETRY = auto()
    INDEX = auto()
    ENERGY = auto()
    ORBITALS = auto()
    EXCITATIONS = auto()
    PROPERTIES = auto()
    DERIVATIVES = auto()
    OPTIMIZATION = auto()
    VIBRATIONS = auto()
    THERMOCHEMISTRY = auto()
    STATUS = auto()
    DONE = auto()


_TABLE_PHASES = (
    (Psi4ParsePhase.ENERGY, {"energy"}),
    (Psi4ParsePhase.ORBITALS, {"levels"}),
    (Psi4ParsePhase.EXCITATIONS, {"excited", "eom"}),
    (Psi4ParsePhase.PROPERTIES, {"charges", "bonds", "spin", "moments"}),
    (Psi4ParsePhase.DERIVATIVES, {"gradient", "hessian"}),
    (Psi4ParsePhase.VIBRATIONS, {"mode", "thermal_modes"}),
    (Psi4ParsePhase.THERMOCHEMISTRY, {"thermo"}),
    (Psi4ParsePhase.OPTIMIZATION, {"convergence", "decision"}),
)


class Psi4FileFrameParserMixin:
    sidecar_handler: ClassVar[SidecarHandler | None] = QMSidecars(
        (
            (PSI4_CHECKPOINT.companion(prefer_orbitals=prefer_checkpoint_orbitals), MOLDEN, WFN),
            (CUBE,),
        ),
        compare_spin=True,
    )

    def _run_geometry_phase(self, state: Psi4Sections, result: ModelParseResult) -> Psi4ParsePhase:
        parser = cast(_HasParseMethod, self)
        result.update(
            geometry(
                state.text,
                structure_only=parser.only_extract_structure,
                evidence=parser.capture_source_evidence,
            )
        )
        return Psi4ParsePhase.DONE if parser.only_extract_structure else Psi4ParsePhase.INDEX

    @staticmethod
    def _run_index_phase(state: Psi4Sections) -> Iterator[Psi4ParsePhase]:
        state.locate()
        for phase, headers in _TABLE_PHASES:
            if not headers.isdisjoint(state.spans):
                yield phase
        yield Psi4ParsePhase.STATUS
        yield Psi4ParsePhase.DONE

    def _parse_block_to_result(self, text: str, context: FrameParseContext) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        evidence = parser.capture_source_evidence
        result = ModelParseResult()
        model = context.additional_data.get("model_chemistry") or QMModelChemistry()
        state = Psi4Sections(principal_output(text) if context.source_records is None else text)
        temperatures: list[float] = []
        phases: Iterator[Psi4ParsePhase] = iter(())
        phase = (
            Psi4ParsePhase.CHECKPOINT
            if context.source_records is not None
            else Psi4ParsePhase.GEOMETRY
        )
        while phase is not Psi4ParsePhase.DONE:
            if phase is Psi4ParsePhase.CHECKPOINT:
                assert context.source_records is not None
                result.update(
                    PSI4_CHECKPOINT.results(
                        text,
                        context.source_records,
                        structure_only=parser.only_extract_structure,
                        evidence=evidence,
                    )
                )
                phase = Psi4ParsePhase.DONE
                continue
            if phase is Psi4ParsePhase.GEOMETRY:
                phase = self._run_geometry_phase(state, result)
                continue

            atoms = result.fields["atoms"]
            if phase is Psi4ParsePhase.INDEX:
                phases = self._run_index_phase(state)
            elif phase is Psi4ParsePhase.ENERGY:
                if values := energies(state, model, evidence=evidence):
                    result.set("energies", values)
            elif phase is Psi4ParsePhase.ORBITALS:
                if (orbitals := orbital_levels(state)) is not None:
                    result.set("molecular_orbitals", orbitals)
                    if "printed" in state.spans:
                        attach_wavefunction(
                            result.fields, printed_orbitals(state, atoms, orbitals), index_base=1
                        )
            elif phase is Psi4ParsePhase.EXCITATIONS:
                states = electronic_states(state, model, result.fields.get("molecular_orbitals"))
                if states is not None:
                    result.set("electronic_states", states)
            elif phase is Psi4ParsePhase.PROPERTIES:
                result.update(properties(state, atoms))
            elif phase is Psi4ParsePhase.DERIVATIVES:
                result.update(derivatives(state, len(atoms), evidence=evidence))
            elif phase is Psi4ParsePhase.OPTIMIZATION:
                if opt := optimization(state):
                    result.set("geometry_optimization_status", opt)
            elif phase is Psi4ParsePhase.VIBRATIONS:
                modes, temperatures = vibrations(state, atoms)
                if modes is not None:
                    result.set("vibrations", modes)
            elif phase is Psi4ParsePhase.THERMOCHEMISTRY:
                result.update(thermochemistry(state, temperatures))
            elif phase is Psi4ParsePhase.STATUS:
                result.set("status", job_status(state.text))
                if "Psi4 wall time" in state.text:
                    result.update(timing(state.text))
            else:
                raise AssertionError(f"Unexpected Psi4 frame parse phase {phase!r}")
            phase = next(phases)
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class Psi4FileFrameParserMemory(Psi4FileFrameParserMixin, BaseFrameParser[Psi4FileFrameMemory]):
    _file_frame_class_ = Psi4FileFrameMemory


class Psi4FileFrameParserDisk(Psi4FileFrameParserMixin, BaseFrameParser[Psi4FileFrameDisk]):
    _file_frame_class_ = Psi4FileFrameDisk


class Psi4FchkFileFrameParserMemory(Psi4FileFrameParserMemory):
    sidecar_handler: ClassVar[SidecarHandler | None] = None


class Psi4FchkFileFrameParserDisk(Psi4FileFrameParserDisk):
    sidecar_handler: ClassVar[SidecarHandler | None] = None
