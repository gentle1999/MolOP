"""Parse one CP2K force evaluation without borrowing a previous geometry."""

from __future__ import annotations

from collections.abc import Mapping
from enum import Enum, auto
from typing import Any, ClassVar, cast

from molop.io.base_models.DataClasses import Energies, EnergyObservation
from molop.io.base_models.FrameParser import (
    BaseFrameParser,
    FrameParseContext,
    SidecarHandler,
    _HasParseMethod,
)
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.codec_exceptions import ParseError
from molop.io.logic.cp2k.output._properties import stress
from molop.io.logic.cp2k.output._shared import energy_value, status
from molop.io.logic.cp2k.output.frame_models.CP2KOutputFileFrame import (
    CP2KOutputFileFrameDisk,
    CP2KOutputFileFrameMemory,
)
from molop.io.logic.cp2k.output.frame_parsers._tables import forces, geometry, populations


class CP2KParsePhase(Enum):
    GEOMETRY = auto()
    ENERGY = auto()
    TABLES = auto()
    STATUS = auto()
    DONE = auto()


def _check_sidecar(text: str, fields: dict[str, Any], context: FrameParseContext) -> None:
    # The file parser has already associated the trajectory with all evaluations.
    if (
        context.parse_options
        and context.parse_options.sidecars is not True
        and not fields.get("sidecar_sources")
    ):
        raise ParseError("No matching CP2K position trajectory for the last evaluation")


class CP2KOutputFileFrameParserMixin:
    sidecar_handler: ClassVar[SidecarHandler | None] = _check_sidecar

    def _parse_block_to_result(self, text: str, context: FrameParseContext) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        evidence = parser.capture_source_evidence
        records = context.source_records or {}
        text = text[: records.get("evaluated_length")]
        result = ModelParseResult()
        kinds: list[int] = []
        phase = CP2KParsePhase.GEOMETRY
        while phase is not CP2KParsePhase.DONE:
            if phase is CP2KParsePhase.GEOMETRY:
                result.update(
                    geometry(
                        text,
                        records.get("count"),
                        structure_only=parser.only_extract_structure,
                        evidence=evidence,
                        kinds=kinds,
                    )
                )
                if (cell := records.get("cell")) is not None:
                    # The run header supplies pbc independently, including
                    # for steps with no printed vectors of their own.
                    result.set("cell", cell.vectors)
                if positions := records.get("trajectory"):
                    result.update(positions)
                phase = (
                    CP2KParsePhase.DONE if parser.only_extract_structure else CP2KParsePhase.ENERGY
                )
            elif phase is CP2KParsePhase.ENERGY:
                if (energy := energy_value(text)) is not None:
                    observations = []
                    if evidence:
                        observations.append(
                            EnergyObservation(
                                method="CP2K",
                                source_label="ENERGY| Total FORCE_EVAL",
                                value=energy,
                                quantity_semantics="total_energy",
                            )
                        )
                    result.set(
                        "energies", Energies(electronic_energy=energy, observations=observations)
                    )
                phase = CP2KParsePhase.TABLES
            elif phase is CP2KParsePhase.TABLES:
                if (tensor := stress(text)) is not None:
                    result.set("stress", tensor)
                atoms = result.fields.get("atoms", [])
                if atoms:
                    result.update(forces(text, atoms, evidence=evidence, kinds=kinds))
                    if pop := populations(text, atoms):
                        result.set("charge_spin_populations", pop)
                phase = CP2KParsePhase.STATUS
            elif phase is CP2KParsePhase.STATUS:
                result.set("status", status(text))
                if (opt := records.get("optimization")) is not None:
                    result.set("geometry_optimization_status", opt.model_copy(deep=True))
                phase = CP2KParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected CP2K phase {phase}")
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        try:
            return self._parse_block_to_result(block, context).model_data()
        except ParseError:
            raise
        except ValueError as exc:
            raise ParseError(f"Invalid CP2K output: {exc}") from exc


class CP2KOutputFileFrameParserMemory(
    CP2KOutputFileFrameParserMixin, BaseFrameParser[CP2KOutputFileFrameMemory]
):
    _file_frame_class_ = CP2KOutputFileFrameMemory


class CP2KOutputFileFrameParserDisk(
    CP2KOutputFileFrameParserMixin, BaseFrameParser[CP2KOutputFileFrameDisk]
):
    _file_frame_class_ = CP2KOutputFileFrameDisk
