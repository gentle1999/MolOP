"""CP2K Quickstep run headers and evaluated steps."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from enum import Enum, auto
from typing import TYPE_CHECKING, Any, ClassVar

from molop.io.base_models.DataClasses import QMModelChemistry
from molop.io.base_models.FileParser import (
    BaseFileParserDisk,
    BaseFileParserMemory,
    _FileParseState,
)
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import ParseError
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.cp2k.common import cp2k_task
from molop.io.logic.cp2k.output._properties import optimization
from molop.io.logic.cp2k.output._shared import cell_vectors, status
from molop.io.logic.cp2k.output.frame_models.CP2KOutputFileFrame import (
    CP2KOutputFileFrameDisk,
    CP2KOutputFileFrameMemory,
)
from molop.io.logic.cp2k.output.frame_parsers.CP2KOutputFileFrameParser import (
    CP2KOutputFileFrameParserDisk,
    CP2KOutputFileFrameParserMemory,
)
from molop.io.logic.cp2k.output.locators import CP2KRun, check_output, locate_runs
from molop.io.logic.cp2k.output.models.CP2KOutputFile import (
    CP2KOutputFileDisk,
    CP2KOutputFileMemory,
)
from molop.io.logic.cp2k.output.parsers._trajectory import attach_trajectory
from molop.io.logic.qm.common import QMFrameRoles
from molop.io.logic.qm.numeric import integer_token


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


_VERSION = MolOPPattern(
    content_pattern=r"(?i)CP2K\| version string: +(?:CP2K version +)?(?P<version>\S+)"
)
_PROJECT = MolOPPattern(content_pattern=r"^[ \t]*GLOBAL\| +Project name +(?P<project>[^\r\n]+)")
_TASK = MolOPPattern(content_pattern=r"^[ \t]*GLOBAL\| +Run type +(?P<task>\S+)")
_STATE = MolOPPattern(
    content_pattern=r"^[ \t]*DFT\|[ \t]+(?P<field>Multiplicity|Charge)\b[ \t]*(?P<value>\S*)",
    content_repeat=0,
)
_COUNT = MolOPPattern(content_pattern=r"^[ \t]*-[ \t]+Atoms:[ \t]*(?P<count>\S*)")
_FUNCTIONAL = MolOPPattern(
    content_pattern=r"^[ \t]*FUNCTIONAL\| +(?P<name>[^:\s]+):", content_repeat=0
)
_BASIS = MolOPPattern(content_pattern=r"^[ \t]*Orbital Basis Set +(?P<name>\S+)", content_repeat=0)
_PERIODIC = MolOPPattern(content_pattern=r"^[ \t]*CELL\|[ \t]+Periodicity\b[ \t]*(?P<axes>\S*)")


class CP2KMetadataParsePhase(Enum):
    PROJECT = auto()
    METHOD = auto()
    STEPS = auto()
    DONE = auto()


class CP2KOutputFileParserMixin:
    format_id: ClassVar[str] = "cp2kout"
    _assess_segment_calculation_status = True
    _geometry_optional = True
    _quick_check_file_format = staticmethod(check_output)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_runs(file_content)

    def _parse_segment_metadata_result(
        self, state: _FileParseState[Any], layout: CP2KRun
    ) -> ModelParseResult:
        blocks = [state.normalized_block(b) for b in layout.frames]
        if layout.unfinished:
            # Preserve the full source span. Limit property extraction to the
            # completed evaluation, even in an interrupted final SCF cycle.
            blocks[-1] = state.normalized_block(
                LocatedTextBlock(layout.frames[-1].start_char, layout.unfinished.start_char)
            )
        header = blocks[0] if blocks else state.normalized_block(layout.segment)
        result = ModelParseResult({"qm_software": "CP2K"})
        phase = CP2KMetadataParsePhase.PROJECT
        while phase is not CP2KMetadataParsePhase.DONE:
            if phase is CP2KMetadataParsePhase.PROJECT:
                if match := _VERSION.search(header):
                    result.set("qm_software_version", match["version"])
                if match := _PROJECT.search(header):
                    result.set("project_name", match["project"].strip())
                if match := _TASK.search(header):
                    result.set("run_type", match["task"])
                    result.set("task_requests", [cp2k_task(match["task"])])
                for match in _STATE.find_iter(header) or ():
                    field = match["field"].lower()
                    result.set(
                        field,
                        integer_token(
                            match["value"],
                            f"CP2K {field}",
                            minimum=1 if field == "multiplicity" else None,
                        ),
                    )
                if match := _PERIODIC.search(header):
                    if match["axes"] not in {"NONE", "X", "Y", "Z", "XY", "XZ", "YZ", "XYZ"}:
                        raise ParseError(f"Invalid CP2K periodicity {match['axes']!r}")
                    result.set("pbc", tuple(axis in match["axes"] for axis in "XYZ"))
                phase = CP2KMetadataParsePhase.METHOD
            elif phase is CP2KMetadataParsePhase.METHOD:
                funcs = list(dict.fromkeys(_FUNCTIONAL.find_named_group_values(header, "name")))
                basis = set(_BASIS.find_named_group_values(header, "name"))
                family = "DFT" if "DFT|" in header or funcs else None
                result.set(
                    "model_chemistry",
                    QMModelChemistry(
                        method_family=family,
                        method=family,
                        functional="+".join(funcs) or None,
                        basis_set=next(iter(basis)) if len(basis) == 1 else None,
                    ),
                )
                phase = CP2KMetadataParsePhase.STEPS
            elif phase is CP2KMetadataParsePhase.STEPS:
                count = (
                    integer_token(match["count"], "CP2K atom count", minimum=1)
                    if (match := _COUNT.search(header))
                    else None
                )
                cell = None
                records = []
                for block in blocks:
                    if (printed := cell_vectors(block)) is not None or result.fields.get(
                        "run_type"
                    ) == "CELL_OPT":
                        cell = printed
                    records.append(
                        {
                            "count": count,
                            "cell": cell,
                            "optimization": None
                            if state.options.only_extract_structure
                            else optimization(
                                block, evidence=state.options.capture_source_evidence
                            ),
                        }
                    )
                # The optional final energy reevaluation at the minimum has
                # no optimizer step of its own. Keep the decision on the file.
                if len(records) > 1 and blocks[-1].lstrip().startswith("Reevaluating energy at"):
                    records[-1]["previous_optimization"] = records[-2]["optimization"]
                if layout.unfinished:
                    records[-1]["evaluated_length"] = len(blocks[-1])
                if state.options.sidecars and records:
                    if len(state.selected) > 1:
                        raise ParseError(
                            "Select one CP2K run before attaching a position trajectory"
                        )
                    attach_trajectory(
                        state.context.get("file_path"),
                        result.fields.get("project_name"),
                        state.options,
                        blocks,
                        records,
                    )
                result.set("_frame_records", records)
                if not state.options.only_extract_structure:
                    terminal = blocks[-1] if blocks else header
                    if layout.unfinished:
                        terminal = state.normalized_block(layout.unfinished)
                    result.set("status", status(terminal))
                phase = CP2KMetadataParsePhase.DONE
            else:
                raise AssertionError(f"Unexpected CP2K metadata phase {phase}")
        return result

    def _parse_located_segment_metadata(
        self, state: _FileParseState[Any], layout: LocatedSourceSegment
    ) -> dict[str, Any]:
        assert isinstance(layout, CP2KRun)
        try:
            return self._parse_segment_metadata_result(state, layout).model_data()
        except ParseError:
            raise
        except ValueError as exc:
            raise ParseError(f"Invalid CP2K run: {exc}") from exc

    def _prepare_file_metadata(
        self, artifact_metadata: Mapping[str, Any], segment_metadata: Sequence[Mapping[str, Any]]
    ) -> dict[str, Any]:
        fields = dict(segment_metadata[-1])
        if records := fields.pop("_frame_records"):
            last = records[-1]
            fields["geometry_optimization_status"] = last["optimization"] or last.get(
                "previous_optimization"
            )
        return fields


class CP2KOutputFileParserMemory(
    CP2KOutputFileParserMixin,
    QMFrameRoles,
    BaseFileParserMemory[
        CP2KOutputFileMemory, CP2KOutputFileFrameMemory, CP2KOutputFileFrameParserMemory
    ],
):
    _release_frame_text_early: ClassVar[bool] = True
    _chem_file = CP2KOutputFileMemory
    _frame_parser = CP2KOutputFileFrameParserMemory


class CP2KOutputFileParserDisk(
    CP2KOutputFileParserMixin,
    QMFrameRoles,
    BaseFileParserDisk[CP2KOutputFileDisk, CP2KOutputFileFrameDisk, CP2KOutputFileFrameParserDisk],
):
    allowed_formats = (".out", ".log", ".cp2kout", ".stdout")
    _release_frame_text_early: ClassVar[bool] = True
    _chem_file = CP2KOutputFileDisk
    _frame_parser = CP2KOutputFileFrameParserDisk


def register(registry: Registry) -> None:
    register_parser_reader(registry, CP2KOutputFileParserDisk, CP2KOutputFileParserMemory)
