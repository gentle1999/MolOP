"""Decode one Q-Chem request without reading optimized coordinates from disk."""

from __future__ import annotations

from collections.abc import Mapping
from enum import Enum, auto
from typing import Any, cast

from molop.io.base_models.DataClasses import CommentContainer, QMResourceRequest
from molop.io.base_models.FrameParser import BaseFrameParser, FrameParseContext, _HasParseMethod
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.qchem.input._units import input_bohr
from molop.io.logic.qchem.input.frame_models.QChemInpFileFrame import (
    QChemInpFileFrameDisk,
    QChemInpFileFrameMemory,
)
from molop.io.logic.qchem.input.locators import locate_jobs
from molop.io.logic.qchem.requests import model_fields, request_fields, settings
from molop.io.logic.qm.input_geometry import ChargeSpin
from molop.io.logic.qm.molecular_input import geometry_fields, read_geometry
from molop.unit import atom_ureg


_ENDPOINT = MolOPPattern(content_pattern=r"^[ \t]*\*{4}[ \t]*(?:[!#][^\n]*)?\r?$")


class QChemInpParsePhase(Enum):
    SECTIONS = auto()
    GEOMETRY = auto()
    MODEL = auto()
    REQUESTS = auto()
    DONE = auto()


class QChemInpFileFrameParserMixin:
    @staticmethod
    def _run_section_phase(blocks: dict[str, str], result: ModelParseResult) -> QChemInpParsePhase:
        rem = settings(blocks["rem"], strict=True)
        if not rem:
            raise ParseError("Empty Q-Chem $rem section")
        result.update(
            {
                "rem": rem,
                "keywords": blocks["rem"],
                "sections": {k: v for k, v in blocks.items() if k not in {"molecule", "rem"}},
            }
        )
        if title := blocks.get("comment"):
            comments = CommentContainer()
            comments.add(title, source_format="qcheminp", marker="$comment")
            result.set("comments", comments)
        return QChemInpParsePhase.GEOMETRY

    def _run_geometry_phase(
        self, body: str, inherited: ChargeSpin | None, result: ModelParseResult
    ) -> QChemInpParsePhase:
        parser = cast(_HasParseMethod, self)
        rem = result.fields["rem"]
        bohr = input_bohr(rem)
        task = rem.get("jobtype", "sp").lower()
        separator = _ENDPOINT.search(body)
        first = body[: separator.start()] if separator else body
        geometry = read_geometry(first, "qcheminp", bohr=bohr)
        result.update(
            geometry_fields(geometry, inherited=inherited, evidence=parser.capture_source_evidence)
        )
        if separator:
            if task != "fsm" or not geometry.state or geometry.requires_native_geometry:
                raise ParseError("Two inline endpoint geometries require a Q-Chem FSM job")
            last = body[separator.end() :]
            q, m = geometry.state
            product = read_geometry(f"{q} {m}\n{last}", "qcheminp", bohr=bohr)
            fields = geometry_fields(product)
            if product.requires_native_geometry or fields["atoms"] != result.fields["atoms"]:
                raise ParseError("Q-Chem FSM endpoints require the same atom order")
            result.set("product_coords", fields["coords"])
        elif task == "fsm" and geometry.read is None:
            raise ParseError("Missing Q-Chem FSM product coordinates")
        return (
            QChemInpParsePhase.DONE if parser.only_extract_structure else QChemInpParsePhase.MODEL
        )

    @staticmethod
    def _run_requests_phase(blocks: dict[str, str], result: ModelParseResult) -> QChemInpParsePhase:
        rem = result.fields["rem"]
        task = rem.get("jobtype", "sp")
        result.update(
            request_fields(
                task,
                rem,
                blocks,
                result.fields["model_chemistry"],
                open_shell=result.fields.get("multiplicity", 1) != 1,
            )
        )
        if (memory := rem.get("mem_total")) and memory.isdecimal():
            result.set(
                "resource_request",
                QMResourceRequest(
                    memory=int(memory) * atom_ureg.megabyte,
                    raw=f"MEM_TOTAL {memory}",
                    options={k: v for k, v in rem.items() if k.startswith("mem_")},
                ),
            )
        return QChemInpParsePhase.DONE

    def _parse_block_to_result(self, block: str, context: FrameParseContext) -> ModelParseResult:
        if records := context.source_records:
            blocks = records["blocks"]
            inherited = records["inherited"]
        else:
            (job,) = locate_jobs(block)
            blocks = {key: block[a:b].strip() for key, (a, b) in job.sections.items()}
            inherited = None
        result = ModelParseResult()
        phase = QChemInpParsePhase.SECTIONS
        while phase is not QChemInpParsePhase.DONE:
            if phase is QChemInpParsePhase.SECTIONS:
                phase = self._run_section_phase(blocks, result)
            elif phase is QChemInpParsePhase.GEOMETRY:
                phase = self._run_geometry_phase(blocks["molecule"], inherited, result)
            elif phase is QChemInpParsePhase.MODEL:
                result.update(
                    model_fields(
                        blocks,
                        result.fields["rem"],
                        open_shell=result.fields.get("multiplicity", 1) != 1,
                    )
                )
                phase = QChemInpParsePhase.REQUESTS
            elif phase is QChemInpParsePhase.REQUESTS:
                phase = self._run_requests_phase(blocks, result)
            else:
                raise AssertionError(f"Unexpected Q-Chem input phase {phase!r}")
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class QChemInpFileFrameParserMemory(
    QChemInpFileFrameParserMixin, BaseFrameParser[QChemInpFileFrameMemory]
):
    _file_frame_class_ = QChemInpFileFrameMemory


class QChemInpFileFrameParserDisk(
    QChemInpFileFrameParserMixin, BaseFrameParser[QChemInpFileFrameDisk]
):
    _file_frame_class_ = QChemInpFileFrameDisk
