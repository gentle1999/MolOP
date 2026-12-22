from __future__ import annotations

from collections.abc import Mapping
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
from molop.io.logic.qchem.output.frame_parsers._geometry import derivatives, geometry, optimization
from molop.io.logic.qchem.output.frame_parsers._orbitals import orbital_fields
from molop.io.logic.qchem.output.frame_parsers._properties import properties
from molop.io.logic.qchem.output.frame_parsers._vibrations import thermochemistry, vibrations
from molop.io.logic.qchem.output.locators import principal_output
from molop.io.logic.qchem.output.parsers._checkpoint import QCHEM_SIDECARS, checkpoint_results


def _sidecars(block: str, fields: dict[str, Any], context: FrameParseContext) -> None:
    if context.additional_data.get("source_format") == "qchemout":
        QCHEM_SIDECARS(block, fields, context)
    elif context.parse_options and context.parse_options.sidecars is not True:
        raise ValueError("qchemfchk does not support explicit sidecars")


class QChemFileFrameParserMixin:
    sidecar_handler: ClassVar[SidecarHandler | None] = _sidecars

    def _parse_block_to_result(self, text: str, context: FrameParseContext) -> ModelParseResult:
        parser = cast(_HasParseMethod, self)
        evidence = parser.capture_source_evidence
        if context.source_records is not None:
            return ModelParseResult(
                checkpoint_results(
                    text,
                    context.source_records,
                    structure_only=parser.only_extract_structure,
                    evidence=evidence,
                )
            )
        fields, output = geometry(principal_output(text), evidence=evidence)
        result = ModelParseResult(fields)
        if parser.only_extract_structure:
            return result
        lines = [line.strip() for line in output.splitlines()]
        model = context.additional_data.get("model_chemistry")
        if values := energies(output, getattr(model, "method", None), evidence=evidence):
            result.set("energies", values)
        result.update(
            orbital_fields(output, lines, fields["atoms"], getattr(model, "spin_treatment", None))
        )
        result.update(properties(output, lines, fields["atoms"]))
        result.set("status", job_status(output))
        result.update(timing(output))
        result.update(derivatives(lines, len(fields["atoms"]), evidence=evidence))
        if spectrum := vibrations(lines, fields["atoms"]):
            result.set("vibrations", spectrum)
        result.update(thermochemistry(lines, fields["atoms"]))
        if opt := optimization(output):
            result.set("geometry_optimization_status", opt)
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class QChemFileFrameParserMemory(QChemFileFrameParserMixin, BaseFrameParser[QChemFileFrameMemory]):
    _file_frame_class_ = QChemFileFrameMemory


class QChemFileFrameParserDisk(QChemFileFrameParserMixin, BaseFrameParser[QChemFileFrameDisk]):
    _file_frame_class_ = QChemFileFrameDisk
