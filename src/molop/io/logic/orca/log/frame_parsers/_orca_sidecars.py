"""ORCA derivative and orbital files associated with a single output geometry."""

from __future__ import annotations

from typing import Any

from molop.io.base_models.source import DecodedSource, normalize_parser_line_endings
from molop.io.codec_types import ParseOptions
from molop.io.logic.orca.hessian.frame_parsers._orca_hessian import extract_orca_hessian
from molop.io.logic.qm.derivatives import extract_engrad
from molop.io.logic.qm.sidecars import CUBE, MOLDEN, WFN, CompanionReader, QMSidecars
from molop.io.logic.wavefunction.parsers._orca_json import extract_orca_json, read_orca_json
from molop.io.logic.wavefunction.parsers.WavefunctionFileParser import ORCAJSONFileParserDisk


def _hess(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
    return extract_orca_hessian(normalize_parser_line_endings(source.parser_text()))


def _json(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
    molecule, _ = read_orca_json(source.parser_text())
    return extract_orca_json(molecule, structure_only=False)


def _engrad(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
    return extract_engrad(
        source.parser_text(),
        structure_only=False,
        evidence=options.capture_source_evidence,
        program="ORCA",
    )


ORCA_SIDECARS = QMSidecars(
    (
        (CompanionReader("orcahess", ("hess",), _hess),),
        (CompanionReader("engrad", ("engrad",), _engrad),),
        (
            CompanionReader("orcajson", ("json",), _json, ORCAJSONFileParserDisk.probe_file_format),
            MOLDEN,
            WFN,
        ),
        (CUBE,),
    )
)
