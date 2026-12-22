"""Gaussian log companions, with formatted checkpoints preferred for the AO basis."""

from __future__ import annotations

from dataclasses import replace
from typing import Any

from molop.io.base_models.source import DecodedSource
from molop.io.codec_types import ParseOptions
from molop.io.logic.gaussian.fchk.output.parsers.G16FchkFileParser import (
    G16FchkFileParserMemory,
)
from molop.io.logic.qm.sidecars import CUBE, MOLDEN, WFN, CompanionReader, QMSidecars


def _fchk(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
    # Read the checkpoint's own charge and multiplicity so that comparing
    # them with the primary calculation remains meaningful.
    parser = G16FchkFileParserMemory(
        parse_options=replace(options, sidecars=False, total_charge=None, total_multiplicity=None),
        capture_source_evidence=options.capture_source_evidence,
    )
    result = parser.parse_decoded_source(source, release_file_content=True)
    if len(result) != 1:
        raise ValueError("Expected one formatted checkpoint frame")
    frame = result[0]
    return {name: getattr(frame, name) for name in frame.model_fields_set}


FCHK = CompanionReader("g16fchk", ("fchk", "fch", "fck"), _fchk)
GAUSSIAN_SIDECARS = QMSidecars(((FCHK, MOLDEN, WFN), (CUBE,)))
