"""Gaussian log companions, with formatted checkpoints preferred for the AO basis."""

from __future__ import annotations

from dataclasses import replace
from typing import Any

import numpy as np

from molop.io.base_models.source import DecodedSource
from molop.io.codec_types import ParseOptions
from molop.io.logic.gaussian.fchk.output.parsers._fchk_extractors import merge_fchk_connectivity
from molop.io.logic.gaussian.fchk.output.parsers.G16FchkFileParser import (
    G16FchkFileParserDisk,
    G16FchkFileParserMemory,
)
from molop.io.logic.qm._merge import Orientation
from molop.io.logic.qm.sidecars import CompanionReader, QMSidecars
from molop.io.logic.wavefunction.parsers.WavefunctionFileParser import CUBE, MOLDEN, WFN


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


def _derivative_components(name: str, values: np.ndarray, orientation: Orientation) -> np.ndarray:
    # The log may print input axes while the checkpoint uses standard axes.
    # Compare norms per atom or atom pair without rotating the supplied data.
    if orientation != "standard":
        return values
    if name == "hessian":
        n = len(values) // 3
        blocks = values.reshape(n, 3, n, 3).swapaxes(1, 2)
        return np.linalg.norm(blocks, axis=(-2, -1))
    return np.linalg.norm(values, axis=-1)


FCHK = CompanionReader(
    G16FchkFileParserDisk.format_id,
    G16FchkFileParserDisk.allowed_formats,
    _fchk,
    share_ao_data=True,
    merge_structure=merge_fchk_connectivity,
)
GAUSSIAN_SIDECARS = QMSidecars(
    ((FCHK, MOLDEN, WFN), (CUBE,)),
    coords_orientation="input",
    derivative_components=_derivative_components,
)
