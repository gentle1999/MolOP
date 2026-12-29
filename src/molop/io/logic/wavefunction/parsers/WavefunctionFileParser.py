"""Readers for wavefunctions and sampled scalar fields."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any, ClassVar, cast

from molop.io.base_models.FileParser import BaseFileParserDisk, BaseFileParserMemory
from molop.io.base_models.source import (
    DecodedSource,
    LocatedSourceSegment,
    LocatedTextBlock,
    normalize_parser_line_endings,
)
from molop.io.codec_types import ParseOptions
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.qm.sidecars import CompanionReader
from molop.io.logic.wavefunction.frame_models.WavefunctionFileFrame import (
    WavefunctionFileFrameDisk,
    WavefunctionFileFrameMemory,
)
from molop.io.logic.wavefunction.frame_parsers.WavefunctionFileFrameParser import (
    CubeFileFrameParserDisk,
    CubeFileFrameParserMemory,
    MoldenFileFrameParserDisk,
    MoldenFileFrameParserMemory,
    ORCAJSONFileFrameParserDisk,
    ORCAJSONFileFrameParserMemory,
    WavefunctionFileFrameParserDisk,
    WavefunctionFileFrameParserMemory,
    WFNFileFrameParserDisk,
    WFNFileFrameParserMemory,
)
from molop.io.logic.wavefunction.models.WavefunctionFile import (
    CubeFileDisk,
    CubeFileMemory,
    MoldenFileDisk,
    MoldenFileMemory,
    WavefunctionFileDisk,
    WavefunctionFileMemory,
    WFNFileDisk,
    WFNFileMemory,
)
from molop.io.logic.wavefunction.parsers._cube import check_cube, extract_cube
from molop.io.logic.wavefunction.parsers._molden import (
    check_molden,
    extract_molden,
    molden_segments,
)
from molop.io.logic.wavefunction.parsers._orca_json import (
    ORCA_MOLECULAR_KEYS,
    check_orca_json,
    extract_orca_json,
    read_orca_json,
)
from molop.io.logic.wavefunction.parsers._wfn import extract_wfn, is_pyscf_wfn, wfn_header


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class MoldenFileParserMixin:
    format_id: ClassVar[str] = "molden"

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        check_molden(file_content)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return molden_segments(file_content)


def _single_wavefunction(file_content: str) -> Sequence[LocatedSourceSegment]:
    block = LocatedTextBlock(0, len(file_content))
    return (LocatedSourceSegment(segment=block, frames=(block,)),)


class CubeFileParserMixin:
    format_id: ClassVar[str] = "cube"
    _geometry_optional = True
    _quick_check_file_format = staticmethod(check_cube)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return _single_wavefunction(file_content)


class ORCAJSONFileParserMixin:
    format_id: ClassVar[str] = "orcajson"

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        check_orca_json(file_content)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return _single_wavefunction(file_content)

    def _parse_segment_metadata(
        self, segment_content: str, *, artifact_metadata: Mapping[str, Any]
    ) -> dict[str, Any]:
        molecule, metadata = read_orca_json(segment_content)
        return {**metadata, "_source_records": {"molecule": molecule}}


class WFNFileParserMixin:
    format_id: ClassVar[str] = "wfn"

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        wfn_header(file_content)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return _single_wavefunction(file_content)

    def _parse_artifact_metadata(self, file_content: str) -> dict[str, Any] | None:
        if is_pyscf_wfn(file_content):
            return {"qm_software": "PySCF"}
        return None

    def _update_file_metadata_from_frames(self, chem_file: Any, metadata: dict[str, Any]) -> None:
        cast(Any, super())._update_file_metadata_from_frames(chem_file, metadata)
        if chem_file.frames and chem_file.frames[0].method:
            chem_file.method = chem_file.frames[0].method


class _WavefunctionMemory(
    BaseFileParserMemory[
        WavefunctionFileMemory, WavefunctionFileFrameMemory, WavefunctionFileFrameParserMemory
    ]
):
    _chem_file = WavefunctionFileMemory


class _WavefunctionDisk(
    BaseFileParserDisk[
        WavefunctionFileDisk, WavefunctionFileFrameDisk, WavefunctionFileFrameParserDisk
    ]
):
    _chem_file = WavefunctionFileDisk


class CubeFileParserMemory(CubeFileParserMixin, _WavefunctionMemory):
    _chem_file = CubeFileMemory
    _frame_parser = CubeFileFrameParserMemory


class CubeFileParserDisk(CubeFileParserMixin, _WavefunctionDisk):
    _chem_file = CubeFileDisk
    _frame_parser = CubeFileFrameParserDisk
    allowed_formats = (".cube", ".cub")

    @staticmethod
    def read_sidecar(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
        return extract_cube(
            normalize_parser_line_endings(source.parser_text()), structure_only=False
        )


class MoldenFileParserMemory(MoldenFileParserMixin, _WavefunctionMemory):
    _chem_file = MoldenFileMemory
    _frame_parser = MoldenFileFrameParserMemory


class MoldenFileParserDisk(MoldenFileParserMixin, _WavefunctionDisk):
    _chem_file = MoldenFileDisk
    _frame_parser = MoldenFileFrameParserDisk
    allowed_formats = (
        ".molden",
        ".moldeninput",
        ".moldenin",
        ".mld",
        ".molf",
        ".molden.input",
        ".molden.inp",
    )
    allowed_filenames = ("molden", "molden.input", "molden.inp")

    @staticmethod
    def read_sidecar(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
        return extract_molden(
            normalize_parser_line_endings(source.parser_text()), structure_only=False
        )


class WFNFileParserMemory(WFNFileParserMixin, _WavefunctionMemory):
    _chem_file = WFNFileMemory
    _frame_parser = WFNFileFrameParserMemory


class WFNFileParserDisk(WFNFileParserMixin, _WavefunctionDisk):
    _chem_file = WFNFileDisk
    _frame_parser = WFNFileFrameParserDisk
    allowed_formats = (".wfn",)

    @staticmethod
    def read_sidecar(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
        return extract_wfn(
            normalize_parser_line_endings(source.parser_text()),
            structure_only=False,
            evidence=options.capture_source_evidence,
        )


class ORCAJSONFileParserMemory(ORCAJSONFileParserMixin, _WavefunctionMemory):
    _frame_parser = ORCAJSONFileFrameParserMemory


class ORCAJSONFileParserDisk(ORCAJSONFileParserMixin, _WavefunctionDisk):
    _frame_parser = ORCAJSONFileFrameParserDisk
    allowed_formats = (".json",)

    @staticmethod
    def read_sidecar(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
        molecule, _ = read_orca_json(source.parser_text())
        return extract_orca_json(molecule, structure_only=False)

    @classmethod
    def probe_file_format(cls, file_path: str | Path) -> bool:
        # A large ORCA property export can share the same Header and Citations.
        # Require the molecular section before preferring it over a Molden file.
        with open(file_path, encoding="utf-8-sig", errors="ignore") as source:
            prefix = source.read(cls.probe_bytes)
            if not prefix.lstrip().startswith("{"):
                return False
            # JSON object order is arbitrary. A matrix may precede the atoms,
            # and any one of the keys can straddle two probe windows.
            required = set(ORCA_MOLECULAR_KEYS)
            overlap = max(map(len, required)) - 1
            while prefix:
                required = {key for key in required if key not in prefix}
                if not required:
                    return True
                chunk = source.read(cls.probe_bytes)
                if not chunk:
                    break
                prefix = prefix[-overlap:] + chunk
        return False


# A compound Molden extension conventionally identifies the same-stem
# companion even when a separate standalone .molden artifact is present.
CUBE = CompanionReader(
    CubeFileParserDisk.format_id,
    CubeFileParserDisk.allowed_formats,
    CubeFileParserDisk.read_sidecar,
)
MOLDEN = CompanionReader(
    MoldenFileParserDisk.format_id,
    (
        "molden.input",
        *MoldenFileParserDisk.allowed_filenames,
        *MoldenFileParserDisk.allowed_formats,
    ),
    MoldenFileParserDisk.read_sidecar,
)
WFN = CompanionReader(
    WFNFileParserDisk.format_id, WFNFileParserDisk.allowed_formats, WFNFileParserDisk.read_sidecar
)


def register(registry: Registry) -> None:
    register_parser_reader(registry, MoldenFileParserDisk, MoldenFileParserMemory)
    register_parser_reader(registry, WFNFileParserDisk, WFNFileParserMemory)
    register_parser_reader(registry, ORCAJSONFileParserDisk, ORCAJSONFileParserMemory)
    register_parser_reader(registry, CubeFileParserDisk, CubeFileParserMemory)


__all__ = [
    "CUBE",
    "MOLDEN",
    "WFN",
    "CubeFileParserDisk",
    "CubeFileParserMemory",
    "MoldenFileParserDisk",
    "MoldenFileParserMemory",
    "ORCAJSONFileParserDisk",
    "ORCAJSONFileParserMemory",
    "WFNFileParserDisk",
    "WFNFileParserMemory",
]
