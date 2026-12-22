"""Readers for wavefunctions and sampled scalar fields."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any, ClassVar, cast

from molop.io.base_models.FileParser import BaseFileParserDisk, BaseFileParserMemory
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.codecs._shared.reader_helpers import register_parser_reader
from molop.io.logic.wavefunction.frame_models.WavefunctionFileFrame import (
    WavefunctionFileFrameDisk,
    WavefunctionFileFrameMemory,
)
from molop.io.logic.wavefunction.frame_parsers.WavefunctionFileFrameParser import (
    WavefunctionFileFrameParserDisk,
    WavefunctionFileFrameParserMemory,
)
from molop.io.logic.wavefunction.models.WavefunctionFile import (
    WavefunctionFileDisk,
    WavefunctionFileMemory,
)
from molop.io.logic.wavefunction.parsers._cube import check_cube
from molop.io.logic.wavefunction.parsers._molden import check_molden, molden_blocks
from molop.io.logic.wavefunction.parsers._orca_json import check_orca_json, read_orca_json
from molop.io.logic.wavefunction.parsers._wfn import is_pyscf_wfn, wfn_header


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


class MoldenFileParserMixin:
    format_id: ClassVar[str] = "molden"

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        check_molden(file_content)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        frames = molden_blocks(file_content)
        return (
            LocatedSourceSegment(
                segment=LocatedTextBlock(frames[0].start_char, frames[-1].end_char), frames=frames
            ),
        )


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
    _frame_parser = WavefunctionFileFrameParserMemory


class _WavefunctionDisk(
    BaseFileParserDisk[
        WavefunctionFileDisk, WavefunctionFileFrameDisk, WavefunctionFileFrameParserDisk
    ]
):
    _chem_file = WavefunctionFileDisk
    _frame_parser = WavefunctionFileFrameParserDisk


class CubeFileParserMemory(CubeFileParserMixin, _WavefunctionMemory): ...


class CubeFileParserDisk(CubeFileParserMixin, _WavefunctionDisk):
    allowed_formats = (".cube", ".cub")


class MoldenFileParserMemory(MoldenFileParserMixin, _WavefunctionMemory): ...


class MoldenFileParserDisk(MoldenFileParserMixin, _WavefunctionDisk):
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


class WFNFileParserMemory(WFNFileParserMixin, _WavefunctionMemory): ...


class WFNFileParserDisk(WFNFileParserMixin, _WavefunctionDisk):
    allowed_formats = (".wfn",)


class ORCAJSONFileParserMemory(ORCAJSONFileParserMixin, _WavefunctionMemory): ...


class ORCAJSONFileParserDisk(ORCAJSONFileParserMixin, _WavefunctionDisk):
    allowed_formats = (".json",)

    @classmethod
    def probe_file_format(cls, file_path: str | Path) -> bool:
        # A large ORCA property export can share the same Header and Citations.
        # Require the molecular section before preferring it over a Molden file.
        with open(file_path, encoding="utf-8-sig", errors="ignore") as source:
            prefix = source.read(cls.probe_bytes)
            try:
                check_orca_json(prefix, partial=len(prefix) == cls.probe_bytes)
            except FormatMismatchError:
                return False
            if (
                '"Molecule"' in prefix
                and '"Atoms"' in prefix
                and (
                    '"ORCA Header"' in prefix or '"BasisFunctions"' in prefix or '"HFTyp"' in prefix
                )
            ):
                return True
            required = {'"Molecule"', '"Atoms"', '"HFTyp"'}
            while prefix:
                required = {key for key in required if key not in prefix}
                if not required:
                    return True
                chunk = source.read(cls.probe_bytes)
                if not chunk:
                    break
                prefix = prefix[-10:] + chunk
        return False


def register(registry: Registry) -> None:
    register_parser_reader(registry, MoldenFileParserDisk, MoldenFileParserMemory)
    register_parser_reader(registry, WFNFileParserDisk, WFNFileParserMemory)
    register_parser_reader(registry, ORCAJSONFileParserDisk, ORCAJSONFileParserMemory)
    register_parser_reader(registry, CubeFileParserDisk, CubeFileParserMemory)


__all__ = [
    "CubeFileParserDisk",
    "CubeFileParserMemory",
    "MoldenFileParserDisk",
    "MoldenFileParserMemory",
    "ORCAJSONFileParserDisk",
    "ORCAJSONFileParserMemory",
    "WFNFileParserDisk",
    "WFNFileParserMemory",
]
