"""Stream unmatched files through Open Babel and select a single record."""

from __future__ import annotations

from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from enum import Enum, auto
from io import StringIO
from itertools import chain, pairwise
from pathlib import Path
from typing import TYPE_CHECKING, Any, ClassVar, cast

from openbabel import pybel

from molop.io.base_models.FileParser import (
    BaseFileParser,
    BaseFileParserDisk,
    BaseFileParserMemory,
    _FileParseState,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import (
    LocatedSourceSegment,
    LocatedTextBlock,
    normalize_parser_line_endings,
)
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.codec_types import (
    PROBE_CHARS,
    ParseOptions,
    ReaderCodec,
    ReaderDetection,
    StructureLevel,
)
from molop.io.codecs._shared.reader_helpers import ParserDiskReader, register_parser_reader
from molop.io.logic.coords._cml import is_cml, locate_cml
from molop.io.logic.coords._smiles import (
    checked_smiles_graph,
    checked_smiles_token,
    iter_smiles_records,
)
from molop.io.logic.coords.frame_models.OpenBabelFileFrame import (
    OpenBabelFileFrameDisk,
    OpenBabelFileFrameMemory,
)
from molop.io.logic.coords.frame_parsers._coords_extractors import extract_xyz_frame_payload
from molop.io.logic.coords.frame_parsers._openbabel import plugin_molecules, valid_pdb_coordinates
from molop.io.logic.coords.frame_parsers._sdf import iter_mol_records
from molop.io.logic.coords.frame_parsers._xyz import iter_xyz_records, plain_xyz_record
from molop.io.logic.coords.frame_parsers.OpenBabelFileFrameParser import (
    OpenBabelFileFrameParserDisk,
    OpenBabelFileFrameParserMemory,
)
from molop.io.logic.coords.models.OpenBabelFile import OpenBabelFileDisk, OpenBabelFileMemory
from molop.io.logic.coords.parsers._coords_file_extractors import (
    locate_sdf_frames,
    locate_smi_frames,
    locate_xyz_frames,
)
from molop.io.logic.coords.parsers.CMLFileParser import load_cml_source


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


_OPENBABEL_FORMAT_ID = "openbabel"
# An initial MOL2 comment can put its counts on line four, where they
# also satisfy the much weaker legacy, unversioned MOL counts probe.
_FALLBACK_FORMATS = ("mol2", "sdf", "mol", "pdb", "xyz", "smi", "cml")


def _candidate_formats(path: str | Path) -> list[str]:
    suffix = Path(path).suffix.lower().lstrip(".")
    candidates: list[str] = []
    # CML and InChI also work with wheels that omit these two plugins.
    if suffix in {"cml", "inchi"} or suffix in pybel.informats:
        candidates.append(suffix)
    for infmt in _FALLBACK_FORMATS:
        if (infmt == "cml" or infmt in pybel.informats) and infmt not in candidates:
            candidates.append(infmt)
    return candidates


_SMILES = {"smi", "smiles", "can", "smy"}
_MOL = {"sdf", "mol", "sd", "mdl"}
_MOL2 = {"mol2", "ml2", "sy2"}
_PDB = {"pdb", "ent"}
_TEXT_FORMATS = _SMILES | _MOL | _MOL2 | _PDB | {"xyz"}
_MOL2_START = MolOPPattern(content_pattern=r"(?i)^@<TRIPOS>MOLECULE[ \t]*\r?$", content_repeat=0)


def _mdl_record(rows: Sequence[str]) -> bool:
    # Even a TRIPOS marker is legal as the free-text title of a MOL record.
    return len(rows) >= 4 and rows[3].rstrip().endswith(("V2000", "V3000"))


def confirm_header(prefix: str) -> bool:
    """Only claim an unmatched in-memory document with an explicit format signature."""
    lines = prefix[:PROBE_CHARS].removeprefix("\ufeff").splitlines()
    first = next((row for row in lines if row.strip()), "")
    if first.rstrip().upper() == "@<TRIPOS>MOLECULE":
        return not _mdl_record(lines)
    if first.startswith("#"):
        # MOL2 permits initial comments. A Gaussian route also begins with
        # '#', so require a second section marker before taking precedence.
        content = (row.rstrip().upper() for row in lines if row.strip() and not row.startswith("#"))
        return next(content, "") == "@<TRIPOS>MOLECULE" and "@<TRIPOS>ATOM" in content
    if not first.startswith(
        ("ATOM  ", "HETATM", "MODEL ", "HEADER", "REMARK", "TITLE ", "COMPND", "CRYST1")
    ):
        return False
    for row in lines:
        if not row.startswith(("ATOM  ", "HETATM")):
            continue
        return (
            row[6:11].strip().isdecimal()
            and bool(row[12:16].strip())
            and valid_pdb_coordinates(row)
        )
    return False


def _mol2_records(lines: Iterator[str]) -> Iterator[str]:
    record: list[str] = []
    for line in lines:
        if line.rstrip().upper() == "@<TRIPOS>MOLECULE":
            if record:
                yield "".join(record)
            record = [line]
        elif record:
            record.append(line)
            if len(record) == 4 and _mdl_record(record):
                return
        elif line.strip() and not line.startswith("#"):
            return  # Do not scan an unrelated trajectory looking for the first marker.
    if record:
        yield "".join(record)


def _pdb_record(lines: Iterator[str], *, last: bool, locate: bool) -> dict[str, Any] | None:
    """Keep one set of atoms and the CONECT table, which can follow the last ENDMDL."""
    atoms: list[str] = []
    connections: list[list[str]] = [[]]
    closed = False
    selected = -1
    index = -1
    in_model = False
    starts: list[int] = []
    cursor = next_start = 0
    for line in lines:
        marker = line[:6].rstrip()
        if index < 0 and line.strip().removeprefix("+").isdecimal():
            return None  # Leave XYZ input to its streaming locator.
        if marker in {"MODEL", "ENDMDL", "END"}:
            in_model = False
            next_start = cursor if marker == "MODEL" else cursor + len(line)
            if marker == "END" and atoms:
                if not last and not locate:
                    break
                # Continue counting models for source evidence without
                # attaching another document's shared CONECT to this one.
                closed = True
            if connections[-1]:
                # Model-local and shared tables independently encode order.
                connections.append([])
        elif line.startswith(("ATOM  ", "HETATM")):
            if not in_model:
                index += 1
                in_model = True
                if locate:
                    starts.append(next_start)
                if last or not atoms:
                    selected = index
                    atoms.clear()
                    connections = [[]]
                    closed = False
            if selected == index:
                atoms.append(line)
        elif marker == "CONECT" and atoms and not closed and (not in_model or index == selected):
            connections[-1].append(line)
        cursor += len(line)
    if not atoms:
        return None
    return {"index": selected, "pdb_atoms": atoms, "conect": connections, "starts": starts}


def _text_records(lines: Iterator[str], infmt: str) -> Iterator[str]:
    """Find record boundaries without trusting Open Babel's silent end-of-stream."""
    if infmt in _SMILES or infmt == "inchi":
        return iter_smiles_records(lines)
    if infmt in _MOL2:
        return _mol2_records(lines)
    if infmt == "xyz":
        return iter_xyz_records(lines)
    return iter_mol_records(lines)


def _read_text_record(
    path: str, infmt: str, options: ParseOptions, document: str | None
) -> dict[str, Any] | None:
    selected = None
    with (
        StringIO(document)
        if document is not None
        else Path(path).open(encoding=options.source_encoding, errors=options.source_decode_errors)
    ) as source:
        lines = chain((next(source, "").removeprefix("\ufeff"),), source)
        if infmt in _PDB:
            return _pdb_record(lines, last=options.only_last_frame, locate=document is not None)
        for index, text in enumerate(_text_records(lines, infmt)):
            # An arbitrary file ending in "C ..." is not a SMILES table.
            # Require the first token to be readable even in last-frame mode.
            if not index and infmt in _SMILES and text.startswith("<"):
                return None  # Leave XML to the CML reader.
            if index == 1 and infmt in _SMILES and selected is not None:
                checked_smiles_graph(selected[1])
            selected = index, text
            if not options.only_last_frame:
                break
    if selected is None:
        return None
    index, text = selected
    text = normalize_parser_line_endings(text)
    if infmt in _MOL2:
        return {"index": index, "mol2": text}
    if infmt in _MOL:
        return {"index": index, "mol": text}
    if infmt == "inchi":
        return {"index": index, "molecule": text.split(maxsplit=1)[0]}
    if infmt in _SMILES:
        checked_smiles_token(text)
        return {"index": index, "smiles": text}
    payload = extract_xyz_frame_payload(text)
    try:
        molecule = pybel.readstring(infmt, plain_xyz_record(payload))
    except OSError as exc:
        raise ParseError(f"Open Babel could not read {infmt} record {index}.") from exc
    return {"index": index, "molecule": molecule, "xyz": payload}


def _read_molecule(
    path: str, infmt: str, options: ParseOptions, document: str | None = None
) -> dict[str, Any] | None:
    selected = None
    try:
        if infmt in _TEXT_FORMATS or (infmt == "inchi" and infmt not in pybel.informats):
            return _read_text_record(path, infmt, options, document)
        molecules = (
            cast(Iterator[pybel.Molecule], pybel.readfile(infmt, path))
            if document is None
            else plugin_molecules(infmt, document)
        )
        for index, mol in enumerate(molecules):
            if mol is not None and mol.OBMol.NumAtoms():
                selected = {"index": index, "molecule": mol}
                if not options.only_last_frame:
                    break
    except (FormatMismatchError, ParseError):
        # A broken XYZ tail can itself look like a valid SMILES molecule.
        raise
    except Exception:
        return None
    return selected


def _cml_record(path: str, options: ParseOptions, document: str | None) -> dict[str, Any] | None:
    if document is None:
        try:
            with Path(path).open(
                encoding=options.source_encoding, errors=options.source_decode_errors
            ) as stream:
                head = stream.read(4096)
                if not is_cml(head.removeprefix("\ufeff")):
                    return None
                document = (head + stream.read()).removeprefix("\ufeff")
        except UnicodeError:
            return None
    if not is_cml(document):
        return None
    layout = locate_cml(document, capture=-1 if options.only_last_frame else 0)
    return {
        "format": "cml",
        "index": len(layout.frames) - 1 if options.only_last_frame else 0,
        "layout": layout,
    }


class OpenBabelParsePhase(Enum):
    FORMAT = auto()
    MOLECULE = auto()
    DONE = auto()


def _select_record(
    path: str,
    options: ParseOptions,
    document: str | None = None,
) -> dict[str, Any]:
    formats = iter(_candidate_formats(path))
    phase = OpenBabelParsePhase.FORMAT
    infmt = ""
    selected = None
    while phase is not OpenBabelParsePhase.DONE:
        if phase is OpenBabelParsePhase.FORMAT:
            infmt = next(formats, "")
            if not infmt:
                raise ParseError(f"OpenBabel could not parse {path or 'the loaded document'}.")
            phase = OpenBabelParsePhase.MOLECULE
        elif phase is OpenBabelParsePhase.MOLECULE:
            selected = (
                _cml_record(path, options, document)
                if infmt == "cml"
                else _read_molecule(path, infmt, options, document)
            )
            phase = OpenBabelParsePhase.DONE if selected is not None else OpenBabelParsePhase.FORMAT
        else:
            raise AssertionError(f"Unexpected Open Babel phase {phase!r}")
    assert selected is not None
    selected["format"] = infmt
    return selected


@dataclass(frozen=True, slots=True)
class _PluginLayout(LocatedSourceSegment):
    """Keep the selected native object local to the parse call."""

    record: Mapping[str, Any]


class OpenBabelFileParserMixin:
    format_id: ClassVar[str] = _OPENBABEL_FORMAT_ID

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        if not file_content.strip():
            raise FormatMismatchError("Empty Open Babel input")

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        parser = cast(BaseFileParser, self)
        options = parser.parse_options or ParseOptions(only_last_frame=parser.only_last_frame)
        document = LocatedTextBlock(0, len(file_content))
        frames: tuple[LocatedTextBlock, ...] = (document,)
        path = parser._file_path or ""
        record = _cml_record(path, options, file_content) or _select_record(
            path, options, file_content
        )
        if record["format"] == "cml":
            frames = record["layout"].frames
        # Reuse real text boundaries when available. Other third-party plugins
        # only expose a molecule and the enclosing document.
        fmt = record["format"]
        if fmt == "xyz":
            frames = locate_xyz_frames(file_content)
        elif fmt in _MOL:
            frames = locate_sdf_frames(file_content)
        elif fmt in _SMILES:
            frames = locate_smi_frames(file_content)
        elif fmt in _PDB or fmt in _MOL2:
            starts = (
                record.pop("starts")
                if fmt in _PDB
                else [match.start() for match in _MOL2_START.find_iter(file_content) or ()]
            )
            # Keep the preamble and trailer, including shared PDB CONECT
            # records, within the original segment's source evidence.
            boundaries = [0, *starts[1:], len(file_content)]
            frames = tuple(LocatedTextBlock(start, end) for start, end in pairwise(boundaries))
        return (_PluginLayout(segment=document, frames=frames, record=record),)

    def _default_frame_indices(self, frame_count: int) -> range:
        return range(frame_count)[:1]

    def _parse_located_segment_metadata(
        self,
        state: _FileParseState[Any],
        layout: LocatedSourceSegment,
    ) -> dict[str, Any]:
        assert isinstance(layout, _PluginLayout)
        state.context["source_format"] = layout.record["format"]
        return {"_source_records": layout.record}

    def _postprocess_frame_configuration(
        self,
        frame: Any,
        segment_metadata: Mapping[str, Any],
        *,
        segment_index: int | None,
        segment_frame_index: int,
        segment_frame_count: int,
    ) -> None:
        record = segment_metadata["_source_records"]
        frame._source_frame_index = record["index"]


class OpenBabelFileParserMemory(
    OpenBabelFileParserMixin,
    BaseFileParserMemory[
        OpenBabelFileMemory, OpenBabelFileFrameMemory, OpenBabelFileFrameParserMemory
    ],
):
    _frame_parser = OpenBabelFileFrameParserMemory
    _chem_file = OpenBabelFileMemory


class OpenBabelFileParserDisk(
    OpenBabelFileParserMixin,
    BaseFileParserDisk[OpenBabelFileDisk, OpenBabelFileFrameDisk, OpenBabelFileFrameParserDisk],
):
    allowed_formats = ()
    _frame_parser = OpenBabelFileFrameParserDisk
    _chem_file = OpenBabelFileDisk

    @classmethod
    def probe_file_format(cls, file_path: str | Path) -> bool:
        # The fallback also accepts binary plugin input. A text probe would reject it.
        return True

    def parse(
        self,
        file_path: str,
        total_charge: int | None = None,
        total_multiplicity: int | None = None,
        release_file_content: bool = False,
    ) -> OpenBabelFileDisk:
        """Let path-based plugins stream binary files without first decoding the whole artifact."""
        options = self._resolved_parse_options(
            total_charge,
            total_multiplicity,
            source_encoding=self.source_encoding,
            source_decode_errors=self.source_decode_errors,
        )
        self.parse_options = options
        path = Path(file_path)
        if (source := load_cml_source(path, options)) is not None:
            return self.parse_decoded_source(
                source,
                file_path=file_path,
                total_charge=total_charge,
                total_multiplicity=total_multiplicity,
                release_file_content=release_file_content,
            )
        record = _select_record(file_path, options)
        context = {"file_path": file_path, "source_format": record["format"]}
        metadata = self._frame_metadata({}, {"_source_records": record}, context)
        if options.total_charge is not None:
            metadata["charge"] = options.total_charge
        if options.total_multiplicity is not None:
            metadata["multiplicity"] = options.total_multiplicity
        frame = self._parse_frame("", additional_data=metadata)
        frame._source_frame_index = record["index"]
        self._apply_forced_charge_and_multiplicity(
            frame,
            charge=options.total_charge,
            multiplicity=options.total_multiplicity,
        )
        file = self._chem_file(
            **context,
            charge=frame.charge,
            multiplicity=frame.multiplicity,
        )
        file._source_size_bytes = path.stat().st_size
        file.append(frame)
        return file


def _OpenBabelFallbackReader(
    format_id: str = _OPENBABEL_FORMAT_ID,
    extensions: frozenset[str] = frozenset(),
    priority: int = -10_000,
) -> ParserDiskReader:
    """Preserve the old constructor while using the shared reader adapter."""
    return ParserDiskReader(
        format_id,
        extensions,
        StructureLevel.COORDS,
        OpenBabelFileParserDisk,
        priority,
        OpenBabelFileParserMemory,
    )


def set_fallback(registry: Registry, factory: Callable[[], ReaderCodec]) -> None:
    registry.register_unmatched_reader(factory, format_id=_OPENBABEL_FORMAT_ID, priority=-10_000)


def register(registry: Registry) -> None:
    with registry._registration(_OPENBABEL_FORMAT_ID) as needed:
        if needed:
            register_parser_reader(
                registry,
                OpenBabelFileParserDisk,
                OpenBabelFileParserMemory,
                priority=-10_000,
                unmatched=True,
                detection=ReaderDetection(confirm_header=confirm_header),
            )


def register_openbabel_fallback_reader(registry: Registry | None = None) -> None:
    from molop.io.codec_registry import default_registry

    register(default_registry if registry is None else registry)


__all__ = ["register", "register_openbabel_fallback_reader"]
