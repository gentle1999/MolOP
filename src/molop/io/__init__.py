"""Parse disk files, batches and in-memory data with the registered readers."""

import glob
import os
from collections.abc import Iterable, Iterator, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Literal, overload

from typing_extensions import Unpack

from molop.io._output_paths import absolute_path as _absolute_path
from molop.io.base_models.calculation_view import Calculation
from molop.io.codec_exceptions import FormatMismatchError, ParseError, UnsupportedFormatError
from molop.io.export_report import ExportOutcome, ExportReport
from molop.io.FileBatchModelDisk import FileBatchModelDisk
from molop.io.FileBatchParserDisk import (
    FileBatchParserDisk,
    _select_disk_readers,
)
from molop.io.FileBatchParserDisk import (
    single_file_parser as _single_file_parser,
)
from molop.io.memory_parser import (
    AutoBytesParser,
    AutoMemoryParser,
    AutoParserMemory,
    AutoTextParser,
)
from molop.io.parse_outcomes import (
    BatchParseError,
    BatchParseResult,
    FileParseOutcome,
    ParseFailure,
)
from molop.io.protocols import PathInput, PathSpec

from .codec_types import FileBundle, ParseOptions, ParseSettings, SidecarInput


if TYPE_CHECKING:
    from molop.io.FileBatchModelDisk import FileDiskObj


def AutoFileParser(
    file_path: PathSpec,
    *,
    total_charge: int | None = None,
    total_multiplicity: int | None = None,
    only_extract_structure: bool = False,
    only_last_frame: bool = False,
    capture_source_evidence: bool = False,
    source_encoding: str = "utf-8",
    release_file_content: bool = True,
    parser_detection: str = "auto",
    parse_options: ParseOptions | None = None,
    sidecars: SidecarInput = False,
    **settings: Unpack[ParseSettings],
) -> "FileDiskObj":
    """Parse one file with automatic format detection.

    Pass one file path to receive its file model directly. Use `AutoParser`
    for globs or batches. This function runs in the caller's process.

    ``parser_detection="auto"`` first uses the path extension and reader
    probes to narrow the candidates, then lets the parser's format checks
    validate the complete source. Pass a format id to select a reader
    explicitly while retaining the same file-level return type.

    Use ``sidecars=True`` to discover companion files supported by this reader.
    A path or sequence of paths selects files explicitly, relative to the
    primary file's directory. Decoding and structure recovery settings such
    as ``source_decode_errors`` are accepted directly.

    Raises:
        TypeError: If ``file_path`` is not a text path-like object.
        ValueError: If ``file_path`` is not an existing regular file.
        UnsupportedFormatError: If no reader is registered or the input version is unsupported.
        FormatMismatchError: If all candidate readers reject the input format.
        ParseError: If a selected reader fails during parsing.
    """
    try:
        path_value = os.fspath(file_path)
    except TypeError as exc:
        raise TypeError("file_path must be a path-like object") from exc
    if not isinstance(path_value, str):
        raise TypeError("file_path must resolve to a text path, not bytes")

    path = Path(_absolute_path(path_value))
    if not path.is_file():
        raise ValueError(f"File {path} does not exist or is not a regular file.")

    possible_readers = _select_disk_readers(
        str(path),
        parser_detection,
        source_encoding=parse_options.source_encoding
        if isinstance(parse_options, ParseOptions)
        else source_encoding,
    )
    outcome = _single_file_parser(
        file_path=str(path),
        possible_readers=possible_readers,
        total_charge=total_charge,
        total_multiplicity=total_multiplicity,
        only_extract_structure=only_extract_structure,
        only_last_frame=only_last_frame,
        capture_source_evidence=capture_source_evidence,
        source_encoding=source_encoding,
        release_file_content=release_file_content,
        parse_options=parse_options,
        sidecars=sidecars,
        **settings,
        return_outcome=True,
    )
    if outcome.succeeded and outcome.value is not None:
        return outcome.value

    failure = outcome.failure
    message = failure.message if failure is not None else f"Failed to parse file {path}."
    if outcome.status == "unsupported":
        raise UnsupportedFormatError(message)
    if outcome.status == "mismatch":
        raise FormatMismatchError(message)
    raise ParseError(message)


def split_path_pattern(path_str: str) -> tuple[Path, str]:
    p = Path(path_str)
    parts = p.parts

    split_index = len(parts)
    for i, part in enumerate(parts):
        if glob.has_magic(part):
            split_index = i
            break
    base_path = Path(*parts[:split_index])
    pattern = str(Path(*parts[split_index:])) if split_index < len(parts) else ""

    return base_path, pattern


def _expand_path_spec(path_spec: PathSpec) -> list[Path]:
    path_str = os.fspath(path_spec)
    if not isinstance(path_str, str):
        raise TypeError("path-like objects must resolve to str, not bytes")
    if os.path.isfile(path_str):
        return [Path(path_str)]
    if not glob.has_magic(path_str):
        return [Path(path_str)]
    base_path, pattern = split_path_pattern(path_str)
    return sorted(base_path.glob(pattern))


def _normalize_file_paths(file_path: PathInput) -> list[Path]:
    paths_by_key: dict[str, Path] = {}
    for absolute_path in _expand_file_paths_preserving_duplicates(file_path):
        key = os.path.normcase(os.fspath(absolute_path))
        paths_by_key.setdefault(key, absolute_path)

    return [paths_by_key[key] for key in sorted(paths_by_key)]


def _expand_file_paths_preserving_duplicates(file_path: PathInput) -> Iterator[Path]:
    """Expand iterator inputs in caller order without applying batch deduplication."""

    if isinstance(file_path, (str, os.PathLike)):
        path_specs: Iterable[PathSpec] = (file_path,)
    else:
        try:
            path_specs = iter(file_path)
        except TypeError as exc:
            raise TypeError(
                "file_path must be a path-like object or an iterable of path-like objects"
            ) from exc

    for index, path_spec in enumerate(path_specs):
        if not isinstance(path_spec, (str, os.PathLike)):
            raise TypeError(
                f"file_path[{index}] must be a path-like object, got {type(path_spec).__name__}"
            )
        try:
            expanded_paths = _expand_path_spec(path_spec)
        except TypeError as exc:
            raise TypeError(
                f"file_path[{index}] must resolve to a text path, got {type(path_spec).__name__}"
            ) from exc
        yield from (Path(_absolute_path(path)) for path in expanded_paths)


@overload
def AutoParser(
    file_path: PathInput,
    *,
    total_charge: int | None = None,
    total_multiplicity: int | None = None,
    n_jobs: int = -1,
    only_extract_structure: bool = False,
    only_last_frame: bool = False,
    capture_source_evidence: bool = False,
    source_encoding: str = "utf-8",
    release_file_content: bool = True,
    parser_detection: str = "auto",
    parse_options: ParseOptions | None = None,
    return_report: Literal[False] = False,
    sidecars: SidecarInput = False,
    **settings: Unpack[ParseSettings],
) -> FileBatchModelDisk["FileDiskObj"]: ...


@overload
def AutoParser(
    file_path: PathInput,
    *,
    total_charge: int | None = None,
    total_multiplicity: int | None = None,
    n_jobs: int = -1,
    only_extract_structure: bool = False,
    only_last_frame: bool = False,
    capture_source_evidence: bool = False,
    source_encoding: str = "utf-8",
    release_file_content: bool = True,
    parser_detection: str = "auto",
    parse_options: ParseOptions | None = None,
    return_report: Literal[True],
    sidecars: SidecarInput = False,
    **settings: Unpack[ParseSettings],
) -> BatchParseResult[FileBatchModelDisk["FileDiskObj"], "FileDiskObj"]: ...


def AutoParser(
    file_path: PathInput,
    *,
    total_charge: int | None = None,
    total_multiplicity: int | None = None,
    n_jobs: int = -1,
    only_extract_structure=False,
    only_last_frame=False,
    capture_source_evidence: bool = False,
    source_encoding: str = "utf-8",
    release_file_content: bool = True,
    parser_detection: str = "auto",
    parse_options: ParseOptions | None = None,
    return_report: bool = False,
    sidecars: SidecarInput = False,
    **settings: Unpack[ParseSettings],
) -> (
    FileBatchModelDisk["FileDiskObj"]
    | BatchParseResult[FileBatchModelDisk["FileDiskObj"], "FileDiskObj"]
):
    """Parse a path, a glob or a collection of inputs into a batch.

    Parameters:
        file_path (PathInput):
            A path, glob pattern, or iterable containing paths and glob patterns.
        total_charge (int | None):
            Override the charge for every input. By default the reader resolves the charge.
        total_multiplicity (int | None):
            Override the spin multiplicity for every input. Defaults depend on the reader.
        n_jobs (int):
            Worker count. Use -1 for automatic parallelism or 1 for serial parsing.
        only_extract_structure (bool):
            Request structure-only parsing and skip non-structural results.
        only_last_frame (bool):
            Retain only the final frame of each file.
        capture_source_evidence (bool):
            Capture source locations and provenance where supported.
        source_encoding (str):
            Text encoding for decoding the source and computing byte offsets.
        release_file_content (bool):
            Release raw file content after parsing.
        parser_detection (str):
            Use path and content checks with `"auto"`, or specify a reader ID.
        parse_options (ParseOptions | None):
            Reusable options. Their charge, spin, frame selection, source evidence,
            encoding and raw content settings take precedence over individual arguments.
        sidecars (bool | str | Path | Sequence[str | Path]):
            Discover companion files for each primary input, or select paths
            relative to each input's directory. False keeps any selection in `parse_options`.
        return_report (bool):
            Include one outcome for each distinct expanded path alongside the batch.
            Unmatched glob patterns contribute no paths.
        **settings: Per-call options such as `source_decode_errors` and `force_unit_transform`.

    Returns:
        FileBatchModelDisk or BatchParseResult: Parsed files sorted by absolute path,
            or the batch and its outcomes when return_report is True.
    """
    files = _normalize_file_paths(file_path)
    parser = FileBatchParserDisk(n_jobs=n_jobs)
    if return_report:
        return parser.parse_with_report(
            files,
            total_charge=total_charge,
            total_multiplicity=total_multiplicity,
            only_extract_structure=only_extract_structure,
            only_last_frame=only_last_frame,
            capture_source_evidence=capture_source_evidence,
            source_encoding=source_encoding,
            release_file_content=release_file_content,
            parser_detection=parser_detection,
            parse_options=parse_options,
            sidecars=sidecars,
            **settings,
        )
    return parser.parse(
        files,
        total_charge=total_charge,
        total_multiplicity=total_multiplicity,
        only_extract_structure=only_extract_structure,
        only_last_frame=only_last_frame,
        capture_source_evidence=capture_source_evidence,
        source_encoding=source_encoding,
        release_file_content=release_file_content,
        parser_detection=parser_detection,
        parse_options=parse_options,
        sidecars=sidecars,
        **settings,
    )


def iter_parse_outcomes(
    file_path: PathInput,
    *,
    total_charge: int | None = None,
    total_multiplicity: int | None = None,
    n_jobs: int = -1,
    only_extract_structure: bool = False,
    only_last_frame: bool = False,
    capture_source_evidence: bool = False,
    source_encoding: str = "utf-8",
    release_file_content: bool = True,
    parser_detection: str = "auto",
    parse_options: ParseOptions | None = None,
    fail_fast: bool = False,
    sidecars: SidecarInput = False,
    **settings: Unpack[ParseSettings],
) -> Iterator[FileParseOutcome["FileDiskObj"]]:
    """Stream one structured parse outcome for each normalized input path.

    The returned iterator yields parallel results as they complete and closes
    MolOP's worker/result resources when the consumer stops early.  Input
    paths are expanded in caller order and repeated paths produce repeated
    outcomes. The iterator does not retain a batch. With ``fail_fast=True``,
    the first unsuccessful input raises `BatchParseError` after cancelling
    active work.
    """

    expanded = _expand_file_paths_preserving_duplicates(file_path)
    # Keep known-size inputs eligible for the small-batch scheduler, but never
    # exhaust an input stream before its first outcome.
    files = list(expanded) if isinstance(file_path, (os.PathLike, Sequence)) else expanded
    return FileBatchParserDisk(n_jobs=n_jobs).iter_outcomes(
        files,
        total_charge=total_charge,
        total_multiplicity=total_multiplicity,
        only_extract_structure=only_extract_structure,
        only_last_frame=only_last_frame,
        capture_source_evidence=capture_source_evidence,
        source_encoding=source_encoding,
        release_file_content=release_file_content,
        parser_detection=parser_detection,
        parse_options=parse_options,
        sidecars=sidecars,
        **settings,
        fail_fast=fail_fast,
    )


__all__ = [
    "AutoBytesParser",
    "AutoFileParser",
    "AutoMemoryParser",
    "AutoParser",
    "AutoParserMemory",
    "AutoTextParser",
    "BatchParseError",
    "BatchParseResult",
    "Calculation",
    "ExportOutcome",
    "ExportReport",
    "FileBundle",
    "FileParseOutcome",
    "ParseFailure",
    "iter_parse_outcomes",
    "FileBatchModelDisk",
    "FileBatchParserDisk",
    "split_path_pattern",
]
