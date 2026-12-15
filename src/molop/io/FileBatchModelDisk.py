from __future__ import annotations

import operator
import os
import random
import shutil
from collections import Counter, OrderedDict
from collections.abc import Callable, Iterable, Iterator, MutableMapping, Sequence
from hashlib import sha256
from pathlib import Path
from typing import (
    TYPE_CHECKING,
    Any,
    Generic,
    Literal,
    Protocol,
    TypeAlias,
    TypeGuard,
    TypeVar,
    cast,
    overload,
)

import numpy as np
import pandas as pd
from molgr import ReconstructionBatchResult

from molop.config import molopconfig, moloplogger
from molop.io._batch_format_transform import BatchFormatTransformMixin
from molop.io._output_paths import check_output_paths
from molop.io.base_models.ChemFileFrame import VibrationSamplingMethod
from molop.io.base_models.summary import build_summary_df
from molop.io.frame_selection import (
    FrameSelector,
    integer_index,
    normalize_frame_selector,
    validate_frame_selector,
)
from molop.io.protocols import DiskFileLike, PathInput, PathSpec
from molop.utils.progressbar import parallel_map


if TYPE_CHECKING:
    from molop.io._typing_catalog import FileDiskObj
else:
    FileDiskObj: TypeAlias = Any


def _text_path(path: PathSpec) -> str:
    key = os.fspath(path)
    if not isinstance(key, str):
        raise TypeError("Batch keys must resolve to text paths")
    return key


def _path_key(path: PathSpec) -> str:
    return os.path.normcase(os.path.abspath(_text_path(path)))


def _looks_like_disk_file(obj: object) -> TypeGuard[DiskFileLike]:
    """Return whether an object satisfies the shared disk-file protocol."""

    return isinstance(obj, DiskFileLike) and bool(obj.file_path)


def _endpoint_output_directories(
    diskfiles: Sequence[DiskFileLike], destination: Path
) -> dict[str, Path]:
    source_paths = [str(diskfile.file_path) for diskfile in diskfiles]
    stems = [Path(source_path).stem or "source" for source_path in source_paths]
    stem_counts = Counter(stem.casefold() for stem in stems)
    used_names: set[str] = set()
    output_directories: dict[str, Path] = {}

    for source_path, stem in zip(source_paths, stems, strict=True):
        directory_name = stem if stem not in {".", ".."} else "source"
        if stem_counts[stem.casefold()] > 1 or directory_name.casefold() in used_names:
            path_digest = sha256(os.fsencode(os.path.abspath(source_path))).hexdigest()[:12]
            directory_name = f"{stem}-{path_digest}"

        candidate = directory_name
        duplicate_index = 2
        while candidate.casefold() in used_names:
            candidate = f"{directory_name}-{duplicate_index}"
            duplicate_index += 1

        used_names.add(candidate.casefold())
        output_directories[source_path] = destination / candidate

    return output_directories


R = TypeVar("R")
TFile = TypeVar("TFile")
TFileDisk = TypeVar("TFileDisk", bound=FileDiskObj)


def calculation_error_state(diskfile: Any) -> bool | None:
    """Combine job termination with explicit failures in any selected frame."""
    if any(getattr(frame, "is_error", None) is True for frame in diskfile):
        return True
    if hasattr(diskfile, "is_error"):
        return diskfile.is_error
    if len(diskfile) and all(getattr(frame, "is_normal", None) for frame in diskfile):
        return False
    return None


class HasNumImaginary(Protocol):
    @property
    def num_imaginary(self) -> int: ...


class HasVibrations(Protocol):
    @property
    def vibrations(self) -> HasNumImaginary: ...


class FileBatchModelDisk(BatchFormatTransformMixin, MutableMapping, Generic[TFileDisk]):
    """
    A class to store a batch of files and their corresponding models.
    """

    def __init__(self, diskfiles: Iterable[TFileDisk] | None = None):
        self.__diskfiles: OrderedDict[str, TFileDisk] = OrderedDict()
        if diskfiles is not None:
            self.add_diskfiles(diskfiles)

    @overload
    def parallel_execute(
        self,
        func: Callable[..., R],
        desc: str = "",
        n_jobs: int = -1,
        return_as: Literal["list", "generator", "generator_unordered"] = "list",
        *args: Any,
        _diskfiles_snapshot: Sequence[TFileDisk] | None = None,
        return_results: Literal[False],
        **kwargs: Any,
    ) -> None: ...
    @overload
    def parallel_execute(
        self,
        func: Callable[..., R],
        desc: str = "",
        n_jobs: int = -1,
        return_as: Literal["list", "generator", "generator_unordered"] = "list",
        *args: Any,
        _diskfiles_snapshot: Sequence[TFileDisk] | None = None,
        return_results: Literal[True],
        **kwargs: Any,
    ) -> Iterable[R]: ...
    @overload
    def parallel_execute(
        self,
        func: Callable[..., R],
        desc: str = "",
        n_jobs: int = -1,
        return_as: Literal["list", "generator", "generator_unordered"] = "list",
        *args: Any,  # do not use this parameter
        _diskfiles_snapshot: Sequence[TFileDisk] | None = None,
        return_results: None = None,
        **kwargs: Any,
    ) -> Iterable[R] | None: ...
    def parallel_execute(
        self,
        func: Callable[..., R],
        desc: str = "",
        n_jobs: int = -1,
        return_as: Literal["list", "generator", "generator_unordered"] = "list",
        *args: Any,  # do not use this parameter
        _diskfiles_snapshot: Sequence[TFileDisk] | None = None,
        return_results: bool | None = None,
        **kwargs: Any,
    ) -> Iterable[R] | None:
        """
        Internal helper to execute a function over the batch in parallel or serial.
        Refactored to support Adaptive UI (Rich/Ipywidgets) and Type Hints.

        Accepts extra keyword arguments to pass to the function.

        Parameters:
            func (Callable[..., R]): The function to execute.
            desc (str, optional): The description to show in the progress bar. Defaults to "".
            n_jobs (int, optional): The number of jobs to use. Defaults to -1.
            return_as (Literal["list", "generator", "generator_unordered"], optional): The return mode to use. Defaults to "list".
            _diskfiles_snapshot (Sequence[TFileDisk] | None, optional): Internal precomputed
                batch snapshot used by callers that need the same item order for zipping results.
            return_results (bool | None, optional): When False, exhaust execution and return None.
                When None, list results containing only implicit None values are returned as None.
            **kwargs: Additional keyword arguments to pass to the function.
        Returns:
            Iterable[R] | None: The function results, or None for side-effect-only calls.
        """
        diskfiles = (
            _diskfiles_snapshot if _diskfiles_snapshot is not None else self._snapshot_diskfiles()
        )

        return parallel_map(
            lambda diskfile: func(diskfile, *args, **kwargs),
            diskfiles,
            n_jobs=molopconfig.set_n_jobs(n_jobs),
            desc=desc,
            total=len(diskfiles),
            disable=not molopconfig.show_progress_bar,
            return_as=return_as,
            return_results=return_results,
            maxtasks_per_child=50,
            max_nbytes=molopconfig.parallel_max_size,
        )

    def _prewarm_topologies(
        self,
        *,
        frame: FrameSelector = "all",
        _diskfiles_snapshot: Sequence[TFileDisk] | None = None,
        backend: Literal["cpp", "python"] | None = None,
        make_dative_bonds: bool | None = None,
        make_stereochemistry: bool | None = None,
        max_workers: int | None = None,
        queue_size: int = 16,
        ordered: bool = False,
        raise_on_error: bool = False,
    ) -> list[ReconstructionBatchResult]:
        """Prewarm coordinate-only frames with MolGR's native batch API.

        Frames are gathered in this process and submitted as one or more
        configuration-homogeneous batches.  This keeps MolGR's bounded native
        worker pool at the outermost reconstruction boundary instead of
        nesting it inside :meth:`parallel_execute` workers.
        """

        from molop.io.base_models.Molecule import reconstruct_topologies_batch

        diskfiles = (
            _diskfiles_snapshot if _diskfiles_snapshot is not None else self._snapshot_diskfiles()
        )

        def iter_frames() -> Iterable[Any]:
            for diskfile in diskfiles:
                file_frames = getattr(diskfile, "frames", None)
                if file_frames is None:
                    file_frames = diskfile
                frame_ids = normalize_frame_selector(
                    frame,
                    len(file_frames),
                    parameter_name="frame",
                    validate_range=True,
                )
                yield from (file_frames[frame_id] for frame_id in frame_ids)

        return reconstruct_topologies_batch(
            iter_frames(),
            backend=backend,
            make_dative_bonds=make_dative_bonds,
            make_stereochemistry=make_stereochemistry,
            max_workers=max_workers,
            queue_size=queue_size,
            ordered=ordered,
            raise_on_error=raise_on_error,
            retain_results=False,
        )

    def _snapshot_diskfiles(self) -> list[TFileDisk]:
        return list(self.__diskfiles.values())

    def _filter_diskfiles(
        self, diskfiles: Sequence[TFileDisk], keep_flags: Iterable[bool]
    ) -> FileBatchModelDisk[TFileDisk]:
        return self._new_batch_from_sorted_diskfiles(
            diskfile for diskfile, keep in zip(diskfiles, keep_flags, strict=True) if keep
        )

    def _add_sorted_diskfiles(self, diskfiles: Iterable[TFileDisk]) -> None:
        for diskfile in diskfiles:
            if not _looks_like_disk_file(diskfile):
                raise TypeError(f"diskfiles must be MolOP file-like objects, got {type(diskfile)}")
            if diskfile.file_path not in self.__diskfiles:
                self.__diskfiles[diskfile.file_path] = diskfile
            else:
                moloplogger.warning(
                    f"File {diskfile.file_path} already exists in the batch, skipped"
                )

    def add_diskfiles(self, diskfiles: Iterable[TFileDisk]) -> None:
        """
        Add disk files to the batch.

        Parameters:
            diskfiles (Iterable[FileDiscObj]): The disk files to add.
        """
        self._add_sorted_diskfiles(sorted(diskfiles, key=lambda d: d.file_path))

    @classmethod
    def new_batch(cls, diskfiles: Iterable[TFileDisk]):
        new_batch: FileBatchModelDisk[TFileDisk] = cls()
        new_batch.add_diskfiles(diskfiles)
        return new_batch

    @classmethod
    def _new_batch_from_sorted_diskfiles(
        cls, diskfiles: Iterable[TFileDisk]
    ) -> FileBatchModelDisk[TFileDisk]:
        new_batch: FileBatchModelDisk[TFileDisk] = cls()
        new_batch._add_sorted_diskfiles(diskfiles)
        return new_batch

    def __repr__(self) -> str:
        return f"{self.__class__.__name__}({len(self)})"

    def _stored_key(self, path: PathSpec) -> str:
        key = _text_path(path)
        if key in self.__diskfiles:
            return key
        return os.path.abspath(key)

    def __contains__(self, key: object) -> bool:
        if isinstance(key, (str, os.PathLike)):
            return self._stored_key(key) in self.__diskfiles
        return _looks_like_disk_file(key) and key in self.__diskfiles.values()

    @overload
    def __getitem__(self, key: int | PathSpec) -> TFileDisk: ...
    @overload
    def __getitem__(
        self, key: slice | Sequence[int | PathSpec]
    ) -> FileBatchModelDisk[TFileDisk]: ...
    def __getitem__(
        self,
        key: int | PathSpec | slice | Sequence[int | PathSpec],
    ) -> TFileDisk | FileBatchModelDisk[TFileDisk]:
        if isinstance(key, (str, os.PathLike)):
            return self.__diskfiles[self._stored_key(key)]
        if isinstance(key, slice):
            return self._new_batch_from_sorted_diskfiles(self._snapshot_diskfiles()[key])
        if isinstance(key, (Sequence, np.ndarray)) and not isinstance(key, (bytes, bytearray)):
            files = self._snapshot_diskfiles()
            return self._new_batch_from_sorted_diskfiles(
                self.__diskfiles[self._stored_key(k)]
                if isinstance(k, (str, os.PathLike))
                else files[integer_index(k, message=f"Invalid key type: {type(k)}")]
                for k in key
            )
        index = integer_index(key, message=f"Invalid key type: {type(key)}")
        return self._snapshot_diskfiles()[index]

    def require(self, key: int | PathSpec, expected_cls: type[TFile]) -> TFile:
        """Return a file with precise type hints, validating at runtime.

        This avoids hardcoding a global list of concrete file classes while still
        allowing callers to opt into format-specific APIs.
        """

        value = self[key]
        if not isinstance(value, expected_cls):
            raise TypeError(
                f"Expected {expected_cls.__name__} for key {key!r}, got {type(value).__name__}"
            )
        return value

    def __setitem__(self, key: PathSpec, value: FileDiskObj) -> None:
        key = _text_path(key)
        if key not in self.__diskfiles and os.path.abspath(key) in self.__diskfiles:
            key = os.path.abspath(key)
        if not _looks_like_disk_file(value):
            raise TypeError(f"Value must be a MolOP file-like object, got {type(value)}")
        if key in self.__diskfiles:
            moloplogger.warning(
                f"File {key} already exists in the batch, replaced with the new one"
            )
        self.__diskfiles[key] = cast(TFileDisk, value)

    def __delitem__(self, key: PathSpec | int) -> None:
        if isinstance(key, (str, os.PathLike)):
            key = self._stored_key(key)
        else:
            index = integer_index(key, message=f"Invalid key type: {type(key)}")
            key = list(self.__diskfiles)[index]
        del self.__diskfiles[key]

    # MutableMapping's implementations assume iteration yields keys.
    def popitem(self) -> tuple[str, TFileDisk]:
        return self.__diskfiles.popitem()

    def clear(self) -> None:
        self.__diskfiles.clear()

    def __reversed__(self) -> Iterator[TFileDisk]:
        return reversed(self.__diskfiles.values())

    def __len__(self) -> int:
        return len(self.__diskfiles)

    def __iter__(self) -> Iterator[TFileDisk]:  # type: ignore[override]
        return iter(self.__diskfiles.values())

    def keys(self):
        return self.__diskfiles.keys()

    def values(self):
        return self.__diskfiles.values()

    def items(self):
        return self.__diskfiles.items()

    def __add__(self, other: FileBatchModelDisk[TFileDisk]) -> FileBatchModelDisk[TFileDisk]:
        """
        Operator +: Merge two batches (Union).

        Supports passing another FileBatchModelDisk instance.

        Parameters:
            other (FileBatchModelDisk): The other batch to merge with.

        Returns:
            FileBatchModelDisk: A new batch containing all unique files from both batches.
        """
        if not isinstance(other, FileBatchModelDisk):
            return NotImplemented
        new_batch = self._new_batch_from_sorted_diskfiles(self)
        new_batch._add_sorted_diskfiles(other)
        return new_batch

    @staticmethod
    def _operand_paths(other: FileBatchModelDisk[TFileDisk] | PathInput) -> set[str]:
        if isinstance(other, FileBatchModelDisk):
            return {_path_key(f.file_path) for f in other}
        if isinstance(other, (str, os.PathLike)):
            return {_path_key(other)}
        return {_path_key(path) for path in other}

    def __sub__(
        self, other: FileBatchModelDisk[TFileDisk] | PathInput
    ) -> FileBatchModelDisk[TFileDisk]:
        """
        Operator -: Remove files from the batch (Difference).

        Supports passing another batch OR a simple list of file paths.
        This avoids the IO overhead of parsing files just to exclude them.

        Parameters:
            other (Union[FileBatchModelDisk, Iterable[str]]): The other batch or list of file paths to exclude.

        Returns:
            FileBatchModelDisk: A new batch containing files not present in the other batch.
        """
        other_paths = self._operand_paths(other)
        return self._new_batch_from_sorted_diskfiles(
            f for f in self if _path_key(f.file_path) not in other_paths
        )

    def __and__(
        self, other: FileBatchModelDisk[TFileDisk] | PathInput
    ) -> FileBatchModelDisk[TFileDisk]:
        """
        Operator &: Keep only files present in both (Intersection).

        Also supports passing a list of file paths.

        Parameters:
            other (Union[FileBatchModelDisk, Iterable[str]]): The other batch or list of file paths to intersect with.

        Returns:
            FileBatchModelDisk: A new batch containing files present in both batches.
        """
        other_paths = self._operand_paths(other)
        return self._new_batch_from_sorted_diskfiles(
            f for f in self if _path_key(f.file_path) in other_paths
        )

    @property
    def file_paths(self) -> list[str]:
        """
        Get the file paths of the batch.

        Returns:
            List[str]: The file paths.
        """
        return [diskfile.file_path for diskfile in self]

    @property
    def file_names(self) -> list[str]:
        """
        Get the file names of the batch.

        Returns:
            List[str]: The file names.
        """
        return [diskfile.filename for diskfile in self]

    def filter_state(
        self,
        state: Literal["ts", "error", "opt", "normal", "thermal", "no-img"],
        negate: bool = False,
        n_jobs: int = -1,
    ) -> FileBatchModelDisk[TFileDisk]:
        """
        Filter the files based on their state using the new execution engine.

        Parameters:
            state (Literal["ts", "error", "opt", "normal", "thermal", "no-img"]): The state to filter.
            negate (bool): Whether to negate the filter.
            n_jobs (int): Number of parallel jobs to filter.

        Returns:
            FileBatchModelDisk: The filtered batch.
        """

        if state not in {"ts", "error", "opt", "normal", "thermal", "no-img"}:
            raise ValueError(f"Invalid state: {state}")

        def has_frequency_data(vibrations: Any) -> bool:
            try:
                return len(vibrations) > 0
            except TypeError:
                frequencies = getattr(vibrations, "frequencies", None)
                if frequencies is None:
                    return True
                try:
                    return len(frequencies) > 0
                except TypeError:
                    return True

        def judge_func(diskfile: TFileDisk) -> bool:
            res: bool = False
            if state == "ts":
                res = any(getattr(frame, "is_TS", None) for frame in diskfile)
            elif state == "error":
                res = calculation_error_state(diskfile) is True
            elif state == "opt":
                if (
                    any(
                        getattr(frame, "geometry_optimization_status", None) is not None
                        for frame in diskfile
                    )
                    and (opt_frame := getattr(diskfile, "closest_optimized_frame", None))
                    is not None
                ):
                    res = calculation_error_state(diskfile) is False and opt_frame.is_optimized
                else:
                    res = False
            elif state == "normal":
                res = calculation_error_state(diskfile) is False
            elif state == "thermal":
                res = any(
                    getattr(frame, "thermal_informations", None) is not None for frame in diskfile
                )
            elif state == "no-img":
                vibration_frames: list[HasVibrations] = [
                    cast(HasVibrations, frame)
                    for frame in diskfile
                    if (vibrations := getattr(frame, "vibrations", None)) is not None
                    and has_frequency_data(vibrations)
                ]
                res = bool(vibration_frames) and all(
                    frame.vibrations.num_imaginary == 0 for frame in vibration_frames
                )
            return res != negate

        desc = f"Filtering {state} files{' negated' if negate else ''} with {molopconfig.set_n_jobs(n_jobs)} jobs"
        diskfiles = self._snapshot_diskfiles()
        return self._filter_diskfiles(
            diskfiles,
            self.parallel_execute(
                judge_func,
                desc,
                n_jobs,
                return_as="generator",
                _diskfiles_snapshot=diskfiles,
                return_results=True,
            ),
        )

    def filter_value(
        self,
        target: Literal["charge", "multiplicity", "format"],
        value: str | float | int,
        compare: Literal["==", "!=", ">", "<", ">=", "<="] = "==",
        n_jobs: int = -1,
    ) -> FileBatchModelDisk[TFileDisk]:
        """
        Filter with updated operator module and parallel execution.

        Parameters:
            target (Literal["charge", "multiplicity", "format"]): The target property to filter.
            value (Union[str, float, int]): The value to compare against.
            compare (Literal["==", "!=", ">", "<", ">=", "<="]): The comparison operator.
            n_jobs (int): Number of parallel jobs to filter.

        Returns:
            FileBatchModelDisk: The filtered batch.
        """
        compare_ops = {
            "==": operator.eq,
            "!=": operator.ne,
            ">": operator.gt,
            "<": operator.lt,
            ">=": operator.ge,
            "<=": operator.le,
        }
        if target not in {"charge", "multiplicity", "format"}:
            raise ValueError(f"Invalid target: {target}")
        if compare not in compare_ops:
            raise ValueError(f"Invalid comparison: {compare}")
        op_func = compare_ops[compare]

        def judge_func(diskfile: TFileDisk) -> bool:
            if target == "format":
                return op_func(diskfile.file_format, value)
            if not len(diskfile):
                return False
            if target == "charge":
                return op_func(diskfile[-1].charge, value)
            return op_func(diskfile[-1].multiplicity, value)

        desc = f"Filtering files with {target} {compare} {value} with {molopconfig.set_n_jobs(n_jobs)} jobs"
        diskfiles = self._snapshot_diskfiles()
        return self._filter_diskfiles(
            diskfiles,
            self.parallel_execute(
                judge_func,
                desc,
                n_jobs,
                return_as="generator",
                _diskfiles_snapshot=diskfiles,
                return_results=True,
            ),
        )

    def filter_custom(
        self,
        condition: Callable[[TFileDisk], bool],
        n_jobs: int = -1,
    ) -> FileBatchModelDisk[TFileDisk]:
        """
        Filter the files based on a custom callable condition.

        This allows for complex filtering logic that goes beyond simple state or value checks.

        Parameters:
            condition (Callable[[FileDiscObj], bool]): A function that accepts a diskfile object and returns True (keep) or False (discard).
            n_jobs (int): Number of parallel jobs.

        Returns:
            FileBatchModelDisk: A new batch containing only the files that satisfy the condition.
        """
        effective_jobs = molopconfig.set_molgr_n_jobs(n_jobs)
        desc = f"Filtering with custom function with {effective_jobs} jobs"
        diskfiles = self._snapshot_diskfiles()
        # A user callback may inspect any frame-level graph (``rdmol``,
        # canonical SMILES, descriptors, ...).  Materialize those graphs in
        # the parent process before the callback can run in a loky worker.
        if molopconfig.prewarm_topologies:
            self._prewarm_topologies(
                _diskfiles_snapshot=diskfiles,
                max_workers=effective_jobs,
            )
        return self._filter_diskfiles(
            diskfiles,
            self.parallel_execute(
                condition,
                desc,
                effective_jobs,
                return_as="generator",
                _diskfiles_snapshot=diskfiles,
                return_results=True,
            ),
        )

    def groupby(
        self, key_func: Callable[[TFileDisk], str], n_jobs: int = -1
    ) -> dict[str, FileBatchModelDisk[TFileDisk]]:
        """
        Group the files into multiple batches based on a key function.

        Parameters:
            key_func (Callable[[FileDiscObj], str]): A function that generates a group key for each file.
            n_jobs (int): Number of parallel jobs to calculate keys.

        Returns:
            (dict[str, FileBatchModelDisk]): A dictionary where keys are group names and values are new batch objects.
        """
        effective_jobs = molopconfig.set_molgr_n_jobs(n_jobs)
        desc = f"Grouping files with {effective_jobs} jobs"
        diskfiles = self._snapshot_diskfiles()
        # ``key_func`` is intentionally arbitrary, so treat it as graph
        # dependent even when the current callback only uses metadata.  This
        # keeps future callbacks from accidentally entering MolGR in workers.
        if molopconfig.prewarm_topologies:
            self._prewarm_topologies(
                _diskfiles_snapshot=diskfiles,
                max_workers=effective_jobs,
            )
        keys = self.parallel_execute(
            key_func,
            desc,
            effective_jobs,
            return_as="generator",
            _diskfiles_snapshot=diskfiles,
            return_results=True,
        )
        temp_groups: dict[str, list[TFileDisk]] = {}
        for diskfile, key in zip(diskfiles, keys, strict=True):
            if key not in temp_groups:
                temp_groups[key] = []
            temp_groups[key].append(diskfile)
        return {
            group_key: self._new_batch_from_sorted_diskfiles(files)
            for group_key, files in temp_groups.items()
        }

    def filter_by_codec_id(
        self,
        codec_id: str,
        *,
        negate: bool = False,
        n_jobs: int = -1,
        on_missing: Literal["keep", "drop", "error"] = "drop",
    ) -> FileBatchModelDisk[TFileDisk]:
        """Filter batch by detected reader codec id.

        This differs from `filter_value(target="format", ...)` which filters by file suffix.

        Parameters:
            codec_id: Reader format id (e.g. "xyz", "g16log"). Compared against each diskfile's
                `detected_format_id` populated during parsing.
            negate: If True, invert the predicate.
            n_jobs: Parallel jobs.
            on_missing: Behavior when `detected_format_id` is missing/None on an item.
                - "drop": drop the item
                - "keep": keep the item
                - "error": raise ValueError
        """

        if on_missing not in {"keep", "drop", "error"}:
            raise ValueError(f"Invalid on_missing: {on_missing}")
        wanted = codec_id.strip().lower()
        if not wanted:
            raise ValueError("codec_id must be non-empty")

        def judge_func(diskfile: TFileDisk) -> bool:
            detected = getattr(diskfile, "detected_format_id", None)
            if detected is None:
                if on_missing == "keep":
                    return True
                if on_missing == "drop":
                    return False
                raise ValueError(
                    f"Missing detected_format_id for {getattr(diskfile, 'file_path', '?')}"
                )
            hit = str(detected).strip().lower() == wanted
            return (not hit) if negate else hit

        desc = (
            f"Filtering files with codec_id == {wanted} with {molopconfig.set_n_jobs(n_jobs)} jobs"
        )
        diskfiles = self._snapshot_diskfiles()
        return self._filter_diskfiles(
            diskfiles,
            self.parallel_execute(
                judge_func,
                desc,
                n_jobs,
                return_as="generator",
                _diskfiles_snapshot=diskfiles,
                return_results=True,
            ),
        )

    def to_summary_df(
        self,
        mode: Literal["file", "frame"] = "frame",
        frame: FrameSelector = -1,
        n_jobs: int = -1,
        *,
        brief: bool = True,
        flatten_columns: bool = False,
        on_missing_frame: Literal["skip", "error"] = "skip",
        **kwargs: Any,
    ) -> pd.DataFrame:
        """
        Generate summary DataFrame using the parallel execution engine.

        Parameters:
            mode (Literal["file", "frame"]): Whether to generate file-level or frame-level summary.
            frame (FrameSelector): Frame IDs to process.
                Use -1 for the last frame or "all" for every frame.
            n_jobs (int): Number of parallel jobs.
            brief (bool): Whether to use the compact summary payload.
            flatten_columns (bool): Whether to flatten MultiIndex columns with dot-separated names.
            on_missing_frame (Literal["skip", "error"]): How to handle frame indices that are
                out of range for a file.
            **kwargs: Additional arguments for to_summary_series.

        Returns:
            pd.DataFrame: A DataFrame containing the summary information.
        """
        if mode not in ["file", "frame"]:
            raise ValueError(f"Invalid mode: {mode}")
        if on_missing_frame not in ["skip", "error"]:
            raise ValueError(f"Invalid on_missing_frame: {on_missing_frame}")

        if mode == "frame":
            frame = validate_frame_selector(frame)

        def selected_frame_ids(diskfile: FileDiskObj) -> Sequence[int]:
            try:
                frame_ids = normalize_frame_selector(
                    frame,
                    len(diskfile),
                    parameter_name="frame",
                    validate_range=on_missing_frame == "error",
                )
            except IndexError as exc:
                raise IndexError(
                    f"{exc} for {getattr(diskfile, 'file_path', '<unknown>')} "
                    f"with {len(diskfile)} frames"
                ) from exc
            if on_missing_frame == "skip":
                return [fid for fid in frame_ids if 0 <= fid < len(diskfile)]
            return frame_ids

        diskfiles = self._snapshot_diskfiles()
        summary_tasks: list[tuple[FileDiskObj, Sequence[int]]] = []
        if mode == "file":
            summary_tasks = [(diskfile, ()) for diskfile in diskfiles]
        else:
            selected_frames: list[Any] = []
            for diskfile in diskfiles:
                frame_ids = list(selected_frame_ids(diskfile))
                selected_frames.extend(diskfile[fid] for fid in frame_ids)
                summary_tasks.append((diskfile, frame_ids))
            if molopconfig.prewarm_topologies:
                from molop.io.base_models.Molecule import reconstruct_topologies_batch

                # The selected source frames have a stable, enumerable input
                # set, so optionally warm their ordinary graph cache in one
                # parent-process native batch before process workers start.
                reconstruct_topologies_batch(
                    selected_frames,
                    max_workers=molopconfig.set_molgr_n_jobs(n_jobs),
                    retain_results=False,
                )

        def process_file_summary(task: tuple[FileDiskObj, Sequence[int]]) -> list[pd.Series]:
            diskfile, frame_ids = task
            if mode == "file":
                return [diskfile.to_summary_series(brief=brief, **kwargs)]
            summaries: list[pd.Series] = []
            for fid in frame_ids:
                summaries.append(diskfile[fid].to_summary_series(brief=brief, **kwargs))
            return summaries

        effective_jobs = (
            molopconfig.set_molgr_n_jobs(n_jobs)
            if mode == "frame"
            else molopconfig.set_n_jobs(n_jobs)
        )
        desc = f"MolOP processing {mode} summary with {effective_jobs} jobs"
        nested_results = parallel_map(
            process_file_summary,
            summary_tasks,
            n_jobs=effective_jobs,
            desc=desc,
            total=len(summary_tasks),
            disable=not molopconfig.show_progress_bar,
            return_results=True,
            maxtasks_per_child=50,
            max_nbytes=molopconfig.parallel_max_size,
        )
        return build_summary_df(
            (series for sublist in nested_results for series in sublist),
            flatten_columns=flatten_columns,
        )

    def release_file_content(self) -> None:
        """
        Release the content of the files in the batch.
        """
        for diskfile in self:
            diskfile.release_file_content()

    def save_pre_post_ts(
        self,
        output_dir: os.PathLike[str] | str,
        *,
        format: Literal["xyz", "sdf"] = "xyz",
        min_ratio: float = 0.6,
        max_ratio: float = 1.4,
        steps: int = 8,
        sampling_method: VibrationSamplingMethod = "harmonic_potential",
        n_jobs: int = -1,
    ) -> dict[str, dict[int, tuple[Path, Path]]]:
        """Export endpoint candidates for every TS frame in every calculation file.

        Each supported source file receives a separate directory. Unique filename
        stems are retained; duplicate stems gain a stable source-path digest to
        prevent overwrites. Files without endpoint-export support are skipped with
        a warning. The result maps supported source paths to the frame-ID-to-endpoint
        mappings returned by each file. Endpoint inference samples ``steps``
        amplitudes on each side from ``min_ratio`` through ``max_ratio``
        according to ``sampling_method``. Defaults are ``min_ratio=0.6``,
        ``max_ratio=1.4``, ``steps=8``, and
        ``sampling_method="harmonic_potential"``.
        """

        destination = Path(output_dir)
        destination.mkdir(parents=True, exist_ok=True)

        diskfiles = self._snapshot_diskfiles()
        exportable_diskfiles: list[TFileDisk] = []
        for diskfile in diskfiles:
            if callable(getattr(diskfile, "save_pre_post_ts", None)):
                exportable_diskfiles.append(diskfile)
            else:
                moloplogger.warning(
                    f"Skipping {diskfile.file_path}: "
                    f"{type(diskfile).__name__} does not support TS endpoint export"
                )
        output_directories = _endpoint_output_directories(
            cast(Sequence[DiskFileLike], exportable_diskfiles), destination
        )

        endpoint_tasks: list[tuple[TFileDisk, Path]] = [
            (diskfile, output_directories[str(diskfile.file_path)])
            for diskfile in exportable_diskfiles
        ]

        outputs: list[str] = []
        for diskfile, directory in endpoint_tasks:
            planner = getattr(diskfile, "_ts_output_paths", None)
            if callable(planner):
                paths = cast(Iterable[Path], planner(directory, format))
                outputs.extend(str(path) for path in paths)
        check_output_paths(self.file_paths, outputs)

        def export_file(
            task: tuple[TFileDisk, Path],
        ) -> tuple[str, dict[int, tuple[Path, Path]]]:
            diskfile, output_directory = task
            save_endpoints = getattr(diskfile, "save_pre_post_ts", None)
            assert callable(save_endpoints)
            source_path = str(diskfile.file_path)
            exports = cast(
                dict[int, tuple[Path, Path]],
                save_endpoints(
                    output_directory,
                    format=format,
                    min_ratio=min_ratio,
                    max_ratio=max_ratio,
                    steps=steps,
                    sampling_method=sampling_method,
                ),
            )
            return source_path, exports

        effective_jobs = molopconfig.set_molgr_n_jobs(n_jobs)
        desc = f"Exporting TS endpoint candidates with {effective_jobs} jobs"
        results = parallel_map(
            export_file,
            endpoint_tasks,
            n_jobs=effective_jobs,
            desc=desc,
            total=len(endpoint_tasks),
            disable=not molopconfig.show_progress_bar,
            return_results=True,
            maxtasks_per_child=50,
            max_nbytes=molopconfig.parallel_max_size,
        )
        return dict(results)

    def draw_grid_image(
        self,
        molsPerRow: int = 4,
        subImgSize: tuple[int, int] = (200, 200),
        maxMols: int = 16,
        useSVG: bool = True,
        n_jobs: int = -1,
        **kwargs: Any,
    ):
        """
        Quick preview of the structures of the first N molecules in a Jupyter Notebook.

        Parameters:
            molsPerRow (int): Number of molecules per row in the grid.
            subImgSize (tuple[int, int]): Size of each sub-image in the grid.
            maxMols (int): Maximum number of molecules to visualize.
            useSVG (bool): Whether to use SVG format for visualization.
            n_jobs (int): Number of parallel jobs.
            **kwargs: Additional arguments for the configured RDKit drawer.

        Returns:
            (PIL.Image.Image | None): A grid image of the molecules, or None if RDKit is not installed.
        """
        try:
            from rdkit import Chem
            from rdkit.Chem import Draw
        except ImportError:
            moloplogger.warning("RDKit is not installed, visualization skipped.")
            return None

        mols = []
        legends = []
        for file_path, smi in (
            self[:maxMols].format_transform("smi", output_dir=None, n_jobs=n_jobs).items()
        ):
            smi = smi[-1] if isinstance(smi, list) and smi else smi
            if isinstance(smi, str) and smi:
                mol = Chem.MolFromSmiles(smi.strip())
                if mol:
                    mols.append(mol)
                    legends.append(os.path.basename(file_path))
                else:
                    mols.append(Chem.MolFromSmiles(""))
                    legends.append(os.path.basename(file_path))
        if not mols:
            moloplogger.warning("No valid molecules found for visualization.")
            return None
        if molopconfig.use_dof_effect_drawer:
            try:
                from rdkit_dof import MolsToGridDofImage
            except ImportError:
                moloplogger.warning("rdkit-dof is not installed; falling back to the RDKit drawer.")
            else:
                dof_kwargs = dict(kwargs)
                dof_kwargs.pop("use_svg", None)
                return MolsToGridDofImage(
                    mols,
                    molsPerRow=molsPerRow,
                    subImgSize=subImgSize,
                    legends=legends,
                    use_svg=useSVG,
                    return_image=not useSVG,
                    **dof_kwargs,
                )

        return Draw.MolsToGridImage(
            mols,
            molsPerRow=molsPerRow,
            subImgSize=subImgSize,
            legends=legends,
            useSVG=useSVG,
            **kwargs,
        )

    def sample(self, n: int = 10, seed: int | None = None) -> FileBatchModelDisk[TFileDisk]:
        """
        Randomly sample n files from the batch.

        Parameters:
            n (int): Number of files to sample.
            seed (int): Random seed for reproducibility.

        Returns:
            FileBatchModelDisk: A new batch containing the sampled files.
        """
        sample = random.sample if seed is None else random.Random(seed).sample
        sampled_files = sample(self._snapshot_diskfiles(), min(n, len(self)))
        return self.new_batch(sampled_files)

    def _prepare_destination(self, output_dir: str) -> None:
        sources = self.file_paths
        check_output_paths(
            sources,
            (os.path.join(output_dir, os.path.basename(path)) for path in sources),
        )
        os.makedirs(output_dir, exist_ok=True)

    def copy_to(self, output_dir: str, n_jobs: int = -1):
        self._prepare_destination(output_dir)

        def copy(diskfile: TFileDisk):
            """
            Copy a file to the output directory.
            """
            try:
                shutil.copy(diskfile.file_path, output_dir)
            except Exception as e:
                return e
            return f"successfully copied {diskfile.file_path} to {output_dir}"

        desc = f"Copying files to {output_dir} with {molopconfig.set_n_jobs(n_jobs)} jobs"
        return self.parallel_execute(copy, desc, n_jobs, return_as="list", return_results=True)

    def move_to(self, output_dir: str, n_jobs: int = -1):
        self._prepare_destination(output_dir)
        diskfiles = self._snapshot_diskfiles()

        def move(diskfile: TFileDisk):
            """
            Move a file to the output directory.
            """
            try:
                shutil.move(diskfile.file_path, output_dir)
            except Exception as e:
                return e
            return f"successfully moved {diskfile.file_path} to {output_dir}"

        desc = f"Moving files to {output_dir} with {molopconfig.set_n_jobs(n_jobs)} jobs"
        results = self.parallel_execute(
            move, desc, n_jobs, return_as="list", return_results=True, _diskfiles_snapshot=diskfiles
        )
        # Workers may own separate copies. Refresh only the successful moves in
        # the parent, keeping failed entries reachable by their original paths.
        updated: OrderedDict[str, TFileDisk] = OrderedDict()
        for (key, diskfile), result in zip(self.__diskfiles.items(), results, strict=True):
            if not isinstance(result, Exception):
                destination = os.path.abspath(os.path.join(output_dir, diskfile.filename))
                if key == diskfile.file_path:
                    key = destination
                diskfile.file_path = destination
                for frame in diskfile:
                    frame.file_path = destination
            updated[key] = diskfile
        self.__diskfiles = updated
        return results
