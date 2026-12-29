from __future__ import annotations

import operator
import os
import random
import shutil
from collections import Counter, OrderedDict
from collections.abc import Callable, Iterable, Iterator, MutableMapping, Sequence
from hashlib import sha256
from itertools import chain, islice
from pathlib import Path
from typing import (
    TYPE_CHECKING,
    Any,
    Generic,
    Literal,
    TypeAlias,
    TypeVar,
    cast,
    get_args,
    overload,
)
from weakref import WeakValueDictionary

import numpy as np
import pandas as pd
from molgr import ReconstructionBatchResult

from molop.config import molopconfig, moloplogger
from molop.io._batch_format_transform import BatchFormatTransformMixin
from molop.io._output_paths import (
    absolute_path,
    check_output_paths,
    group_move_sources,
    move_file_group,
    staged_output,
)
from molop.io.base_models.calculation_view import Calculation
from molop.io.base_models.ChemFileFrame import VibrationSamplingMethod
from molop.io.base_models.summary import build_summary_df
from molop.io.frame_selection import (
    FrameSelector,
    integer_index,
    normalize_frame_selector,
    validate_frame_selector,
)
from molop.io.protocols import DiskFileLike, PathInput, PathSpec
from molop.structure.ts_export import (
    DEFAULT_ENDPOINT_FORMAT,
    EndpointFormat,
    validate_endpoint_export,
)
from molop.utils.progressbar import parallel_map


if TYPE_CHECKING:
    from molop.io._typing_catalog import FileDiskObj, FrameDiskObj
else:
    FileDiskObj: TypeAlias = Any
    FrameDiskObj: TypeAlias = Any


def _text_path(path: PathSpec) -> str:
    key = os.fspath(path)
    if not isinstance(key, str):
        raise TypeError("Batch keys must resolve to text paths")
    return key


def _path_key(path: PathSpec) -> str:
    return os.path.normcase(absolute_path(_text_path(path)))


def _transfer_files(
    sources: list[str], output_dir: str, n_jobs: int, *, move: bool
) -> list[str | Exception]:
    """Send just the paths to the workers and return one result per batch entry."""
    groups = group_move_sources(sources) if move else [[path] for path in sources]
    jobs = molopconfig.set_n_jobs(n_jobs, task_count=len(groups))
    directory = Path(output_dir)
    check_output_paths(sources, (str(directory / Path(path).name) for path in sources))
    directory.mkdir(parents=True, exist_ok=True)

    def transfer(group: list[str]) -> Exception | None:
        try:
            if move:
                move_file_group(group, directory)
            else:
                source = group[0]
                with staged_output(directory / Path(source).name) as temporary:
                    shutil.copy(source, temporary)
        except Exception as exc:
            return exc
        return None

    action = "Moving" if move else "Copying"
    errors = parallel_map(
        transfer,
        groups,
        n_jobs=jobs,
        total=len(groups),
        desc=f"{action} files to {output_dir} with {jobs} jobs",
        disable=not molopconfig.show_progress_bar,
        return_as="list",
        return_results=True,
    )
    failures = {
        source: error
        for group, error in zip(groups, errors, strict=True)
        if error is not None
        for source in group
    }
    done = "moved" if move else "copied"
    return [failures.get(path, f"successfully {done} {path} to {output_dir}") for path in sources]


def _looks_like_disk_file(obj: object) -> bool:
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
            path_digest = sha256(os.fsencode(absolute_path(source_path))).hexdigest()[:12]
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


_batch_indexes: WeakValueDictionary[int, _BatchIndex[Any]] = WeakValueDictionary()


class _BatchIndex(OrderedDict[str, TFileDisk]):
    """Path keys for a batch. Selections can share a file across several indexes."""

    def __init__(self) -> None:
        super().__init__()
        # Track only live indexes. A subset must not keep its parent or its files alive.
        _batch_indexes[id(self)] = self

    def rekey(self, moved: dict[str, str]) -> None:
        entries = [(moved.get(key, key), value) for key, value in self.items()]
        self.clear()
        self.update(entries)


def calculation_error_state(diskfile: Any) -> bool | None:
    """Combine job termination with explicit failures in any selected frame."""
    if any(getattr(frame, "is_error", None) is True for frame in diskfile):
        return True
    if hasattr(diskfile, "is_error"):
        return diskfile.is_error
    if len(diskfile) and all(getattr(frame, "is_normal", None) for frame in diskfile):
        return False
    return None


def normalize_filter_value(target: str, value: str | float | int) -> str | float | int:
    """Use the same comparison types in the Python and command-line interfaces."""
    if target == "format":
        if not isinstance(value, str):
            raise ValueError("value must be a file extension string for format")
        return value
    message = f"value must be a finite number for {target}"
    if isinstance(value, str):
        try:
            return int(value)
        except ValueError:
            try:
                value = float(value)
            except ValueError as exc:
                raise ValueError(message) from exc
    if isinstance(value, (int, np.integer)) and not isinstance(value, bool):
        return int(value)
    if isinstance(value, (float, np.floating)) and np.isfinite(float(value)):
        return float(value)
    raise ValueError(message)


FilterState: TypeAlias = Literal["ts", "error", "opt", "normal", "thermal", "no-img"]
FilterMode: TypeAlias = Literal["file", "frame"]


def _no_imaginary_modes(frame: object) -> bool | None:
    """Distinguish a measured zero count from absent or empty frequency data."""
    vibrations = getattr(frame, "vibrations", None)
    if vibrations is None:
        return None
    try:
        count = len(vibrations)
    except TypeError:
        # Some readers expose only frequencies or an explicit imaginary count.
        try:
            count = len(vibrations.frequencies)
        except (AttributeError, TypeError):
            count = None
    if count == 0:
        return None
    return bool(vibrations.num_imaginary == 0)


def _frame_matches_state(frame: object, state: FilterState) -> bool:
    if state == "ts":
        return bool(getattr(frame, "is_TS", None))
    if state == "normal":
        return getattr(frame, "is_normal", None) is True
    if state == "error":
        return getattr(frame, "is_error", None) is True
    if state == "opt":
        return bool(getattr(frame, "is_optimized", None))
    if state == "thermal":
        return getattr(frame, "thermal_informations", None) is not None
    return _no_imaginary_modes(frame) is True


def _file_matches_state(diskfile: FileDiskObj, state: FilterState) -> bool:
    if state == "error":
        return calculation_error_state(diskfile) is True
    if state == "normal":
        return calculation_error_state(diskfile) is False
    if state == "opt":
        if not any(getattr(f, "geometry_optimization_status", None) is not None for f in diskfile):
            return False
        best = getattr(diskfile, "closest_optimized_frame", None)
        return (
            best is not None
            and calculation_error_state(diskfile) is False
            and _frame_matches_state(best, state)
        )
    if state == "no-img":
        observed = False
        for frame in diskfile:
            matches = _no_imaginary_modes(frame)
            if matches is None:
                continue
            if not matches:
                return False
            observed = True
        return observed
    return any(_frame_matches_state(frame, state) for frame in diskfile)


class FileBatchModelDisk(BatchFormatTransformMixin, MutableMapping, Generic[TFileDisk]):
    """
    A class to store a batch of files and their corresponding models.
    """

    def __init__(self, diskfiles: Iterable[TFileDisk] | None = None):
        self.__diskfiles: _BatchIndex[TFileDisk] = _BatchIndex()
        if diskfiles is not None:
            self.add_diskfiles(diskfiles)

    def __copy__(self) -> FileBatchModelDisk[TFileDisk]:
        """Copy the ordered index, including explicit aliases, but share the files."""
        copied = type(self).__new__(type(self))
        copied.__dict__.update(self.__dict__)
        copied.__diskfiles = self.__diskfiles.copy()
        return copied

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
            n_jobs=molopconfig.set_n_jobs(n_jobs, task_count=len(diskfiles)),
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
        skip_missing_frames: bool = False,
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
                try:
                    frame_ids = normalize_frame_selector(
                        frame, len(file_frames), validate_range=True
                    )
                except IndexError:
                    if skip_missing_frames:
                        continue
                    raise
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

    @classmethod
    def _from_entries(
        cls, entries: Iterable[tuple[str, TFileDisk]]
    ) -> FileBatchModelDisk[TFileDisk]:
        """Build a selection without replacing explicit keys with file paths."""
        selected = cls()
        selected.__diskfiles.update(entries)
        return selected

    def _filter_diskfiles(
        self, diskfiles: Sequence[TFileDisk], keep_flags: Iterable[bool]
    ) -> FileBatchModelDisk[TFileDisk]:
        return self._from_entries(
            (key, file)
            for key, file, keep in zip(tuple(self.__diskfiles), diskfiles, keep_flags, strict=True)
            if keep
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

    @property
    def calculations(self) -> tuple[Calculation[Any], ...]:
        """Group inputs by actual companion links, leaving the file batch unchanged."""
        views: list[tuple[str, Calculation[Any]]] = []
        linked: set[str] = set()
        for file in self:
            view = getattr(file, "calculation", None)
            if not isinstance(view, Calculation):
                raise TypeError(f"{type(file).__name__} does not expose a calculation view")
            views.append((os.path.normcase(file.file_path), view))
            linked.update(
                os.path.normcase(source.path)
                for source in view.sources
                if source.role == "sidecar" and source.path
            )
        return tuple(view for path, view in views if path not in linked or len(view.sources) > 1)

    def __repr__(self) -> str:
        return f"{self.__class__.__name__}({len(self)})"

    def _stored_key(self, path: PathSpec) -> str:
        key = _text_path(path)
        if key in self.__diskfiles:
            return key
        return absolute_path(key)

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
            return self._from_entries(list(self.__diskfiles.items())[key])
        if isinstance(key, (Sequence, np.ndarray)) and not isinstance(key, (bytes, bytearray)):
            keys = list(self.__diskfiles)
            selected = (
                self._stored_key(k)
                if isinstance(k, (str, os.PathLike))
                else keys[integer_index(k, message=f"Invalid key type: {type(k)}")]
                for k in key
            )
            return self._from_entries((k, self.__diskfiles[k]) for k in selected)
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
        if key not in self.__diskfiles and (absolute := absolute_path(key)) in self.__diskfiles:
            key = absolute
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
    def update(self, other: Any = (), /, **kwargs: Any) -> None:
        if other is self:
            other = ()
        elif isinstance(other, FileBatchModelDisk):
            other = other.items()
        super().update(other, **kwargs)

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
        by_path: dict[str, tuple[str, TFileDisk]] = {}
        for key, file in chain(self.__diskfiles.items(), other.__diskfiles.items()):
            by_path.setdefault(file.file_path, (key, file))
        # A union has one entry per file. If an alias conflicts with another
        # alias or a file's real path, keep both files under their paths.
        counts = Counter(key for key, _ in by_path.values())
        return self._from_entries(
            (key if counts[key] == 1 and key not in by_path else path, file)
            for path, (key, file) in by_path.items()
        )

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
        return self._from_entries(
            (key, f)
            for key, f in self.__diskfiles.items()
            if _path_key(f.file_path) not in other_paths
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
        return self._from_entries(
            (key, f) for key, f in self.__diskfiles.items() if _path_key(f.file_path) in other_paths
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

    @overload
    def filter_state(
        self,
        state: FilterState,
        negate: bool = False,
        n_jobs: int = -1,
        *,
        mode: Literal["file"] = "file",
    ) -> FileBatchModelDisk[TFileDisk]: ...

    @overload
    def filter_state(
        self,
        state: FilterState,
        negate: bool = False,
        n_jobs: int = -1,
        *,
        mode: Literal["frame"],
    ) -> list[FrameDiskObj]: ...

    def filter_state(
        self,
        state: FilterState,
        negate: bool = False,
        n_jobs: int = -1,
        *,
        mode: FilterMode = "file",
    ) -> FileBatchModelDisk[TFileDisk] | list[FrameDiskObj]:
        """Select whole files or the matching frames in batch order.

        Parameters:
            state: One of `ts`, `error`, `opt`, `normal`, `thermal` or `no-img`.
            negate: Invert the match at the selected level, including unknowns.
            n_jobs: Number of workers for the file tasks.
            mode: `"file"` (default) keeps whole files. `"frame"` tests each
                retained frame independently of file termination or other frames.

        Returns:
            A file batch with the original keys, or a flat list of original frame
            objects in file and frame order. The frames keep their IDs and links.
        """
        if state not in get_args(FilterState):
            raise ValueError(f"Invalid state: {state}")
        if mode not in get_args(FilterMode):
            raise ValueError(f"Invalid filter mode: {mode}")

        diskfiles = self._snapshot_diskfiles()
        jobs = molopconfig.set_n_jobs(n_jobs, task_count=len(diskfiles))
        desc = f"Filtering {state} {mode}s{' negated' if negate else ''} with {jobs} jobs"
        if mode == "file":
            keep = self.parallel_execute(
                lambda file: _file_matches_state(file, state) != negate,
                desc,
                jobs,
                return_as="generator",
                _diskfiles_snapshot=diskfiles,
                return_results=True,
            )
            return self._filter_diskfiles(diskfiles, keep)

        # Keep both inputs and matches in shared memory. Serializing a file can
        # copy large arrays, and deserialized frames would lose object identity.
        def matching_frames(file: TFileDisk) -> list[FrameDiskObj]:
            return [frame for frame in file if _frame_matches_state(frame, state) != negate]

        matches = parallel_map(
            matching_frames,
            diskfiles,
            desc=desc,
            n_jobs=jobs,
            require="sharedmem",
            total=len(diskfiles),
            disable=not molopconfig.show_progress_bar,
            return_as="generator",
            return_results=True,
        )
        return list(chain.from_iterable(matches))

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
        value = normalize_filter_value(target, value)
        op_func = compare_ops[compare]

        def judge_func(diskfile: TFileDisk) -> bool:
            if target == "format":
                return op_func(diskfile.file_format, value)
            if not len(diskfile):
                return False
            if target == "charge":
                return op_func(diskfile[-1].charge, value)
            return op_func(diskfile[-1].multiplicity, value)

        diskfiles = self._snapshot_diskfiles()
        jobs = molopconfig.set_n_jobs(n_jobs, task_count=len(diskfiles))
        desc = f"Filtering files with {target} {compare} {value} with {jobs} jobs"
        return self._filter_diskfiles(
            diskfiles,
            self.parallel_execute(
                judge_func,
                desc,
                jobs,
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
        diskfiles = self._snapshot_diskfiles()
        effective_jobs = molopconfig.set_molgr_n_jobs(n_jobs, task_count=len(diskfiles))
        desc = f"Filtering with custom function with {effective_jobs} jobs"
        # A user callback may inspect any frame-level graph (``rdmol``,
        # canonical SMILES, descriptors, ...).  Materialize those graphs in
        # the parent process before the callback can run in a loky worker.
        if molopconfig.prewarm_topologies:
            self._prewarm_topologies(
                _diskfiles_snapshot=diskfiles,
                max_workers=molopconfig.set_molgr_n_jobs(n_jobs),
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
        diskfiles = self._snapshot_diskfiles()
        effective_jobs = molopconfig.set_molgr_n_jobs(n_jobs, task_count=len(diskfiles))
        desc = f"Grouping files with {effective_jobs} jobs"
        # ``key_func`` is intentionally arbitrary, so treat it as graph
        # dependent even when the current callback only uses metadata.  This
        # keeps future callbacks from accidentally entering MolGR in workers.
        if molopconfig.prewarm_topologies:
            self._prewarm_topologies(
                _diskfiles_snapshot=diskfiles,
                max_workers=molopconfig.set_molgr_n_jobs(n_jobs),
            )
        keys = self.parallel_execute(
            key_func,
            desc,
            effective_jobs,
            return_as="generator",
            _diskfiles_snapshot=diskfiles,
            return_results=True,
        )
        groups: dict[str, list[tuple[str, TFileDisk]]] = {}
        for name, diskfile, key in zip(tuple(self.__diskfiles), diskfiles, keys, strict=True):
            groups.setdefault(key, []).append((name, diskfile))
        return {key: self._from_entries(entries) for key, entries in groups.items()}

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

        diskfiles = self._snapshot_diskfiles()
        jobs = molopconfig.set_n_jobs(n_jobs, task_count=len(diskfiles))
        desc = f"Filtering files with codec_id == {wanted} with {jobs} jobs"
        return self._filter_diskfiles(
            diskfiles,
            self.parallel_execute(
                judge_func,
                desc,
                jobs,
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
        summary_tasks: Sequence[Sequence[FileDiskObj | FrameDiskObj]]
        if mode == "file":
            summary_tasks = [(diskfile,) for diskfile in diskfiles]
        else:
            # Keep one ordered task per contributing file. Sending the file
            # itself would also pickle every unselected frame in a trajectory.
            frame_tasks: list[list[FrameDiskObj]] = []
            for diskfile in diskfiles:
                selected = [diskfile[fid] for fid in selected_frame_ids(diskfile)]
                if selected:
                    frame_tasks.append(selected)
            if frame_tasks and molopconfig.prewarm_topologies:
                from molop.io.base_models.Molecule import reconstruct_topologies_batch

                reconstruct_topologies_batch(
                    chain.from_iterable(frame_tasks),
                    max_workers=molopconfig.set_molgr_n_jobs(n_jobs),
                    retain_results=False,
                )
            summary_tasks = frame_tasks

        def process_file_summary(task: Sequence[FileDiskObj | FrameDiskObj]) -> list[pd.Series]:
            return [item.to_summary_series(brief=brief, **kwargs) for item in task]

        effective_jobs = (
            molopconfig.set_molgr_n_jobs(n_jobs, task_count=len(summary_tasks))
            if mode == "frame"
            else molopconfig.set_n_jobs(n_jobs, task_count=len(summary_tasks))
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
        format: EndpointFormat = DEFAULT_ENDPOINT_FORMAT,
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

        validate_endpoint_export(format, min_ratio, max_ratio, steps, sampling_method)
        destination = Path(output_dir)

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
        effective_jobs = molopconfig.set_molgr_n_jobs(n_jobs, task_count=len(exportable_diskfiles))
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
        destination.mkdir(parents=True, exist_ok=True)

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
        useSVG: bool | None = None,
        n_jobs: int = -1,
        **kwargs: Any,
    ):
        """
        Quick preview of the structures of the first N molecules in a Jupyter Notebook.

        Parameters:
            molsPerRow (int): Number of molecules per row in the grid.
            subImgSize (tuple[int, int]): Size of each sub-image in the grid.
            maxMols (int): Maximum number of molecules to visualize.
            useSVG (bool | None): Use SVG by default, or infer the format from filename.
            n_jobs (int): Number of parallel jobs.
            **kwargs: Optional filename and additional arguments for the configured drawer.
                Legends and highlights are selected in batch order. Highlight indices
                refer to the final frame's RDKit graph, including explicit hydrogens.

        Returns:
            (str | PIL.Image.Image | None): SVG text or a raster image, or None for an empty selection.
        """
        message = "Grid dimensions and molecule counts must be positive integers."
        molsPerRow = integer_index(molsPerRow, message=message)
        maxMols = integer_index(maxMols, message=message)
        if len(subImgSize) != 2:
            raise ValueError(message)
        subImgSize = (
            integer_index(subImgSize[0], message=message),
            integer_index(subImgSize[1], message=message),
        )
        if min(molsPerRow, maxMols, *subImgSize) <= 0:
            raise ValueError("Grid dimensions and molecule counts must be positive.")
        filename = kwargs.pop("filename", None)
        out = Path(filename) if filename else None
        if out is not None:
            check_output_paths(self.file_paths, [os.fspath(out)])
            if kwargs.get("return_drawer"):
                raise ValueError("Cannot save a grid image when return_drawer=True")
        svg_option = kwargs.pop("use_svg", None)
        if any(
            value is not None and not isinstance(value, (bool, np.bool_))
            for value in (useSVG, svg_option)
        ):
            raise TypeError("SVG mode must be a boolean")
        if svg_option is not None and useSVG is not None and svg_option != useSVG:
            raise ValueError("Conflicting SVG options")
        requested = useSVG if useSVG is not None else svg_option
        useSVG = (
            bool(requested)
            if requested is not None
            else out is None or out.suffix.lower() == ".svg"
        )
        if out is not None and useSVG != (out.suffix.lower() == ".svg"):
            raise ValueError("SVG mode must match the filename extension")
        try:
            from rdkit.Chem import Draw
        except ImportError:
            moloplogger.warning("RDKit is not installed, visualization skipped.")
            return None

        from molop.visualization.grid import (
            rdkit_grid_renderer,
            select_grid_values,
            write_grid_image,
        )

        # A canonical SMILES round trip loses conformers and can reorder atoms
        # and bonds, causing the drawer to highlight a different site.
        files = list(islice(self, min(maxMols, len(self))))
        jobs = molopconfig.set_molgr_n_jobs(n_jobs)
        if molopconfig.prewarm_topologies and files:
            self._prewarm_topologies(
                frame=-1, _diskfiles_snapshot=[f for f in files if len(f)], max_workers=jobs
            )
        graphs = self.parallel_execute(
            lambda model: model[-1]._usable_rdmol() if len(model) else None,
            "Preparing molecular grid",
            min(jobs, len(files)) if files and not molopconfig.prewarm_topologies else 1,
            _diskfiles_snapshot=files,
            return_results=True,
        )
        indices = []
        mols = []
        for index, graph in enumerate(graphs):
            if graph is not None and graph.GetNumAtoms():
                indices.append(index)
                mols.append(graph)
        if not mols:
            moloplogger.warning("No valid molecules found for visualization.")
            return None
        for name in ("legends", "highlightAtomLists", "highlightBondLists"):
            if (values := kwargs.get(name)) is not None:
                kwargs[name] = select_grid_values(values, indices, len(files), len(self), name)
        if kwargs.get("legends") is None:
            kwargs["legends"] = [files[index].filename for index in indices]

        def save_grid(image: Any) -> Any:
            if out is not None:
                write_grid_image(image, out)
            return image

        if molopconfig.use_dof_effect_drawer:
            try:
                from rdkit_dof import MolsToGridDofImage
            except ImportError:
                moloplogger.warning("rdkit-dof is not installed; falling back to the RDKit drawer.")
            else:
                kwargs.setdefault("return_image", not useSVG)
                return save_grid(
                    MolsToGridDofImage(
                        mols,
                        molsPerRow=molsPerRow,
                        subImgSize=subImgSize,
                        use_svg=useSVG,
                        **kwargs,
                    )
                )

        if "return_image" in kwargs:
            kwargs.setdefault("returnPNG", not kwargs.pop("return_image"))
        render_grid = rdkit_grid_renderer(Draw)
        return save_grid(
            render_grid(
                mols,
                molsPerRow=molsPerRow,
                subImgSize=subImgSize,
                useSVG=useSVG,
                **kwargs,
            )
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
        n = integer_index(n, message="Sample size must be a non-negative integer.")
        if n < 0:
            raise ValueError("Sample size must be a non-negative integer.")
        if seed is not None:
            seed = integer_index(seed, message="Sample seed must be an integer.")
        sample = random.sample if seed is None else random.Random(seed).sample
        entries = sample(list(self.__diskfiles.items()), min(n, len(self)))
        return self._from_entries(sorted(entries, key=lambda entry: entry[1].file_path))

    def copy_to(self, output_dir: str, n_jobs: int = -1):
        return _transfer_files(self.file_paths, output_dir, n_jobs, move=False)

    def move_to(self, output_dir: str, n_jobs: int = -1):
        diskfiles = self._snapshot_diskfiles()
        directory = Path(absolute_path(output_dir, create_parents=True))
        destinations = {f.file_path: str(directory / f.filename) for f in diskfiles}
        # Only path keys following the identical model move. Explicit aliases and
        # independent parses of the same path retain their keys.
        affected = []
        for index in list(_batch_indexes.values()):
            keys = {file.file_path for file in diskfiles if index.get(file.file_path) is file}
            for key in keys:
                if destinations[key] in index:
                    raise FileExistsError(f"Move would overwrite batch key {destinations[key]}")
            if keys:
                affected.append((index, keys))
        results = _transfer_files([f.file_path for f in diskfiles], output_dir, n_jobs, move=True)
        # Workers may own separate copies. Refresh only the successful moves in
        # the parent, keeping failed entries reachable by their original paths.
        moved: dict[str, str] = {}
        for diskfile, result in zip(diskfiles, results, strict=True):
            if not isinstance(result, Exception):
                destination = destinations[diskfile.file_path]
                moved[diskfile.file_path] = destination
                diskfile.file_path = destination
                for frame in diskfile:
                    frame.file_path = destination
        for index, keys in affected:
            index.rekey({key: moved[key] for key in keys & moved.keys()})
        return results
