"""Plan disk writes before any output file is opened."""

from __future__ import annotations

import os
import shutil
import stat
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from contextlib import ExitStack, contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, field, replace
from itertools import chain
from pathlib import Path
from tempfile import TemporaryDirectory

from molop.io.codec_types import BundleLayout, FileBundle, validate_member_names
from molop.io.frame_selection import FrameSelector, normalize_frame_selector
from molop.io.protocols import DiskFileLike, PathSpec


_protected_inputs: ContextVar[tuple[str, ...]] = ContextVar("protected_inputs", default=())
_TEXT_CHUNK_SIZE = 256 * 1024


def absolute_path(path: str | os.PathLike[str], *, create_parents: bool = False) -> str:
    """Make a path absolute without collapsing a symlink followed by '..'."""
    value = os.fspath(path)
    if os.pardir in value:
        parts = Path(value).parts
        if os.pardir in parts:
            # Resolve only through the last '..'. Keep a trailing symlink's
            # own name, extension and identity for parsing and moving it.
            stop = len(parts) - parts[::-1].index(os.pardir)
            prefix = Path(*parts[:stop])
            if not create_parents and not prefix.is_dir():
                # An invalid traversal must not silently select another file.
                return str(Path(value).absolute())
            return str(prefix.resolve().joinpath(*parts[stop:]))
    return os.path.abspath(value)


def group_move_sources(sources: Sequence[str]) -> list[list[str]]:
    """Keep selected links and their referent in the same worker."""
    if not any(os.path.islink(source) for source in sources):
        return [[source] for source in sources]
    groups: dict[str, list[str]] = {}
    for source in sources:
        groups.setdefault(os.path.normcase(os.path.realpath(source)), []).append(source)
    return list(groups.values())


def _entry_key(path: Path) -> tuple[int, int, str]:
    """Identify the directory entry without dereferencing the final link."""
    # Windows readlink() can return an extended-length absolute target even
    # when the very same entry was selected using a plain drive-letter path.
    parent = path.parent.stat()
    return parent.st_dev, parent.st_ino, os.path.normcase(path.name)


def _move_regular_file(source: Path, directory: Path) -> None:
    # shutil.move falls back to copy + unlink across filesystems. Avoid
    # publishing partial data or leaving a copy when unlinking fails.
    with ExitStack() as rollback:

        def copy(src: str | Path, dst: str | Path) -> str:
            output = Path(dst)
            with staged_output(output) as temporary:
                shutil.copy2(src, temporary)
            rollback.callback(output.unlink)
            return str(output)

        shutil.move(source, directory, copy_function=copy)
        rollback.pop_all()


def move_file_group(sources: Sequence[str], output_dir: Path) -> None:
    """Rebase links on their new directory, keeping selected link chains intact."""
    paths = [Path(source) for source in sources]
    for path in paths:
        # shutil.move checks exists(), which misses a dangling symlink.
        if os.path.lexists(output_dir / path.name):
            raise FileExistsError(f"Destination already exists: {output_dir / path.name}")
    if len(paths) == 1 and not paths[0].is_symlink():
        _move_regular_file(paths[0], output_dir)
        return

    directory = output_dir.resolve(strict=True)
    destinations = {_entry_key(path): directory / path.name for path in paths}
    links: dict[Path, Path] = {}
    regular = None
    # Compute every target before unlinking anything. A link may itself be
    # the target of another selected link, including across directories.
    with ExitStack() as rollback:
        for path in paths:
            if not path.is_symlink():
                regular = path
                continue
            path.stat()  # Reject broken or cyclic chains before walking them.
            original = path.readlink()
            immediate = path.parent / original
            # A skipped intermediate link can lose its own target during
            # this move. Follow the chain up to the first selected entry.
            current = immediate
            while _entry_key(current) not in destinations and current.is_symlink():
                current = current.parent / current.readlink()
            target = destinations.get(_entry_key(current))
            if target is None:
                target = immediate.parent.resolve(strict=True) / immediate.name
            if not original.is_absolute():
                target = Path(os.path.relpath(target, directory))
            new_link = directory / path.name
            new_link.symlink_to(target)
            rollback.callback(new_link.unlink)
            links[path] = original
        for path, original in links.items():
            path.unlink()
            rollback.callback(path.symlink_to, original)
        if regular is not None:
            _move_regular_file(regular, output_dir)
        rollback.pop_all()


def _output_mode(path: Path, target: Path) -> int | None:
    """Check both the existing file and the directory used for staging."""
    try:
        info = target.stat()
    except FileNotFoundError:
        mode = None
    else:
        if not stat.S_ISREG(info.st_mode):
            raise OSError(f"Expected a regular output file: {path}")
        if not os.access(target, os.W_OK):
            raise PermissionError(f"Output file is not writable: {path}")
        mode = stat.S_IMODE(info.st_mode)
    # A new directory tree is created under the requested parent. Following
    # a final link must never implicitly create directories at its referent.
    directory = target.parent
    if not directory.is_dir():
        if path.is_symlink():
            raise FileNotFoundError(f"Missing output link target directory: {directory}")
        directory = path.parent
        while not directory.exists() and directory != directory.parent:
            if directory.is_symlink():
                raise NotADirectoryError(directory)
            directory = directory.parent
        if not directory.is_dir():
            raise NotADirectoryError(directory)
    if not os.access(directory, os.W_OK | os.X_OK):
        raise PermissionError(f"Output directory is not writable: {directory}")
    return mode


@contextmanager
def _staging_area() -> Iterator[Callable[[Path], Path]]:
    """Keep a private staging directory on each destination filesystem."""
    directories: dict[Path, Path] = {}
    pending: list[tuple[Path, Path, int | None]] = []
    with ExitStack() as stack:

        def stage(path: Path) -> Path:
            path.parent.mkdir(parents=True, exist_ok=True)
            target = path.resolve()
            mode = _output_mode(path, target)
            directory = directories.get(target.parent)
            # Two differently located symlinks can share a name and point to
            # distinct files in the same directory. Keep both staged names.
            if directory is None or (directory / path.name).exists():
                temporary = TemporaryDirectory(dir=target.parent, prefix=".molop-")
                directory = directories[target.parent] = Path(stack.enter_context(temporary))
            staged = directory / path.name
            pending.append((staged, target, mode))
            return staged

        yield stage
        for staged, target, mode in reversed(pending):
            if mode is not None:
                staged.chmod(mode)
            staged.replace(target)


@contextmanager
def staged_output(path: Path) -> Iterator[Path]:
    """Replace a file only after encoding succeeds, preserving format inference."""
    with _staging_area() as stage:
        yield stage(path)


def write_rendered_files(files: Iterable[tuple[str | Path, str | bytes]]) -> None:
    """Finish staging a selection before replacing the first destination."""
    with _staging_area() as stage:
        for path, data in files:
            staged = stage(Path(path))
            if type(data) is str and len(data) > _TEXT_CHUNK_SIZE:
                # Keep the temporary UTF-8 buffer bounded even for large grids.
                with staged.open("wb") as stream:
                    for start in range(0, len(data), _TEXT_CHUNK_SIZE):
                        chunk = data[start : start + _TEXT_CHUNK_SIZE].encode("utf-8")
                        if stream.write(chunk) != len(chunk):
                            raise OSError(f"Incomplete write to {path}")
                continue
            if isinstance(data, str):
                data = data.encode("utf-8")
            if staged.write_bytes(data) != len(data):
                raise OSError(f"Incomplete write to {path}")


@contextmanager
def protect_input_paths(paths: Iterable[str]) -> Iterator[None]:
    """Keep original inputs in preflight checks across filters within one CLI invocation."""
    token = _protected_inputs.set((*_protected_inputs.get(), *paths))
    try:
        yield
    finally:
        _protected_inputs.reset(token)


@dataclass(frozen=True, slots=True)
class OutputLayout:
    """An ordinary file or a directory with a writer's reserved filenames."""

    extension: str
    members: tuple[str, ...] = ()
    additional_inputs: Callable[[object, Mapping[str, object]], Iterable[PathSpec]] | None = None

    def __post_init__(self) -> None:
        if self.members:
            validate_member_names(self.members)

    def roots(self, path: str, indices: Sequence[int], embed: bool) -> tuple[str, ...]:
        if not self.members:
            return tuple(frame_output_paths(path, indices, embed))
        if not indices:
            raise ValueError("Cannot write an empty frame selection")
        if embed:
            return (path,)
        return tuple(os.path.join(path, f"{i:03d}") for i in indices)

    def reserved_paths(self, roots: Sequence[str]) -> tuple[str, ...]:
        if not self.members:
            return tuple(roots)
        return tuple(os.path.join(root, name) for root in roots for name in self.members)


def _snapshot_inputs(paths: Iterable[str]) -> tuple[str, ...]:
    """Protect both the names used at preparation and their original referents."""
    result: dict[str, None] = {}
    for path in dict.fromkeys(chain(_protected_inputs.get(), paths)):
        if path:
            # Preserve symlink/.. traversal while binding relative paths to this cwd.
            absolute = str(Path(path).absolute())
            result[absolute] = None
            result[os.path.realpath(absolute)] = None
    return tuple(result)


def _pair_records(
    paths: Iterable[str], records: Sequence[str | FileBundle]
) -> list[tuple[str, str | bytes]]:
    contents = chain.from_iterable(
        (record,) if isinstance(record, str) else record.values() for record in records
    )
    return list(zip(paths, contents, strict=True))


@dataclass(frozen=True, slots=True)
class _OutputFile:
    """The original route to a destination and the file it was allowed to replace."""

    absolute: str
    target: str
    stamp: tuple[int, int, int, int] | None

    @classmethod
    def capture(cls, path: str) -> _OutputFile:
        absolute = str(Path(path).absolute())
        target = os.path.realpath(absolute)
        try:
            info = os.stat(target)
        except FileNotFoundError:
            stamp = None
        else:
            # An inode can be recycled between checking and publishing a job.
            stamp = info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns
        return cls(absolute, target, stamp)


@dataclass(frozen=True, slots=True)
class _OutputDirectory:
    absolute: str
    reserved: tuple[str, ...]
    written: tuple[str, ...]
    overwrite: bool

    def check(self) -> None:
        # A missing prefix such as new/../ must not hide an existing member.
        directory = Path(absolute_path(self.absolute, create_parents=True))
        if directory.is_symlink():
            raise FileExistsError(f"Output directory is a symbolic link: {directory}")
        if directory.exists() and not directory.is_dir():
            raise NotADirectoryError(directory)
        for name in self.reserved:
            child = directory / name
            if os.path.lexists(child):
                if name not in self.written:
                    raise FileExistsError(f"Unrequested {child} remains. Use a clean directory.")
                if not self.overwrite or child.is_symlink():
                    raise FileExistsError(f"Output already exists: {child}")


@dataclass(frozen=True, slots=True)
class PreparedPaths:
    """A disk plan independent of the source objects, writers and current directory."""

    paths: tuple[str, ...]
    _inputs: tuple[str, ...]
    _outputs: tuple[_OutputFile, ...]
    _directories: tuple[_OutputDirectory, ...]

    _dynamic: bool = False

    def bind_records(self, records: Sequence[str | FileBundle]) -> PreparedPaths:
        """Keep the original file stamps even when a legacy plugin omits optional files."""
        if not self._directories:
            return self
        inputs = list(self._inputs)
        pairs = {
            output.absolute: (path, output)
            for path, output in zip(self.paths, self._outputs, strict=True)
        }
        paths = []
        outputs = []
        directories = []
        for folder, record in zip(self._directories, records, strict=True):
            if not isinstance(record, FileBundle):
                raise TypeError("Expected a directory writer result")
            if not self._dynamic and (
                tuple(record) != folder.written or record.overwrite != folder.overwrite
            ):
                raise ValueError("Writer output does not match its prepared directory layout")
            inputs.extend(_snapshot_inputs(record.input_paths))
            directories.append(
                _OutputDirectory(folder.absolute, folder.reserved, tuple(record), record.overwrite)
            )
            for name in record:
                path, output = pairs[os.path.join(folder.absolute, name)]
                paths.append(path)
                outputs.append(output)
        return PreparedPaths(
            tuple(paths), tuple(dict.fromkeys(inputs)), tuple(outputs), tuple(directories)
        )

    def files(self, records: Sequence[str | FileBundle]) -> list[tuple[str, str | bytes]]:
        """Pair the prepared records with their original absolute destinations."""
        return _pair_records((output.target for output in self._outputs), records)


def check_prepared_paths(
    plans: Iterable[PreparedPaths], *, extra_inputs: Iterable[str] = ()
) -> None:
    """Recheck a selection together, before staging the first prepared output."""
    sources = list(extra_inputs)
    outputs: list[str] = []
    for plan in plans:
        sources.extend(plan._inputs)
        for directory in plan._directories:
            directory.check()
            # Another plan must not create an omitted member after this check.
            outputs.extend(
                os.path.join(directory.absolute, name)
                for name in directory.reserved
                if name not in directory.written
            )
        for output in plan._outputs:
            if _OutputFile.capture(output.absolute) != output:
                raise FileExistsError(f"Output changed after preparation: {output.absolute}")
            outputs.append(output.absolute)
    check_output_paths(sources, outputs, staged=True)


@dataclass(slots=True)
class WriterDestination:
    """Bind the requested path to each attempted writer, including fallbacks."""

    requested: str
    explicit: bool
    indices: tuple[int, ...]
    embed: bool
    base: Path | None = None
    reserved: dict[str, _OutputFile] | None = field(default=None, repr=False)
    paths: tuple[str, ...] = field(init=False, default=())
    _roots: tuple[str, ...] = field(init=False, default=())
    _members: tuple[str, ...] = field(init=False, default=())

    @property
    def resolved(self) -> bool:
        return bool(self._roots)

    def _bound(self, path: str) -> str:
        return str(self.base / path) if self.base is not None else path

    def reserve_for_retry(self) -> None:
        """Even a missing field must not let a retry approve a new target."""
        names = (
            (str(Path(root) / member) for root in self._roots for member in self._members)
            if self._members
            else iter(self._roots)
        )
        self.reserved = {}
        for name in names:
            try:
                self.reserved[name] = _OutputFile.capture(self._bound(name))
            except (OSError, ValueError):
                # A path we could not inspect requires a new explicit check.
                continue

    def resolve(self, layout: OutputLayout, basenames: Iterable[str] = ()) -> str:
        path = self.requested
        basename = os.path.basename(path).casefold()
        if not layout.members and os.path.isdir(self._bound(path)):
            raise IsADirectoryError(path)
        if not self.explicit or (
            not layout.members and not any(basename == name.casefold() for name in basenames)
        ):
            path = f"{os.path.splitext(path)[0]}.{layout.extension}"
        self._roots = layout.roots(path, self.indices, self.embed)
        self._members = layout.members
        # A directory writer can omit optional members. Only report actual files.
        self.paths = () if layout.members else self._roots
        return path

    def _check(
        self, model: object, records: Sequence[BundleLayout | None], *, validate: bool = True
    ) -> tuple[list[str], tuple[_OutputDirectory, ...]]:
        """Check the selected members, including optional files left by previous runs."""
        if len(records) != len(self._roots):
            raise ValueError(f"Expected {len(self._roots)} outputs, got {len(records)}")
        paths: list[str] = []
        inputs = list(model_input_paths(model))
        directories: list[_OutputDirectory] = []
        for path, record in zip(self._roots, records, strict=True):
            if record is None and not self._members:
                paths.append(path)
                continue
            if record is None or not self._members:
                raise TypeError("Writer output does not match its declared output layout")
            directory = Path(path)
            paths.extend(str(directory / name) for name in record.members)
            inputs.extend(record.input_paths)
            directories.append(
                _OutputDirectory(
                    str(Path(self._bound(path)).absolute()),
                    self._members,
                    record.members,
                    record.overwrite,
                )
            )
        self.paths = tuple(paths)
        if validate:
            for folder in directories:
                folder.check()
            check_output_paths(inputs, tuple(map(self._bound, self.paths)), staged=True)
        return inputs, tuple(directories)

    def check_selection(
        self,
        model: object,
        bundles: tuple[BundleLayout, ...],
        *,
        overwrite: bool = False,
        validate: bool = True,
    ) -> tuple[list[str], tuple[_OutputDirectory, ...], bool]:
        """Validate a bound writer's destination before any expensive operations."""
        dynamic = bool(self._members and not bundles)
        if dynamic:
            bundles = (BundleLayout(self._members, overwrite=overwrite),) * len(self._roots)
        inputs, directories = self._check(
            model, bundles or (None,) * len(self._roots), validate=validate
        )
        return inputs, directories, dynamic

    def prepare_selection(
        self,
        model: object,
        bundles: tuple[BundleLayout, ...],
        *,
        overwrite: bool = False,
        previous: PreparedPaths | None = None,
    ) -> PreparedPaths:
        """Keep the checked paths and original file stamps for later reuse."""
        inputs, directories, dynamic = self.check_selection(
            model, bundles, overwrite=overwrite, validate=previous is None
        )
        if previous is not None:
            # Refreshing inputs keeps the original filenames and file stamps.
            # Revalidate them on publication.
            if (
                self.paths != previous.paths
                or directories != previous._directories
                or dynamic != previous._dynamic
            ):
                raise ValueError("The output layout changed. Call check_export again.")
            return replace(
                previous,
                _inputs=tuple(dict.fromkeys((*previous._inputs, *_snapshot_inputs(inputs)))),
            )
        if self.reserved is None:
            outputs = tuple(_OutputFile.capture(self._bound(path)) for path in self.paths)
        else:
            try:
                outputs = tuple(self.reserved[path] for path in self.paths)
            except KeyError:
                raise FileExistsError("Unverified output path. Call check_export again.") from None
        return PreparedPaths(self.paths, _snapshot_inputs(inputs), outputs, directories, dynamic)

    def prepare(self, model: object, records: Sequence[str | FileBundle]) -> PreparedPaths:
        """Bind paths for a caller that has already produced its records."""
        inputs, directories = self._check(model, _record_layouts(records))
        outputs = tuple(_OutputFile.capture(path) for path in self.paths)
        return PreparedPaths(self.paths, _snapshot_inputs(inputs), outputs, directories)

    def plan(
        self, model: object, records: Sequence[str | FileBundle]
    ) -> list[tuple[str, str | bytes]]:
        """Preserve the requested names for callers doing an immediate write."""
        self._check(model, _record_layouts(records))
        return _pair_records(self.paths, records)


def _record_layouts(records: Sequence[str | FileBundle]) -> list[BundleLayout | None]:
    return [
        BundleLayout(tuple(record), record.input_paths, record.overwrite)
        if isinstance(record, FileBundle)
        else None
        for record in records
    ]


def frame_output_paths(path: str, frame_ids: Sequence[int], embed: bool) -> list[str]:
    if not frame_ids:
        raise ValueError("Cannot write an empty frame selection")
    if embed:
        return [path]
    stem, extension = os.path.splitext(path)
    if not extension:
        return [f"{path}.{index:03d}" for index in frame_ids]
    return [f"{stem}{index:03d}{extension}" for index in frame_ids]


def transform_output_path(file: DiskFileLike, directory: str | None, extension: str) -> str:
    parent = directory or os.path.dirname(file.file_path)
    return os.path.join(parent, f"{os.path.splitext(file.filename)[0]}.{extension}")


def model_input_paths(model: object) -> Iterator[str]:
    """Protect the container, individual frame files and all their companions."""
    if source := getattr(model, "file_path", None):
        yield os.fspath(source)
    for frame in getattr(model, "frames", (model,)):
        if frame is not model and (source := getattr(frame, "file_path", None)):
            yield os.fspath(source)
        for companion in getattr(frame, "sidecar_sources", ()):
            yield companion.path


def check_transform_paths(
    files: Iterable[DiskFileLike],
    directory: str | None,
    extension: str | tuple[str | OutputLayout, ...],
    frame: FrameSelector,
    embed: bool,
    *,
    skip_missing_frames: bool = False,
    options: Mapping[str, object] | None = None,
    capture_inputs: bool = True,
) -> tuple[str, ...]:
    """Check all batch destinations and optionally retain inputs for a later write."""
    extensions = (extension,) if isinstance(extension, str) else extension
    sources: list[str] = []
    outputs: list[str] = []
    for file in files:
        sources.extend(model_input_paths(file))
        try:
            indices = normalize_frame_selector(frame, len(file), validate_range=True)
        except IndexError:
            if skip_missing_frames:
                # Keep its inputs protected. The worker reports the invalid selection.
                continue
            raise
        if not indices and skip_missing_frames:
            continue
        for suffix in extensions:
            layout = OutputLayout(suffix) if isinstance(suffix, str) else suffix
            path = transform_output_path(file, directory, layout.extension)
            outputs.extend(layout.reserved_paths(layout.roots(path, indices, embed)))
            if layout.additional_inputs is not None:
                # Protect a writer's inputs from every other worker, including
                # workers that do not themselves need these files.
                for index in indices:
                    paths = layout.additional_inputs(file[index], options or {})
                    sources.extend(os.fspath(item) for item in paths)
    check_output_paths(sources, outputs, staged=True)
    return _snapshot_inputs(sources) if capture_inputs else ()


def _path_identity(path: str, target: str | None = None) -> str | tuple[int, int]:
    # Existing names can refer to the same file even through hard links.
    try:
        info = os.stat(path)
    except FileNotFoundError:
        # Writers create missing parents. "new/../out" can then refer to
        # an existing input, including through a symbolic or hard link.
        resolved = target if target is not None else os.path.realpath(path)
        if resolved == path:
            return os.path.normcase(resolved)
        try:
            info = os.stat(resolved)
        except FileNotFoundError:
            return os.path.normcase(resolved)
    if stat.S_ISDIR(info.st_mode):
        raise IsADirectoryError(path)
    return info.st_dev, info.st_ino


def check_output_paths(
    sources: Iterable[str], outputs: Iterable[str], *, staged: bool = False
) -> None:
    """Reject source aliases and competing writes, including across workers."""
    inputs = {
        _path_identity(path): path
        for path in dict.fromkeys(chain(_protected_inputs.get(), sources))
        if path
    }
    planned: dict[str | tuple[int, int], tuple[str, str | None]] = {}
    for output in outputs:
        # Resolve once per pass, using the same rules as _OutputFile.capture.
        # Let stat() report symlink loops as OS errors on every Python version.
        target = os.path.realpath(output) if staged else None
        identity = _path_identity(output, target)
        if identity in inputs:
            raise FileExistsError(f"Output {output} would overwrite input {inputs[identity]}")
        if identity in planned:
            raise FileExistsError(f"Multiple outputs target the same file: {output}")
        planned[identity] = output, target
    if staged:
        for identity, (destination, target) in planned.items():
            # A missing path may be reserved as a file and also needed as a
            # parent directory by another output. Staging would create that
            # directory before publication of the first file could fail.
            if isinstance(identity, str):
                for ancestor in Path(identity).parents:
                    name = os.fspath(ancestor)
                    if name in inputs or name in planned:
                        raise FileExistsError(
                            f"Cannot use reserved file {name} as a directory for {destination}"
                        )
            assert target is not None
            _output_mode(Path(destination), Path(target))


def check_model_output_paths(
    model: object,
    outputs: Iterable[str | os.PathLike[str]],
    *,
    extra_inputs: Iterable[str] = (),
) -> None:
    """Protect the original disk input and the companions used to parse it."""
    inputs = chain(model_input_paths(model), extra_inputs)
    check_output_paths(inputs, (os.fspath(path) for path in outputs), staged=True)
