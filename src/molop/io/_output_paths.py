"""Plan disk writes before any output file is opened."""

from __future__ import annotations

import os
import shutil
import stat
from collections.abc import Iterable, Iterator, Sequence
from contextlib import ExitStack, contextmanager
from contextvars import ContextVar
from itertools import chain
from pathlib import Path
from tempfile import TemporaryDirectory

from molop.io.frame_selection import FrameSelector, normalize_frame_selector
from molop.io.protocols import DiskFileLike


_protected_inputs: ContextVar[tuple[str, ...]] = ContextVar("protected_inputs", default=())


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


@contextmanager
def staged_output(path: Path) -> Iterator[Path]:
    """Replace a file only after encoding succeeds, preserving format inference."""
    path.parent.mkdir(parents=True, exist_ok=True)
    target = path.resolve()
    mode = None
    if target.exists():
        if not target.is_file():
            raise ValueError(f"Expected a regular output file: {path}")
        if not os.access(target, os.W_OK):
            raise PermissionError(f"Output file is not writable: {path}")
        mode = stat.S_IMODE(target.stat().st_mode)
    # pandas and Pillow select compression and format from the requested name.
    with TemporaryDirectory(dir=target.parent, prefix=".molop-") as directory:
        staged = Path(directory) / path.name
        yield staged
        if mode is not None:
            staged.chmod(mode)
        staged.replace(target)


def write_rendered_files(files: Iterable[tuple[str | Path, bytes]]) -> None:
    """Finish staging a selection before replacing the first destination."""
    with ExitStack() as stack:
        for path, data in files:
            staged = stack.enter_context(staged_output(Path(path)))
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


def frame_output_paths(path: str, frame_ids: Sequence[int], embed: bool) -> list[str]:
    if not frame_ids:
        raise ValueError("Cannot write an empty frame selection")
    if embed:
        return [path]
    stem, extension = os.path.splitext(path)
    return [f"{stem}{index:03d}{extension}" for index in frame_ids]


def transform_output_path(file: DiskFileLike, directory: str | None, extension: str) -> str:
    parent = directory or os.path.dirname(file.file_path)
    return os.path.join(parent, f"{os.path.splitext(file.filename)[0]}.{extension}")


def sidecar_input_paths(model: object) -> Iterator[str]:
    """Include all companions, even when exporting a different frame."""
    for frame in getattr(model, "frames", (model,)):
        for source in getattr(frame, "sidecar_sources", ()):
            yield source.path


def check_transform_paths(
    files: Iterable[DiskFileLike],
    directory: str | None,
    extension: str,
    frame: FrameSelector,
    embed: bool,
    *,
    skip_missing_frames: bool = False,
) -> None:
    """Plan the same destinations before CLI directory creation and batch writes."""
    sources: list[str] = []
    outputs: list[str] = []
    for file in files:
        sources.append(file.file_path)
        sources.extend(sidecar_input_paths(file))
        try:
            indices = normalize_frame_selector(frame, len(file), validate_range=True)
        except IndexError:
            if skip_missing_frames:
                # Keep its inputs protected. The worker reports the invalid selection.
                continue
            raise
        if not indices and skip_missing_frames:
            continue
        path = transform_output_path(file, directory, extension)
        outputs.extend(frame_output_paths(path, indices, embed))
    check_output_paths(sources, outputs)


def _path_identity(path: str) -> str | tuple[int, int]:
    # Existing names can refer to the same file even through hard links.
    try:
        info = os.stat(path)
    except FileNotFoundError:
        # Writers create missing parents. "new/../out" can then refer to
        # an existing input, including through a symbolic or hard link.
        resolved = os.path.realpath(path)
        try:
            info = os.stat(resolved)
        except FileNotFoundError:
            return os.path.normcase(resolved)
    if stat.S_ISDIR(info.st_mode):
        raise IsADirectoryError(path)
    return info.st_dev, info.st_ino


def check_output_paths(sources: Iterable[str], outputs: Iterable[str]) -> None:
    """Reject source aliases and competing writes, including across workers."""
    inputs = {
        _path_identity(path): path
        for path in dict.fromkeys(chain(_protected_inputs.get(), sources))
        if path
    }
    planned: dict[str | tuple[int, int], str] = {}
    for output in outputs:
        identity = _path_identity(output)
        if identity in inputs:
            raise FileExistsError(f"Output {output} would overwrite input {inputs[identity]}")
        if identity in planned:
            raise FileExistsError(f"Multiple outputs target the same file: {output}")
        planned[identity] = output


def check_model_output_paths(model: object, outputs: Iterable[str | os.PathLike[str]]) -> None:
    """Protect the original disk input and the companions used to parse it."""
    source = getattr(model, "file_path", None)
    inputs = chain((source,) if source else (), sidecar_input_paths(model))
    check_output_paths(inputs, (os.fspath(path) for path in outputs))
