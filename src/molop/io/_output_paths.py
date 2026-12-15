"""Plan disk writes before any output file is opened."""

from __future__ import annotations

import os
from collections.abc import Iterable, Iterator, Sequence
from contextlib import contextmanager
from contextvars import ContextVar
from itertools import chain


_protected_inputs: ContextVar[tuple[str, ...]] = ContextVar("protected_inputs", default=())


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


def _path_identity(path: str) -> str | tuple[int, int]:
    # Existing names can refer to the same file even through hard links.
    try:
        info = os.stat(path)
    except FileNotFoundError:
        return os.path.normcase(os.path.realpath(path))
    if os.path.isdir(path):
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
    """Protect the original disk input of a file or frame, if present."""
    source = getattr(model, "file_path", None)
    check_output_paths((source,) if source else (), (os.fspath(path) for path in outputs))
