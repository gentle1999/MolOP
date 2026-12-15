"""Low-dependency runtime protocols shared across the IO stack."""

from __future__ import annotations

import os
from collections.abc import Iterable
from typing import Any, Protocol, TypeAlias, runtime_checkable


PathSpec: TypeAlias = str | os.PathLike[str]
PathInput: TypeAlias = PathSpec | Iterable[PathSpec]


@runtime_checkable
class DiskFileLike(Protocol):
    """Minimum file-model surface required by a disk batch."""

    file_path: str

    @property
    def filename(self) -> str: ...

    @property
    def file_format(self) -> str: ...

    def __len__(self) -> int: ...

    def __getitem__(self, index: int) -> object: ...

    def format_transform(self, *args: Any, **kwargs: Any) -> object: ...

    def to_summary_series(self, **kwargs: Any) -> object: ...

    def release_file_content(self) -> None: ...


__all__ = ["DiskFileLike", "PathInput", "PathSpec"]
