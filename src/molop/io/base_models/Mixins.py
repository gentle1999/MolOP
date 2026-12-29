"""
Author: TMJ
Date: 2025-07-29 12:36:28
LastEditors: TMJ
LastEditTime: 2026-02-04 16:04:37
Description: 请填写简介
"""

import os
from collections.abc import Sequence
from functools import total_ordering
from typing import ClassVar, Literal, Protocol, cast, overload

from pydantic import Field, computed_field
from typing_extensions import Self

from molop.io.base_models.summary import SummaryDict, summary_column
from molop.io.frame_selection import FrameSelector, normalize_frame_selector


class _RenderableFrame(Protocol):
    frame_id: int

    def _render(self, **kwargs) -> str: ...


class _HasRenderableFrames(Protocol):
    frames: Sequence[_RenderableFrame]

    def _render_frames_in_one_file(self, frame_ids: Sequence[int], **kwargs) -> str: ...

    def _render_frames(self, frame_ids: Sequence[int], **kwargs) -> list[str]: ...


class MemoryStorageMixin: ...


@total_ordering
class DiskStorageMixin:
    file_path: str = Field(default="", repr=False)
    detected_format_id: str | None = Field(default=None, repr=False)

    @computed_field()  # type: ignore[prop-decorator] # type: ignore[prop-decorator]
    @property
    def filename(self) -> str:
        """
        Get the filename of the frame.
        Returns:
            str: The filename of the frame.
        """
        return os.path.basename(self.file_path)

    @property
    def pure_filename(self) -> str:
        """
        Get the pure filename of the frame.
        Returns:
            str: The pure filename of the frame.
        """
        return os.path.splitext(self.filename)[0]

    @property
    def file_dir_path(self) -> str:
        """
        Get the file directory path of the frame.
        Returns:
            str: The file directory path of the frame.
        """
        return os.path.dirname(self.file_path)

    @property
    def file_format(self) -> str:
        """
        Get the file format of the object.
        Returns:
            str: The file format of the object.
        """
        return os.path.splitext(self.file_path)[-1]

    def _storage_key(self) -> tuple[str, int]:
        # A last-frame-only parse renumbers its selected frame to zero.
        index = getattr(self, "_source_frame_index", None)
        if index is None:
            index = getattr(self, "file_frame_index", None)
        return self.file_path, index if index is not None else getattr(self, "frame_id", -1)

    def __lt__(self, other: Self) -> bool:
        if not isinstance(other, DiskStorageMixin):
            return NotImplemented
        return self._storage_key() < other._storage_key()

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, DiskStorageMixin):
            return NotImplemented
        return self._storage_key() == other._storage_key()

    def to_summary_dict(self, brief: bool = True, **kwargs) -> SummaryDict:
        return {
            summary_column("DiskStorage", "FilePath"): self.file_path,
            summary_column("DiskStorage", "FileFormat"): self.file_format,
            **super().to_summary_dict(brief=brief, **kwargs),  # type: ignore
        }


class FileMixin:
    file_frame_separator: ClassVar[str] = "\n"

    @overload
    def _render(
        self,
        frame: FrameSelector,
        embed_in_one_file: Literal[True],
        **kwargs,
    ) -> str: ...
    @overload
    def _render(
        self,
        frame: FrameSelector,
        embed_in_one_file: Literal[False],
        **kwargs,
    ) -> list[str]: ...
    @overload
    def _render(
        self,
        frame: FrameSelector = -1,
        embed_in_one_file: bool = True,
        **kwargs,
    ) -> str | list[str]: ...
    def _render(
        self,
        frame: FrameSelector = -1,
        embed_in_one_file: bool = True,
        **kwargs,
    ) -> str | list[str]:
        typed_self = cast(_HasRenderableFrames, self)
        frame_ids = normalize_frame_selector(
            frame,
            len(typed_self.frames),
            parameter_name="frame",
            validate_range=True,
        )
        if embed_in_one_file:
            return typed_self._render_frames_in_one_file(frame_ids, **kwargs)
        else:
            return typed_self._render_frames(frame_ids, **kwargs)

    def _render_frames_in_one_file(self, frame_ids: Sequence[int], **kwargs) -> str:
        blocks = self._render_frames(frame_ids, **kwargs)
        if len(blocks) > 1 and any(not block.strip() for block in blocks):
            raise ValueError("Cannot combine frames with missing output")
        return self.file_frame_separator.join(blocks)

    def _render_frames(self, frame_ids: Sequence[int], **kwargs) -> list[str]:
        typed_self = cast(_HasRenderableFrames, self)
        return [typed_self.frames[index]._render(**kwargs) for index in frame_ids]
