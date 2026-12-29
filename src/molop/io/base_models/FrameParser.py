"""
Author: TMJ
Date: 2025-07-29 19:04:21
LastEditors: TMJ
LastEditTime: 2026-03-23 10:59:00
Description: 请填写简介
"""

from abc import abstractmethod
from collections.abc import Callable, Mapping
from copy import deepcopy
from dataclasses import dataclass, field
from types import MappingProxyType
from typing import Any, ClassVar, Generic, Protocol, TypeVar, cast

from pydantic import ConfigDict, Field, PrivateAttr

from molop.io.base_models.Bases import BaseDataClassWithUnit
from molop.io.base_models.ChemFileFrame import BaseChemFileFrame
from molop.io.base_models.summary import SummaryDict, summary_column
from molop.io.codec_exceptions import ParseError
from molop.io.codec_types import ParseOptions


FrameT = TypeVar("FrameT", bound=BaseChemFileFrame)


class _HasParseMethod(Protocol):
    only_extract_structure: bool
    capture_source_evidence: bool

    def parse(self, block: str, *, additional_data: dict[str, Any] | None = None) -> Any: ...


@dataclass(frozen=True, slots=True)
class FrameParseContext:
    """File-level metadata supplied to one frame parse."""

    additional_data: Mapping[str, Any]
    parse_options: ParseOptions | None = None
    source_records: Mapping[str, Any] | None = field(default=None, init=False, repr=False)

    def __post_init__(self) -> None:
        metadata = dict(self.additional_data)
        # A parser may decode records once for both segment and frame
        # extraction. The read-only input never becomes a field on the model.
        records = metadata.pop("_source_records", None)
        if records is not None:
            object.__setattr__(self, "source_records", MappingProxyType(records))
        object.__setattr__(
            self,
            "additional_data",
            # A shallow proxy still shares models and arrays between frames.
            MappingProxyType(deepcopy(metadata)),
        )


SidecarHandler = Callable[[str, dict[str, Any], FrameParseContext], None]


class BaseFrameParser(BaseDataClassWithUnit, Generic[FrameT]):
    model_config = ConfigDict(defer_build=True)

    sidecar_handler: ClassVar[SidecarHandler | None] = None
    only_extract_structure: bool = Field(default=False, exclude=True, repr=False)
    capture_source_evidence: bool = Field(default=False, exclude=True, repr=False)
    parse_options: ParseOptions | None = Field(default=None, exclude=True, repr=False)
    _file_frame_class_: type[FrameT] = PrivateAttr()

    def _frame_model_for(self, fields: Mapping[str, Any]) -> type[FrameT]:
        """Select the frame type after parsing a record in a possibly mixed trajectory."""
        return self._file_frame_class_

    def parse(self, block: str, *, additional_data: dict[str, Any] | None = None) -> FrameT:
        context = FrameParseContext(
            additional_data=additional_data if additional_data is not None else {},
            parse_options=self.parse_options,
        )
        temp_dict: dict[str, Any] = {"frame_content": block}
        temp_dict.update(self._parse_frame(block, context=context))
        options = context.parse_options
        if options and options.sidecars:
            handler = type(self).sidecar_handler
            if handler is not None:
                handler(block, temp_dict, context)
            elif options.sidecars and options.sidecars is not True:
                fmt = context.additional_data.get("source_format", type(self).__name__)
                raise ValueError(f"{fmt} does not support explicit sidecars")
        provided_topology = temp_dict.pop("provided_topology", None)
        if provided_topology is not None:
            # A global override cannot redistribute a supplied graph's formal
            # charges or unpaired electrons across its atoms.
            for field in ("charge", "multiplicity"):
                requested = context.additional_data.get(field)
                observed = temp_dict.get(field)
                if requested is not None and observed is not None and requested != observed:
                    raise ParseError(
                        f"total_{field}={requested} conflicts with the supplied molecular "
                        f"graph ({field}={observed})"
                    )
        temp_dict.update(context.additional_data)
        validation_context = (
            {"force_unit_transform": context.parse_options.force_unit_transform}
            if context.parse_options is not None
            else None
        )
        frame = cast(
            FrameT,
            self._frame_model_for(temp_dict).model_validate(temp_dict, context=validation_context),
        )
        if provided_topology is not None:
            frame._set_provided_topology(provided_topology)
        return frame

    @abstractmethod
    def _parse_frame(
        self,
        block: str,
        *,
        context: FrameParseContext,
    ) -> Mapping[str, Any]:
        raise NotImplementedError()

    def to_summary_dict(self, **kwargs) -> SummaryDict:
        return {
            summary_column("FrameParser", "only_extract_structure"): self.only_extract_structure,
            summary_column("FrameParser", "capture_source_evidence"): (
                self.capture_source_evidence
            ),
        }


FrameParser = TypeVar("FrameParser", bound="BaseFrameParser[Any]")
