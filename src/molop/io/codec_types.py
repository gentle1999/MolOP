from __future__ import annotations

from dataclasses import dataclass, replace
from enum import Enum
from pathlib import Path
from typing import Generic, Literal, Protocol, TypeVar

import numpy as np

from molop.utils.functions import integer_index


class StructureLevel(str, Enum):
    GRAPH = "graph"
    COORDS = "coords"


GraphPolicy = Literal["prefer", "strict", "coords"]
WriterDomain = Literal["file", "frame"]


@dataclass(frozen=True, slots=True)
class ParseWarning:
    code: str
    message: str


@dataclass(frozen=True, slots=True)
class ConversionWarning:
    code: str
    message: str


@dataclass(frozen=True, slots=True)
class ParseOptions:
    """Immutable options shared by batch dispatch and reader codecs."""

    total_charge: int | None = None
    total_multiplicity: int | None = None
    only_extract_structure: bool = False
    only_last_frame: bool = False
    capture_source_evidence: bool = False
    source_encoding: str = "utf-8"
    release_file_content: bool = True
    force_unit_transform: bool | None = None
    graph_reconstruction_backend: Literal["cpp", "python"] | None = None
    reconstruction_failure_policy: Literal["raise", "return_suspicious"] | None = None
    make_dative_bonds: bool | None = None
    make_stereochemistry: bool | None = None
    source_decode_errors: Literal["strict", "surrogateescape"] = "strict"

    def __post_init__(self) -> None:
        # Normalize integer scalars once so the immutable options and the
        # JSON provenance record describe the same electronic state.
        for name in ("total_charge", "total_multiplicity"):
            value = getattr(self, name)
            if value is not None:
                number = integer_index(value, message=f"{name} must be an integer")
                if name == "total_multiplicity" and number < 1:
                    raise ValueError("total_multiplicity must be positive")
                object.__setattr__(self, name, number)
        for name in (
            "only_extract_structure",
            "only_last_frame",
            "capture_source_evidence",
            "release_file_content",
            "force_unit_transform",
            "make_dative_bonds",
            "make_stereochemistry",
        ):
            value = getattr(self, name)
            if value is None and name in (
                "force_unit_transform",
                "make_dative_bonds",
                "make_stereochemistry",
            ):
                continue
            if not isinstance(value, (bool, np.bool_)):
                raise TypeError(f"{name} must be a boolean")
            object.__setattr__(self, name, bool(value))
        if self.graph_reconstruction_backend not in (None, "cpp", "python"):
            raise ValueError("graph_reconstruction_backend must be 'cpp' or 'python'")
        if self.reconstruction_failure_policy not in (None, "raise", "return_suspicious"):
            raise ValueError("reconstruction_failure_policy must be 'raise' or 'return_suspicious'")
        if self.source_decode_errors not in {"strict", "surrogateescape"}:
            raise ValueError("source_decode_errors must be 'strict' or 'surrogateescape'")

    def resolved(self) -> ParseOptions:
        """Snapshot process-global defaults that affect parse-time model behavior."""

        from molop.config import molopconfig

        return replace(
            self,
            force_unit_transform=(
                molopconfig.force_unit_transform
                if self.force_unit_transform is None
                else self.force_unit_transform
            ),
            graph_reconstruction_backend=(
                molopconfig.graph_reconstruction_backend
                if self.graph_reconstruction_backend is None
                else self.graph_reconstruction_backend
            ),
            reconstruction_failure_policy=(
                molopconfig.reconstruction_failure_policy
                if self.reconstruction_failure_policy is None
                else self.reconstruction_failure_policy
            ),
            make_dative_bonds=(
                molopconfig.make_dative_bonds
                if self.make_dative_bonds is None
                else self.make_dative_bonds
            ),
            make_stereochemistry=(
                molopconfig.make_stereochemistry
                if self.make_stereochemistry is None
                else self.make_stereochemistry
            ),
        )


T = TypeVar("T")


@dataclass(frozen=True, slots=True)
class ParseResult(Generic[T]):
    value: T
    level: StructureLevel
    warnings: tuple[ParseWarning, ...] = ()
    detected_format: str | None = None


class ReaderCodec(Protocol):
    @property
    def format_id(self) -> str: ...

    @property
    def extensions(self) -> frozenset[str]: ...

    @property
    def priority(self) -> int: ...

    def read(self, path: str | Path, **kwargs) -> ParseResult[object]: ...


class MemoryReaderCodec(Protocol):
    """Reader surface for already-loaded text and byte sources."""

    format_id: str
    priority: int

    def probe_text(self, text: str) -> bool: ...

    def read_text(self, text: str, **kwargs) -> ParseResult[object]: ...

    def read_bytes(self, raw_bytes: bytes, **kwargs) -> ParseResult[object]: ...


class WriterCodec(Protocol):
    format_id: str
    priority: int
    required_level: StructureLevel

    def write(self, value: object, **kwargs) -> object: ...
