from __future__ import annotations

from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import dataclass, replace
from enum import Enum
from pathlib import Path
from typing import TYPE_CHECKING, Any, Generic, Literal, Protocol, TypeAlias, TypedDict, TypeVar

import numpy as np
from typing_extensions import Unpack

from molop.utils.functions import integer_index


class StructureLevel(str, Enum):
    GRAPH = "graph"
    COORDS = "coords"


GraphPolicy = Literal["prefer", "strict", "coords"]
WriterDomain = Literal["file", "frame"]
SidecarInput: TypeAlias = bool | str | Path | Sequence[str | Path]
PROBE_CHARS = 20_000


def boolean_option(value: object, name: str) -> bool:
    """Do not treat non-empty strings such as 'false' as enabled options."""
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be a boolean")
    return bool(value)


def validate_member_names(names: Sequence[str]) -> None:
    """A directory writer can only publish distinct direct children of its destination."""
    if not names or any(
        not isinstance(name, str)
        or not name.strip()
        or name in {".", ".."}
        or any(char in name for char in "/\\:\x00")
        for name in names
    ):
        raise ValueError("Expected non-empty output filenames without directory components")
    if len({name.casefold() for name in names}) != len(names):
        raise ValueError("Duplicate output filenames in a file bundle")


class FileBundle(Mapping[str, str | bytes]):
    """One rendered record made of named text and binary files.

    The writer supplies the content and any additional inputs to protect.
    Only the export pipeline decides when to publish it.
    """

    __slots__ = ("_files", "input_paths", "overwrite")

    def __init__(
        self,
        files: Mapping[str, str | bytes],
        *,
        input_paths: Sequence[str | Path] = (),
        overwrite: bool = False,
    ) -> None:
        self._files = dict(files)
        validate_member_names(tuple(self._files))
        for name, data in self._files.items():
            if not isinstance(data, (str, bytes)):
                raise TypeError(f"Expected text or bytes for {name}")
            if not data or (isinstance(data, str) and not data.strip()):
                raise ValueError(f"Refusing empty output for {name}")
        self.input_paths = tuple(map(str, input_paths))
        self.overwrite = boolean_option(overwrite, "overwrite")

    def __getitem__(self, key: str) -> str | bytes:
        return self._files[key]

    def __iter__(self) -> Iterator[str]:
        return iter(self._files)

    def __len__(self) -> int:
        return len(self._files)

    def __repr__(self) -> str:
        return f"FileBundle({', '.join(self)})"


ExportValue: TypeAlias = str | list[str] | FileBundle | list[FileBundle]


@dataclass(frozen=True, slots=True)
class BundleLayout:
    """The members and inputs of one directory export before any content is rendered."""

    members: tuple[str, ...]
    input_paths: tuple[str, ...] = ()
    overwrite: bool = False

    def __post_init__(self) -> None:
        validate_member_names(self.members)


_Result = TypeVar("_Result", covariant=True)


@dataclass(slots=True)
class _DeferredGraph:
    """A graph's execution-time working frame, populated before prewarming."""

    frame: Any = None


@dataclass(frozen=True, slots=True, repr=False)
class WriterPlan(Generic[_Result]):
    """A writer's borrowed inputs and deferred work for one selection.

    Keep inputs unmodified. Graph writers may allocate a private working
    molecule in a guard before prewarming or reporting a failure.
    """

    render: Callable[[], _Result]
    graph_frames: tuple[Any, ...] = ()
    bundles: tuple[BundleLayout, ...] = ()
    before_graph: tuple[Callable[[], None], ...] = ()
    in_process: bool = False

    def resolved_graphs(self) -> Iterator[Any]:
        """Expose only the frames available so far, including on a guard failure."""
        for entry in self.graph_frames:
            frame = entry.frame if isinstance(entry, _DeferredGraph) else entry
            if frame is not None:
                yield frame


def reader_filename_keys(filename: str) -> tuple[str, ...]:
    """Match exact basenames and opt-in tags such as OUTCAR.relax.2 or POSCAR-ss."""
    name = filename.lower()
    keys = [name]
    for separator in (".", "-"):
        stem, _, tag = name.partition(separator)
        if stem and tag.strip():
            keys.append(stem + separator + "*")
    return tuple(keys)


class ParseSettings(TypedDict, total=False):
    """Additional per-call settings accepted by both disk and memory readers."""

    source_decode_errors: Literal["strict", "surrogateescape"]
    force_unit_transform: bool | None
    graph_reconstruction_backend: Literal["cpp", "python"] | None
    reconstruction_failure_policy: Literal["raise", "return_suspicious"] | None
    make_dative_bonds: bool | None
    make_stereochemistry: bool | None


def _sidecar_selection(value: SidecarInput) -> bool | tuple[str, ...]:
    if isinstance(value, bool):
        return value
    if isinstance(value, (str, Path)):
        value = (value,)
    if not isinstance(value, Sequence) or isinstance(value, (bytes, bytearray)):
        raise TypeError("sidecars must be a boolean, a path or a sequence of paths")
    if not all(isinstance(p, (str, Path)) and str(p).strip() for p in value):
        raise TypeError("sidecars entries must be non-empty paths")
    return tuple(map(str, value))


@dataclass(frozen=True, slots=True)
class ParseWarning:
    code: str
    message: str


@dataclass(frozen=True, slots=True)
class ConversionWarning:
    code: str
    message: str
    fields: tuple[str, ...] = ()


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
    sidecars: SidecarInput = False

    def __post_init__(self) -> None:
        object.__setattr__(self, "sidecars", _sidecar_selection(self.sidecars))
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
            object.__setattr__(self, name, boolean_option(value, name))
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


def resolve_parse_options(
    *,
    parse_options: ParseOptions | None = None,
    total_charge: int | None = None,
    total_multiplicity: int | None = None,
    only_extract_structure: bool = False,
    only_last_frame: bool = False,
    capture_source_evidence: bool = False,
    source_encoding: str = "utf-8",
    release_file_content: bool = True,
    sidecars: SidecarInput = False,
    **settings: Unpack[ParseSettings],
) -> ParseOptions:
    """Preserve legacy option precedence and apply per-call settings to a fresh snapshot."""
    if parse_options is not None:
        if not isinstance(parse_options, ParseOptions):
            raise TypeError("parse_options must be a ParseOptions instance")
        if sidecars is False and not settings:
            return parse_options.resolved()
        return replace(
            parse_options,
            sidecars=parse_options.sidecars if sidecars is False else sidecars,
            **settings,
        ).resolved()
    return ParseOptions(
        total_charge=total_charge,
        total_multiplicity=total_multiplicity,
        only_extract_structure=only_extract_structure,
        only_last_frame=only_last_frame,
        capture_source_evidence=capture_source_evidence,
        source_encoding=source_encoding,
        release_file_content=release_file_content,
        sidecars=sidecars,
        **settings,
    ).resolved()


T = TypeVar("T")


@dataclass(frozen=True, slots=True)
class ParseResult(Generic[T]):
    value: T
    level: StructureLevel
    warnings: tuple[ParseWarning, ...] = ()
    detected_format: str | None = None


@dataclass(frozen=True, slots=True)
class ReaderDetection:
    """Optional evidence used only when selecting a reader automatically.

    A confirmed header prevents a broader parser from hiding a malformed
    document. A deferred result remains usable unless a more specific reader
    succeeds. A fallback-only reader cannot displace such a result.
    """

    confirm_header: Callable[[str], bool] | None = None
    defer_result: Callable[[Any], bool] | None = None
    fallback_only: bool = False
    allow_fallback: Callable[[str], bool] | None = None
    # A canonical basename can be more specific than a shared extension.
    exclusive_filename: bool = False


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
    """The registry only reads codec metadata. Frozen codecs are valid writers."""

    if TYPE_CHECKING:

        @property
        def format_id(self) -> str: ...

        @property
        def priority(self) -> int: ...

        @property
        def required_level(self) -> StructureLevel: ...
    else:
        # Keep plain attributes for older plugins explicitly subclassing the
        # protocol and assigning their metadata in __init__.
        format_id: str
        priority: int
        required_level: StructureLevel

    def write(self, value: object, **kwargs) -> object: ...
