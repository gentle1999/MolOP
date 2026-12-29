"""Companions with their own geometry, shared by electronic structure logs."""

from __future__ import annotations

from collections.abc import Callable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

from molop.io.base_models.FrameParser import FrameParseContext
from molop.io.base_models.source import DecodedSource
from molop.io.codec_types import ParseOptions
from molop.io.logic.qm._merge import Orientation, merge_qm_properties, merge_vibrations
from molop.io.sidecars import SidecarTrace, discoverable, read_sidecar, select_sidecars


if TYPE_CHECKING:
    import numpy as np

    from molop.io.base_models.DataClasses import Wavefunction


@dataclass(frozen=True)
class CompanionReader:
    """One companion decoder and the evidence it can contribute to this log."""

    kind: str
    suffixes: tuple[str, ...]
    read: Callable[[DecodedSource, ParseOptions], dict[str, Any]]
    probe: Callable[[Path], bool] | None = None

    share_ao_data: bool = False
    prefer_orbitals: Callable[[Wavefunction, Wavefunction], bool] | None = None
    merge_vibrations: Callable[
        [dict[str, Any], dict[str, Any], Orientation, SidecarTrace], None
    ] = merge_vibrations
    merge_structure: Callable[[dict[str, Any], dict[str, Any], SidecarTrace], None] | None = None

    def __post_init__(self) -> None:
        # Accept the reader's dotted extensions as well as standalone names.
        suffixes = tuple(dict.fromkeys(value.removeprefix(".") for value in self.suffixes))
        object.__setattr__(self, "suffixes", suffixes)

    def matches(self, path: Path) -> bool:
        name = path.name.lower()
        return any(name == suffix or name.endswith("." + suffix) for suffix in self.suffixes)

    def find(self, log: Path) -> Iterator[Path]:
        for suffix in self.suffixes:
            for ending in (suffix, suffix.upper()):
                candidate = log.with_suffix("." + ending)
                if (
                    candidate != log
                    and discoverable(candidate)
                    and (self.probe is None or self.probe(candidate))
                ):
                    yield candidate


@dataclass(frozen=True)
class QMSidecars:
    """Read one matching file per group, in order of preference."""

    groups: tuple[tuple[CompanionReader, ...], ...]
    coords_orientation: Literal["input", "source"] = "source"
    compare_spin: bool = False
    orbital_atol: float = 1e-5
    derivative_components: Callable[[str, np.ndarray, Orientation], np.ndarray] | None = None

    def discover(self, log: Path) -> list[Path]:
        paths = []
        for group in self.groups:
            matches = (path for reader in group for path in reader.find(log))
            if (path := next(matches, None)) is not None:
                paths.append(path)
        return paths

    def __call__(self, block: str, fields: dict[str, Any], context: FrameParseContext) -> None:
        options = context.parse_options
        if not options or not options.sidecars or options.only_extract_structure:
            return
        paths = select_sidecars(
            context.additional_data.get("file_path"), options.sidecars, self.discover
        )
        sources = []
        wavefunction_seen = False
        for path in paths:
            reader = next((r for group in self.groups for r in group if r.matches(path)), None)
            if reader is None:
                raise ValueError(
                    f"Unsupported sidecar {path.name} for {context.additional_data['source_format']}"
                )
            try:
                source = read_sidecar(path, options)
                extra = reader.read(source, options)
                if extra.get("wavefunction") is not None:
                    if wavefunction_seen:
                        raise ValueError("Choose one wavefunction sidecar per log")
                    wavefunction_seen = True
                trace = SidecarTrace()
                merge_qm_properties(
                    fields, extra, context.additional_data, trace, log=self, reader=reader
                )
                if reader.merge_structure is not None:
                    reader.merge_structure(fields, extra, trace)
            except (OSError, ValueError) as exc:
                raise ValueError(f"Invalid {reader.kind} sidecar {path.name}: {exc}") from exc
            sources.append(trace.source(path, reader.kind, source, options))
        if sources:
            fields["sidecar_sources"] = sources
