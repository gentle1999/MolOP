"""Companions with their own geometry, shared by electronic structure logs."""

from __future__ import annotations

from collections.abc import Callable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from molop.io.base_models.FrameParser import FrameParseContext
from molop.io.base_models.source import DecodedSource, normalize_parser_line_endings
from molop.io.codec_types import ParseOptions
from molop.io.logic.qm._merge import merge_qm_properties
from molop.io.logic.wavefunction.parsers._cube import extract_cube
from molop.io.logic.wavefunction.parsers._molden import extract_molden
from molop.io.logic.wavefunction.parsers._wfn import extract_wfn
from molop.io.sidecars import SidecarTrace, discoverable, read_sidecar, select_sidecars


@dataclass(frozen=True)
class CompanionReader:
    kind: str
    suffixes: tuple[str, ...]
    read: Callable[[DecodedSource, ParseOptions], dict[str, Any]]
    probe: Callable[[Path], bool] | None = None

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


def _cube(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
    return extract_cube(normalize_parser_line_endings(source.parser_text()), structure_only=False)


def _molden(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
    return extract_molden(normalize_parser_line_endings(source.parser_text()), structure_only=False)


def _wfn(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
    return extract_wfn(
        normalize_parser_line_endings(source.parser_text()),
        structure_only=False,
        evidence=options.capture_source_evidence,
    )


MOLDEN = CompanionReader(
    "molden",
    ("molden.input", "molden", "molden.inp", "moldeninput", "moldenin", "mld", "molf"),
    _molden,
)
CUBE = CompanionReader("cube", ("cube", "cub"), _cube)
WFN = CompanionReader("wfn", ("wfn",), _wfn)


@dataclass(frozen=True)
class QMSidecars:
    """Read one matching file per group, in order of preference."""

    groups: tuple[tuple[CompanionReader, ...], ...]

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
                merge_qm_properties(fields, extra, context.additional_data, reader.kind, trace)
            except (OSError, ValueError) as exc:
                raise ValueError(f"Invalid {reader.kind} sidecar {path.name}: {exc}") from exc
            sources.append(trace.source(path, reader.kind, source, options))
        if sources:
            fields["sidecar_sources"] = sources
