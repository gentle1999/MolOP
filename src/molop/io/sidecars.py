"""Path selection, decoding and provenance shared by companion-file readers."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from hashlib import sha256
from pathlib import Path
from stat import S_ISREG

from molop.io._output_paths import absolute_path
from molop.io.base_models.source import DecodedSource, SidecarSource
from molop.io.codec_types import ParseOptions, SidecarInput


def discoverable(path: Path) -> bool:
    """Only consider nonempty regular siblings during automatic discovery."""
    return not path.is_symlink() and path.is_file() and bool(path.stat().st_size)


def select_sidecars(
    primary: str | None,
    selection: SidecarInput,
    discover: Callable[[Path], Sequence[Path]],
) -> list[Path]:
    if not selection:
        return []
    if not primary:
        raise ValueError("sidecars requires a disk-backed file")
    log = Path(primary)
    if selection is True:
        paths = list(discover(log))
    else:
        # ParseOptions freezes all path selections into a tuple.
        entries = (selection,) if isinstance(selection, (str, Path)) else selection
        paths = [log.parent / entry for entry in entries]
    if not paths:
        return []
    # Detect aliases through '..', symbolic links and hard links before
    # opening large files or merging any of their fields.
    info = log.stat()
    seen = {(info.st_dev, info.st_ino)}
    for path in paths:
        try:
            info = path.stat()
        except OSError as exc:
            raise ValueError(f"Cannot read sidecar {path}: {exc}") from exc
        if not S_ISREG(info.st_mode):
            raise ValueError(f"Expected a regular sidecar file at {path}")
        key = (info.st_dev, info.st_ino)
        if key in seen:
            raise ValueError(
                f"Sidecars must be distinct from each other and the main file ({path})"
            )
        seen.add(key)
    return paths


def read_sidecar(path: Path, options: ParseOptions) -> DecodedSource:
    return DecodedSource.from_bytes(
        path.read_bytes(), options.source_encoding, errors=options.source_decode_errors
    )


@dataclass
class SidecarTrace:
    """Collect merge decisions at the point where a reader makes them."""

    provided: set[str] = field(default_factory=set)
    merged: set[str] = field(default_factory=set)
    checked: set[str] = field(default_factory=set)

    def source(
        self, path: Path, kind: str, source: DecodedSource, options: ParseOptions
    ) -> SidecarSource:
        raw = source.raw_bytes
        return SidecarSource(
            kind=kind,
            path=absolute_path(path),
            size_bytes=len(raw),
            sha256=sha256(raw).hexdigest() if options.capture_source_evidence else None,
            provided_fields=tuple(sorted(self.provided)),
            merged_fields=tuple(sorted(self.merged)),
            checked_fields=tuple(sorted(self.checked)),
        )
