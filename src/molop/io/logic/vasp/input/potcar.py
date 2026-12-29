"""Assemble user-supplied local POTCAR datasets in POSCAR species order."""

from __future__ import annotations

import os
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from stat import S_ISREG
from typing import TypeAlias

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import MissingExportData
from molop.io.codecs._export.prepared import matches_checked_input, resolve_input_path
from molop.structure.utils import ATOMIC_NUMBERS


_LocalPath: TypeAlias = str | PathLike[str]
PotcarInput: TypeAlias = _LocalPath | Mapping[str, _LocalPath]

# The potential name is also a single directory component. Fractional-valence
# hydrogen datasets such as H.5 and H1.25 have no separating underscore.
_LABEL = MolOPPattern(
    content_pattern=r"^(?P<symbol>[A-Z][a-z]?)(?:[0-9]*\.[0-9]+)?(?:_[A-Za-z0-9_+.-]+)?\Z"
)


def _element(label: str) -> str:
    if not isinstance(label, str):
        raise TypeError("POTCAR names must be strings")
    match = _LABEL.match(label)
    if not match or not ATOMIC_NUMBERS.get(match["symbol"]):
        raise ValueError(f"Invalid POTCAR potential name {label!r}")
    return match["symbol"]


def _title(value: bytes) -> str:
    parts = value.split()
    # Older ultrasoft datasets can have a two-token title without a date.
    if len(parts) < 2:
        raise ValueError("Malformed POTCAR title")
    return parts[1].decode("ascii")


def _headers(data: bytes) -> Iterator[dict[bytes, str]]:
    """Identify complete datasets without decoding or rewriting their payload."""
    headers: dict[bytes, str] = {}
    in_record = False
    for raw in data.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line == b"End of Dataset":
            yield headers
            headers = {}
            in_record = False
            continue
        if line.startswith((b"PAW ", b"PAW\t", b"PAW_", b"US ", b"US\t", b"US_")):
            if not in_record:
                headers[b"title"] = _title(line)
            elif (
                len(parts := line.split(maxsplit=2)) >= 2
                and parts[1].isascii()
                and _LABEL.match(parts[1].decode("ascii"))
            ):
                # "PAW radial sets" is an ordinary body line. A second
                # potential title instead indicates a lost record boundary.
                raise ValueError("Unexpected repeated POTCAR title before End of Dataset")
        in_record = True
        if line.startswith((b"TITEL", b"VRHFIN")):
            key, separator, value = line.partition(b"=")
            key = key.strip()
            if not separator or key not in (b"TITEL", b"VRHFIN") or key in headers:
                raise ValueError("Malformed or repeated POTCAR header before End of Dataset")
            headers[key] = (
                _title(value)
                if key == b"TITEL"
                else value.partition(b":")[0].strip().decode("ascii")
            )
    if in_record:
        raise ValueError("Incomplete POTCAR, expected End of Dataset")


def _check_datasets(data: bytes, species: Sequence[str], *, selected: str | None = None) -> None:
    count = 0
    for count, headers in enumerate(_headers(data), start=1):
        if count > len(species):
            raise ValueError(f"Extra POTCAR dataset after {len(species)} POSCAR species")
        if not headers:
            raise ValueError(f"Missing POTCAR element identification for dataset {count}")
        expected = species[count - 1]
        for label in headers.values():
            if _element(label) != expected:
                raise ValueError(f"POTCAR dataset {count} identifies {label}, expected {expected}")
        title = headers.get(b"TITEL", headers.get(b"title"))
        if headers.get(b"title", title) != title:
            raise ValueError("Conflicting POTCAR first line and TITEL")
        if selected is not None and (title or expected) != selected:
            raise ValueError(f"POTCAR title {title!r} does not identify selected {selected}")
    if count != len(species):
        raise ValueError(f"POTCAR contains {count} datasets for {len(species)} POSCAR species")


def _path(value: _LocalPath) -> Path:
    if not isinstance(value, (str, PathLike)):
        raise TypeError("Expected a local POTCAR path")
    if not str(value).strip() or "\x00" in str(value):
        raise ValueError("Invalid local POTCAR path")
    return Path(value)


@dataclass(frozen=True, slots=True)
class _Source:
    path: Path
    stamp: tuple[int, int, int, int]

    @classmethod
    def capture(cls, path: Path, field: str) -> _Source:
        path = resolve_input_path(path)
        try:
            info = path.stat()
        except FileNotFoundError:
            raise MissingExportData(f"Local POTCAR file does not exist: {path}", field) from None
        if not S_ISREG(info.st_mode):
            raise ValueError(f"Expected a regular POTCAR file: {path}")
        if not os.access(path, os.R_OK):
            raise PermissionError(f"Cannot read POTCAR file: {path}")
        stamp = _stamp(info)
        if not matches_checked_input(path, stamp):
            raise ValueError(f"POTCAR changed after preflight: {path}")
        return cls(path.absolute(), stamp)


def _stamp(info: os.stat_result) -> tuple[int, int, int, int]:
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns


def _read(source: _Source) -> bytes:
    with source.path.open("rb") as stream:
        if _stamp(os.fstat(stream.fileno())) != source.stamp:
            raise ValueError(f"POTCAR changed after preflight: {source.path}")
        data = stream.read()
        if _stamp(os.fstat(stream.fileno())) != source.stamp:
            raise ValueError(f"POTCAR changed during export: {source.path}")
    return data


@dataclass(frozen=True, slots=True)
class PotcarPlan:
    """Bind local inputs now, then read and validate each dataset once on execution."""

    species: tuple[str, ...]
    paths: tuple[Path, ...]
    sources: tuple[_Source, ...]
    labels: tuple[tuple[str, str | None], ...]

    def render(self) -> bytes:
        if not self.labels:
            data = _read(self.sources[0])
            _check_datasets(data, self.species)
            return data
        datasets = {}
        for (symbol, label), source in zip(self.labels, self.sources, strict=True):
            data = _read(source)
            _check_datasets(data, (symbol,), selected=label)
            if symbol in self.species[:-1] and not data.endswith((b"\r", b"\n")):
                raise ValueError(f"Missing newline after End of Dataset in {source.path}")
            datasets[symbol] = data
        return b"".join(datasets[s] for s in self.species)


def assemble_potcar(
    species: Sequence[str],
    *,
    potcar: PotcarInput | None = None,
    potential_dir: _LocalPath | None = None,
    potentials: Mapping[str, str] | None = None,
) -> bytes:
    """Return unmodified local datasets in the order of the POSCAR species line.

    Supply a complete file, one file per element, or a local library containing
    NAME/POTCAR files. Library names default to the exact element symbol.
    Repeated species groups require repeated datasets.
    """
    data, _ = read_potcar_sources(
        species, potcar=potcar, potential_dir=potential_dir, potentials=potentials
    )
    return data


def potcar_files(
    species: Sequence[str],
    *,
    potcar: PotcarInput | None,
    potential_dir: _LocalPath | None,
    potentials: Mapping[str, str] | None,
) -> Path | dict[str, Path]:
    """Resolve selected sources for planning and rendering, without reading their content."""
    elements = tuple(dict.fromkeys(species))
    if potcar is not None:
        if potential_dir is not None or potentials is not None:
            raise ValueError("Specify either potcar or a potential_dir with optional potentials")
        if not isinstance(potcar, Mapping):
            return _path(potcar)
        return {s: _path(potcar[s]) for s in elements if s in potcar}
    if potentials is not None and not isinstance(potentials, Mapping):
        raise TypeError("potentials must map element symbols to potential names")
    if potential_dir is None:
        raise MissingExportData(
            "Supply a local potcar file, element mapping or potential_dir",
            "potential_dir" if potentials is not None else "potcar",
        )
    root = _path(potential_dir)
    directory = resolve_input_path(root)
    if directory.exists() and not directory.is_dir():
        raise ValueError(f"Expected a POTCAR library directory: {root}")
    names = potentials or {}
    for symbol, name in names.items():
        if _element(name) != symbol:
            raise ValueError(f"POTCAR name {name!r} does not match {symbol!r}")
    return {s: root / names.get(s, s) / "POTCAR" for s in elements}


def prepare_potcar(
    species: Sequence[str],
    *,
    potcar: PotcarInput | None,
    potential_dir: _LocalPath | None,
    potentials: Mapping[str, str] | None,
) -> PotcarPlan:
    """Check the species, source selection and file metadata without reading any datasets."""
    if not isinstance(species, Sequence) or isinstance(species, (str, bytes)):
        raise TypeError("Expected an ordered sequence of POSCAR species")
    if not species:
        raise MissingExportData("Missing POSCAR species for POTCAR", "atoms")
    for symbol in species:
        if _element(symbol) != symbol:
            raise ValueError(f"Expected a POSCAR element symbol, got {symbol!r}")
    files = potcar_files(species, potcar=potcar, potential_dir=potential_dir, potentials=potentials)
    if isinstance(files, Path):
        return PotcarPlan(tuple(species), (files,), (_Source.capture(files, "potcar"),), ())
    missing = [s for s in dict.fromkeys(species) if s not in files]
    if missing:
        raise MissingExportData("Missing POTCAR files for " + ", ".join(missing), "potcar")
    field = "potcar" if potcar is not None else "potential_dir"
    names = potentials or {}
    return PotcarPlan(
        tuple(species),
        tuple(files.values()),
        tuple(_Source.capture(path, field) for path in files.values()),
        tuple((symbol, names.get(symbol)) for symbol in files),
    )


def read_potcar_sources(
    species: Sequence[str],
    *,
    potcar: PotcarInput | None,
    potential_dir: _LocalPath | None,
    potentials: Mapping[str, str] | None,
) -> tuple[bytes, tuple[Path, ...]]:
    """Return the validated datasets and the exact files to protect during export."""
    plan = prepare_potcar(
        species, potcar=potcar, potential_dir=potential_dir, potentials=potentials
    )
    return plan.render(), plan.paths
