from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any


def _payload_mapping(value: Any) -> dict[str, Any]:
    if isinstance(value, Mapping):
        return {key: item for key, item in value.items() if item is not None}
    if hasattr(value, "model_dump"):
        return value.model_dump(
            round_trip=True,
            exclude_unset=True,
            exclude_none=True,
            exclude_computed_fields=True,
        )
    return {}


def _has_payload_value(value: Any) -> bool:
    if value is None:
        return False
    if isinstance(value, str):
        return bool(value.strip())
    try:
        return len(value) > 0  # type: ignore[arg-type]
    except Exception:
        return True


def _merge_payload(
    existing: Any,
    incoming: Mapping[str, Any],
    *,
    overwrite: bool = False,
) -> dict[str, Any]:
    merged = _payload_mapping(existing)
    for key, value in incoming.items():
        if value is None:
            continue
        if overwrite or not _has_payload_value(merged.get(key)):
            merged[key] = value
    return merged


@dataclass(slots=True, init=False)
class TextParseContext:
    """Scan the original text by position, retaining the remaining-content API."""

    source: str
    cursor: int

    def __init__(self, content: str) -> None:
        self.source = content
        self.cursor = 0

    @property
    def content(self) -> str:
        return self.source[self.cursor :]

    @content.setter
    def content(self, text: str) -> None:
        self.source = text
        self.cursor = 0

    def readline(self) -> str:
        """Read one row without copying the rest of the source."""
        start = self.cursor
        end = self.source.find("\n", start)
        if end < 0:
            self.cursor = len(self.source)
            return self.source[start:].rstrip("\r")
        self.cursor = end + 1
        return self.source[start:end].rstrip("\r")

    def split(self, pattern: Any) -> str:
        if hasattr(pattern, "split_content_from"):
            focus_content, self.cursor = pattern.split_content_from(self.source, self.cursor)
        else:
            focus_content, self.content = pattern.split_content(self.content)
        return focus_content


@dataclass(slots=True)
class ModelParseResult:
    """Model-ready parse fields before Pydantic validation."""

    fields: dict[str, Any] = field(default_factory=dict)

    def set(self, key: str, value: Any) -> None:
        self.fields[key] = value

    def update(self, values: Mapping[str, Any]) -> None:
        self.fields.update(values)

    def set_missing_from(self, values: Mapping[str, Any]) -> None:
        for key, value in values.items():
            if not _has_payload_value(self.fields.get(key)):
                self.fields[key] = value

    def merge_payload_field(
        self,
        key: str,
        incoming: Mapping[str, Any],
        *,
        overwrite: bool = False,
    ) -> None:
        if key in self.fields:
            self.fields[key] = _merge_payload(self.fields[key], incoming, overwrite=overwrite)
        else:
            self.fields[key] = _payload_mapping(incoming)

    def has_value(self, key: str) -> bool:
        return _has_payload_value(self.fields.get(key))

    def model_data(self) -> dict[str, Any]:
        return dict(self.fields)
