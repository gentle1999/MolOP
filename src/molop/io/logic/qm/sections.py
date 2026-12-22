"""Frame-local table indexing shared by text-based QM readers."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field
from typing import ClassVar

from molop.io.base_models.SearchPattern import MolOPMatch, MolOPPattern


@dataclass
class QMSections:
    """Frame-local spans. A new header closes the active block, including truncated tables."""

    header: ClassVar[MolOPPattern]
    text: str
    spans: dict[str, list[tuple[int, int]]] = field(default_factory=dict, init=False)

    def locate(self) -> None:
        active = None
        cursor = 0
        for header in self.header.find_iter(self.text) or ():
            if active is not None and active != "boundary":
                self.spans.setdefault(active, []).append((cursor, header.start()))
            active, cursor = header.lastgroup, header.start()
        if active is not None and active != "boundary":
            self.spans.setdefault(active, []).append((cursor, len(self.text)))

    def blocks(self, name: str) -> Iterator[str]:
        for start, end in self.spans.get(name, ()):
            yield self.text[start:end]

    def last_block(self, name: str) -> str:
        if name not in self.spans:
            return ""
        start, end = self.spans[name][-1]
        return self.text[start:end]

    def tables(self, name: str) -> Iterator[list[str]]:
        for block in self.blocks(name):
            yield [line.strip() for line in block.splitlines()]

    def last_table(self, name: str) -> list[str]:
        return [line.strip() for line in self.last_block(name).splitlines()]

    def matches(self, name: str, pattern: MolOPPattern) -> Iterator[MolOPMatch]:
        for start, _ in self.spans.get(name, ()):
            if match := pattern.match(self.text, start):
                yield match
