"""Iterate over large raw control files without building split-line tables."""

from collections.abc import Iterator

from molop.io.base_models.SearchPattern import MolOPPattern


_NEWLINE = MolOPPattern(content_pattern=r"\r\n?|\n", content_repeat=0)


def control_lines(text: str, name: str) -> Iterator[str]:
    if any(char in text for char in "\0\v\f\x1c\x1d\x1e\x85\u2028\u2029"):
        raise ValueError(f"Invalid control character in {name}")
    start = 0
    for match in _NEWLINE.find_iter(text) or ():
        yield text[start : match.start()]
        start = match.end()
    if start < len(text):
        yield text[start:]
