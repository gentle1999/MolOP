"""Index VASP ionic steps, retaining only the XML tables used by the reader."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import pairwise
from xml.etree.ElementTree import Element
from xml.parsers import expat

from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.logic.vasp.common import VASP_PARAMETERS


_SCALARS = VASP_PARAMETERS | {
    "version",
    "program",
    "e_fr_energy",
    "e_wo_entrp",
    "e_0_energy",
    "efermi",
}
_TEXT_FIELDS = {"c", "v", "i", "atoms", "types"}


@dataclass(frozen=True, slots=True)
class VasprunLayout(LocatedSourceSegment):
    header: Element
    steps: tuple[Element | None, ...]


def check_vasprun(text: str) -> None:
    prefix = text[:20000]
    if "<modeling" not in prefix or not any(
        marker in prefix for marker in ("<generator", "<atominfo", "<incar")
    ):
        raise FormatMismatchError("Missing VASP modeling XML header")


def _keep(parent: str, tag: str, name: str, structure_only: bool) -> bool:
    if parent == "modeling":
        return tag in {"generator", "atominfo", "incar", "parameters", "calculation"}
    if parent == "calculation":
        return tag == "structure" or (
            not structure_only
            and (
                tag in {"energy", "dos", "scstep"}
                or (tag == "varray" and name in {"forces", "stress"})
            )
        )
    if parent == "scstep":
        return tag == "energy"
    if parent in {"generator", "incar", "parameters", "separator", "energy", "dos"}:
        return tag == "separator" or (tag == "i" and name in _SCALARS)
    if parent == "atominfo":
        return tag in {"atoms", "types"} or (tag == "array" and name in {"atoms", "atomtypes"})
    if parent in {"structure", "crystal"}:
        return tag == "crystal" or (tag == "varray" and name in {"basis", "positions"})
    return (parent, tag) in {("varray", "v"), ("array", "set"), ("set", "rc"), ("rc", "c")}


def locate_vasprun(text: str, *, last: bool, structure_only: bool) -> VasprunLayout:
    """Walk XML once. Expat columns count characters, even for non-ASCII titles."""
    parser = expat.ParserCreate()
    header = Element("modeling")
    stack: list[Element | None] = []
    steps: list[Element | None] = []
    starts = [0]
    line = 1
    offset = 0

    def start(tag: str, attrs: dict[str, str]) -> None:
        nonlocal line, offset
        if not stack:
            if tag != "modeling":
                raise FormatMismatchError("Expected a VASP modeling XML document")
            stack.append(header)
            return
        parent = stack[-1]
        if parent is not None and parent.tag in _TEXT_FIELDS:
            # Skipping a child here would concatenate the two text fragments
            # on either side, potentially changing a number or element.
            raise ParseError(f"Unexpected nested tag in vasprun.xml {parent.tag}")
        if parent is None or not _keep(parent.tag, tag, attrs.get("name", ""), structure_only):
            stack.append(None)
            return
        if tag == "scstep":
            # Only the last SCF cycle before the ionic total can resolve
            # the smearing correction. Later cycles may describe DFPT.
            if parent.find("energy") is not None:
                stack.append(None)
                return
            if (old := parent.find("scstep")) is not None:
                parent.remove(old)
        element = Element(tag, attrs)
        stack.append(element)
        if tag != "calculation":
            parent.append(element)
            return
        if steps:
            while line < parser.CurrentLineNumber:
                offset = text.index("\n", offset) + 1
                line += 1
            starts.append(offset + parser.CurrentColumnNumber)
            if last:
                steps[-1] = None
        steps.append(element)

    def data(value: str) -> None:
        if stack and (element := stack[-1]) is not None and element.tag in _TEXT_FIELDS:
            element.text = (element.text or "") + value

    def reject_doctype(*args: object) -> None:
        raise ParseError("DOCTYPE is not supported in vasprun.xml")

    parser.StartDoctypeDeclHandler = reject_doctype
    parser.StartElementHandler = start
    parser.EndElementHandler = lambda tag: stack.pop()
    parser.CharacterDataHandler = data
    parser.buffer_text = True
    try:
        parser.Parse(text, True)
    except (expat.ExpatError, UnicodeError) as exc:
        raise ParseError(f"Invalid vasprun.xml: {exc}") from exc
    finally:
        parser.StartElementHandler = None
    if not steps:
        raise ParseError("No ionic calculation in vasprun.xml")
    starts.append(len(text))
    return VasprunLayout(
        segment=LocatedTextBlock(0, len(text)),
        frames=tuple(LocatedTextBlock(a, b) for a, b in pairwise(starts)),
        header=header,
        steps=tuple(steps),
    )
