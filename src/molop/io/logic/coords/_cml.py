"""CML document boundaries shared by the file and stand-alone frame parsers."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import pairwise
from math import isfinite
from xml.etree import ElementTree as ET
from xml.parsers import expat
from zlib import crc32

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError, ParseError


GENERATED_DRAWING = "MolOP_GENERATED_2D"


def drawing_checksum(atoms: list[ET.Element]) -> str | None:
    """Identify an unchanged generated 2-D drawing, independently of XML IDs."""
    checksum = 0
    for row in atoms:
        if (
            "x2" not in row.attrib
            or "y2" not in row.attrib
            or any(key in row.attrib for key in ("x3", "xyz3", "xy2", "xFract"))
        ):
            return None
        point = f"{row.attrib['x2']} {row.attrib['y2']}\n"
        checksum = crc32(point.encode(), checksum)
    return f"{checksum:08x}"


_CML_OPEN = MolOPPattern(
    content_pattern=r"\A\s*(?:<\?xml\s+[^?]*\?>\s*)?<(?:[\w.-]+:)?(?:cml|molecule)(?=[\s/>]|\Z)",
    content_repeat=0,
)


class _RootFound(Exception):
    """Stop the prefix probe without reading atom tables or requiring a complete XML file."""


def is_cml(text: str) -> bool:
    if not text.lstrip().startswith("<"):
        return False

    def root(name: str, attrs: dict[str, str]) -> None:
        raise _RootFound(name.rsplit(":", 1)[-1])

    parser = expat.ParserCreate()
    parser.StartElementHandler = root
    try:
        for offset in range(0, len(text), 4096):
            parser.Parse(text[offset : offset + 4096], False)
    except _RootFound as match:
        return match.args[0] in {"cml", "molecule"}
    except (expat.ExpatError, UnicodeError):
        pass
    # A truncated root never triggers Expat's start callback. Let the full
    # locator report the XML error instead of falling through to another format.
    return bool(_CML_OPEN.match(text))


def _check_cml_coordinates(attrs: dict[str, str]) -> None:
    # Open Babel can silently replace missing coordinates by zero or read a numeric prefix.
    def check(key: str, value: str) -> None:
        try:
            if value.isascii() and "_" not in value and isfinite(float(value)):
                return
        except ValueError:
            pass
        raise ParseError(f"Invalid or missing CML atom coordinate {key}={value!r}")

    for name, length in (("xy2", 2), ("xyz3", 3)):
        if name in attrs:
            parts = attrs[name].split()
            if len(parts) != length:
                raise ParseError(f"Invalid CML atom coordinate {name}={attrs[name]!r}")
            for value in parts:
                check(name, value)
    for keys in (("x2", "y2"), ("x3", "y3", "z3"), ("xFract", "yFract", "zFract")):
        if any(key in attrs for key in keys):
            for key in keys:
                check(key, attrs.get(key, ""))


@dataclass(frozen=True, slots=True)
class CMLLayout(LocatedSourceSegment):
    """A selected XML subtree plus source boundaries for every molecule."""

    molecule: ET.Element | None
    marvin: bool


def locate_cml(text: str, *, capture: int | None = None) -> CMLLayout:
    """Validate the whole document and index outer molecules in the original character view."""
    parser = expat.ParserCreate()
    starts: list[int] = []
    line = 1
    offset = 0
    depth = 0
    recognized = False
    marvin = in_marvin = False
    builder: ET.TreeBuilder | None = None
    selected: ET.Element | None = None

    def start(name: str, attrs: dict[str, str]) -> None:
        nonlocal recognized, line, offset, depth, builder, marvin, in_marvin
        tag = name.rsplit(":", 1)[-1]
        if not recognized:
            if tag not in {"cml", "molecule"}:
                raise FormatMismatchError("Expected a CML or molecule root element")
            recognized = True
        if tag == "atom":
            _check_cml_coordinates(attrs)
        elif tag == "MChemicalStruct":
            in_marvin = True
        if tag == "molecule" and depth == 0:
            if capture == -1 or capture == len(starts):
                marvin = in_marvin
                builder = ET.TreeBuilder()
            if starts:
                while line < parser.CurrentLineNumber:
                    offset = text.index("\n", offset) + 1
                    line += 1
                starts.append(offset + parser.CurrentColumnNumber)
            else:
                # Keep the XML declaration, namespaces and shared wrapper in the first block.
                starts.append(0)
        if tag == "molecule":
            depth += 1
        if builder is not None:
            builder.start(tag, attrs)

    def data(value: str) -> None:
        if builder is not None:
            builder.data(value)

    def end(name: str) -> None:
        nonlocal depth, selected, builder, in_marvin
        tag = name.rsplit(":", 1)[-1]
        if builder is not None:
            builder.end(tag)
        if tag == "MChemicalStruct":
            in_marvin = False
        if tag == "molecule":
            depth -= 1
            if depth == 0 and builder is not None:
                selected = builder.close()
                builder = None

    parser.StartElementHandler = start
    parser.EndElementHandler = end
    parser.CharacterDataHandler = data
    try:
        parser.Parse(text, True)
    except UnicodeEncodeError:
        # Preserve offsets for surrogateescaped bytes without copying ordinary XML.
        return locate_cml(text.encode("utf-8", "replace").decode("utf-8"), capture=capture)
    except expat.ExpatError as exc:
        raise ParseError(f"Malformed XML document: {exc}") from exc
    finally:
        parser.StartElementHandler = None
        parser.EndElementHandler = None
        parser.CharacterDataHandler = None
    if not starts:
        raise ParseError("No molecule in CML document")
    starts.append(len(text))
    return CMLLayout(
        molecule=selected,
        marvin=marvin,
        segment=LocatedTextBlock(0, len(text)),
        frames=tuple(LocatedTextBlock(a, b) for a, b in pairwise(starts)),
    )


def plugin_text(text: str) -> str:
    """The plugin receives UTF-8 via ReadString, irrespective of the source encoding."""
    if text.startswith("<?xml") and text[5:6].isspace():
        return text.partition("?>")[2]
    return text
