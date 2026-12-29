from __future__ import annotations

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.coords._smiles import checked_smiles_token
from molop.io.logic.coords.frame_parsers._xyz_patterns import xyz_patterns
from molop.structure.utils import read_smiles_graph


_SDF_END = MolOPPattern(content_pattern=r"(?<=^[^\S\n]*)\${4}[^\S\n]*(?:\n|$)", content_repeat=0)
_SMILES_RECORD = MolOPPattern(content_pattern=r"^[^\S\n]*+[^\s#][^\n]*(?:\n|$)", content_repeat=0)


def locate_xyz_frames(file_content: str) -> tuple[LocatedTextBlock, ...]:
    """Read each count and jump over the comment and its declared atom rows."""
    cursor = 0
    size = len(file_content)
    find = file_content.find
    frames: list[LocatedTextBlock] = []
    while cursor < size:
        start = cursor
        cursor = find("\n", start) + 1 or size
        header = file_content[start:cursor].strip()
        try:
            num_atoms = int(header)
        except ValueError:
            if frames and xyz_patterns.ATOMS.match(file_content, start):
                raise FormatMismatchError("Not an XYZ file: more atoms than declared.") from None
            if header:
                # Sidecar readers use this locator directly, without the
                # file parser's separate source coverage check.
                raise FormatMismatchError("Unexpected content outside an XYZ frame.") from None
            continue
        if num_atoms <= 0 or not header.removeprefix("+").isdecimal():
            raise FormatMismatchError("Not an XYZ file: atom count must be positive.")
        # Only the final atom may lack a terminating newline. Skip the
        # comment and the first N - 1 rows without retaining line offsets.
        for _ in range(num_atoms):
            cursor = find("\n", cursor) + 1
            if not cursor:
                raise FormatMismatchError("Not an XYZ file: incomplete frame.")
        if cursor == size:
            raise FormatMismatchError("Not an XYZ file: incomplete frame.")
        cursor = find("\n", cursor) + 1 or size
        frames.append(LocatedTextBlock(start, cursor))
    if not frames:
        raise FormatMismatchError("Not an XYZ file: no atom-count header found.")
    return tuple(frames)


def locate_sdf_frames(file_content: str) -> tuple[LocatedTextBlock, ...]:
    """Keep delimiters with their records, including a possible final MOL block."""
    frames: list[LocatedTextBlock] = []
    start = 0
    for marker in _SDF_END.find_iter(file_content) or ():
        frames.append(LocatedTextBlock(start, marker.end()))
        start = marker.end()
    if start < len(file_content) and file_content[start:].strip():
        frames.append(LocatedTextBlock(start, len(file_content)))
    if not frames:
        raise FormatMismatchError("Not an SDF/MOL file: no non-empty record found.")
    return tuple(frames)


def locate_smi_frames(file_content: str) -> tuple[LocatedTextBlock, ...]:
    """Skip blanks and leading '#' comments while retaining triple bonds and [#n]."""
    frames: list[LocatedTextBlock] = []
    previous = 0
    for record in _SMILES_RECORD.find_iter(file_content) or ():
        start = record.start()
        # Source evidence covers all nonblank input. Keep comment lines
        # with the record they precede, without creating phantom frames.
        if file_content.find("#", previous, start) != -1:
            start = previous
        previous = record.end()
        frames.append(LocatedTextBlock(start, previous))
    if not frames:
        raise FormatMismatchError("Not a SMILES file: empty file.")
    if file_content.find("#", previous) != -1:
        frames[-1] = LocatedTextBlock(frames[-1].start_char, len(file_content))
    if len(frames) > 1:
        # An ORCA terminator "*" and an XYZ element can both be valid
        # SMILES. Check the first record even in last-frame mode.
        token = checked_smiles_token(frames[0].text(file_content))
        if (
            not (token[0].isalpha() or token[0] in "[*")
            or read_smiles_graph(token, sanitize=False) is None
        ):
            raise FormatMismatchError("Not a SMILES file: invalid first record.")
    return tuple(frames)


__all__ = [
    "locate_sdf_frames",
    "locate_smi_frames",
    "locate_xyz_frames",
]
