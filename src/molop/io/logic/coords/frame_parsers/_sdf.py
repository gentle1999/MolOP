"""Validate and decode SD and MOL records, including their optional metadata."""

from __future__ import annotations

from collections import deque
from collections.abc import Iterator
from itertools import chain, islice
from typing import Any

from rdkit import Chem

from molop.io.base_models.DataClasses import Comment, CommentContainer
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.coords.frame_parsers._ctab import checked_ctab
from molop.structure.serialization import read_sdf_graph, restore_mdl_singlets
from molop.structure.topology import coupled_multiplicity


_MOL_END = MolOPPattern(content_pattern=r"(?<=^[ \t]*)M  END[ \t]*\r?$")


def single_mol_record(block: str, *, singlets: set[int] | None = None) -> str:
    """Reject structures after M  END that SDMolSupplier would silently ignore."""
    # Keep the three MOL header lines, even if the title is blank. A small
    # sliding window handles extra blank lines before a record.
    offsets = deque([0], maxlen=5)
    while True:
        newline = block.find("\n", offsets[-1])
        if newline < 0:
            raise FormatMismatchError("Not an SDF/MOL frame: missing M  END.")
        offsets.append(newline + 1)
        if len(offsets) == 5:
            start = offsets[0]
            if (
                block[offsets[-2] : newline].rstrip().endswith(("V2000", "V3000"))
                or block[start : offsets[1]].strip()
            ):
                break
    end = _MOL_END.search(block, offsets[-1])
    if end is None:
        raise FormatMismatchError("Not an SDF/MOL frame: missing M  END.")
    ctab = checked_ctab(block[start : end.end()], singlets=singlets)
    data = block[end.end() :]
    in_data = False
    for line in data.splitlines():
        stripped = line.strip()
        if not stripped:
            in_data = False
        elif stripped == "$$$$":
            if in_data:
                # The record locator already separated this marker. Without
                # an empty line SDMolSupplier appends it to the final value.
                data = data.rstrip().rsplit("\n", 1)[0] + "\n\n"
            break
        elif stripped.startswith(">"):
            in_data = True
        elif not in_data:
            raise FormatMismatchError(
                "Unexpected content after M  END. Missing SDF $$$$ delimiter?"
            )
    return ctab + data


def read_mol_graph(block: str) -> Chem.Mol:
    singlets: set[int] = set()
    graph = read_sdf_graph(single_mol_record(block, singlets=singlets))
    if graph is None or not graph.GetNumAtoms():
        raise FormatMismatchError("Not an SDF/MOL frame: invalid mol block.")
    if singlets:
        try:
            restore_mdl_singlets(graph, singlets)
        except ValueError as exc:
            raise FormatMismatchError(str(exc)) from exc
    return graph


def add_sdf_metadata(payload: dict[str, Any]) -> None:
    """Apply SD-specific title and coupled spin annotations to an extracted graph."""
    mol: Chem.Mol = payload["provided_topology"]
    if coupled := coupled_multiplicity(mol, sum(payload["formal_num_radicals"])):
        payload["multiplicity"] = coupled
    if mol.HasProp("_Name") and (name := mol.GetProp("_Name").strip()):
        payload["comments"] = CommentContainer(
            items=[
                Comment(
                    text=name,
                    kind="title",
                    source_format="sdf",
                    source_line=0,
                )
            ]
        )


def iter_mol_records(lines: Iterator[str]) -> Iterator[str]:
    """Recognize the counts line before buffering a complete record."""
    # SDF is tried before XYZ. Check the counts line before buffering a
    # record, or an unrelated trajectory would be read in its entirety.
    prefix = list(islice(lines, 4))
    while len(prefix) == 4:
        counts = prefix[-1].rstrip()
        if counts.endswith(("V2000", "V3000")):
            break
        # A numeric XYZ element and its x coordinate can look like
        # legacy unstamped atom/bond counts in columns 1-6.
        if (
            not prefix[0].strip().removeprefix("+").isdecimal()
            and len(counts) >= 6
            and counts[:3].strip().isdigit()
            and counts[3:6].strip().isdigit()
        ):
            break
        if prefix[0].strip():
            return
        prefix = prefix[1:] + list(islice(lines, 1))
    else:
        return
    record = []
    for line in chain(prefix, lines):
        record.append(line)
        if line.strip() == "$$$$":
            yield "".join(record)
            record.clear()
    if any(line.strip() for line in record):
        yield "".join(record)
