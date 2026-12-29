"""Validate SMILES records and generate coordinates only for a displayed frame."""

from collections.abc import Iterator

from rdkit import Chem

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import FormatMismatchError
from molop.structure.utils import read_smiles_graph


_SMILES_WIDE_INTEGER = MolOPPattern(
    content_pattern=r"(?P<prefix>\[|#|[+-]|H)(?P<number>\d{3,})(?=[^\[\]]*\])",
    content_repeat=0,
)
_SMILES_INTEGER_LIMIT = {"[": 65535, "#": 118, "+": 127, "-": 128, "H": 255}


def checked_smiles_token(block: str) -> str:
    if block.lstrip().startswith("#"):
        # The locator includes adjacent comment lines in the source span.
        block = next(iter_smiles_records(iter(block.splitlines())), "")
    tokens = block.split(maxsplit=1)
    if not tokens:
        raise FormatMismatchError("Not a SMILES frame: empty SMILES token.")
    token = tokens[0]
    # RDKit narrows bracket atom fields to fixed-width integers. For
    # example, [#257] becomes hydrogen and [Fe+256] becomes neutral iron.
    for match in _SMILES_WIDE_INTEGER.find_iter(token) or ():
        limit = _SMILES_INTEGER_LIMIT[match.group("prefix")]
        value = match.group("number")
        if len(value) > 5 or int(value) > limit:
            raise FormatMismatchError("Not a SMILES frame: atom field exceeds its range.")
    return token


def checked_smiles_graph(block: str) -> Chem.Mol:
    molecule = read_smiles_graph(checked_smiles_token(block))
    if molecule is None:
        raise FormatMismatchError("Not a SMILES frame: invalid SMILES token.")
    # RDKit's valence heuristic can assign nine radicals to [Li+2]. For an
    # isolated atom with zero or one electron the count is unambiguous.
    for atom in molecule.GetAtoms():
        if not atom.GetAtomicNum():
            continue
        electrons = atom.GetAtomicNum() - atom.GetFormalCharge()
        if 0 <= electrons <= 1 and not atom.GetTotalDegree():
            atom.SetNumRadicalElectrons(electrons)
        elif atom.GetNumRadicalElectrons() > electrons:
            raise FormatMismatchError("SMILES radical count exceeds the available electrons.")
    return molecule


def depicted_smiles_graph(block: str) -> Chem.Mol:
    """Give SMILES frames a deterministic depiction without changing the graph reader."""
    from rdkit.Chem.rdDepictor import Compute2DCoords

    graph = checked_smiles_graph(block)
    Compute2DCoords(graph)
    return graph


def iter_smiles_records(lines: Iterator[str]) -> Iterator[str]:
    """Skip blank lines and comments in a streaming SMILES table."""
    for raw in lines:
        line = raw.strip()
        if line and not line.startswith("#"):
            yield line
