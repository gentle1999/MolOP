"""Legacy XYZ block exchange with graph reconstruction and graph-only codecs."""

from collections.abc import Iterable, Sequence

from molop.io.codec_exceptions import ConversionError
from molop.structure.serialization import xyz_block
from molop.utils.types import PintArrayNx3


def graph_upgrade_xyz(value: object) -> str:
    """Accept the raw block and legacy block provider used by graph-only codecs."""
    if isinstance(value, str):
        return value
    getter = getattr(value, "to_XYZ_block", None)
    if not callable(getter):
        raise ConversionError("No coordinate data available for graph upgrade.")
    block = getter()
    if not isinstance(block, str):
        raise ConversionError("XYZ block must be a string for graph upgrade.")
    return block


def render_molecule_xyz(atom_symbols: Sequence[str], coords: PintArrayNx3) -> str:
    """Keep the blank comment and fixed precision expected by the topology backend."""
    if len(coords) != len(atom_symbols):
        raise ValueError("XYZ requires coordinates for every atom")
    return xyz_block(atom_symbols, coords.m_as("angstrom"))


def render_internal_xyz(symbols: Sequence[str], coords: Iterable[Sequence[float]]) -> str:
    """Preserve the six-decimal XYZ representation of converted internal coordinates."""
    return f"{len(symbols)}\n\n" + "\n".join(
        f"{symbol} {x:.6f} {y:.6f} {z:.6f}"
        for symbol, (x, y, z) in zip(symbols, coords, strict=True)
    )
