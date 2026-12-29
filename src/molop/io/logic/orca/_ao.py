"""Labels shared by ORCA's printed and JSON orbital tables."""

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.wavefunction.parsers._common import atomic_number


_ORCA_AO = MolOPPattern(
    content_pattern=r"^\s*(?P<center>\d+)\s*(?P<symbol>[A-Za-z]+)\s+(?P<label>.+)$"
)


def orca_ao(label: str, atoms: list[int]) -> tuple[int, str] | None:
    """Split a native ORCA AO name into center and local function label."""
    match = _ORCA_AO.match(label)
    if not match:
        return None
    center = int(match.group("center"))
    if center >= len(atoms) or atomic_number(match.group("symbol")) != atoms[center]:
        raise ValueError(f"ORCA AO label {label!r} does not match its atom")
    return center, match.group("label").strip()
