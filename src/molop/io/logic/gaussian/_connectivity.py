"""Source atom pairs from Gaussian input and formatted checkpoint tables."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Annotated

from pydantic import BaseModel, ConfigDict, Field, StrictFloat, model_validator
from rdkit import Chem
from typing_extensions import Self

from molop.structure.GeometryTransformation import set_conformer_position
from molop.utils.types import Integer, PintArrayNx3, RdMol


_Order = Annotated[StrictFloat, Field(ge=0, allow_inf_nan=False)]
# Gaussian also uses fractional orders for drawing and internal coordinates.
# They do not necessarily denote aromaticity or even a chemical bond.
_TYPES = {1.0: Chem.BondType.SINGLE, 2.0: Chem.BondType.DOUBLE, 3.0: Chem.BondType.TRIPLE}
_NEUTRAL_VALENCE = {1: 1, 6: 4, 7: 3, 8: 2, 9: 1, 14: 4, 17: 1, 35: 1, 53: 1}


class GaussianConnectivity(BaseModel):
    """Explicit center order and zero-based pairs. A missing RBond leaves orders unknown."""

    model_config = ConfigDict(frozen=True, extra="forbid")
    atoms: tuple[Integer, ...]
    bonds: tuple[tuple[Integer, Integer, _Order | None], ...]
    state_observed: bool = Field(
        default=True,
        description="Both total charge and multiplicity were recorded with the table",
        exclude_if=lambda observed: observed,
    )

    @model_validator(mode="after")
    def _validate_pairs(self) -> Self:
        if not self.atoms or any(not 0 <= number <= 118 for number in self.atoms):
            raise ValueError("Invalid Gaussian connectivity centers")
        seen: set[tuple[int, int]] = set()
        for left, right, _ in self.bonds:
            if not 0 <= left < right < len(self.atoms):
                raise ValueError("Invalid Gaussian connectivity atom pair")
            if (left, right) in seen:
                raise ValueError("Duplicate Gaussian connectivity atom pair")
            seen.add((left, right))
        return self

    def check_atoms(self, atoms: Sequence[int]) -> None:
        if len(atoms) != len(self.atoms) or any(
            a != b for a, b in zip(atoms, self.atoms, strict=True)
        ):
            raise ValueError("Gaussian connectivity must match the rendered atoms in order")

    def gjf_lines(self) -> str:
        """Write each pair once, including empty rows for unbonded centers."""
        rows = [[str(i + 1)] for i in range(len(self.atoms))]
        for i, j, order in self.bonds:
            if order is None:
                raise ValueError("Gaussian connectivity requires an order for every bond")
            rows[i].extend((str(j + 1), str(order)))
        return "\n".join(" ".join(row) for row in rows)

    def topology(
        self, coords: PintArrayNx3, charge: int | None, multiplicity: int | None
    ) -> RdMol | None:
        """Only expose a complete molecular graph when no hydrogen or site state is missing."""
        if not self.state_observed:
            return None
        # A single H center has no ambiguity about where its electrons reside.
        hydrogen = self.atoms == (1,) and (charge, multiplicity) in ((-1, 1), (0, 2), (1, 1))
        if not hydrogen:
            if charge != 0 or multiplicity != 1:
                return None
            valence = [0] * len(self.atoms)
            for left, right, order in self.bonds:
                if order is None or order not in _TYPES:
                    return None
                valence[left] += int(order)
                valence[right] += int(order)
            if any(
                count != _NEUTRAL_VALENCE.get(atom)
                for atom, count in zip(self.atoms, valence, strict=True)
            ):
                return None

        mol = Chem.RWMol()
        for number in self.atoms:
            atom = Chem.Atom(number)
            atom.SetNoImplicit(True)
            if hydrogen and charge is not None:
                atom.SetFormalCharge(charge)
                atom.SetNumRadicalElectrons(int(multiplicity == 2))
            mol.AddAtom(atom)
        for left, right, order in self.bonds:
            assert order is not None
            mol.AddBond(left, right, _TYPES[order])
        # Preserve the actual orders (including an explicit Kekulé pattern).
        # No aromaticity, distances, or 3-D stereochemical assignment is needed.
        mol.UpdatePropertyCache(strict=True)
        Chem.GetSymmSSSR(mol)
        set_conformer_position(mol, coords.m_as("angstrom"))
        return mol.GetMol()


class GaussianConnectivityFields:
    gaussian_connectivity: GaussianConnectivity | None = Field(
        default=None,
        description="Source connectivity in zero-based atom order, separate from a chemical graph",
        exclude_if=lambda table: table is None,
    )
