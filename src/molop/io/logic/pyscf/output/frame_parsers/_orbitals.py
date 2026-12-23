"""The analyze() tables, including separate symmetry-adapted spin channels."""

from dataclasses import dataclass, field
from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.wavefunction import OrbitalSpin
from molop.io.base_models.DataClasses import MolecularOrbitals, QMModelChemistry, Wavefunction
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qm.numeric import NUMBER, number
from molop.io.logic.qm.sections import QMSections
from molop.io.logic.wavefunction.parsers._tables import OrbitalBlocks, numeric_tail
from molop.unit import atom_ureg


_LEVEL = MolOPPattern(
    content_pattern=rf"^(?:(?P<spin>alpha|beta) +)?MO +#(?P<i>\d+) +"
    rf"(?:\((?P<sym>\S+) +#\d+ *\),? +)?energy= *(?P<energy>{NUMBER})"
    rf"(?: +\| *(?P<second>{NUMBER})(?: +\| *(?P<third>{NUMBER}))?)?"
    rf" +occ= *(?P<occ>{NUMBER})(?: +\| *(?P<beta>{NUMBER}))? *$",
    content_repeat=0,
)
_REMOVED = MolOPPattern(
    content_pattern=r"^WARN: (?P<count>\d+) small eigenvectors? of overlap matrix removed"
)
_COLUMN = MolOPPattern(content_pattern=r"#(?P<i>\d+)(?:\([^)]+\))?", content_repeat=0)


@dataclass
class _Levels:
    start: int
    energies: list[float] = field(default_factory=list)
    occupations: list[float] = field(default_factory=list)
    symmetries: list[str | None] = field(default_factory=list)

    def add(self, index: int, energy: str, occupation: str, symmetry: str | None) -> bool:
        value, occ = number(energy), number(occupation)
        if index != self.start + len(self.energies) or not isfinite(value) or not 0 <= occ <= 2:
            return False
        self.energies.append(value)
        self.occupations.append(occ)
        self.symmetries.append(symmetry)
        return True


def _coefficients(
    sections: QMSections,
    atoms: list[int],
    nao: int,
    alpha: _Levels,
    beta: _Levels | None,
) -> Wavefunction | None:
    # dump_mat.dump_rec prints one header per group of columns. Each group
    # must span the entire AO axis, with the same labels in the same order.
    spans = sections.spans.get("coefficients", [])
    channels: list[tuple[OrbitalSpin, _Levels]] = (
        [("alpha", alpha), ("beta", beta)] if beta else [("alpha_beta", alpha)]
    )
    if len(spans) < len(channels) or not atoms:
        return None
    blocks = OrbitalBlocks()
    for (start, stop), (spin, levels) in zip(spans[-len(channels) :], channels, strict=True):
        lines = iter(sections.text[start:stop].splitlines())
        title = next(lines)
        if spin != "alpha_beta" and spin not in title:
            return None
        prefix = "meta-Lowdin " if "meta-Lowdin" in title else ""
        cursor = 0
        while cursor < len(levels.energies):
            header = next(lines, "")
            indices = [int(m["i"]) for m in _COLUMN.find_iter(header) or ()]
            end = cursor + len(indices)
            if (
                not indices
                or end > len(levels.energies)
                or indices != list(range(levels.start + cursor, levels.start + end))
            ):
                return None
            centers, labels, rows = [], [], []
            for _ in range(nao):
                label, row = numeric_tail(next(lines, ""), len(indices), 10)
                center, atom, ao = label.split(maxsplit=2)
                if not center.isdecimal() or int(center) >= len(atoms):
                    return None
                centers.append(int(center))
                labels.append(f"{prefix}{atom} {ao}")
                rows.append(row)
            blocks.add(
                indices,
                spin,
                levels.energies[cursor:end],
                levels.occupations[cursor:end],
                centers,
                labels,
                rows,
                levels.symmetries[cursor:end],
            )
            cursor = end
    # The table can refer to orthogonalized AOs. A radial basis is supplied
    # only by a complete, checked sidecar together with its own coefficients.
    return blocks.wavefunction("pyscfout", atoms, None, {}, None)


def orbitals(
    sections: QMSections, model: QMModelChemistry, nao: int | None, atoms: list[int]
) -> dict[str, Any]:
    if model.spin_treatment == "G":
        return {}  # Generalized spinors cannot be represented as spatial MOs.
    alpha = beta = None
    for match in _LEVEL.find_iter(sections.last_block("levels")) or ():
        index, spin = int(match["i"]), match["spin"]
        if alpha is None:
            if index not in (0, 1) or spin == "beta":
                return {}
            alpha = _Levels(index)
            if spin or match["beta"]:
                beta = _Levels(index)
        if spin != "beta" and not alpha.add(index, match["energy"], match["occ"], match["sym"]):
            return {}
        # ROHF prints the spatial eigenvalue followed by two diagonal
        # Fock elements. Only a paired occupation column identifies UHF.
        if (spin == "beta" or match["beta"]) and (
            beta is None
            or not beta.add(
                index,
                match["second"] or match["energy"],
                match["beta"] or match["occ"],
                match["sym"],
            )
        ):
            return {}
    nmo = nao
    if (
        nmo
        and "overlap matrix removed" in sections.text
        and (removed := _REMOVED.search(sections.text))
    ):
        nmo -= int(removed["count"])
    if not alpha or (nmo is not None and len(alpha.energies) != nmo):
        return {}
    values = np.asarray(alpha.energies) * atom_ureg.hartree
    if beta:
        if (
            len(beta.energies) != len(alpha.energies)
            or max(alpha.occupations + beta.occupations) > 1
        ):
            return {}
        levels = MolecularOrbitals(
            orbital_basis="spin_resolved",
            alpha_energies=values,
            beta_energies=np.asarray(beta.energies) * atom_ureg.hartree,
            alpha_occupancies=[*alpha.occupations],
            beta_occupancies=[*beta.occupations],
            alpha_symmetries=alpha.symmetries,
            beta_symmetries=beta.symmetries,
        )
    else:
        levels = MolecularOrbitals.from_spatial_orbitals(
            values,
            alpha.occupations,
            closed_shell=model.spin_treatment == "R",
            high_spin=model.spin_treatment == "RO",
            symmetries=alpha.symmetries,
        )
    fields: dict[str, Any] = {"molecular_orbitals": levels}
    if nao and "coefficients" in sections.spans:
        try:
            wf = _coefficients(sections, atoms, nao, alpha, beta)
        except ValueError:
            # Truncation or a custom dump_mat layout leaves the level table intact.
            return fields
        if wf is not None:
            fields["wavefunction"] = wf
            if not beta:
                levels.coefficients = list(wf.coefficients)
    return fields
