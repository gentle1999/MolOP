"""Atom-aligned Mulliken analyses and molecular dipoles."""

from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import (
    AtomicPopulationSeries,
    ChargeSpinPopulations,
    Polarizability,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.pyscf.output.frame_parsers._geometry import atom_number
from molop.io.logic.qm.numeric import NUMBER, number
from molop.io.logic.qm.sections import QMSections
from molop.unit import atom_ureg


_ATOM = MolOPPattern(
    content_pattern=rf"^(?:charge|spin density) of +(?P<i>\d+) *(?P<atom>[^\s=]+) += +(?P<value>{NUMBER})"
    rf"(?: +\( *(?P<alpha>{NUMBER}) +(?P<beta>{NUMBER}) *\))? *$",
    content_repeat=0,
)
_DIPOLE = MolOPPattern(
    content_pattern=rf"^Dipole moment\(X, Y, Z, (?P<unit>Debye|A\.U\.)\): *"
    rf"(?P<x>{NUMBER}), *(?P<y>{NUMBER}), *(?P<z>{NUMBER}) *$"
)


def _populations(sections: QMSections, atoms: list[int]) -> dict[str, AtomicPopulationSeries]:
    series: dict[str, AtomicPopulationSeries] = {}
    if not atoms:
        return series
    # mulliken_meta() calls the ordinary Mulliken printer after transforming
    # the density. Its extra header applies only to the immediately following table.
    meta = {end for _, end in sections.spans.get("meta", [])}
    for table in ("charges", "spins"):
        for start, end in sections.spans.get(table, []):
            block = sections.text[start:end]
            rows = list(_ATOM.find_iter(block) or ())
            if len(rows) != len(atoms) or any(
                int(row["i"]) != i or atom_number(row["atom"]) != atoms[i]
                for i, row in enumerate(rows)
            ):
                continue
            scheme = "meta_lowdin" if start in meta else "mulliken"
            label = block.partition("\n")[0].strip()
            values = [number(row["value"]) for row in rows]
            if not np.isfinite(values).all():
                continue
            series[f"{scheme}_{table}"] = AtomicPopulationSeries(
                scheme=scheme,
                values=values,
                source_label=label,
                quantity="charge" if table == "charges" else "spin_density",
                spin_channel="total" if table == "spins" else None,
            )
            if all(row["alpha"] for row in rows):
                for channel in ("alpha", "beta"):
                    counts = [number(row[channel]) for row in rows]
                    if np.isfinite(counts).all():
                        series[f"{scheme}_{channel}_electrons"] = AtomicPopulationSeries(
                            scheme=scheme,
                            values=counts,
                            source_label=label,
                            quantity="electron_population",
                            spin_channel=channel,
                        )
    return series


def properties(sections: QMSections, atoms: list[int]) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    if populations := _populations(sections, atoms):
        fields["charge_spin_populations"] = ChargeSpinPopulations(populations=populations)
    for dipole in sections.matches("moment", _DIPOLE):
        values = np.array([number(dipole[axis]) for axis in "xyz"])
        if np.isfinite(values).all():
            unit = (
                atom_ureg.debye
                if dipole["unit"] == "Debye"
                else atom_ureg.elementary_charge * atom_ureg.bohr
            )
            fields["polarizability"] = Polarizability.model_validate({"dipole": values * unit})
    return fields
