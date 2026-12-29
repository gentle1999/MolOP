"""TD-SCF driver results, optional analyze() tables and neutral EOM-CCSD roots."""

from math import isfinite
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import (
    ElectronicConfiguration,
    ElectronicState,
    ElectronicStates,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.pyscf.output._shared import EXCITATION_HEADER, TD_DRIVER
from molop.io.logic.qm.numeric import NUMBER, number
from molop.io.logic.qm.sections import QMSections
from molop.unit import atom_ureg


_ARRAY = MolOPPattern(
    content_pattern=rf"^{EXCITATION_HEADER} *\n\[\s*(?P<values>{NUMBER}(?:\s+{NUMBER})*+)\s*\]"
)
_FAILED = MolOPPattern(content_pattern=r"^TD-SCF states \[(?P<ids>[\d, ]+)\] not converged\.")
_DETAIL = MolOPPattern(
    content_pattern=rf"^Excited State +(?P<root>\d+): +(?:(?P<sym>\S+) +)?"
    rf"(?P<energy>{NUMBER}) +eV +(?P<nm>{NUMBER}|inf) +nm +f= *(?P<f>{NUMBER}) *$"
    rf"|^ +(?P<left>\d+)(?P<spin>[ab]?) +-> +(?P<right>\d+)(?P=spin) +(?P<x>{NUMBER}) *$"
    r"|^(?P<invalid>Excited State\b)",
    content_repeat=0,
)
_DIPOLE = MolOPPattern(
    content_pattern=rf"^ *(?P<root>\d+) +(?P<x>{NUMBER}) +(?P<y>{NUMBER}) +(?P<z>{NUMBER}) +"
    rf"{NUMBER} +{NUMBER} *$",
    content_repeat=0,
)
_EOM = MolOPPattern(
    content_pattern=rf"^EOM-CCSD root +(?P<root>\d+) E = *(?P<energy>{NUMBER}) +qpwt = *(?P<weight>{NUMBER})"
    r" +conv = (?P<conv>True|False)",
    content_repeat=0,
)


def _analyze(text: str, roots: dict[int, dict[str, Any]], mo_base: int) -> None:
    body, _, dipoles = text.partition("** Transition electric dipole moments (AU) **")
    current = None
    for row in _DETAIL.find_iter(body) or ():
        if row["invalid"]:
            # Even a damaged heading ends the preceding list of amplitudes.
            current = None
        elif row["root"]:
            root = int(row["root"])
            value, strength = number(row["energy"]), number(row["f"])
            if not isfinite(value) or not isfinite(strength):
                current = None
                continue
            current = roots.setdefault(root, {"excitation_energy": value * atom_ureg.eV})
            current.update(irrep=row["sym"], oscillator_strength=strength)
            if isfinite(wavelength := number(row["nm"])):
                current.setdefault("properties", {})["wavelength_nm"] = wavelength
        elif current is not None and isfinite(x := number(row["x"])):
            left, right = int(row["left"]), int(row["right"])
            spin = row["spin"]
            current.setdefault("configurations", []).append(
                ElectronicConfiguration(
                    raw=row.group(),
                    label=f"{left}{spin} -> {right}{spin}",
                    coefficient=x,
                    amplitude_type="X",
                    spin_channel="alpha" if spin == "a" else "beta" if spin == "b" else None,
                    orbital_indices=[left - mo_base, right - mo_base]
                    if min(left, right) >= mo_base
                    else [],
                )
            )
    # The velocity and magnetic tables use the same row numbers.
    for moment in _DIPOLE.find_iter(dipoles.partition("\n**")[0]) or ():
        root = int(moment["root"])
        vector = np.asarray([number(moment[axis]) for axis in "xyz"])
        if root in roots and np.isfinite(vector).all():
            roots[root]["transition_dipole"] = vector * atom_ureg.elementary_charge * atom_ureg.bohr


def _td(header: str, block: str, mo_base: int) -> list[ElectronicState]:
    driver = TD_DRIVER.match(header)
    method = driver["method"] if driver else None
    if method and method.endswith("TDDFT"):
        method = "TDDFT"
    spin = driver["spin"] if driver else None
    if "** Singlet excitation" in block:
        spin = "singlet"
    elif "** Triplet excitation" in block:
        spin = "triplet"
    multiplicity = {"singlet": 1, "triplet": 3}.get(spin) if spin else None
    roots: dict[int, dict[str, Any]] = {}
    if values := _ARRAY.match(block):
        # The compact array is printed even without analyze(), usually with
        # more precision than the rows containing oscillator strengths.
        for root, token in enumerate(values["values"].split(), 1):
            if isfinite(value := number(token)):
                roots[root] = {"excitation_energy": value * atom_ureg.eV}
    _analyze(block, roots, mo_base)
    if failed := _FAILED.search(header):
        # TDBase._finalize prints zero-based array offsets in this warning.
        indices = {int(i) for i in failed["ids"].replace(",", " ").split()}
        for root, data in roots.items():
            data.setdefault("properties", {})["converged"] = root - 1 not in indices
    return [
        ElectronicState(
            root=root,
            label=f"Excited State {root}",
            is_ground_state=False,
            method=method,
            multiplicity=multiplicity,
            source="PySCF TD-SCF",
            **values,
        )
        for root, values in sorted(roots.items())
    ]


def _eom(block: str) -> list[ElectronicState]:
    title = block.partition("\n")[0]
    mult = 1 if "EOMEESinglet" in title else 3 if "EOMEETriplet" in title else None
    states = []
    for row in _EOM.find_iter(block) or ():
        energy, weight = number(row["energy"]), number(row["weight"])
        if isfinite(energy) and isfinite(weight):
            states.append(
                ElectronicState(
                    root=int(row["root"]),
                    label=f"EOM-CCSD root {row['root']}",
                    method="EOM-CCSD",
                    multiplicity=mult,
                    source="PySCF EOM-EE",
                    is_ground_state=False,
                    excitation_energy=energy * atom_ureg.hartree,
                    properties={"converged": row["conv"] == "True", "qpwt": weight},
                )
            )
    return states


def excited(sections: QMSections) -> dict[str, Any]:
    states = []
    mo_base = 0 if "MO #0 " in sections.last_block("levels") else 1
    start = 0
    for begin, end, key in sorted(
        (i, j, label)
        for label in ("td", "excitation", "eom")
        for i, j in sections.spans.get(label, [])
    ):
        if key == "td":
            start = begin
            continue
        block = sections.text[begin:end]
        if key == "excitation":
            states.extend(_td(sections.text[start:begin], block, mo_base))
        else:
            states.extend(_eom(block))
        start = end
    for index, state in enumerate(states):
        state.state_index = index
    return {"electronic_states": ElectronicStates(states=states)} if states else {}
