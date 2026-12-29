"""Read converged TDSCF and EOM roots and their printed configurations."""

from __future__ import annotations

from math import isfinite

from molop.io.base_models.DataClasses import (
    ElectronicConfiguration,
    ElectronicState,
    ElectronicStates,
    MolecularOrbitals,
    QMModelChemistry,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.psi4.output._shared import EOM_STATE_ROW, LINE
from molop.io.logic.qm.numeric import NUMBER, number
from molop.io.logic.qm.sections import QMSections
from molop.unit import atom_ureg


_ROOT = MolOPPattern(
    content_pattern=LINE + r"(?P<root>\d+) +(?P<symmetry>\S+->(?P<irrep>\S+) +"
    r"\((?P<mult>[13]) +(?P<transition>\S+)\)) +"
    rf"{NUMBER} +(?P<ev>{NUMBER}) +(?P<total>{NUMBER}) +"
    rf"(?P<fl>{NUMBER}) +(?P<fv>{NUMBER}) +(?P<rl>{NUMBER}) +(?P<rv>{NUMBER}) *$",
    content_repeat=0,
)
_DETAIL = MolOPPattern(
    content_pattern=LINE + r"Excited State\b(?: +(?P<root>\d+) +\()?", content_repeat=0
)
_AMPLITUDE = MolOPPattern(
    content_pattern=LINE + r"(?P<left>\d+[^\s]+) +(?:\((?P<spin>[ab])\) +)?"
    r"(?P<arrow>->|<-) *(?P<right>\d+[^\s]+) +(?:\([ab]\) +)?"
    rf"(?P<coefficient>{NUMBER}) +\( *(?P<percent>{NUMBER})%\)",
    content_repeat=0,
)


def _indices(symmetries: list[str | None]) -> dict[str, int]:
    """Psi4 numbers orbitals separately in each irrep."""
    counts: dict[str, int] = {}
    indices = {}
    for i, symbol in enumerate(symmetries):
        if symbol is not None:
            key = symbol.lower()
            counts[key] = counts.get(key, 0) + 1
            indices[f"{counts[key]}{key}"] = i
    return indices


_EOM = MolOPPattern(
    content_pattern=LINE + rf"(?:{EOM_STATE_ROW}"
    r"|R(?P<channel>IA|ia|IJAB|ijab|IjAb) +\(libdpd indices\)[^\n]*"
    rf"|[\d >]+: +(?P<left>\S+(?: +\S+)?) +> +(?P<right>\S+(?: +\S+)?) +: +(?P<coeff>{NUMBER})"
    r"|(?P<invalid>EOM State\b[^\n]*))[ \t]*$",
    content_repeat=0,
)


def _eom_states(
    sections: QMSections, model: QMModelChemistry, orbitals: MolecularOrbitals | None
) -> ElectronicStates | None:
    """One summary per irrep. Only the cscf column uses the printed MO numbering."""
    alpha = _indices(orbitals.alpha_symmetries) if orbitals is not None else {}
    beta = _indices(orbitals.beta_symmetries) if orbitals is not None else {}
    states = []
    for block in sections.blocks("eom"):
        irrep = block.partition("\n")[0].split()[-1]
        state = None
        channel = ""
        for entry in _EOM.find_iter(block) or ():
            if entry["invalid"]:
                state = None
                channel = ""
            elif entry["root"]:
                total, excitation = number(entry["total"]), number(entry["excitation"])
                state = None
                channel = ""
                if not (isfinite(total) and isfinite(excitation)):
                    continue
                root = int(entry["root"])
                state = ElectronicState(
                    root=root,
                    irrep=irrep,
                    label=f"EOM State {root} {irrep}",
                    is_ground_state=False,
                    method="EOM-CCSD" if "EOM CCSD R0" in sections.text else "EOM",
                    energy=total * atom_ureg.hartree,
                    excitation_energy=excitation * atom_ureg.hartree,
                    source="Psi4 CCEOM",
                )
                states.append(state)
            elif entry["channel"]:
                channel = entry["channel"]
            elif state is not None and channel and isfinite(coefficient := number(entry["coeff"])):
                left, right = entry["left"].split(), entry["right"].split()
                labels = left + right
                if len(labels) != len(channel) or len(left) != len(right):
                    continue
                lookup = [
                    beta if model.spin_treatment == "U" and key.islower() else alpha
                    for key in channel
                ]
                indices = [
                    table[label]
                    for table, label in zip(lookup, labels, strict=True)
                    if label in table
                ]
                state.configurations.append(
                    ElectronicConfiguration(
                        label=f"{' '.join(left)} > {' '.join(right)}",
                        raw=entry.group(),
                        coefficient=coefficient,
                        orbital_indices=indices if len(indices) == len(labels) else [],
                        spin_channel=None
                        if model.spin_treatment != "U"
                        else "alpha"
                        if channel.isupper()
                        else "beta"
                        if channel.islower()
                        else None,
                    )
                )
    return ElectronicStates(states=states) if states else None


def electronic_states(
    sections: QMSections, model: QMModelChemistry, orbitals: MolecularOrbitals | None
) -> ElectronicStates | None:
    if "eom" in sections.spans:
        return _eom_states(sections, model, orbitals)
    text = sections.last_block("excited")
    states = {}
    for entry in _ROOT.find_iter(text) or ():
        root = int(entry["root"])
        if not all(isfinite(number(entry[k])) for k in ("ev", "total", "fl", "fv", "rl", "rv")):
            continue
        # Unrestricted TDSCF labels spin-conserving transitions, not spin eigenstates.
        multiplicity = int(entry["mult"]) if model.spin_treatment == "R" else None
        states[root] = ElectronicState(
            root=root,
            label=f"Excited state {root} {entry['symmetry']}",
            is_ground_state=False,
            energy=number(entry["total"]) * atom_ureg.hartree,
            excitation_energy=number(entry["ev"]) * atom_ureg.eV,
            oscillator_strength=number(entry["fl"]),
            multiplicity=multiplicity,
            spin=(multiplicity - 1) / 2 if multiplicity else None,
            method="TDDFT" if model.functional else "TDHF",
            irrep=entry["irrep"],
            source="Psi4 TDSCF",
            properties={
                "transition_irrep": entry["transition"],
                "oscillator_strength_velocity": number(entry["fv"]),
                "rotatory_strength_length": number(entry["rl"]),
                "rotatory_strength_velocity": number(entry["rv"]),
            },
        )
    if not states:
        return None
    alpha = _indices(orbitals.alpha_symmetries) if orbitals is not None else {}
    beta = _indices(orbitals.beta_symmetries) if orbitals is not None else {}
    details = _DETAIL.find_matches(text)
    for index, heading in enumerate(details):
        if not heading["root"]:
            continue
        state = states.get(int(heading["root"]))
        if state is None:
            continue
        end = details[index + 1].start() if index + 1 < len(details) else len(text)
        for match in _AMPLITUDE.find_iter(text[heading.end() : end]) or ():
            coeff, percent = number(match["coefficient"]), number(match["percent"])
            if not isfinite(coeff) or not isfinite(percent):
                continue
            channel = match["spin"]
            lookup = beta if channel == "b" else alpha
            pair = [match["left"], match["right"]]
            indices = [lookup[p] for p in pair] if all(p in lookup for p in pair) else []
            state.configurations.append(
                ElectronicConfiguration(
                    raw=match.group(),
                    label=f"{pair[0]} {match['arrow']} {pair[1]}",
                    coefficient=coeff,
                    weight=percent / 100.0,
                    orbital_indices=indices,
                    spin_channel="alpha" if channel == "a" else "beta" if channel == "b" else None,
                    amplitude_type="X" if match["arrow"] == "->" else "Y",
                )
            )
    return ElectronicStates(states=list(states.values()))
