"""Select the reported method total independently of the order of scaled alternatives."""

from math import isfinite
from typing import Any, Literal

from molop.io.base_models.DataClasses import (
    Energies,
    EnergyObservation,
    QMModelChemistry,
    TotalSpin,
)
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.pyscf.output._shared import FINAL_SCF, HARTREE_END, POST_TOTAL, TRIPLES
from molop.io.logic.qm.numeric import NUMBER, number
from molop.io.logic.qm.sections import QMSections
from molop.unit import atom_ureg


_POST = MolOPPattern(
    content_pattern=POST_TOTAL + rf"(?: +E_corr = *(?P<corr>{NUMBER}))?" + HARTREE_END
)
_T = MolOPPattern(content_pattern=TRIPLES + HARTREE_END)
_CAS = MolOPPattern(
    content_pattern=rf"^(?P<method>CASCI E|CASSCF energy) *= *(?P<value>{NUMBER})"
    rf"(?=[ \t]+(?:E\(CI\)|S\^2)[ \t]*=|{HARTREE_END})"
)
_COMPONENT = MolOPPattern(
    content_pattern=rf"^(?P<label>[\w -]+ Energy) += *(?P<value>{NUMBER})" + HARTREE_END,
    content_repeat=0,
)
_MP2_GUESS = MolOPPattern(
    content_pattern=rf"^Init t2, MP2 energy = *(?P<value>{NUMBER})"
    rf"(?:[ \t]+E_corr\(MP2\)[ \t]+(?P<corr>{NUMBER}))?" + HARTREE_END
)
_Kind = Literal["total_energy", "correlation_correction", "component"]


def energies(sections: QMSections, model: QMModelChemistry, *, evidence: bool) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    totals = {}
    observations = []
    scf = model.functional or model.reference_method or "SCF"

    def observe(name: str, label: str, value: float, kind: _Kind = "total_energy") -> None:
        if not isfinite(value):
            return
        energy = value * atom_ureg.hartree
        if kind == "total_energy":
            totals[name] = energy
        if evidence:
            observations.append(
                EnergyObservation(
                    method=name,
                    source_label=label,
                    value=energy,
                    quantity_semantics=kind,
                )
            )

    for block in sections.blocks("energy"):
        if result := FINAL_SCF.match(block):
            observe(scf, result["label"], number(result["energy"]))
            if result["s2"]:
                square, mult = number(result["s2"]), number(result["mult"])
                if isfinite(square) and isfinite(mult):
                    fields["total_spin"] = TotalSpin(
                        spin_square=square, spin_quantum_number=(mult - 1) / 2
                    )
        elif post := _POST.match(block):
            label = post["method"]
            name = label if label.startswith("SCS-") else label.removeprefix("DF").lstrip("RUG")
            observe(name, f"E({label})", number(post["value"]))
            if post["corr"]:
                observe(name, "E_corr", number(post["corr"]), "correlation_correction")
        elif corr := _T.match(block):
            delta = number(corr["value"])
            observe("CCSD(T)", corr["method"] + " correction", delta, "correlation_correction")
            if "CCSD" in totals and isfinite(delta):
                totals["CCSD(T)"] = totals["CCSD"] + delta * atom_ureg.hartree
        elif cas := _CAS.match(block):
            observe(cas["method"].split()[0], cas["method"], number(cas["value"]))

    if (
        "MP2" not in totals
        and "Init t2, MP2 energy" in sections.text
        and (guess := _MP2_GUESS.search(sections.text))
    ):
        # PySCF's CISD initialization prints emp2 alone. CCSD prints
        # e_hf + emp2 followed by the separately labeled correction.
        kind: _Kind = (
            "correlation_correction"
            if model.method == "CISD" and not guess["corr"]
            else "total_energy"
        )
        observe("MP2", "Init t2, MP2 energy", number(guess["value"]), kind)
    for entry in _COMPONENT.find_iter(sections.last_block("summary")) or ():
        label = entry["label"].strip()
        observe(
            scf,
            label,
            number(entry["value"]),
            "total_energy" if label == "Total Energy" else "component",
        )

    if totals or observations:
        fields["energies"] = Energies(
            electronic_energy=totals.get(
                scf if model.method_family in ("DFT", "HF", "SCF", None) else model.method
            ),
            reference_energy=totals.get(scf),
            mp2_energy=totals.get("MP2"),
            ccsd_energy=totals.get("CCSD"),
            ccsd_t_energy=totals.get("CCSD(T)"),
            observations=observations,
        )
    return fields
