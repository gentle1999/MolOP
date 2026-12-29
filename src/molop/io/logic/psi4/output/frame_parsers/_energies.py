"""Distinguish method totals from correlation corrections and scaled alternatives."""

from __future__ import annotations

from collections.abc import Iterator
from math import isfinite

from molop.io.base_models.DataClasses import Energies, EnergyObservation, QMModelChemistry
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.psi4.output._methods import CORRELATION_METHOD, canonical_method
from molop.io.logic.psi4.output._shared import EOM_CURRENT, FINAL_SCF, HARTREE_END
from molop.io.logic.psi4.output.frame_parsers._sections import Psi4Sections
from molop.io.logic.qm.numeric import NUMBER, number
from molop.unit import atom_ureg


_NAMED = MolOPPattern(
    content_pattern=rf"(?i)(?:\* +)?(?P<label>(?P<method>{CORRELATION_METHOD}) +"
    rf"(?P<kind>total|correlation) energy(?: +\(a\.u\.\))?)(?: *[:=] *| +)(?P<value>{NUMBER})"
    + HARTREE_END
)
_SUMMARY = MolOPPattern(
    content_pattern=rf"^[ \t]*(?P<label>(?:SCS )?(?:Total|Correlation) Energy|Total CI energy|"
    rf"@Final double-hybrid DFT total energy) += *(?P<value>{NUMBER})" + HARTREE_END,
    content_repeat=0,
)
_METHOD_FIELDS = {
    "MP2": "mp2_energy",
    "MP3": "mp3_energy",
    "MP4": "mp4_energy",
    "MP5": "mp5_energy",
    "CCSD": "ccsd_energy",
    "CCSD(T)": "ccsd_t_energy",
}


def _entries(sections: Psi4Sections, model: QMModelChemistry) -> Iterator[tuple[str, str, float]]:
    # The SCF in a double hybrid is only the DFT reference, even when
    # the final correction is absent from a truncated calculation.
    double_hybrid = (
        "=> MP2 Correlation <=" in sections.text
        or "Double Hybrid Exchange-Correlation" in sections.text
    )
    reference = (None if double_hybrid else model.functional) or model.reference_method or "SCF"
    for block in sections.blocks("energy"):
        block = block.lstrip()
        if final := FINAL_SCF.match(block):
            yield reference, final["label"], number(final["value"])
        elif named := _NAMED.match(block):
            yield canonical_method(named["method"]), named["label"], number(named["value"])
        else:
            heading = block.partition("\n")[0]
            method = reference
            if "DF-MP2 Energies" in heading:
                method = "MP2"
            elif "DF-SCS-MP2 Energies" in heading:
                method = "SCS-MP2"
            elif heading.startswith("@Final double-hybrid"):
                method = model.method or "DFT"
            for entry in _SUMMARY.find_iter(block) or ():
                if entry["label"] == "Total CI energy":
                    yield (
                        model.method if model.method and "CI" in model.method else "CI",
                        entry["label"],
                        number(entry["value"]),
                    )
                else:
                    yield method, entry["label"], number(entry["value"])

    for block in sections.blocks("eom"):
        if current := EOM_CURRENT.search(block):
            method = "EOM-CCSD" if "EOM CCSD R0" in sections.text else "EOM"
            yield method, current["label"], number(current["value"])


def energies(sections: Psi4Sections, model: QMModelChemistry, *, evidence: bool) -> Energies | None:
    reference = None
    totals = {}
    observations = []
    for method, label, value in _entries(sections, model):
        if not isfinite(value):
            continue
        correlation = "correlation" in label.lower()
        energy = value * atom_ureg.hartree
        if not correlation:
            if label.endswith("Final Energy") or (
                label == "Total Energy" and method not in _METHOD_FIELDS
            ):
                reference = energy
            totals[method] = energy
        if evidence:
            observations.append(
                EnergyObservation(
                    method=method,
                    quantity_semantics="correlation_correction" if correlation else "total_energy",
                    value=energy,
                    source_label=label,
                )
            )
    if not totals and not observations:
        return None
    fields = {field: totals[key] for key, field in _METHOD_FIELDS.items() if key in totals}
    return Energies(
        reference_energy=reference,
        electronic_energy=reference
        if model.method_family == "HF" or (model.method_family == "DFT" and not model.method)
        else totals.get(model.method or ""),
        observations=observations,
        **fields,
    )
