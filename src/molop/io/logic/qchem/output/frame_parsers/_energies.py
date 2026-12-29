"""Distinguish reference and correlated totals from correlation corrections."""

from __future__ import annotations

from math import isfinite
from typing import Any

from molop.io.base_models.DataClasses import Energies, EnergyObservation
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qchem.output._shared import NUMBER, number
from molop.io.logic.qchem.output.frame_parsers._sections import QChemSections
from molop.unit import atom_ureg


_ENERGY = MolOPPattern(
    content_pattern=(
        r"(?i)^[ \t]*(?P<label>"
        r"(?P<scf>SCF|Total) +energy(?P<basis> in the final basis set)?|"
        r"Total +(?P<scaled>(?:MOS|SOS|SCS)-?MP2) +energy|"
        r"(?P<method>(?:RI-?)?MP[2345](?:SDQ)?|CCSD(?:\(T\))?|CCD) +(?:total +)?energy|"
        r"E(?P<mp>MP[2345](?:SDQ)?)|(?P<final>Final energy is))"
        rf"[ \t]*(?:=[ \t]*)?(?P<energy>{NUMBER})[ \t]*(?:a\.?u\.?|hartrees?)?[ \t]*\r?$"
    ),
    content_repeat=0,
)
_FIELDS = {
    "MP2": "mp2_energy",
    "MP3": "mp3_energy",
    "MP4SDQ": "mp4_energy",
    "MP4": "mp4_energy",
    "MP5": "mp5_energy",
    "CCSD": "ccsd_energy",
    "CCSD(T)": "ccsd_t_energy",
}


def energies(sections: QChemSections, method: str | None, *, evidence: bool) -> Energies | None:
    totals: dict[str, Any] = {}
    observations = []
    requested = (method or "").upper().replace("-", "").removeprefix("RI")
    full_basis = set()
    for match in sections.matches("energy", _ENERGY):
        key = (
            match.group("scf")
            or match.group("method")
            or match.group("scaled")
            or match.group("mp")
            or "FINAL"
        ).upper()
        key = key.replace("-", "").removeprefix("RI")
        scalar = number(match.group("energy"))
        if not isfinite(scalar):
            continue
        value = scalar * atom_ureg.hartree
        # Post-HF summaries sometimes repeat a rounded SCF energy.
        if match.group("basis"):
            full_basis.add(key)
        if key not in full_basis or match.group("basis"):
            totals[key] = value
        if evidence:
            label = key
            if key == "TOTAL" and value == totals.get("SCF"):
                label = "SCF"
            elif key in {"TOTAL", "FINAL"}:
                label = method or "Q-Chem"
            observations.append(
                EnergyObservation(
                    method=label,
                    quantity_semantics="total_energy",
                    value=value,
                    source_label=" ".join(match.group("label").split()),
                )
            )
    if not totals:
        return None
    data = {field: totals[key] for key, field in _FIELDS.items() if key in totals}
    if "SCF" in totals:
        data["reference_energy"] = totals["SCF"]
    # Q-Chem prints "Total energy in the final basis set" *before* MP/CC.
    # Prefer the requested level and the optimizer's higher-precision final value.
    if "FINAL" in totals:
        data["electronic_energy"] = totals["FINAL"]
    elif requested in totals:
        data["electronic_energy"] = totals[requested]
    elif "CCD" in totals:
        data["electronic_energy"] = totals["CCD"]
    elif "TOTAL" in totals and not any(k in totals for k in _FIELDS):
        data["electronic_energy"] = totals["TOTAL"]
    return Energies(observations=observations, **data)
