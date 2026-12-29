"""Resolve species in POTCAR order and retain the printed VASP input parameters."""

from __future__ import annotations

from typing import Any

import numpy as np

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qm.derivatives import finite_number
from molop.io.logic.vasp.common import vasp_options, vasp_setup
from molop.io.logic.vasp.output.locators import COUNTS, VERSION
from molop.structure.utils import ATOMIC_NUMBERS
from molop.unit import atom_ureg


_POTENTIAL = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*(?P<record>TITEL|VRHFIN|POTCAR)[ \t]*[:=](?P<value>[^\n]*)",
    content_repeat=0,
)
_ELEMENT = MolOPPattern(content_pattern=r"^(?P<symbol>[A-Z][a-z]?)(?=[_:.0-9-]|$)")
_NIONS = MolOPPattern(content_pattern=r"\bNIONS[ \t]*=[ \t]*(?P<count>[^\s;]*)", content_repeat=0)
_PARAMETER = MolOPPattern(
    content_pattern=r"\b(?P<key>IBRION|NSW|ISPIN|ISIF|NELM|ISMEAR|ENCUT|NELECT|EDIFFG?|SIGMA|PSTRESS|"
    r"GGA|METAGGA|LHFCALC|LNONCOLLINEAR|LSORBIT)[ \t]*=[ \t]*(?P<value>[^\s;]+)"
    # The echoed parameter may instead be followed by descriptive prose
    # such as "stopping-criterion for ELM" or "broadening in eV".
    r"(?:[ \t]+(?P<unit>(?i:[(\[]?(?:eV|Ha|Hartree|Ry|Rydberg|k?cal|k?J|[kmg]?Pa|"
    r"k?bar|kB|atm)(?:/[a-zå]+)?[)\]]?))(?=[ \t;\r\n]|$))?",
    content_repeat=0,
)
_PER_TYPE = MolOPPattern(
    content_pattern=r"\b(?P<key>POMASS|ZVAL)[ \t]*=[ \t]*(?P<values>[^;\n]+)", content_repeat=0
)


def _species(header: str, ntypes: int) -> list[int]:
    # Some VASP versions print the whole POTCAR list twice. The same
    # element can also legitimately occupy two distinct species slots.
    entries: dict[str, list[int]] = {"VRHFIN": [], "TITEL": [], "POTCAR": []}
    for item in _POTENTIAL.find_iter(header) or ():
        number = 0
        for token in item["value"].split()[:2]:
            if (element := _ELEMENT.match(token)) and element["symbol"] in ATOMIC_NUMBERS:
                number = ATOMIC_NUMBERS[element["symbol"]]
                break
        # Preserve an unknown slot. Removing it could shift species or
        # let a repeated POTCAR list stand in for an entirely missing type.
        entries[item["record"].upper()].append(number)
    order: list[int] = []
    for identities in entries.values():
        if len(identities) < ntypes or 0 in identities:
            continue
        order = order or identities[:ntypes]
        if order * (len(identities) // ntypes) != identities:
            raise ValueError("Inconsistent VASP species records for ions per type")
    if not order:
        raise ValueError("Missing VASP species for ions per type (VRHFIN, TITEL or POTCAR)")
    return order


def composition(header: str, size: int) -> dict[str, Any]:
    counts: list[int] = []
    for marker in COUNTS.find_iter(header) or ():
        tokens = marker["counts"].split()
        if not tokens or not all(t.isascii() and t.isdecimal() for t in tokens):
            raise ValueError("Malformed VASP ions per type")
        declared = [int(t) for t in tokens]
        if counts and counts != declared:
            raise ValueError("Conflicting VASP ions per type")
        counts = declared
    if not counts:
        raise ValueError("Missing or malformed VASP ions per type")
    total = sum(counts)
    if total == 0 or total > size:
        raise ValueError("Invalid VASP ion count")
    for nions in _NIONS.find_iter(header) or ():
        if not nions["count"].isdecimal() or int(nions["count"]) != total:
            raise ValueError("VASP NIONS disagrees with ions per type")
    numbers = _species(header, len(counts))
    records: dict[str, Any] = {"atoms": np.repeat(numbers, counts).tolist(), "counts": counts}
    per_type: dict[str, list[float]] = {"POMASS": [], "ZVAL": []}
    for line in _PER_TYPE.find_iter(header) or ():
        values = []
        for token in line["values"].split():
            # The per-potential form ends with "mass and valence".
            if token.lower() == "mass":
                break
            values.append(finite_number(token))
        if line["key"] == "POMASS" and any(v <= 0 for v in values):
            raise ValueError("VASP POMASS must be positive")
        if len(values) == len(counts):
            per_type[line["key"]] = values
        elif len(values) == 1:
            per_type[line["key"]].extend(values)
    for key, values in per_type.items():
        if len(values) == len(counts):
            records[key] = values
    if masses := records.get("POMASS"):
        records["masses"] = np.repeat(masses, counts) * atom_ureg.amu
    return records


def calculation(header: str, records: dict[str, Any]) -> dict[str, Any]:
    options = vasp_options(
        (match["key"], match["value"], match["unit"])
        for match in _PARAMETER.find_iter(header) or ()
    )
    valence = float(np.dot(records["ZVAL"], records["counts"])) if "ZVAL" in records else None
    fields = vasp_setup(options, valence)
    if version := VERSION.search(header):
        fields["qm_software_version"] = version["version"]
    return fields
