"""Locate property tables once, independently of Q-Chem's print order."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field

from molop.io.base_models.SearchPattern import MolOPMatch, MolOPPattern


POPULATION_TABLES = {
    "Ground-State Mulliken Net Atomic Charges": "mulliken",
    "Ground-State ChElPG Net Atomic Charges": "chelpg",
    "Hirshfeld Atomic Charges": "hirshfeld",
    "Charge Model 5": "cm5",
    "Merz-Kollman ESP Net Atomic Charges": "esp",
    "Merz-Kollman RESP Net Atomic Charges": "resp",
}
EXCITATION_METHOD = r"(?:SF[- ])?(?:TDDFT(?:/TDA)?|TDHF|CIS|RPA)"
_DERIVATIVE = r" of (?:the )?(?:SCF|MP2|RI-MP2|DFT|total) energy\b"
# Do not split SETman roots at "Total energy for state N" or <S**2> : ...
# They belong to the excitation table and are not ground-state properties.
_HEADERS = {
    "energy": (
        r"(?:SCF|Total) +energy\b(?![ \t]+for\b)|Total +(?:MOS|SOS|SCS)-?MP2 +energy"
        r"|(?:(?:RI-?)?MP[2345](?:SDQ)?|CCSD(?:\(T\))?|CCD) +(?:total +)?energy"
        r"|EMP[2345](?:SDQ)?|Final energy is"
    ),
    "levels": r"(?:Alpha|Beta) MOs\b",
    "matrix": r"Final (?:Alpha|Beta) (?:MO Coefficients|MO Eigenvalues|Density Matrix)",
    "printed": r"(?:ALPHA|BETA|RESTRICTED \(RHF\))[ \t]+MOLECULAR ORBITAL COEFFICIENTS",
    "basis": r"Basis set in general basis input format:",
    "excited": rf"{EXCITATION_METHOD}[ \t]+Excitation Energies[ \t]*\r?$",
    "analysis": r"Excited State Analysis[ \t]*\r?$",
    "population": "(?:"
    + "|".join(map(MolOPPattern.escape_literal, POPULATION_TABLES))
    + r")[ \t]*\r?$",
    "solvent": r"Charges \(in A\.U\.\) from ",
    "spin": r"<S(?:\^|\*\*)2>[ \t]*=",
    "dipole": r"Dipole Moment \(Debye\)",
    "derivative": (
        rf"(?:(?:Full Analytical )?Gradient|Hessian){_DERIVATIVE}"
        r"|-- total gradient after adding PCM contribution|Final Hessian\."
    ),
    "mode": r"Mode:",
    "thermo": r"STANDARD THERMODYNAMIC QUANTITIES AT",
    "metric": r"(?:Gradient|Displacement|Energy change)[ \t]+(?=[+*.\d-])",
    "decision": r"[*#= \t]*(?:OPTIMIZATION (?:CONVERGED|FAILED)|MAXIMUM OPTIMIZATION CYCLES REACHED)",
    "timing": r"Total job time:",
}
_HEADER = MolOPPattern(
    # Reject numerical rows before trying individual table headers.
    content_pattern=r"(?i)^[ \t]*+(?=[a-z*#=<-])(?:"
    + "|".join(f"(?P<{name}>{pattern})" for name, pattern in _HEADERS.items())
    + ")",
    content_repeat=0,
)


@dataclass
class QChemSections:
    """Frame-local spans. A new header closes the active block, including truncated tables."""

    text: str
    spans: dict[str, list[tuple[int, int]]] = field(default_factory=dict, init=False)

    def locate(self) -> None:
        active = None
        cursor = 0
        for header in _HEADER.find_iter(self.text) or ():
            if active is not None:
                self.spans.setdefault(active, []).append((cursor, header.start()))
            active, cursor = header.lastgroup, header.start()
        if active is not None:
            self.spans.setdefault(active, []).append((cursor, len(self.text)))

    def tables(self, name: str) -> Iterator[list[str]]:
        for start, end in self.spans.get(name, ()):
            yield [line.strip() for line in self.text[start:end].splitlines()]

    def last_table(self, name: str) -> list[str]:
        if name not in self.spans:
            return []
        start, end = self.spans[name][-1]
        return [line.strip() for line in self.text[start:end].splitlines()]

    def matches(self, name: str, pattern: MolOPPattern) -> Iterator[MolOPMatch]:
        for start, _ in self.spans.get(name, ()):
            if match := pattern.match(self.text, start):
                yield match
