"""Index result headers once. A repeated header closes its preceding table."""

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.pyscf.output._shared import EXCITATION_HEADER, POST_HF
from molop.io.logic.qm.sections import QMSections


_HEADERS = {
    "energy": rf"(?:converged )?SCF energy =|E\((?:SCS-)?{POST_HF}\) +="
    r"|(?:DF)?[RUG]?CCSD\(T\) correction *=|(?:CASCI E|CASSCF energy) *=",
    "summary": r"\*+ SCF Summaries",
    "levels": r"\*+ MO energy",
    "coefficients": r"\*+ (?:(?:alpha|beta) +)?MO coefficients",
    "meta": r"\*+ Mulliken (?:spin )?pop[^\n]*meta-lowdin",
    "charges": r"\*+ Mulliken atomic charges",
    "spins": r"\*+ Mulliken Spin Density \(per atom\)",
    "moment": r"Dipole moment\(X, Y, Z,|(?:Traceless )?quadrupole moment \(",
    "gradient_unit": r"unit[ \t]*=",
    "gradient": r"-+ [\w().-]+ gradients -+",
    "modes": r"Mode +\d+",
    "thermo": r"temperature +[\d.]+ +\[K\]",
    "td": r"\*+ <class 'pyscf\.tdscf\.",
    "excitation": EXCITATION_HEADER,
    "eom": r"\*+ <class 'pyscf\.cc\.eom_\w+\.EOMEE",
    "opt": r"(?:Step +\d+ : |[0-9]+ Convergence criteria:|[0-9]+ Maximum number of steps)",
    "boundary": r"\*+ <class '|Traceback \(most recent call last\):",
}


class PySCFSections(QMSections):
    header = MolOPPattern(
        content_pattern=r"^[ \t]*+(?=[*A-Za-z0-9\-])(?:"
        + "|".join(f"(?P<{k}>{v})" for k, v in _HEADERS.items())
        + ")",
        content_repeat=0,
    )
