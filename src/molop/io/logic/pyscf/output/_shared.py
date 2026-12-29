"""Information PySCF reports separately for the SCF solver and Python process."""

from molop.io.base_models.DataClasses import Status
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.qm.numeric import NUMBER


EXCITATION_HEADER = r"Excit(?:ation|ed State) energies \(eV\)"
TD_DRIVER = MolOPPattern(
    content_pattern=r"^\*+ <class 'pyscf\.tdscf\.[\w.]+\.(?P<method>\w+)'>[^\n]*\n"
    r"nstates = *(?P<n>\d+)(?: +(?P<spin>singlet|triplet))?",
    content_repeat=0,
)
HARTREE_END = r"(?:[ \t]+(?i:Eh|Hartrees?|a\.u\.))?[ \t]*\r?$"
FINAL_SCF = MolOPPattern(
    content_pattern=rf"^(?P<label>(?:converged )?SCF energy) =[ \t]*(?P<energy>{NUMBER})"
    rf"(?: +after +\d+ cycles)?(?: +<S\^2> = *(?P<s2>{NUMBER}) +2S\+1 = *(?P<mult>{NUMBER}))?"
    + HARTREE_END
)
POST_HF = r"(?:DF)?[RUG]?(?:MP2|CCSD|CISD)"
TRIPLES = rf"^(?P<method>(?:DF)?[RUG]?CCSD\(T\)) correction *= *(?P<value>{NUMBER})(?=\s|$)"
POST_TOTAL = rf"^E\((?P<method>(?:SCS-)?{POST_HF})\) *= *(?P<value>{NUMBER})(?=\s|$)"


def job_status(text: str) -> Status:
    # A Python program can keep running after any successful kernel() call.
    # PySCF doesn't print a general success marker when the interpreter exits.
    scf = None
    if "SCF not converged." in text:
        scf = False
    elif (result := FINAL_SCF.search(text)) and result["label"].startswith("converged "):
        scf = True
    failed = "Traceback (most recent call last):" in text or "KeyboardInterrupt" in text
    return Status(scf_converged=scf, normal_terminated=False if failed else None)
