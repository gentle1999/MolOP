"""Index only result headers. Geometry repeats in derivative and optimizer modules."""

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.logic.psi4.output._methods import CORRELATION_METHOD
from molop.io.logic.psi4.output._shared import REFERENCE
from molop.io.logic.qm.sections import QMSections


_HEADERS = {
    "energy": rf"@(?:[\w-]+-)?{REFERENCE} Final Energy:|=+> Energetics <="
    rf"|@Final double-hybrid DFT total energy|=+> DF-(?:SCS-)?MP2 Energies <"
    rf"|(?:\* +)?{CORRELATION_METHOD} +(?:total|correlation) +energy\b",
    "levels": r"Orbital Energies +(?:\[Eh\]|\(a\.u\.\))",
    "basis": r"==> AO Basis Functions <==",
    "printed": r"==> (?:(?:Alpha|Beta)-Spin )?Molecular Orbitals <==",
    "spin": r"@S\^2 +Observed:",
    "charges": r"(?:Mulliken|L[oö]wdin) Charges:",
    "bonds": r"(?:Mayer|Wiberg) Bond Indices",
    "moments": r"Multipole Moments:|Dipole Moment: +\(Debye\)|(?:Traceless )?Quadrupole Moment: +\(Debye Ang\)",
    "gradient": r"-Total Gradient:|Gradient written\.",
    "hessian": r"## Total Hessian \(Symmetry 0\) ##",
    "convergence": r"==> Convergence Check <==",
    "decision": r"\*+ +Optimization is complete|Final optimized geometry and variables:|(?:PsiException: +)?Could not converge geometry optimization",
    "mode": r"Vibration +\d+|Irrep +Harmonic Frequency",
    "thermal_modes": r"No\. +Vib\. Freq\. +\[cm\^-1\] +Vib\. Temp\. +\[K\]",
    "thermo": r"==> (?:Inputs to Thermochemistry|(?:Thermochemistry )?(?:Components|Energy Analysis)) <==",
    "eom": r"Final Energetic Summary for Converged Roots of Irrep ",
    "excited": r"Excitation Energy +Total Energy +Oscillator Strength",
    "boundary": r"==> |=> |\*\*\* (?:tstop|tstart|Psi4)|Properties (?:computed|will be)",
}


class Psi4Sections(QMSections):
    header = MolOPPattern(
        content_pattern=r"(?i)^[ \t]*+(?=[a-z@#=*\-])(?:"
        + "|".join(f"(?P<{name}>{pattern})" for name, pattern in _HEADERS.items())
        + ")",
        content_repeat=0,
    )
