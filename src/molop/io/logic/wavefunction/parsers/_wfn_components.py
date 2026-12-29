"""Cartesian component codes in WFN primitive records."""

from molop.io.logic.wavefunction.parsers._basis import CARTESIAN_COMPONENTS


# WFN f components 14..19 differ from Molden. Type 36 begins the h shell.
WFN_COMPONENTS = (
    *CARTESIAN_COMPONENTS["s"],
    *CARTESIAN_COMPONENTS["p"],
    *CARTESIAN_COMPONENTS["d"],
    "xxx",
    "yyy",
    "zzz",
    "xxy",
    "xxz",
    "yyz",
    "xyy",
    "xzz",
    "yzz",
    "xyz",
    *CARTESIAN_COMPONENTS["g"],
    *("x" * x + "y" * y + "z" * (5 - x - y) for x in range(6) for y in range(6 - x)),
)
