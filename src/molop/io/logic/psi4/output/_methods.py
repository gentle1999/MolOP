"""Names shared by Psi4 drivers, module headers and individual energy labels."""

from molop.io.base_models.SearchPattern import MolOPPattern


CORRELATION_METHOD = (
    r"(?:DF-|CD-)?(?:(?:SCSN?|SOS|SOS-PI)-)?"
    r"(?:O?MP(?:2(?:\.5)?|3|4(?:\(SDT?Q\))?|5)(?:-VDW)?|"
    r"(?:CCSD|QCISD)(?:\(T\))?|(?:O?L)?CCD|CEPA\(0\)|CISD(?:TQ?)?|FCI)"
)
# More than one unscaled total can be printed in the same calculation.
_PRIORITY = (
    "FCI",
    "CISDTQ",
    "CISDT",
    "CISD",
    "CCSD(T)",
    "CCSD",
    "QCISD(T)",
    "QCISD",
    "OLCCD",
    "LCCD",
    "CCD",
    "OMP3",
    "OMP2.5",
    "OMP2",
    "MP5",
    "MP4",
    "MP4(SDQ)",
    "MP3",
    "MP2.5",
    "MP2",
)
_SCALED = {"SCS-MP2", "SOS-MP2", "SCSN-MP2", "SOS-PI-MP2", "SCS-MP2-VDW"}
_FINAL_RESULTS = MolOPPattern(
    content_pattern=rf"^[ \t]*=+ +(?P<method>{CORRELATION_METHOD}) FINAL RESULTS\b"
)
_CORRELATED = MolOPPattern(
    content_pattern=rf"(?i)(?:DF-(?P<df>MP2) Energies <|"
    rf"^[ \t]*+(?:\* +)?(?P<method>{CORRELATION_METHOD}) +total energy\b"
    r"|Wave *function += +(?P<cc>CCSD_T|CCSD|CCD)\b"
    r"|==> (?P<ci>FCI|CISD(?:TQ?)?) root +\d+ information <==)",
    content_repeat=0,
)


def canonical_method(name: str) -> str:
    name = name.upper().removeprefix("DF-").removeprefix("CD-")
    return {"CCSD_T": "CCSD(T)", "MP4(SDTQ)": "MP4", "CEPA(0)": "LCCD"}.get(name, name)


def requested_correlation(name: str) -> tuple[str, str] | None:
    method = canonical_method(name)
    if method in _SCALED:
        return method, "MP2"
    if method in _PRIORITY:
        return method, method.removesuffix("(T)")
    return None


def correlated_method(text: str) -> tuple[str, str] | None:
    # MP2.5 and MP3 both print both totals. The OCC banner distinguishes them
    # even when PsiAPI has not echoed the driver call.
    if heading := _FINAL_RESULTS.search(text):
        return requested_correlation(heading["method"])
    reported = {
        canonical_method(m["method"] or m["df"] or m["cc"] or m["ci"])
        for m in _CORRELATED.find_iter(text) or ()
    }
    return next((requested_correlation(key) for key in _PRIORITY if key in reported), None)
