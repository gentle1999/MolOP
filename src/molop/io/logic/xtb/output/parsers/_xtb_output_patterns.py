from __future__ import annotations

from molop.io.base_models.SearchPattern import MolOPPattern


XTB_FLOAT_PATTERN = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[DdEe][-+]?\d+)?"


# Start searches at literal labels. Check indentation only at a candidate
# position so large numerical sections can be skipped by the regex engine.
_LINE = r"(?im)(?<=^[ \t]*)"
_GRADIENT_UNIT = r"Eh/(?:α|a0|bohr)"
_MODERN_LABEL = r"\*[ \t]*xtb[ \t]+version\b"


def scalar_record(label: str, suffix: str = "") -> MolOPPattern:
    """Keep the last labeled row even if its value, unit or closing box is missing."""
    # An empty capture survives find_named_group_values. Skipping a damaged
    # row instead would allow the preceding optimization step to win.
    return MolOPPattern(
        content_pattern=_LINE + label + rf"[ \t]*(?P<value>(?:\S+(?={suffix}[ \t]*\r?$))?)[^\r\n]*",
        content_repeat=0,
    )


def _rows(*labels: str, suffix: str = r"[ \t]*\r?$") -> tuple[MolOPPattern, ...]:
    # Independent literal labels let the engine skip large numeric tables.
    # Select by source position across all layouts, including truncated rows.
    return tuple(
        MolOPPattern(content_pattern=_LINE + label + suffix, content_repeat=0) for label in labels
    )


_STATE_VALUE = r"[ \t]*(?P<value>[^ \t:\r\n]*)[ \t]*(?::|e)?[ \t]*\r?$"


class XTBOutputPatterns:
    BANNER = MolOPPattern(content_pattern=r"(?i)\bx\s+T\s+B\b")
    VERSION_DECLARATION = MolOPPattern(content_pattern=_LINE + _MODERN_LABEL, content_repeat=0)
    RUN_TITLE = MolOPPattern(
        content_pattern=r"(?im)(?<=^[ \t]*(?:\|[ \t]*)?)x[ \t]+T[ \t]+B[ \t]*\|?[ \t]*\r?$",
        content_repeat=0,
    )
    MODERN_VERSION = MolOPPattern(
        content_pattern=(
            _LINE + _MODERN_LABEL + r"[ \t]+"
            r"(?P<version>\d+(?:\.\d+){1,2}[-+._A-Za-z0-9]*)(?=[ \t\r]|$)"
        ),
        content_repeat=0,
    )
    LEGACY_VERSION = MolOPPattern(
        content_pattern=(
            _LINE + r"\|[ \t]*Version[ \t]+"
            r"(?P<version>\d+(?:\.\d+){1,2}(?:[ \t]+[^|\r\n]+?)?)[ \t]*\|[ \t]*\r?$"
        ),
        content_repeat=0,
    )
    PROGRAM_CALL = MolOPPattern(
        content_pattern=(
            r"(?im)(?<=^[ \t]*)program call[ \t]*:[ \t]*(?P<value>[^\r\n]*"
            r"(?:\r?\n[ \t]+--?[a-z][^\r\n]*)*)"
        ),
        content_repeat=0,
    )
    COORDINATE_FILE = MolOPPattern(
        content_pattern=_LINE + r"coordinate file[ \t]*:[ \t]*(?P<value>[^\r\n]*)",
        content_repeat=0,
    )
    ATOM_GROUPS = MolOPPattern(
        content_pattern=_LINE + r"ID[ \t]+Z[ \t]+sym\.[ \t]+atoms[ \t]*\r?\n",
    )
    OMP_THREADS = MolOPPattern(
        content_pattern=_LINE + r"omp threads[ \t]*:[ \t]*(?P<value>\d+)[ \t]*\r?$",
        content_repeat=0,
    )
    HAMILTONIAN = MolOPPattern(
        content_pattern=(
            r"(?im)\bHamiltonian(?:[ \t]+|[ \t]*[:=][ \t]*)"
            r"(?P<value>GFN(?:\d+|-?FF)?-xTB|G-?xTB|PTB)\b"
        ),
        content_repeat=0,
    )
    GXTB_METHOD = MolOPPattern(
        content_pattern=_LINE + r"\|[ \t]*g[ \t]*-?[ \t]*x[ \t]*T[ \t]*B[ \t]*\|[ \t]*\r?$"
    )
    GXTB_CORE_INCREMENT = MolOPPattern(
        content_pattern=rf"(?im)(?<=^[ \t]*)core increment energy[ \t]+{XTB_FLOAT_PATTERN}[ \t]+Eh[ \t]*\r?$"
    )
    GFNFF_METHOD = MolOPPattern(content_pattern=_LINE + r"\|\s*G\s*F\s*N\s*-\s*F\s*F\s*\|\s*$")
    WAVEFUNCTION = MolOPPattern(
        content_pattern=_LINE + r"wavefunction[ \t]+(?P<value>(?:un)?restricted)[ \t]*\r?$",
        content_repeat=0,
    )
    SPACED_HAMILTONIAN = MolOPPattern(
        content_pattern=(
            _LINE + r"\|\s*G\s*F\s*N\s*"
            r"(?:(?P<level>\d+|[-]?F\s*F)\s*)?-\s*x\s*T\s*B\s*\|"
        ),
        content_repeat=0,
    )
    SOLVATION_MODEL = MolOPPattern(
        content_pattern=_LINE + r"\*?\s*Solvation model\s*:\s*(?P<value>\S+)",
        content_repeat=0,
    )
    SOLVENT = MolOPPattern(
        content_pattern=_LINE + r"Solvent\s+(?P<value>\S+)\s*$",
        content_repeat=0,
    )
    ELECTRON_TEMPERATURE = _rows(
        r":[ \t]*electronic temp\.[ \t]+",
        r"electronic temp\.[ \t]*:[ \t]*",
        r"T\(el\)[ \t]*:[ \t]*",
        suffix=r"(?P<value>\S*)(?:[ \t]+K)?[ \t]*:?[ \t]*\r?$",
    )
    VIB_TEMPERATURE = MolOPPattern(
        content_pattern=r"(?im)(?<=^[ \t]*(?P<value>\S+)[ \t]+)VIB\b",
        content_repeat=0,
    )
    SOLVENT_TEMPERATURE = MolOPPattern(
        content_pattern=_LINE + r"Temperature[ \t]+(?P<value>\S+)[ \t]+K\b",
        content_repeat=0,
    )
    SETUP_CHARGE = _rows(
        r"charge[ \t]*:", r":[ \t]*net charge\b", r"molecular charge\b", suffix=_STATE_VALUE
    )
    SETUP_SPIN = _rows(
        r"spin[ \t]*:",
        r":[ \t]*unpaired electrons\b",
        r"number of unpaired electrons\b",
        suffix=_STATE_VALUE,
    )
    TOTAL_CHARGE = MolOPPattern(
        content_pattern=r"(?im)total charge[ \t]+(?P<value>\S+)[ \t]+e\b",
        content_repeat=0,
    )
    VERTICAL_CALCULATION = MolOPPattern(
        content_pattern=(
            _LINE + r"\|[ \t]*vertical[ \t]+delta[ \t]+SCC[ \t]+"
            r"(?P<kind>IP|EA)[ \t]+calculation[ \t]*\|[ \t]*\r?$"
        ),
        content_repeat=0,
    )
    # Select the last record before validating its numeric token. Otherwise
    # a damaged final result can expose a preceding optimization iteration.
    NUMBER_TOKEN = MolOPPattern(content_pattern=rf"\A{XTB_FLOAT_PATTERN}\Z")
    FINAL_ENERGIES = (
        scalar_record(r"total energy\b(?![ \t]+(?:gain|contains)\b)", r"[ \t]+Eh"),
        scalar_record(r"\|[ \t]*TOTAL ENERGY\b", r"[ \t]+Eh[ \t]*\|"),
        scalar_record(r"::[ \t]*total energy\b", r"[ \t]+Eh[ \t]*::"),
        scalar_record(r"total E[ \t]*:"),
        scalar_record(r"\*[ \t]*total energy[ \t]*:", r"[ \t]+Eh(?:[ \t]+[^\r\n]*)?"),
    )
    TIME_VALUE = MolOPPattern(
        content_pattern=r"(?i)^[ \t]*(?P<days>\d+)[ \t]*d,[ \t]*(?P<hours>\d+)[ \t]*h,[ \t]*"
        rf"(?P<minutes>\d+)[ \t]*min,[ \t]*(?P<seconds>{XTB_FLOAT_PATTERN})[ \t]*sec(?:onds)?[ \t]*$"
    )
    TOTAL_TIME_HEADER = MolOPPattern(content_pattern=_LINE + r"total:\s*$", content_repeat=0)
    TOTAL_WALL_TIME = MolOPPattern(
        content_pattern=r"(?im)^\s*total:\s*$\s*^\s*\*[ \t]*wall-time:(?P<duration>[^\r\n]*)",
        content_repeat=0,
    )
    ANY_WALL_TIME = MolOPPattern(
        content_pattern=_LINE + r"\*[ \t]*wall-time:(?P<duration>[^\r\n]*)",
        content_repeat=0,
    )
    TOTAL_CPU_TIME = MolOPPattern(
        content_pattern=r"(?im)^\s*total:\s*$\s*"
        r"(?:^\s*\*[ \t]*wall-time:[^\r\n]*[\r\n]+)?"
        r"^\s*\*[ \t]*cpu-time:(?P<duration>[^\r\n]*)",
        content_repeat=0,
    )
    ANY_CPU_TIME = MolOPPattern(
        content_pattern=_LINE + r"\*[ \t]*cpu-time:(?P<duration>[^\r\n]*)",
        content_repeat=0,
    )
    FINAL_STRUCTURE = MolOPPattern(
        content_pattern=_LINE + r"final structure:\s*$",
        content_repeat=0,
    )
    COORDINATE_VALUE = MolOPPattern(content_pattern=rf"^{XTB_FLOAT_PATTERN}$")
    LEGACY_COORDINATE_HEADER = MolOPPattern(
        content_pattern=(
            _LINE + r"Z[ \t]+(?:q\(EN\)[ \t]+CN[ \t]+RAES|AO/shell[^\r\n]*)"
            r"[ \t]+Cart\.[ \t]+coordinates[ \t]*\r?$"
        ),
        content_repeat=0,
    )
    ATOM_COUNT = MolOPPattern(
        content_pattern=_LINE + r"number of atoms[ \t]*:[ \t]*(?P<count>[^\r\n]*)",
        content_repeat=0,
    )
    ENERGY_CONVERGENCE = scalar_record(r"(?::[ \t]*)?energy convergence\b", r"[ \t]+Eh[ \t]*:?")
    ENERGY_CHANGE = MolOPPattern(
        content_pattern=r"(?im)\bchange[ \t]+(?P<value>\S+)[ \t]+Eh\b",
        content_repeat=0,
    )
    GRADIENT_CONVERGENCE = scalar_record(
        r"(?::[ \t]*)?grad\. convergence\b", rf"[ \t]+{_GRADIENT_UNIT}[ \t]*:?"
    )
    GRADIENT_NORM = scalar_record(
        r"gradient norm[ \t]*:", rf"[ \t]+{_GRADIENT_UNIT}(?:[ \t]+[^\r\n]*)?"
    )
    FINAL_GRADIENT_NORM = tuple(
        scalar_record(
            prefix + r"[ \t]*gradient norm\b", rf"[ \t]+{_GRADIENT_UNIT}(?:[ \t]*(?:\||::))?"
        )
        for prefix in (r"\|", "::")
    )
    INDEXED_VALUE = MolOPPattern(
        content_pattern=rf"(?<!\S)(?P<index>\d+)[ \t]*:[ \t]*(?P<value>{XTB_FLOAT_PATTERN})(?!\S)",
        content_repeat=0,
    )
    FREQUENCY_HEADER = MolOPPattern(
        content_pattern=_LINE
        + r"(?:projected )?vibrational frequencies \(cm(?:⁻¹|-1|\^-1)\)[ \t]*$",
        content_repeat=0,
    )
    REDUCED_MASS_HEADER = MolOPPattern(content_pattern=r"(?im)^\s*reduced masses \(amu\)\s*$")
    IR_HEADER = MolOPPattern(content_pattern=r"(?im)^\s*IR intensities \(km(?:.mol.¹|/mol)\)\s*$")
    RAMAN_HEADER = MolOPPattern(
        content_pattern=r"(?im)^[ \t]*Raman intensities[ \t]*\((?P<unit>[^)]+)\)[ \t]*$"
    )
    HESSIAN_METHOD = MolOPPattern(
        content_pattern=r"(?im)^[ \t]*Hessian matrix computed using (?P<method>[^.\r\n]+)\.[ \t]*$",
        content_repeat=0,
    )
    VIB_INTENSITY_METHOD = MolOPPattern(
        content_pattern=r"(?im)^[ \t]*Calculating vibrational intensities using (?P<method>\S+)[ \t]+\.\.\.[ \t]*$",
        content_repeat=0,
    )
    WBO_HEADERS = _rows(
        rf"largest[ \t]+\(>(?P<threshold>{XTB_FLOAT_PATTERN})\)[ \t]+Wiberg bond orders for each atom",
        rf"total WBO[ \t]+WBO to atom >[ \t]+(?P<threshold>{XTB_FLOAT_PATTERN})[ \t]+\.\.\.",
        suffix=r"[ \t]*$",
    )
    WBO_MODERN_ROW = MolOPPattern(
        content_pattern=rf"^[ \t]*(?P<atom>\d+)[ \t]+(?P<atomic_number>\d+)[ \t]+"
        rf"(?P<symbol>[A-Za-z]+)[ \t]+(?P<total>{XTB_FLOAT_PATTERN})[ \t]+--[ \t]*(?P<pairs>.*)$"
    )
    WBO_LEGACY_ROW = MolOPPattern(
        content_pattern=rf"^[ \t]*(?P<atom>\d+)[ \t]+(?P<symbol>[A-Za-z]+)[ \t]+"
        rf"(?P<total>{XTB_FLOAT_PATTERN})(?=[ \t]|$)[ \t]*(?P<pairs>.*)$"
    )
    WBO_MODERN_PAIR = MolOPPattern(
        content_pattern=rf"[ \t]*(?P<atom>\d+)[ \t]+(?P<symbol>[A-Za-z]+)[ \t]+(?P<value>{XTB_FLOAT_PATTERN})(?=[ \t]|$)",
        content_repeat=0,
    )
    WBO_LEGACY_PAIR = MolOPPattern(
        content_pattern=rf"[ \t]*(?P<symbol>[A-Za-z]+)[ \t]+(?P<atom>\d+)[ \t]+(?P<value>{XTB_FLOAT_PATTERN})(?=[ \t]|$)",
        content_repeat=0,
    )
    FREQUENCY_ROW = MolOPPattern(
        content_pattern=r"(?im)^[ \t]*eigval[ \t]*:[ \t]*(?P<values>.*)$",
        content_repeat=0,
    )
    FREQUENCY_VALUES = MolOPPattern(
        content_pattern=rf"^{XTB_FLOAT_PATTERN}(?:(?:[ \t]+|(?=[+-])){XTB_FLOAT_PATTERN})*[ \t]*\r?$"
    )
    FLOAT_TOKEN = MolOPPattern(
        content_pattern=rf"(?P<value>{XTB_FLOAT_PATTERN})",
        content_repeat=0,
    )
    ZPVE = scalar_record(r"::[ \t]*zero point energy\b", r"[ \t]+Eh(?:[ \t]*::)?")
    TOTAL_ENTHALPY = scalar_record(r"\|[ \t]*TOTAL ENTHALPY\b", r"[ \t]+Eh(?:[ \t]*\|)?")
    TOTAL_FREE_ENERGY = scalar_record(r"\|[ \t]*TOTAL FREE ENERGY\b", r"[ \t]+Eh(?:[ \t]*\|)?")
    THERMO_TOTAL_ROW = MolOPPattern(
        content_pattern=_LINE + r"TOT[ \t]+(?P<values>[^\r\n]*)\r?$",
        content_repeat=0,
    )
    THERMO_SETTING = MolOPPattern(
        content_pattern=r"(?<=^[ \t]*:[ \t]+)(?P<label>scaling factor|rotor cutoff|imag\. cutoff)[ \t]+(?P<value>\S+)",
        content_repeat=0,
    )
    MOLECULAR_MASS = MolOPPattern(
        content_pattern=_LINE + r"molecular mass/u[ \t]*:[ \t]*(?P<value>\S*)",
        content_repeat=0,
    )
    ROTATION_CONSTANTS = MolOPPattern(
        content_pattern=(
            _LINE + r"rotational constants/cm(?:⁻¹|-1|\^-1)[ \t]*:[ \t]*"
            r"(?P<values>[^\r\n]*)"
        ),
        content_repeat=0,
    )
    GFN1_CHARGE_HEADER = MolOPPattern(
        content_pattern=(_LINE + r"Mulliken/CM5 charges\s+n\(s\)\s+n\(p\)\s+n\(d\)\s*$"),
        content_repeat=0,
    )
    GFN1_CHARGE_ROW = MolOPPattern(
        content_pattern=(
            rf"^\s*(?P<index>\d+)(?P<symbol>[A-Za-z]{{1,3}})\s+"
            rf"(?P<mulliken>{XTB_FLOAT_PATTERN})\s+"
            rf"(?P<cm5>{XTB_FLOAT_PATTERN})(?=\s|$)"
        )
    )
    GFN2_CHARGE_HEADER = MolOPPattern(
        content_pattern=_LINE + r"#\s+Z\s+(?:sym\s+)?covCN\s+q\s+C6AA",
        content_repeat=0,
    )
    GFN2_CHARGE_ROW = MolOPPattern(
        content_pattern=(
            rf"^\s*(?P<index>\d+)\s+(?P<atomic_number>\d+)\s+(?P<symbol>[A-Za-z]{{1,3}})\s+{XTB_FLOAT_PATTERN}\s+"
            rf"(?P<charge>{XTB_FLOAT_PATTERN})(?=\s|$)"
        )
    )
    TBLITE_CHARGE_HEADER = MolOPPattern(
        content_pattern=_LINE + r"Atomic charges and shell populations \(in atomic units\):[ \t]*$",
        content_repeat=0,
    )
    PTB_CHARGE_HEADER = MolOPPattern(
        content_pattern=_LINE
        + r"\* Atomic partial charges \(q\)[ \t]+Shell populations \(p\)[ \t]*$",
        content_repeat=0,
    )
    PTB_CHARGE_ROW = MolOPPattern(
        content_pattern=(
            rf"^[ \t]*(?P<index>\d+)[ \t]+(?P<symbol>[A-Za-z]{{1,3}})"
            rf"[ \t]+(?P<ptb>{XTB_FLOAT_PATTERN})(?P<shells>(?:[ \t]+{XTB_FLOAT_PATTERN})+)[ \t]*$"
        )
    )
    TBLITE_SPIN_HEADER = MolOPPattern(
        content_pattern=_LINE + r"Atomic and shell magnetization \(in atomic units\):[ \t]*$",
        content_repeat=0,
    )
    TBLITE_ATOM_ROW = MolOPPattern(
        content_pattern=(
            rf"^[ \t]*(?P<index>\d+)[ \t]+(?P<atomic_number>\d+)[ \t]+(?P<symbol>[A-Za-z]{{1,3}})"
            rf"[ \t]+(?P<value>{XTB_FLOAT_PATTERN})(?P<shells>(?:[ \t]+{XTB_FLOAT_PATTERN})+)[ \t]*$"
        )
    )
    SPIN_ORBITAL_HEADER = MolOPPattern(
        content_pattern=(
            r"(?im)^[ \t]*(?P<spin>alpha|beta)[ \t]+#[ \t]+Occupation[ \t]+Energy/Eh[ \t]+Energy/eV[ \t]*$"
        ),
        content_repeat=0,
    )
    MODERN_ORBITAL_HEADER = MolOPPattern(
        content_pattern=(
            _LINE + r"(?:\*[ \t]*Orbital Energies and Occupations|"
            r"#[ \t]+Occupation[ \t]+Energy/Eh[ \t]+Energy/eV)[ \t]*\r?$"
        ),
        content_repeat=0,
    )
    ATOMIC_ORBITAL_COUNT = MolOPPattern(
        content_pattern=r"(?im)(?<=^[ \t]*:?[ \t]*)#[ \t]+atomic orbitals[ \t]+(?P<value>\d+)[ \t]*:?[ \t]*\r?$",
        content_repeat=0,
    )
    MODERN_ORBITAL_ROW = MolOPPattern(
        content_pattern=(
            rf"^[ \t]*(?P<index>\d+)[ \t]+(?:(?P<occupancy>{XTB_FLOAT_PATTERN})[ \t]+)?"
            rf"(?P<hartree>{XTB_FLOAT_PATTERN})[ \t]+(?P<ev>{XTB_FLOAT_PATTERN})"
            r"(?:[ \t]+\((?P<frontier>HOMO|LUMO)\))?[ \t]*$"
        )
    )
    HL_GAP = MolOPPattern(content_pattern=r"(?im)^\s*HL-Gap\b")
    LEGACY_ORBITAL_HEADER = MolOPPattern(
        content_pattern=_LINE + r"eigenvalues\s*$",
        content_repeat=0,
    )
    SCC_ENERGY_HEADER = MolOPPattern(content_pattern=r"(?im)^\s*SCC energy\s*:")
    LEGACY_ORBITAL_ROW = MolOPPattern(
        content_pattern=r"(?im)^[ \t]*(?P<label>#|occ\.|eps)[ \t]*:(?P<values>.*)$",
        content_repeat=0,
    )
    LEGACY_ORBITAL_VALUES = MolOPPattern(
        content_pattern=rf"^{XTB_FLOAT_PATTERN}(?:[ \t]+{XTB_FLOAT_PATTERN})*$"
    )
    DIPOLE_HEADERS = _rows(
        r"molecular dipole:",
        r"dipole moment from electron density \(au\)",
        r"Atomic dipole moments \(in atomic units\):",
        r"molecular dipole moment \(a\.u\.\)",
    )
    TBLITE_DIPOLE = MolOPPattern(content_pattern=r"(?im)^[ \t]*total[ \t]+(?P<values>[^\r\n]+)$")
    QUADRUPOLE_HEADER = MolOPPattern(content_pattern=r"(?im)^[ \t]*molecular quadrupole\b")
    DIPOLE = MolOPPattern(
        content_pattern=r"(?im)^[ \t]*full:[ \t]*(?P<values>[^\r\n]*)",
        content_repeat=0,
    )
    DENSITY_DIPOLE = MolOPPattern(
        content_pattern=(
            r"(?im)^[ \t]*dipole moment from electron density \(au\)[ \t]*\r?\n"
            r"[ \t]*X[ \t]+Y[ \t]+Z[ \t]*\r?\n"
            rf"[ \t]*(?P<x>{XTB_FLOAT_PATTERN})[ \t]+(?P<y>{XTB_FLOAT_PATTERN})"
            rf"[ \t]+(?P<z>{XTB_FLOAT_PATTERN})[ \t]+total \(Debye\):[ \t]+"
            rf"(?P<total>{XTB_FLOAT_PATTERN})[ \t]*\r?$"
        ),
        content_repeat=0,
    )
    VIP = MolOPPattern(
        content_pattern=r"(?im)delta SCC IP \(eV\):[ \t]*(?P<value>\S*)",
        content_repeat=0,
    )
    VEA = MolOPPattern(
        content_pattern=r"(?im)delta SCC EA \(eV\):[ \t]*(?P<value>\S*)",
        content_repeat=0,
    )
    GEI = MolOPPattern(
        content_pattern=r"(?im)Global electrophilicity index \(eV\):[ \t]*(?P<value>\S*)",
        content_repeat=0,
    )
    FUKUI_HEADER = MolOPPattern(
        content_pattern=_LINE + r"#\s+f\(\+\)\s+f\(-\)\s+f\(0\)\s*$",
        content_repeat=0,
    )
    FUKUI_ROW = MolOPPattern(
        content_pattern=(
            rf"^\s*(?P<index>\d+)(?P<symbol>[A-Za-z]{{1,3}})\s+"
            rf"(?P<positive>{XTB_FLOAT_PATTERN})\s+"
            rf"(?P<negative>{XTB_FLOAT_PATTERN})\s+"
            rf"(?P<zero>{XTB_FLOAT_PATTERN})\s*$"
        )
    )


xtb_output_patterns = XTBOutputPatterns()


__all__ = ["XTB_FLOAT_PATTERN", "XTBOutputPatterns", "xtb_output_patterns"]
