"""Project explicit CP2K method and kind assignments onto common QM fields."""

from typing import Any

from molop.io.base_models.DataClasses import QMBasisSet, QMModelChemistry
from molop.io.codec_exceptions import ParseError
from molop.io.logic.cp2k.input.locators import Section
from molop.structure.utils import pt


def _basis_sets(subsystem: Section, labels: list[str], atoms: list[int]) -> list[QMBasisSet]:
    indices: dict[str, list[int]] = {}
    for i, label in enumerate(labels):
        indices.setdefault(label.upper(), []).append(i)
    result = []
    for kind in subsystem.sections("KIND"):
        label = kind.arguments[0]
        if not (rows := indices.get(label.upper())):
            continue
        for entry in kind.records:
            key = entry[0].upper()
            if key not in {"BASIS_SET", "POTENTIAL"}:
                continue
            if len(entry) < 2:
                raise ParseError(f"Missing CP2K {key} for kind {label}")
            if key == "POTENTIAL":
                if entry[1].upper() in {"ALL", "CNEO"}:
                    continue
                role = "pseudopotential"
            elif entry[-1].upper() == "NONE":
                continue
            elif len(entry) == 2 or entry[1].upper() == "ORB":
                role = "orbital"
            else:
                role = "auxiliary"
            result.append(
                QMBasisSet(
                    name=entry[-1],
                    role=role,
                    scope="atom",
                    atom_indices=rows,
                    element_symbols=[pt.GetElementSymbol(atoms[rows[0]])],
                    raw=" ".join(entry),
                    options={"kind": label, "qualifiers": list(entry[1:-1])},
                )
            )
    return result


def _global_basis(items: list[QMBasisSet], role: str, size: int) -> str | None:
    assigned = [item for item in items if item.role == role]
    names = {item.name for item in assigned}
    if len(names) == 1 and len({i for item in assigned for i in item.atom_indices}) == size:
        return names.pop()
    return None


def chemistry(force_eval: Section, labels: list[str], atoms: list[int]) -> QMModelChemistry:
    dft = force_eval.section("DFT")
    engine = force_eval.scalar("METHOD", default="QS").upper()
    options: dict[str, Any] = {"force_eval_method": engine}
    keywords = [f"METHOD {engine}"]
    functional = None
    spin = None
    method = engine
    if dft.start >= 0:
        scheme = dft.section("QS").scalar("METHOD", default="GPW").upper()
        options["qs_method"] = scheme
        if guess := dft.section("SCF").scalar("SCF_GUESS"):
            options["scf_guess"] = guess.upper()
        method = "DFT" if scheme in {"GPW", "GAPW", "GAPW_XC"} else scheme
        options["basis_set_files"] = [
            " ".join(row[1:]) for row in dft.records if row[0].upper() == "BASIS_SET_FILE_NAME"
        ]
        if potential_file := dft.scalar("POTENTIAL_FILE_NAME"):
            options["potential_file"] = potential_file
        if dft.enabled("ROKS", "RESTRICTED_OPEN_KOHN_SHAM"):
            spin = "RO"
        else:
            spin = (
                "U"
                if dft.enabled("UKS", "UNRESTRICTED_KOHN_SHAM", "LSD", "SPIN_POLARIZED")
                else "R"
            )
        xc = dft.section("XC").section("XC_FUNCTIONAL")
        if len(xc.arguments) > 1:
            raise ParseError("Expected a single CP2K XC_FUNCTIONAL shortcut")
        shortcut = xc.arguments[0].upper() if xc.arguments else "NO_SHORTCUT"
        components = [
            section.name
            for section in xc.children
            if not section.arguments
            or section.arguments[0].upper() not in {"F", "FALSE", "OFF", ".FALSE.", "0"}
        ]
        if components:
            options["xc_components"] = components
        if shortcut != "NO_SHORTCUT":
            functional = shortcut
        elif len(components) == 1:
            functional = components[0]
        if functional:
            keywords.append(f"XC_FUNCTIONAL {functional}")
    items = _basis_sets(force_eval.section("SUBSYS"), labels, atoms)
    return QMModelChemistry(
        method_family=method,
        method=method,
        functional=functional,
        basis_set=_global_basis(items, "orbital", len(atoms)),
        auxiliary_basis_set=_global_basis(items, "auxiliary", len(atoms)),
        basis_sets=items,
        spin_treatment=spin,
        raw_keywords="\n".join(keywords),
        options=options,
    )
