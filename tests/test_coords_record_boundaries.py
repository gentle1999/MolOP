"""Regressions for coordinate readers and structure writers at record boundaries."""

from __future__ import annotations

import numpy as np
import pytest
from _helpers_export import CML_ENGINES
from rdkit import Chem

from molop import AutoFileParser, AutoParser, AutoTextParser
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.coords.parsers.SDFFileParser import SDFFileParserMemory


def _v3000(atom: str) -> str:
    block = Chem.MolToV3KMolBlock(Chem.MolFromSmiles("CO"))
    return "\n".join(
        "M  V30 " + atom if row.startswith("M  V30 1 C ") else row for row in block.splitlines()
    )


@pytest.mark.parametrize("value", ["1.2.3", "1.2bad", "2E+", "x", "NaN", "1e999", "0x10", "1_3"])
def test_v3000_coordinates_must_be_complete_decimal_numbers(value):
    with pytest.raises(FormatMismatchError):
        SDFFileParserMemory().parse(_v3000(f"1 C 0 {value} 1 0"))


@pytest.mark.parametrize(
    "field", ["CHG=256", "CHG=-129", "CHG=", "MASS=65536", "MASS=-1", "RAD=", "RAD=7"]
)
def test_v3000_rejects_lossy_electronic_fields(field):
    with pytest.raises(FormatMismatchError):
        SDFFileParserMemory().parse(_v3000(f"1 C 0 1 2 0 {field}"))


@pytest.mark.parametrize("end", ["\n", "\r\n", "\r"])
def test_v3000_continuations_and_signed_fields_preserve_the_source(end):
    source = _v3000("1 C 1.5D+02 2E-3 +3. 7 CHG=+1 -\nM  V30 MASS=13")
    source += "\n>  <note>\nM  V30 CHG=256\n\n$$$$"
    source = source.replace("\n", end)
    frame = SDFFileParserMemory(capture_source_evidence=True).parse(source)[0]
    assert frame.frame_content == source
    assert frame.charge == 1
    np.testing.assert_allclose(frame.coords.m[0], [150, 0.002, 3])
    assert frame.rdmol.GetAtomWithIdx(0).GetIsotope() == 13
    assert frame.rdmol.GetAtomWithIdx(0).GetAtomMapNum() == 7
    assert frame.rdmol.GetProp("note") == "M  V30 CHG=256"


def test_v3000_cannot_discard_an_entire_bond_table():
    block = _v3000("1 C 0 1 2 0").replace("COUNTS 2 1", "COUNTS 2 0")
    with pytest.raises(FormatMismatchError):
        SDFFileParserMemory().parse(block)


@pytest.mark.parametrize("v3000", [False, True])
def test_signed_counts_bond_types_and_indices_keep_the_original_order(v3000):
    block = Chem.MolToMolBlock(Chem.MolFromSmiles("C=O"), forceV3000=v3000)
    if v3000:
        block = (
            block.replace("COUNTS 2 1", "COUNTS +2 +1")
            .replace("M  V30 1 C ", "M  V30 +1 C ")
            .replace("M  V30 1 2 1 2", "M  V30 +1 +2 +1 +2")
        )
    else:
        lines = block.splitlines()
        lines[3] = " +2 +1" + lines[3][6:]
        lines[6] = " +1 +2 +2" + lines[6][9:]
        block = "\n".join(lines)
    source = SDFFileParserMemory(capture_source_evidence=True).parse(block)
    assert source[0].frame_content == block
    assert source[0].rdmol.GetBondWithIdx(0).GetBondType() == Chem.BondType.DOUBLE
    reread = SDFFileParserMemory().parse(source.format_transform("sdf"))
    assert reread[0].bonds == source[0].bonds


@pytest.mark.parametrize("value", ["", "-1", "1x", "2.", "999"])
def test_v2000_invalid_bond_types_cannot_turn_into_unspecified_bonds(value):
    source = Chem.MolToMolBlock(Chem.MolFromSmiles("CO")).splitlines()
    source[6] = source[6][:6] + value.rjust(3) + source[6][9:]
    with pytest.raises(FormatMismatchError):
        SDFFileParserMemory().parse("\n".join(source))


@pytest.mark.parametrize(
    "row", ["1.1 1 1 2", "1 2x 1 2", "1 1e3 1 2", "1 1 1.0 2", "1 1 1 3", "1 1 2 2"]
)
def test_v3000_rejects_invalid_bond_records(row):
    block = _v3000("1 C 0 1 2 0").replace("M  V30 1 1 1 2", "M  V30 " + row)
    with pytest.raises(FormatMismatchError):
        SDFFileParserMemory().parse(block)


@pytest.mark.parametrize(
    "atom",
    [
        "1.0 C 0 1 2 0",
        "2 C 0 1 2 0",
        "1 C 0 1 2 0 chg=257",
        "1 C 0 1 2 0 Mass=65536",
        "1 C 0 1 2 0 CHG=1 chg=2",
    ],
)
def test_v3000_validates_indices_and_case_insensitive_electronic_fields(atom):
    with pytest.raises(FormatMismatchError):
        SDFFileParserMemory().parse(_v3000(atom))


def test_v3000_lowercase_charge_and_isotope_accept_an_explicit_plus():
    frame = SDFFileParserMemory().parse(_v3000("1 C 0 1 2 0 Chg=+1 mass=+13"))[0]
    assert frame.formal_charges == [1, 0]
    assert frame.rdmol.GetAtomWithIdx(0).GetIsotope() == 13


def test_v2000_conflicting_assignments_to_the_same_atom_are_not_last_wins():
    block = Chem.MolToMolBlock(Chem.MolFromSmiles("CO"))
    extra = "M  CHG  1   1   1\nM  CHG  1   1  -1\n"
    with pytest.raises(FormatMismatchError, match="Conflicting"):
        SDFFileParserMemory().parse(block.replace("M  END", extra + "M  END"))


@pytest.mark.parametrize("engine", ["rdkit", "openbabel"])
def test_sdf_writer_cannot_silently_lower_a_quadruple_bond(engine, tmp_path):

    source = AutoTextParser("[Mo]$[Mo]", parser_detection="smi")
    options = {"file_path": tmp_path / "mol.sdf", "write_to_disk": True, "engine": engine}
    check = source.check_export("sdf", **options)
    assert not check.ok and "QUADRUPLE" in check.failure.message
    assert check == source.format_transform("sdf", return_report=True, **options)
    assert not list(tmp_path.iterdir())


def test_sdf_writer_preserves_hydrogen_bonds_as_v3000():
    mol = Chem.RWMol(Chem.MolFromSmiles("O.N"))
    mol.AddBond(0, 1, Chem.BondType.HYDROGEN)
    mol.UpdatePropertyCache(strict=False)
    block = Molecule.from_rdmol(mol.GetMol()).format_transform("sdf")
    assert "V3000" in block
    graph = SDFFileParserMemory().parse(block)[0].rdmol
    assert graph.GetBondWithIdx(0).GetBondType() == Chem.BondType.HYDROGEN


@pytest.mark.parametrize(
    "field",
    [
        "M  CHG  1   1 256",
        "M  CHG  1   1-129",
        "M  CHG  1   1 128",
        "M  CHG  1   1   1   2  -1",
        "M  ISO  1   1  -1",
    ],
)
def test_v2000_narrow_fields_cannot_wrap_or_disappear(field):
    molecule = Chem.MolToMolBlock(Chem.MolFromSmiles("CO"))
    with pytest.raises(FormatMismatchError):
        SDFFileParserMemory().parse(molecule.replace("M  END", field + "\nM  END"))


def test_v2000_multi_atom_charges_and_isotopes_are_local_to_the_record():
    first = Chem.MolToMolBlock(Chem.MolFromSmiles("[13CH3][NH3+].[Cl-]"))
    second = Chem.MolToMolBlock(Chem.MolFromSmiles("O"))
    model = SDFFileParserMemory().parse(first + ">  <note>\nM  CHG  1   1 256\n\n$$$$\n" + second)
    assert model[0].formal_charges == [0, 1, -1]
    assert model[0].rdmol.GetAtomWithIdx(0).GetIsotope() == 13
    assert model[1].formal_charges == [0]


@pytest.mark.parametrize("last", ["$$$$", "  $$$$  ", " $$$$\r\n", ""])
def test_sdf_last_field_never_consumes_the_record_terminator(last):
    first = Chem.MolToMolBlock(Chem.MolFromSmiles("O"))
    source = first + ">  <note>\nline 1\nline 2\n" + last
    model = SDFFileParserMemory().parse(source)
    assert model[0].rdmol.GetProp("note") == "line 1\nline 2"
    output = model.format_transform("sdf")
    assert output.splitlines().count("$$$$") == 1
    assert SDFFileParserMemory().parse(output)[0].rdmol.GetProp("note") == "line 1\nline 2"


@pytest.mark.parametrize("engine", ["rdkit", "openbabel"])
@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("_Name", "second\nline"),
        ("_Name", "$$$$"),
        ("_Name", "A\u2028B"),
        ("batch", "a\n\nb"),
        ("batch", "a\n$$$$\nb"),
        ("batch", "a\0b"),
        ("a\u2028b", "1"),
    ],
)
def test_sdf_writer_cannot_drop_fields_or_emit_spurious_records(engine, key, value):
    mol = Chem.MolFromSmiles("CC")
    mol.SetProp(key, value)
    with pytest.raises(ValueError, match="SDF"):
        Molecule.from_rdmol(mol).format_transform("sdf", engine=engine)


@pytest.mark.parametrize("fmt", ["xyz", "smi", "sdf"])
@pytest.mark.parametrize("end", ["\n", "\r\n", "\r"])
def test_unknown_extension_preserves_first_and_last_across_bom_and_blank_lines(tmp_path, fmt, end):

    if fmt == "xyz":
        records = ["1\nfirst\nHe 1 2 3\n", "1\nlast\nNe 4 5 6\n"]
    elif fmt == "smi":
        records = ["[He] first\n", "[Ne] last\n"]
    else:
        records = [Chem.SDWriter.GetText(Chem.MolFromSmiles(token)) for token in ("[He]", "[Ne]")]
    path = tmp_path / "mixed.unknown"
    source = "\ufeff" + "\n".join(records).rstrip()
    path.write_bytes(source.replace("\n", end).encode())
    for last in (False, True):
        model = AutoFileParser(path, only_last_frame=last)
        assert model.detected_format_id == fmt
        assert len(model) == 1
        assert model[0].atoms == ([10] if last else [2])
        if fmt == "xyz":
            np.testing.assert_allclose(model[0].coords.m[0], [4, 5, 6] if last else [1, 2, 3])


@pytest.mark.parametrize("fmt", ["sdf", "smi"])
def test_unknown_extension_last_record_cannot_silently_return_previous_molecule(tmp_path, fmt):

    first = Chem.SDWriter.GetText(Chem.MolFromSmiles("CO")) if fmt == "sdf" else "CO\n"
    path = tmp_path / "truncated.unknown"
    path.write_text(first + "not_a_valid_record\n")
    assert AutoFileParser(path)[0].atoms == [6, 8]
    with pytest.raises(ValueError):
        AutoFileParser(path, only_last_frame=True)


@pytest.mark.parametrize(
    "last",
    ["2\nlast\nC 1 2 3", "1\nlast\nC 1 2 3e+", "C 1 2 3"],
)
def test_broken_xyz_last_row_must_not_be_mistaken_for_smiles(tmp_path, last):

    path = tmp_path / "broken.unknown"
    path.write_text("1\nfirst\nO 0 0 0\n" + last)
    assert AutoFileParser(path)[0].atoms == [8]
    with pytest.raises(ValueError):
        AutoFileParser(path, only_last_frame=True)


def test_xyz_numeric_elements_arent_misread_as_a_legacy_mol_counts_line(tmp_path):

    path = tmp_path / "numeric.unknown"
    path.write_text("2\ntwo\n6 0 0 0\n17 123 456 789")
    model = AutoFileParser(path)
    assert model.detected_format_id == "xyz"
    assert model[0].atoms == [6, 17]
    np.testing.assert_array_equal(model[0].coords.m[1], [123, 456, 789])


@pytest.mark.parametrize("first", ["[Fe+256]", "[#257]"])
def test_smiles_first_record_range_check_also_applies_in_last_frame_mode(first):
    from molop.io.logic.coords.parsers.SMIFileParser import SMIFileParserMemory

    with pytest.raises(FormatMismatchError):
        SMIFileParserMemory(only_last_frame=True).parse(first + "\nO")


@pytest.mark.parametrize("engine", CML_ENGINES)
def test_cml_reports_only_selected_coordination_features(engine):

    source = AutoTextParser(
        "[Pt@SP3](F)(Cl)(Br)I\n[NH3]->[Cu+2]\nF[C@@H](Cl)Br",
        parser_detection="smi",
    )
    assert not source.check_export("cml", frame=-1, engine=engine).warnings
    with pytest.warns(RuntimeWarning, match="coordination stereochemistry"):
        checked = source.check_export("cml", frame=[0, 1, 0], engine=engine)
    with pytest.warns(RuntimeWarning, match="dative bonds"):
        actual = source.format_transform("cml", frame=[0, 1, 0], engine=engine, return_report=True)
    assert actual.ok and checked.ok
    assert checked.warnings == actual.warnings
    assert len(actual.warnings) == 1
    assert actual.warnings[0].code == "cml_coordination"
    assert actual.warnings[0].fields == ("coordination_stereochemistry", "dative_bonds")
    with pytest.warns(RuntimeWarning, match="dative bonds"):
        outcome = source[1].check_export("cml", engine=engine)
    assert outcome.warnings[0].fields == ("dative_bonds",)


def test_cml_report_does_not_probe_a_missing_graph():
    from molop.io.export_report import export_warnings

    frame = AutoTextParser("1\nexample\nHe 0 0 0", parser_detection="xyz")[0]
    assert frame.topology_reconstruction_status is None
    assert not export_warnings("cml", [frame], {})
    assert frame.topology_reconstruction_status is None


def _v2000_with_field(start, end, value):
    lines = Chem.MolToMolBlock(Chem.MolFromSmiles("C.O")).splitlines()
    lines[4] = lines[4][:start] + value.rjust(end - start) + lines[4][end:]
    return "\n".join(lines)


@pytest.mark.parametrize(
    ("start", "end", "value"),
    [
        (0, 10, "-1-2"),
        (10, 20, "-1+2"),
        (36, 39, "-1"),
        (36, 39, "8"),
        (36, 39, "3+"),
        (60, 63, "-1"),
    ],
)
def test_v2000_rejects_malformed_fixed_fields(start, end, value):
    with pytest.raises(FormatMismatchError):
        SDFFileParserMemory().parse(_v2000_with_field(start, end, value))


def test_v2000_explicit_plus_sign_preserves_charge_isotope_and_radical():
    source = _v2000_with_field(60, 63, "+7").replace(
        "M  END", "M  CHG  1   1  +1\nM  ISO  1   1 +13\nM  RAD  1   2  +2\nM  END"
    )
    model = SDFFileParserMemory().parse(source)
    assert model[0].formal_charges == [1, 0]
    assert model[0].formal_num_radicals == [0, 1]
    atom = model[0].rdmol.GetAtomWithIdx(0)
    assert atom.GetIsotope() == 13
    assert atom.GetAtomMapNum() == 7


def test_v2000_inline_doublet_does_not_cancel_a_neighbors_charge():
    lines = _v2000_with_field(36, 39, "4").splitlines()
    lines[5] = lines[5][:36] + " +3" + lines[5][39:]
    frame = SDFFileParserMemory().parse("\n".join(lines))[0]
    assert frame.formal_charges == [0, 1]
    assert frame.formal_num_radicals == [1, 0]
    assert frame.multiplicity == 2
    # Explicit M  CHG and M  RAD records supersede the inline charge codes.
    lines.insert(-1, "M  CHG  1   2  -1")
    frame = SDFFileParserMemory().parse("\n".join(lines))[0]
    assert frame.formal_charges == [0, -1]
    assert frame.formal_num_radicals == [0, 0]


@pytest.mark.parametrize("level,smiles", [("atom", "CCC"), ("bond", "CCCC")])
def test_malformed_property_cannot_hide_later_columns_or_records(tmp_path, level, smiles):
    molecule = Chem.MolFromSmiles(smiles)
    molecule.SetProp(f"{level}.dprop.too_long", "0 1 2 3")
    molecule.SetProp(f"{level}.iprop.overflow", "1 2147483648 2")
    molecule.SetProp(f"{level}.bprop.invalid", "0 2 1")
    molecule.SetProp(f"{level}.iprop.count", "-2 n/a 3")
    molecule.SetProp(f"{level}.bprop.mask", "1 0 n/a")
    molecule.SetProp(f"{level}.prop.site.label", "[?] A ? B")
    molecule.SetProp("source", "first")
    next_mol = Chem.MolFromSmiles("O")
    next_mol.SetProp("source", "second")
    path = tmp_path / "mixed-properties.sdf"
    path.write_text(Chem.SDWriter.GetText(molecule) + Chem.SDWriter.GetText(next_mol))
    first, second = AutoParser(path, n_jobs=1)[0]
    assert second.rdmol.GetProp("source") == "second"
    restored = AutoTextParser(first.format_transform("sdf"), parser_detection="sdf")[0]
    for graph in [first.rdmol, restored.rdmol]:
        assert graph.GetProp("source") == "first"
        assert graph.GetProp(f"{level}.dprop.too_long") == "0 1 2 3"
        a, b, c = graph.GetAtoms() if level == "atom" else graph.GetBonds()
        assert a.GetIntProp("count") == -2 and c.GetIntProp("count") == 3
        assert a.GetBoolProp("mask") and not b.GetBoolProp("mask")
        assert a.GetProp("site.label") == "A" and c.GetProp("site.label") == "B"
        assert not b.HasProp("count") and not c.HasProp("mask") and not b.HasProp("site.label")
        for name in ("too_long", "overflow", "invalid"):
            assert not any(site.HasProp(name) for site in (a, b, c))


def test_openbabel_sdf_preserves_padding_in_data_fields():
    mol = Chem.MolFromSmiles("CO")
    mol.SetProp("fixed", "  A  B  ")
    model = Molecule.from_rdmol(mol)
    with pytest.warns(UserWarning, match="inconsistent SDF"):
        result = model.format_transform("sdf", engine="openbabel")
    assert SDFFileParserMemory().parse(result)[0].rdmol.GetProp("fixed") == "  A  B  "


@pytest.mark.parametrize("first", ["2.0\nexample\nO 0 0 0", "not_SMILES", "[Fe+256]"])
def test_openbabel_last_record_requires_a_recognizable_first_record(tmp_path, first):

    path = tmp_path / "ambiguous.unknown"
    path.write_text(first + "\nC 1 2 3")
    with pytest.raises(ValueError):
        AutoFileParser(path, only_last_frame=True)


def test_openbabel_projects_extended_xyz_fields_and_preserves_electronic_state(tmp_path):

    path = tmp_path / "extended.unknown"
    path.write_text(
        "\ufeff1\r\ncharge -1 multiplicity 2 Properties=forces:R:3:pos:R:3:Z:I:1\r\n"
        "0 1 2 3 -4D+00 5 17",
        encoding="utf-8",
        newline="",
    )
    frame = AutoFileParser(path)[0]
    assert frame.atoms == [17]
    np.testing.assert_array_equal(frame.coords.m, [[3, -4, 5]])
    assert (frame.charge, frame.multiplicity) == (-1, 2)


def test_xyz_writer_does_not_collapse_small_scientific_coordinates_to_zero():

    frame = AutoTextParser("1\nsmall\nHe 1e-12 -2.56D-30 0.183", parser_detection="xyz")[0]
    rendered = frame.format_transform("xyz")
    restored = AutoTextParser(rendered, parser_detection="xyz")[0]
    np.testing.assert_array_equal(restored.coords.m, frame.coords.m)


@pytest.mark.parametrize("fmt", ["pdb", "mol2"])
@pytest.mark.parametrize("suffix", ["known", "unknown"])
def test_openbabel_bom_must_not_drop_the_first_atom_or_first_model(tmp_path, fmt, suffix):
    from openbabel import pybel

    if fmt not in pybel.informats:
        pytest.skip(f"Open Babel {fmt} plugin is unavailable")
    if fmt == "pdb":
        text = (
            "HETATM    1  O   HOH     1       0.900   0.600   0.300  1.00  0.00           O  \n"
            "HETATM    2  H   HOH     1       1.600   0.000   0.300  1.00  0.00           H  \n"
            "ENDMDL\nMODEL        2\n"
            "HETATM    1  C   UNL     1       1.200   3.400   5.600  1.00  0.00           C  \n"
            "ENDMDL\nEND\n"
        )
    else:
        text = (
            "@<TRIPOS>MOLECULE\nfirst\n2 1 0 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n"
            "1 O 0.9 0.6 0.3 O.3\n2 H 1.6 0 0.3 H\n@<TRIPOS>BOND\n1 1 2 1\n"
            "@<TRIPOS>MOLECULE\nlast\n1 0 0 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n"
            "1 C 1.2 3.4 5.6 C.3\n@<TRIPOS>BOND\n"
        )
    path = tmp_path / ("molecule." + (fmt if suffix == "known" else "unknown"))
    path.write_bytes(text.replace("\n", "\r\n").encode("utf-8-sig"))
    first = AutoFileParser(path)
    assert first.detected_format_id == fmt
    assert first[0].atoms == [8, 1]
    np.testing.assert_allclose(first[0].coords.m[0], [0.9, 0.6, 0.3])
    last = AutoFileParser(path, only_last_frame=True)
    assert last[0].atoms == [6]
    np.testing.assert_allclose(last[0].coords.m[0], [1.2, 3.4, 5.6])
