# pyright: reportPrivateUsage=false

import numpy as np
import pytest
from rdkit import Chem

from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.coords.frame_parsers.SDFFileFrameParser import SDFFileFrameParserMemory
from molop.io.logic.coords.frame_parsers.SMIFileFrameParser import SMIFileFrameParserMemory
from molop.io.logic.coords.frame_parsers.XYZFileFrameParser import XYZFileFrameParserMemory
from molop.io.logic.coords.parsers.SDFFileParser import SDFFileParserMemory
from molop.io.logic.coords.parsers.SMIFileParser import SMIFileParserMemory
from molop.io.logic.coords.parsers.XYZFileParser import XYZFileParserMemory


def test_xyz_frame_parser_builds_model_parse_result() -> None:
    block = "\n".join(
        [
            "3",
            "charge -1 multiplicity 2",
            "O 0.000000 0.000000 0.000000",
            "H 0.957200 0.000000 0.000000",
            "H -0.239987 0.927297 0.000000",
        ]
    )

    result = XYZFileFrameParserMemory()._parse_block_to_result(block)
    data = result.model_data()

    assert isinstance(result, ModelParseResult)
    assert data["comment"] == "charge -1 multiplicity 2"
    assert data["atoms"] == [8, 1, 1]
    assert data["charge"] == -1
    assert data["multiplicity"] == 2
    assert data["coords"].m.shape == (3, 3)


def test_xyz_reads_complete_numbers_only_from_coordinate_rows() -> None:
    source = "2\nH 9.0 9.0 9.0\nC 0 -.5 +1.25e-3\nO 2. +3.5D+1 -1.2345678901 extra\n"
    frame = XYZFileParserMemory().parse(source)[-1]
    assert frame.atoms == [6, 8]
    np.testing.assert_allclose(
        frame.coords.m_as("angstrom"),
        [[0, -0.5, 0.00125], [2, 35, -1.2345678901]],
        rtol=1e-12,
    )


def test_xyz_declared_columns_follow_each_frame_and_writer_projects_coordinates():
    source = (
        '2\ncharge -1 multiplicity 2 note="old Properties=xyz" '
        'Properties = "species:S:1:forces:R:3:pos:R:3" energy=-42\n'
        "Cl 1 2 3 -.5 4d-1 2.\n"
        "H 7 8 9 +1.2 3 4\n"
        "1\nProperties=mask:L:1:pos:R:3:Z:I:1:species:S:1\n"
        "T 9 8 7 8 o\n"
        "1\nProperties=pos:R:3:Z:I:1\n"
        "2 3 4 6"
    )
    frames = XYZFileParserMemory().parse(source)
    assert [frame.atoms for frame in frames] == [[17, 1], [8], [6]]
    np.testing.assert_allclose(frames[0].coords.m, [[-0.5, 0.4, 2], [1.2, 3, 4]])
    np.testing.assert_allclose(frames[1].coords.m, [[9, 8, 7]])
    np.testing.assert_allclose(frames[2].coords.m, [[2, 3, 4]])
    assert frames[0].comment == source.splitlines()[1]
    rendered = frames.format_transform("xyz", frame="all")
    assert rendered.splitlines()[1] == (
        'comment charge -1 multiplicity 2 note="old Properties=xyz" '
        "Properties=species:S:1:pos:R:3 energy=-42"
    )
    assert rendered.count("Properties=species:S:1:pos:R:3") == 3
    restored = XYZFileParserMemory().parse(rendered)
    for original, reread in zip(frames, restored, strict=True):
        assert reread.atoms == original.atoms
        assert (reread.charge, reread.multiplicity) == (original.charge, original.multiplicity)
        np.testing.assert_allclose(reread.coords.m, original.coords.m)


@pytest.mark.parametrize(
    ("schema", "row"),
    [
        ("species:S:1:forces:R:3", "H 1 2 3"),
        ("species:S:1:pos:R:2", "H 1 2 3"),
        ("species:S:1:pos:R:3:extra:I:1", "H 1 2 3"),
        ("species:S:1:pos:R:3", "H 1 2 3 4"),
        ("species:S:1:pos:R:3:Z:I:1", "H 1 2 3 6"),
        ("Z:I:1:pos:R:3", "H 1 2 3"),
        ("Z:I:1:pos:R:3", "257 1 2 3"),
        ("species:S:1:pos:R:3:other:K:1", "H 1 2 3 4"),
        ("species:S:1:pos:R:3:other:I:0", "H 1 2 3"),
        ("species:S:1:pos:R:3:other:I", "H 1 2 3"),
        ("species:S:1:pos:R:3:pos:R:3", "H 1 2 3 4 5 6"),
        ("species:S:1:pos:R:3 Properties=species:S:1:pos:R:3", "H 1 2 3"),
        ('"species:S:1:pos:R:3', "H 1 2 3"),
        ("species:S:1:f:R:3:pos:R:3", "H 1 2 3 4 5 1e999"),
    ],
)
def test_xyz_declared_columns_cannot_fall_back_to_first_four_fields(schema, row):
    with pytest.raises(FormatMismatchError):
        XYZFileParserMemory().parse(f"1\nProperties={schema}\n{row}\n")


def test_xyz_writer_projects_supplied_properties_and_keeps_plain_comments():
    frame = XYZFileParserMemory().parse('1\nnote="past Properties=ignored"\nH 1 2 3 extra')[0]
    assert frame.format_transform("xyz").splitlines()[1] == 'comment note="past Properties=ignored"'
    output = frame.format_transform("xyz", comment="Properties=pos:R:3:species:S:1")
    assert output.splitlines()[1] == "comment Properties=species:S:1:pos:R:3"
    with pytest.raises(FormatMismatchError, match="Properties"):
        frame.format_transform("xyz", comment="Properties=species:S:1:forces:R:3")


@pytest.mark.parametrize("bad_row", ["H 1.0 2.0 3.0e-", "H 1.0 2.0 3.0bad", "H 1.0 2.0"])
def test_xyz_does_not_substitute_comment_for_malformed_atom(bad_row: str) -> None:
    with pytest.raises(FormatMismatchError):
        XYZFileParserMemory().parse(f"1\nH 0.0 0.0 0.0\n{bad_row}\n")


def test_xyz_writer_comment_preserves_charge_and_multiplicity_on_repeated_reads() -> None:
    source = "1\ncharge -1 multiplicity 2\nO 0 0 0\n"
    for _ in range(3):
        frame = XYZFileParserMemory().parse(source)[-1]
        assert (frame.charge, frame.multiplicity) == (-1, 2)
        source = frame.format_transform("xyz")
        assert source.splitlines()[1] == "comment charge -1 multiplicity 2"


@pytest.mark.parametrize(
    "comment",
    [
        "charge -1 multiplicity -2",
        "comment charge 1 multiplicity 1.5",
        "charge +2 multiplicity",
        "charge 0.1 multiplicity 2",
        "charge -1 multiplicity 2x",
    ],
)
def test_invalid_xyz_state_cannot_fall_back_to_neutral_singlet(comment):
    with pytest.raises(FormatMismatchError, match="multiplicity"):
        XYZFileParserMemory().parse(f"1\n{comment}\nCl 0 0 0\n")


def test_xyz_mixed_element_spelling_and_signed_multiplicity():
    source = "3\ncharge +1 multiplicity +2 note\n17 0 0 0\nCL 0 1 0\ncl 1 0 0\n"
    frame = XYZFileParserMemory().parse(source)[0]
    assert frame.atoms == [17, 17, 17]
    assert (frame.charge, frame.multiplicity) == (1, 2)
    assert frame.format_transform("xyz").splitlines()[1] == "comment charge 1 multiplicity 2 note"
    with pytest.raises(FormatMismatchError):
        XYZFileParserMemory().parse(source.replace("17 ", "119 "))
    with pytest.raises(FormatMismatchError):
        XYZFileParserMemory().parse("0_" + source)


@pytest.mark.parametrize("terminator", ["", "$$$$\n"])
def test_sdf_concatenated_mol_records_require_a_delimiter(terminator):
    first = Chem.MolToMolBlock(Chem.MolFromSmiles("CO"))
    second = Chem.MolToMolBlock(Chem.MolFromSmiles("N"))
    with pytest.raises(FormatMismatchError, match="delimiter"):
        SDFFileParserMemory().parse(first + second + terminator)
    source = first + ">  <note>\nM  END\n\n$$$$\n\n" + second + terminator
    parsed = SDFFileParserMemory(capture_source_evidence=True).parse(source)
    assert [frame.atoms for frame in parsed] == [[6, 8], [7]]
    assert parsed[0].rdmol.GetProp("note") == "M  END"
    assert parsed[-1].source_span.end_char == len(source)


@pytest.mark.parametrize(
    "parser,block",
    [
        (SDFFileFrameParserMemory, Chem.MolToMolBlock(Chem.MolFromSmiles("CCO"))),
        (SMIFileFrameParserMemory, "CCO ethanol"),
    ],
    ids=["sdf", "smi-first-token"],
)
def test_graph_frame_parser_builds_model_parse_result(parser, block):
    result = parser()._parse_block_to_result(block)
    data = result.model_data()

    assert isinstance(result, ModelParseResult)
    assert data["atoms"] == [6, 6, 8]
    assert data["charge"] == 0
    assert data["multiplicity"] == 1
    assert data["coords"].m.shape == (3, 3)
    assert len(data["bonds"]) == 2


def test_coords_file_parsers_need_no_empty_metadata_hook() -> None:
    parsers = [
        XYZFileParserMemory(),
        SDFFileParserMemory(),
        SMIFileParserMemory(),
    ]

    for parser in parsers:
        assert parser._parse_artifact_metadata("") is None
        assert not hasattr(parser, "_parse_metadata")
        assert not hasattr(parser, "_split_file")


@pytest.mark.parametrize("comment", ["charge -1 multiplicity 2 note", "note"])
def test_xyz_writer_uses_current_state_and_separates_large_coordinates(comment):
    source = "1\n" + comment + "\nO 0 -123456789 2\n"
    parsed = XYZFileParserMemory(forced_charge=1, forced_multiplicity=3).parse(source)
    output = parsed.format_transform("xyz")
    assert output.splitlines()[1] == "comment charge 1 multiplicity 3 note"
    copy = XYZFileParserMemory().parse(output)[0]
    assert (copy.charge, copy.multiplicity) == (1, 3)
    assert copy.coords.m[0, 1] == -123456789


def test_xyz_rejects_coordinate_overflow():
    with pytest.raises(FormatMismatchError, match="finite"):
        XYZFileParserMemory().parse("1\ncomment\nH 1e999 0 0\n")


@pytest.mark.parametrize(
    "smiles", ["[NH4+]", "[CH3]", "F[C@](Cl)(Br)I", "C/C=C/C", "[13CH3:5]C", "[Na+].[Cl-]"]
)
def test_provided_graph_survives_smi_and_sdf_roundtrip(smiles):
    expected = Chem.CanonSmiles(smiles, useChiral=True)
    model = SMIFileParserMemory().parse(smiles)
    for parsed in (model, SDFFileParserMemory().parse(model.format_transform("sdf"))):
        assert parsed[0].topology_reconstruction_status == "provided"
        assert parsed[0].to_canonical_SMILES() == expected
        assert parsed[0].format_transform("smi") == expected
        assert parsed.format_transform("smi") == expected


@pytest.mark.parametrize("engine", ["rdkit", "openbabel"])
def test_multi_sdf_writes_exactly_one_terminator_per_record(engine):
    model = SMIFileParserMemory().parse("CO\nCCO\n")
    rendered = model.format_transform("sdf", frame=[1, 0], engine=engine)
    assert rendered.count("$$$$") == 2
    assert rendered.rstrip().endswith("$$$$")
    parsed = SDFFileParserMemory().parse(rendered)
    assert [frame.to_canonical_SMILES() for frame in parsed] == ["CCO", "CO"]


def test_rdkit_sdf_preserves_title_and_sd_fields():
    mol = Chem.MolFromSmiles("CCO")
    mol.SetProp("_Name", "sample")
    mol.SetProp("batch_id", "a12")
    source = Chem.SDWriter.GetText(mol)
    parsed = SDFFileParserMemory().parse(source)
    parsed.release_file_content()
    copy = SDFFileParserMemory().parse(parsed.format_transform("sdf"))
    assert copy[0].rdmol.GetProp("_Name") == "sample"
    assert copy[0].rdmol.GetProp("batch_id") == "a12"


@pytest.mark.parametrize("suffix", ["", "\n1\nsecond\nHe 0 0 0\n"])
def test_xyz_does_not_silently_discard_atoms_beyond_declared_count(suffix):
    with pytest.raises(FormatMismatchError, match="more atoms"):
        XYZFileParserMemory().parse("1\nfirst\nC 0 0 0\nH 0 0 1\n" + suffix)


@pytest.mark.parametrize("text", ["1\ncharge 0 multiplicity 0\nC 0 0 0\n", "1\n\nXyz 2 3 4\n"])
def test_invalid_xyz_state_or_element_is_reported_as_format_mismatch(text):
    with pytest.raises(FormatMismatchError):
        XYZFileParserMemory().parse(text)


def test_wildcard_attachment_atoms_roundtrip_through_xyz_but_require_substitution_for_qm():
    from pathlib import Path

    from molop import AutoFileParser

    template = Path(__file__).parent / "test_files/substitution/four_anchor_replacement.mol"
    model = AutoFileParser(template)
    copy = XYZFileParserMemory().parse(model.format_transform("xyz"))[0]
    assert copy.atoms == model[0].atoms
    assert copy.atoms.count(0) == 4
    np.testing.assert_allclose(copy.coords.m, model[0].coords.m)
    for target, options in [("gjf", {}), ("orcainp", {"keywords": "HF"})]:
        with pytest.raises(ValueError, match="wildcard"):
            model.format_transform(target, **options)


@pytest.mark.parametrize("end", ["\n", "\r", "\r\n"])
def test_last_coordinate_frame_keeps_raw_offsets_across_blank_lines(end):
    mol = Chem.MolToMolBlock(Chem.MolFromSmiles("CO"))
    for parser_cls, first, last in (
        (XYZFileParserMemory, "1\nfirst\nH 0 0 0\n", "2\nlast\nC 1 0 0\nO 2 0 0"),
        (SMIFileParserMemory, "O water\n", "  CO methanol"),
        (SDFFileParserMemory, mol + "  $$$$ \n", mol.rstrip()),
    ):
        source = (first + "\n\n" + last).replace("\n", end)
        full = parser_cls(capture_source_evidence=True).parse(source)
        single = parser_cls(only_last_frame=True, capture_source_evidence=True).parse(source)
        assert len(full) == 2 and len(single) == 1
        assert single[0].atoms == [6, 8]
        assert single[0].source_span == full[-1].source_span
        assert single[0].file_frame_index == 1
        assert single[0].frame_content == source[single[0].source_span.start_char :]
        assert single.source_segments[0].captured_frame_indices == [1]
        assert not single.source_complete


def test_xyz_parser_can_be_reused_after_a_truncated_frame():
    parser = XYZFileParserMemory(only_last_frame=True, capture_source_evidence=True)
    good = "1\nmolecule\nC 0.0 0.0 0.0\n"
    with pytest.raises(FormatMismatchError, match="incomplete"):
        parser.parse(good + "2\ntruncated\nC 1 2 3\n")
    result = parser.parse(good)
    assert result.source_complete
    assert result[0].file_frame_index == 0
    assert result[0].source_span.start_char == 0


def test_single_xyz_frame_cannot_replace_a_broken_row_with_a_later_atom():
    with pytest.raises(FormatMismatchError, match="atom number"):
        XYZFileFrameParserMemory().parse("1\ncomment\nH 0 0\nO 1 2 3\n")


@pytest.mark.parametrize("comment", ["charge 0 multiplicity 0", "comment charge 1 multiplicity ?"])
def test_xyz_writer_rejects_unreadable_explicit_state(comment):
    model = XYZFileParserMemory().parse("1\nexample\nHe 1 2 3\n")
    with pytest.raises(ValueError, match="multiplicity"):
        model.format_transform("xyz", comment=comment)


@pytest.mark.parametrize("v3000", [True, False])
def test_sdf_rejects_empty_connection_table(v3000):
    empty = Chem.MolToMolBlock(Chem.Mol(), forceV3000=v3000)
    with pytest.raises(FormatMismatchError, match="mol block"):
        SDFFileParserMemory().parse(empty)


def test_sdf_rejects_non_finite_coordinates_before_graph_projection():
    source = Chem.MolToV3KMolBlock(Chem.MolFromSmiles("C"))
    with pytest.raises(FormatMismatchError):
        SDFFileParserMemory().parse(source.replace("0.000000", "NaN", 1))


@pytest.mark.parametrize("smiles", ["[65536C]", "[#257]", "[CH256]", "[Fe+256]", "C.[U-129]"])
def test_smiles_rejects_fields_that_would_wrap_in_rdkit(smiles):
    with pytest.raises(FormatMismatchError, match="range"):
        SMIFileParserMemory().parse(smiles)


@pytest.mark.parametrize(
    ("smiles", "atoms", "maps"),
    [
        ("[H]O[H]", [1, 8, 1], [0, 0, 0]),
        ("[H][C@](F)(Br)Cl", [1, 6, 9, 35, 17], [0, 0, 0, 0, 0]),
        ("[H:42]O[H:43]", [1, 8, 1], [42, 0, 43]),
        ("[#1:42]O[H]", [1, 8, 1], [42, 0, 0]),
        ("N[C@@]([H:17])(F)Cl", [7, 6, 1, 9, 17], [0, 0, 17, 0, 0]),
    ],
)
def test_smiles_and_sdf_keep_explicit_hydrogens(smiles, atoms, maps):
    model = SMIFileParserMemory().parse(smiles)
    canonical = model.format_transform("smi")
    for frame in (model[0], SDFFileParserMemory().parse(model.format_transform("sdf"))[0]):
        assert frame.atoms == atoms
        assert frame.coords.shape == (len(atoms), 3)
        assert [a.GetAtomMapNum() for a in frame.rdmol.GetAtoms()] == maps
        assert frame.format_transform("smi") == canonical
    restored = SMIFileParserMemory().parse(canonical)[0]
    assert sorted(restored.atoms) == sorted(atoms)
    assert sorted(a.GetAtomMapNum() for a in restored.rdmol.GetAtoms()) == sorted(maps)
    assert restored.format_transform("smi") == canonical
    if "@" in smiles:
        assert "@" in canonical


@pytest.mark.parametrize("smiles", ["[CH3:1234]C", "[1000C]", "[C-100]"])
def test_sdf_uses_v3000_when_atom_fields_exceed_v2000_width(smiles):
    frame = SMIFileParserMemory().parse(smiles)[0]
    output = frame.format_transform("sdf")
    assert "V3000" in output
    restored = SDFFileParserMemory().parse(output)[0]
    assert restored.canonical_smiles == frame.canonical_smiles


@pytest.mark.parametrize("x", [-9999.99999, 99999.99999])
def test_sdf_rounded_coordinate_cannot_overwrite_neighboring_columns(x):
    from molop.io.base_models.Molecule import Molecule

    graph = Chem.MolFromSmiles("CO")
    conformer = Chem.Conformer(2)
    conformer.SetAtomPosition(0, (x, 12.5, -3.0))
    graph.AddConformer(conformer)
    frame = Molecule.from_rdmol(graph)
    output = frame.format_transform("sdf")
    assert "V3000" in output
    copy = SDFFileParserMemory().parse(output)[0]
    np.testing.assert_allclose(copy.coords.m_as("angstrom")[0], [x, 12.5, -3.0], rtol=0, atol=1e-6)
