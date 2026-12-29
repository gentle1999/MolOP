from __future__ import annotations

from pathlib import Path
from typing import cast

import pytest
from pydantic import field_serializer
from rdkit import Chem

from molop.io import AutoParser, AutoTextParser, ParseOptions
from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.Molecule import Molecule
from molop.unit import atom_ureg


def test_xyz_frame_writer_uses_explicit_comment_override(tmp_path: Path) -> None:
    path = tmp_path / "h2.xyz"
    path.write_text(
        "2\ncharge 1 multiplicity 2\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n",
        encoding="utf-8",
    )
    frame = AutoParser(str(path), n_jobs=1)[0][0]

    rendered = cast(str, frame.format_transform("xyz", comment="custom comment"))

    assert rendered.splitlines()[0] == "2"
    assert rendered.splitlines()[1] == "comment custom comment"


@pytest.mark.parametrize("target", ["smi", "sdf", "xyz"])
def test_structure_writers_do_not_serialize_unrelated_calculation_results(target):
    class FrameWithExternalResults(BaseCalcFrame):
        @field_serializer("energies")
        def encode_results(self, value):
            raise AssertionError("A structure export must not fetch external calculation data")

    source = AutoTextParser("F[C@](Cl)(Br)I", parser_detection="smi")[0]
    frame = FrameWithExternalResults.model_validate(source.model_dump(round_trip=True))
    block = frame.format_transform(target)
    result = AutoTextParser(block, parser_detection=target)[0]
    assert result.atoms == source.atoms
    if target != "xyz":
        assert result.canonical_smiles == source.canonical_smiles


def test_custom_structure_writer_adapter_still_receives_extra_source_fields():
    from molop.io.codecs._shared.writer_helpers import clone_frame
    from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameMemory

    class LabeledXYZFrame(XYZFileFrameMemory):
        @classmethod
        def adapt_writer_payload(cls, data):
            return {**data, "comment": data["qm_software"]}

    source = BaseCalcFrame(qm_software="Example")
    assert clone_frame(source, LabeledXYZFrame).comment == "Example"


def test_sdf_frame_writer_supports_rdkit_openbabel_engines_and_rejects_unknown_engine(
    tmp_path: Path,
) -> None:
    path = tmp_path / "ethanol.sdf"
    mol = Chem.MolFromSmiles("CCO")
    assert mol is not None
    path.write_text(f"{Chem.MolToMolBlock(mol)}\n$$$$\n", encoding="utf-8")
    frame = AutoParser(str(path), n_jobs=1)[0][-1]

    rdkit_block = cast(str, frame.format_transform("sdf", engine="rdkit"))
    native = frame.omol.write("sdf")
    if Chem.MolFromMolBlock(native, removeHs=False) is None:
        with pytest.warns(UserWarning, match="Open Babel returned an inconsistent SDF record"):
            openbabel_block = cast(str, frame.format_transform("sdf", engine="openbabel"))
        assert openbabel_block == rdkit_block
    else:
        openbabel_block = cast(str, frame.format_transform("sdf", engine="openbabel"))
        assert "OpenBabel" in openbabel_block

    assert "M  END" in rdkit_block
    assert "M  END" in openbabel_block
    assert AutoTextParser(openbabel_block, parser_detection="sdf")[0].canonical_smiles == "CCO"
    with pytest.raises(ValueError, match="Unsupported engine"):
        frame.format_transform("sdf", engine="not-a-real-engine")


def test_smi_reader_uses_first_token_and_writer_canonicalizes(tmp_path: Path) -> None:
    path = tmp_path / "ethanol.smi"
    path.write_text("OCC ethanol name ignored\n", encoding="utf-8")
    file_model = AutoParser(str(path), n_jobs=1)[0]

    frame = file_model[-1]
    rendered = cast(str, file_model.format_transform("smi"))

    assert frame.to_canonical_SMILES() == "CCO"
    assert rendered == "CCO"


def test_canonical_smiles_returns_empty_for_unparseable_reconstructed_graph() -> None:
    atom_count = 6
    molecule = Molecule(
        atoms=[6, 1, 1, 1, 1, 1],
        coords=[[0.0, 0.0, 0.0]] * atom_count * atom_ureg.angstrom,
        bonds=[(0, atom_index, 0, 0) for atom_index in range(1, atom_count)],
        formal_charges=[0] * atom_count,
        formal_num_radicals=[0] * atom_count,
    )

    smiles = molecule.to_SMILES()
    assert smiles
    assert Chem.MolFromSmiles(smiles) is None
    assert molecule.to_canonical_SMILES() == ""
    assert molecule.to_canonical_SMILES() == ""


def test_openbabel_unknown_extension_fallback_keeps_first_molecule_coordinates(
    tmp_path: Path,
) -> None:
    path = tmp_path / "multi_frame_unknown.foo"
    path.write_text(
        "\n".join(
            [
                "2",
                "first molecule",
                "H 0.0 0.0 0.0",
                "H 0.0 0.0 0.7",
                "3",
                "second molecule",
                "O 0.0 0.0 0.0",
                "H 0.0 0.0 0.7",
                "H 0.7 0.0 0.0",
            ]
        ),
        encoding="utf-8",
    )

    file_model = AutoParser(str(path), n_jobs=1)[0]
    frame = file_model[0]

    assert file_model.detected_format_id == "xyz"
    assert len(file_model) == 1
    assert frame.atoms == [1, 1]
    assert tuple(frame.coords.shape) == (2, 3)
    assert frame.coords.to("angstrom").magnitude[1, 2] == pytest.approx(0.7)


def test_openbabel_fallback_materializes_atoms_only_for_the_selected_molecule(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from openbabel import pybel

    from molop.io.codec_exceptions import ParseError
    from molop.io.codecs import openbabel_reader
    from molop.io.logic.coords.parsers import OpenBabelFileParser

    path = tmp_path / "atoms.foo"
    path.write_text("1\nfirst\nHe 0 0 0\n1\nlast\nNe 0 0 2\n", encoding="utf-8")
    formats = ["empty", "xyz"]
    monkeypatch.setattr(OpenBabelFileParser, "_candidate_formats", lambda _: formats)
    readfile = pybel.readfile
    monkeypatch.setattr(
        pybel, "readfile", lambda fmt, name: iter(()) if fmt == "empty" else readfile(fmt, name)
    )
    atoms = pybel.Molecule.atoms
    reads = []

    def read_atoms(mol):
        reads.append(mol.title)
        return atoms.__get__(mol)

    monkeypatch.setattr(pybel.Molecule, "atoms", property(read_atoms))
    reader = openbabel_reader._OpenBabelFallbackReader()
    result = reader.read(path, only_last_frame=True)
    assert result.detected_format == "xyz"
    assert reads == ["last"]
    formats.pop()
    with pytest.raises(ParseError, match="OpenBabel could not parse"):
        reader.read(path)


def test_openbabel_fallback_respects_last_frame_and_state_overrides(tmp_path):
    path = tmp_path / "molecules.foo"
    path.write_text("1\nfirst\nHe 0 0 0\n1\nlast\nO 0 0 2\n", encoding="utf-8")
    file = AutoParser(path, n_jobs=1, only_last_frame=True, total_charge=-1, total_multiplicity=2)[
        0
    ]
    assert len(file) == 1
    assert file[0].atoms == [8]
    assert file[0].coords.m_as("angstrom")[0, 2] == pytest.approx(2)
    for model in (file, file[0]):
        assert (model.charge, model.multiplicity) == (-1, 2)


@pytest.mark.parametrize("smiles", ["F[C@](Br)(Cl)I", "C/C=C/C", "C/C=C\\C"])
def test_stereochemistry_survives_conversion_after_lazy_reconstruction(smiles) -> None:
    from rdkit.Chem import AllChem

    from molop import AutoTextParser

    raw = Chem.MolFromSmiles(smiles)
    expected = Chem.MolToSmiles(raw)
    mol = Chem.AddHs(raw)
    assert AllChem.EmbedMolecule(mol, randomSeed=10) == 0
    model = AutoTextParser(Chem.MolToXYZBlock(mol), parser_detection="xyz")
    assert model.format_transform("smi", keep_hydrogens=False) == expected
    frame = model[0]
    assert frame.canonical_smiles == expected
    assert frame.topology_reconstruction_status == "succeeded"
    for source in (model, frame):
        restored = AutoTextParser(source.format_transform("smi"), parser_detection="smi")[0]
        assert Chem.MolToSmiles(restored.rdmol) == Chem.MolToSmiles(mol)
        exported = Chem.MolFromMolBlock(source.format_transform("sdf"))
        assert Chem.MolToSmiles(exported) == expected
    assert frame.topology_reconstruction_status == "succeeded"


def test_openbabel_fallback_preserves_size_indices_and_reconstruction_settings(tmp_path):
    path = tmp_path / "atoms.foo"
    path.write_text("1\nfirst\nHe 0 0 0\n1\nlast\nHe 0 0 2\n", encoding="utf-8")
    first = AutoParser(path, n_jobs=1)[0]
    options = ParseOptions(
        only_last_frame=True,
        graph_reconstruction_backend="python",
        reconstruction_failure_policy="return_suspicious",
        make_stereochemistry=False,
        make_dative_bonds=False,
    )
    last = AutoParser(path, n_jobs=1, parse_options=options)[0]
    assert first.file_size == last.file_size == path.stat().st_size
    assert first[0] != last[0]
    assert last[0].topology_reconstruction_backend == "python"
    assert last[0].topology_reconstruction_failure_policy == "return_suspicious"
    assert last[0].topology_make_stereochemistry is False
    assert last[0].topology_make_dative_bonds is False


@pytest.mark.parametrize(
    "smiles", ["[NH3]->[Cu+2]", "[O-]", "[C]", "[13CH3]C", "[Pt@SP3](F)(Cl)(Br)I"]
)
def test_openbabel_sdf_roundtrip_preserves_electrons_and_stereo(smiles: str):
    frame = AutoTextParser(smiles, parser_detection="smi")[0]
    block = frame.format_transform("sdf", engine="openbabel")
    if "->" in smiles:
        assert "V3000" in block
    restored = AutoTextParser(block, parser_detection="sdf")[0]
    assert restored.canonical_smiles == frame.canonical_smiles
    assert restored.formal_num_radicals == frame.formal_num_radicals
    assert restored.multiplicity == frame.multiplicity


def test_openbabel_draws_graph_only_stereo_for_sdf_without_creating_a_conformer():
    graph = Chem.MolFromSmiles("N[C@@H](O)C(Cl)(Br)I")
    model = Molecule.from_rdmol(graph)
    block = model.format_transform("sdf", engine="openbabel")
    restored = AutoTextParser(block, parser_detection="sdf")[0]
    assert Chem.MolToSmiles(restored.rdmol) == Chem.MolToSmiles(graph)
    assert model.rdmol.GetNumConformers() == 0


@pytest.mark.parametrize(
    ("smiles", "replacement"),
    [
        ("CCO", "zero-bond"),
        ("[O-]", "[O]"),
        ("[13CH3]C", "CC"),
        ("C=O", "CO"),
        ("[NH3]->[Cu+2]", "empty-v3000"),
        ("[CH3]", "C"),
        ("[CH3:72]C", "CC"),
        ("F[C@@](Cl)(Br)I", "F[C@](Cl)(Br)I"),
        ("C/C=C/C", r"C/C=C\C"),
    ],
)
def test_inconsistent_openbabel_sdf_preserves_original_graph(monkeypatch, smiles, replacement):
    frame = AutoTextParser(smiles, parser_detection="smi")[0]
    if replacement == "zero-bond":
        bad = frame.format_transform("sdf").replace("  1  2  1", "  0  0  0", 1)
        assert Chem.MolFromMolBlock(bad, removeHs=False) is None
    elif replacement == "empty-v3000":
        bad = Chem.MolToV3KMolBlock(Chem.Mol()) + "$$$$\n"
    else:
        bad = AutoTextParser(replacement, parser_detection="smi")[0].format_transform("sdf")

    def corrupt_writer(self, fmt, **kwargs):
        assert fmt == "sdf"
        return bad

    monkeypatch.setattr(type(frame.omol), "write", corrupt_writer)
    with pytest.warns(UserWarning, match="Open Babel returned an inconsistent SDF record"):
        output = frame.format_transform("sdf", engine="openbabel")
    assert output == frame.format_transform("sdf")
    restored = AutoTextParser(output, parser_detection="sdf")[0]
    assert restored.canonical_smiles == frame.canonical_smiles
    assert restored.formal_num_radicals == frame.formal_num_radicals


def test_openbabel_sdf_writer_errors_propagate(monkeypatch):
    frame = AutoTextParser("C", parser_detection="smi")[0]

    def broken_writer(self, fmt):
        raise ValueError("explicit writer failure")

    monkeypatch.setattr(type(frame.omol), "write", broken_writer)
    with pytest.raises(ValueError, match="explicit writer failure"):
        frame.format_transform("sdf", engine="openbabel")


def test_unknown_extension_xyz_uses_full_numeric_token_and_state(tmp_path):
    from molop import AutoFileParser

    path = tmp_path / "selected.foo"
    path.write_text("1\nfirst\nHe 0 0 0\n1\ncharge -1 multiplicity 2\nO 1.2D+03 0 1\n")
    last = AutoFileParser(path, only_last_frame=True)[0]
    assert last.coords.m_as("angstrom")[0, 0] == pytest.approx(1200)
    assert (last.charge, last.multiplicity) == (-1, 2)


def test_unknown_extension_xyz_first_record_is_independent_of_incomplete_tail(tmp_path):
    from molop import AutoFileParser

    path = tmp_path / "incomplete.foo"
    path.write_text(
        "1\nProperties=species:S:1:forces:R:3:pos:R:3\nHe 99 99 99 1 2 3\n2\nincomplete\nHe 0 0 0\n"
    )
    first = AutoFileParser(path)[0]
    assert first.atoms == [2]
    assert first.coords.m_as("angstrom")[0].tolist() == [1, 2, 3]
    with pytest.raises(ValueError):
        AutoFileParser(path, only_last_frame=True)


@pytest.mark.parametrize("end", ["He 0 0 0bad\n", "He 0 0 0\n2\ntruncated\nHe 1 2 3\n"])
def test_unknown_extension_xyz_cannot_silently_accept_bad_last_record(tmp_path, end):
    from molop import AutoFileParser

    path = tmp_path / "damaged.foo"
    path.write_text("1\nfirst\n" + end)
    with pytest.raises(ValueError):
        AutoFileParser(path, only_last_frame=True)
