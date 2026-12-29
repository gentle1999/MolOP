"""An unmatched extension must not discard a connection table or invent a new one."""

from pathlib import Path

import numpy as np
import pytest
from _helpers_export import SDF_CML_ENGINES
from rdkit import Chem

from molop import AutoBytesParser, AutoFileParser, AutoTextParser


def _records(tmp_path, text, *, last=False):
    raw = text.replace("\n", "\r\n").encode("utf-8-sig")
    path = tmp_path / "source.unknown"
    path.write_bytes(raw)
    return (
        AutoFileParser(path, only_last_frame=last),
        AutoBytesParser(raw, parser_detection="openbabel", only_last_frame=last),
    )


@pytest.mark.parametrize("kind", ["sdf", "smi"])
@pytest.mark.parametrize("smiles", ["[13CH3:7][C@@H](F)Cl", r"C/C=C\Cl", "[NH4+].[Br-]", "[CH2]Cl"])
def test_unknown_extension_preserves_original_graph(tmp_path, kind, smiles):
    source = AutoTextParser(smiles, parser_detection="smi")[0]
    first = AutoTextParser("Cl", parser_detection="smi")[0]
    text = (
        "Cl\n" + smiles + "\n"
        if kind == "smi"
        else (first.format_transform(kind) + source.format_transform(kind))
    )
    for parsed in _records(tmp_path, text, last=True):
        assert parsed.source_format == kind
        frame = parsed[0]
        assert frame.topology_reconstruction_status == "provided"
        assert frame.atoms == source.atoms
        assert frame.formal_charges == source.formal_charges
        assert frame.formal_num_radicals == source.formal_num_radicals
        assert frame.multiplicity == parsed.multiplicity == source.multiplicity
        assert frame.format_transform("smi") == source.format_transform("smi")
        assert frame.source_to_topology_atom_permutation == list(range(len(source.atoms)))


def _pdb_atom(serial, symbol, x, charge=""):
    return (
        f"HETATM{serial:5d} {symbol:>2s}   UNL     1    {x:8.3f}{0.0:8.3f}{0.0:8.3f}"
        f"  1.00  0.00          {symbol:>2s}{charge:2s}\n"
    )


@pytest.mark.parametrize("last", [False, True])
@pytest.mark.parametrize("order", [1, 2])
def test_pdb_conect_applies_to_each_model_without_distance_perception(tmp_path, last, order):
    text = "".join(
        f"MODEL     {i:4d}\n"
        + _pdb_atom(29, "C", shift)
        + _pdb_atom(7, "O", shift + 1.283)
        + _pdb_atom(91, "Cl", shift - 1.4, "1-")
        + "ENDMDL\n"
        for i, shift in enumerate([0.0, 2.5], 1)
    )
    # Reverse entries do not count twice. The adjacent chloride has no CONECT.
    text += "CONECT   29" + "    7" * order + "\nCONECT    7" + "   29" * order + "\nEND\n"
    for file in _records(tmp_path, text, last=last):
        assert file.source_format == "pdb"
        frame = file[0]
        assert frame.topology_reconstruction_status == "provided"
        assert frame._source_frame_index == int(last)
        np.testing.assert_allclose(frame.coords.m[0], [2.5 if last else 0, 0, 0])
        assert frame.bonds == [(0, 1, order, 0)]
        assert frame.formal_charges == [0, 0, -1]
        assert file.charge == frame.charge == -1
        assert frame.rdmol.GetAtomWithIdx(0).GetTotalNumHs() == 4 - order
        restored = AutoTextParser(frame.format_transform("sdf"), parser_detection="sdf")[0]
        assert restored.formal_charges == frame.formal_charges
        assert restored.bonds == frame.bonds


def test_no_conect_keeps_atomic_charges_without_claiming_a_graph(tmp_path):
    text = _pdb_atom(1, "N", 0, "1+") + _pdb_atom(2, "Cl", 1.3, "1-") + "END\n"
    for file in _records(tmp_path, text):
        frame = file[0]
        assert frame.formal_charges == [1, -1]
        assert "bonds" not in frame.model_fields_set
        assert frame.topology_reconstruction_status is None


@pytest.mark.parametrize("last", [False, True])
def test_pdb_conect_tables_do_not_multiply_order_or_cross_end_records(tmp_path, last):
    atoms = _pdb_atom(1, "C", 0) + _pdb_atom(2, "O", 1.28)
    single, double = "CONECT    1    2\n", "CONECT    1    2    2\n"
    models = "".join(f"MODEL     {i:4d}\n{atoms}{single}ENDMDL\n" for i in (1, 2))
    for parsed in _records(tmp_path, models + single + "END\n", last=last):
        assert parsed[0].bonds == [(0, 1, 1, 0)]
    with pytest.raises(ValueError, match="Conflicting.*CONECT"):
        AutoTextParser(models + double + "END\n", only_last_frame=last)

    documents = "".join(
        f"MODEL        1\n{atoms}ENDMDL\n{table}END\n" for table in [single, double]
    )
    for parsed in _records(tmp_path, documents, last=last):
        assert parsed[0].bonds == [(0, 1, 2 if last else 1, 0)]


@pytest.mark.parametrize("target", [1, 99])
def test_pdb_conect_requires_two_distinct_existing_serial_numbers(target):
    text = _pdb_atom(1, "C", 0) + f"CONECT    1{target:5d}\nEND\n"
    with pytest.raises(ValueError, match="CONECT"):
        AutoTextParser(text, parser_detection="openbabel")


def _mol2(atoms, bonds, attrs=""):
    return (
        "@<TRIPOS>MOLECULE\nrecord\n"
        f"{len(atoms)} {len(bonds)} 0 0 0\nSMALL\nUSER_CHARGES\n\n"
        "@<TRIPOS>ATOM\n"
        + "\n".join(atoms)
        + "\n"
        + ("@<TRIPOS>UNITY_ATOM_ATTR\n" + attrs + "\n" if attrs else "")
        + "@<TRIPOS>BOND\n"
        + "\n".join(bonds)
        + "\n"
    )


def test_mol2_keeps_aromatic_bonds_and_implicit_hydrogens(tmp_path):
    atoms = [f"{i} C{i} {i}.0 0 0 C.ar 1 BEN 0.01" for i in range(1, 7)]
    bonds = [f"{i} {i} {i % 6 + 1} ar" for i in range(1, 7)]
    for file in _records(tmp_path, _mol2(atoms, bonds)):
        assert file.source_format == "mol2"
        frame = file[0]
        assert frame.topology_reconstruction_status == "provided"
        assert frame.atoms == [6] * 6
        assert frame.formal_charges == [0] * 6
        assert len(frame.bonds) == 6
        assert all(bond.GetIsAromatic() for bond in frame.rdmol.GetBonds())
        assert all(atom.GetNumImplicitHs() == 1 for atom in frame.rdmol.GetAtoms())
        assert frame.format_transform("smi").strip() == "c1ccccc1"


def test_mol2_missing_aromatic_valence_must_not_change_ring_or_charge():
    angle = 2 * np.pi / 5
    atoms = [
        f"{i} {kind[0]}{i} {1.2 * np.cos(i * angle)} {1.2 * np.sin(i * angle)} 0 {kind}"
        for i, kind in enumerate(["C.ar", "C.ar", "C.ar", "N.ar", "C.ar"], 1)
    ]
    bonds = [f"{i} {i} {i % 5 + 1} ar" for i in range(1, 6)]
    # There is no hydrogen or formal charge to resolve the N's valence.
    # Silently accepting the plugin's C1=CCN=C1 would lose aromaticity.
    with pytest.raises(ValueError, match="aromatic ring"):
        AutoTextParser(_mol2(atoms, bonds))
    frame = AutoTextParser(_mol2(atoms, bonds, "4 1\ncharge -1"))[0]
    assert frame.charge == -1
    assert frame.format_transform("smi").strip() == "c1cc[n-]c1"


def test_mol2_non_ring_ar_can_encode_a_delocalized_carboxylate():
    text = _mol2(
        ["1 C 0 0 0 C.2", "2 O 1.15 0.6 0 O.co2", "3 O -1.15 0.6 0 O.co2"],
        ["1 1 2 ar", "2 1 3 ar"],
    )
    assert AutoTextParser(text)[0].format_transform("smi").strip() == "O=C[O-]"


def test_mol2_atom_ids_and_unity_formal_charges_survive_selection(tmp_path):
    first = _mol2(["31 C1 0 0 0 C.2 1 RES 0.4", "12 O2 1.3 0 0 O.2 1 RES -0.4"], ["1 31 12 2"])
    last = _mol2(
        ["91 N 0 0 0 N.4 1 RES 0.2", "10 Cl 1 0 0 Cl 1 RES -0.2"],
        [],
        "91 1\ncharge 1\n10 1\ncharge -1",
    )
    for file in _records(tmp_path, first + last):
        assert file[0].bonds == [(0, 1, 2, 0)]
        assert file[0].formal_charges == [0, 0]
        assert file[0].format_transform("smi").strip() == "C=O"
    for file in _records(tmp_path, first + last, last=True):
        frame = file[0]
        assert frame.topology_reconstruction_status == "provided"
        assert frame.bonds == []
        assert frame.formal_charges == [1, -1]
        assert Chem.MolToSmiles(frame.rdmol) == "[Cl-].[NH4+]"
        restored = AutoTextParser(frame.format_transform("sdf"), parser_detection="sdf")[0]
        assert restored.formal_charges == [1, -1]
        assert Chem.MolToSmiles(restored.rdmol) == "[Cl-].[NH4+]"


def test_commented_mol2_with_optional_bond_count_does_not_claim_missing_graph(tmp_path):
    text = "# Exported molecule\n" + _mol2(
        ["1 C 0 0 0 C.2", "2 O 1.3 0 0 O.2"], ["1 1 2 2"]
    ).replace("2 1 0 0 0", "2")
    assert AutoTextParser(text)[0].bonds == [(0, 1, 2, 0)]
    geometry = text.split("@<TRIPOS>BOND")[0]
    for parsed in (AutoTextParser(geometry), *_records(tmp_path, geometry)):
        assert parsed.source_format == "mol2"
        assert parsed[0].atoms == [6, 8]
        assert parsed[0].topology_reconstruction_status is None
        assert "bonds" not in parsed[0].model_fields_set


def test_mol2_signature_wins_over_unversioned_mol_counts_probe(tmp_path):
    text = "# converted\n" + _mol2(["1 C 0 0 0 C.2", "2 O 1.3 0 0 O.2"], ["1 1 2 2"]).replace(
        "2 1 0 0 0", "  2  1  0  0  0"
    )
    for parsed in (AutoTextParser(text), *_records(tmp_path, text)):
        assert parsed.source_format == "mol2"
        assert parsed[0].bonds == [(0, 1, 2, 0)]


def test_mol2_marker_as_free_text_title_does_not_hide_a_versioned_mol(tmp_path):
    block = AutoTextParser("CO", parser_detection="smi").format_transform("sdf")
    text = "@<TRIPOS>MOLECULE\n" + block.partition("\n")[2]
    for parsed in (AutoTextParser(text), *_records(tmp_path, text)):
        assert parsed.source_format == "sdf"
        assert parsed[0].bonds == [(0, 1, 1, 0)]


@pytest.mark.parametrize("edge", ["1 1 1 1", "1 1 5 2", "1 1 2 invalid", ""])
def test_malformed_mol2_never_silently_drops_a_bond(edge):
    data = _mol2(["1 C 0 0 0 C.2", "2 O 1.3 0 0 O.2"], [edge])
    with pytest.raises(ValueError, match="MOL2"):
        AutoTextParser(data, parser_detection="openbabel")


@pytest.mark.parametrize("kind", ["mol2", "pdb"])
def test_autodetected_text_and_bytes_keep_explicit_graphs(kind):
    if kind == "mol2":
        text = _mol2(["1 C 0 0 0 C.2", "2 O 1.3 0 0 O.2"], ["1 1 2 2"])
    else:
        text = (
            "REMARK    synthetic\n"
            + _pdb_atom(7, "C", 0)
            + _pdb_atom(5, "O", 1.283)
            + "CONECT    7    5    5\nEND\n"
        )
    for file in (AutoTextParser(text), AutoBytesParser(text.encode("utf-8-sig"))):
        assert file.source_format == kind
        assert file[0].bonds == [(0, 1, 2, 0)]


@pytest.mark.parametrize("kind", ["mol2", "pdb"])
@pytest.mark.parametrize("last", [False, True])
def test_loaded_models_keep_original_indices_and_source_spans(kind, last):
    if kind == "mol2":
        first = "# First molecule\n" + _mol2(["1 C 0 0 0 C.2", "2 O 1.3 0 0 O.2"], ["1 1 2 2"])
        second = _mol2(["1 C 1 0 0 C.2", "2 O 2.3 0 0 O.2"], ["1 1 2 2"])
    else:
        first = (
            "HEADER    synthetic\nMODEL        1\n"
            + _pdb_atom(1, "C", 0)
            + _pdb_atom(2, "O", 1.3)
            + "ENDMDL\n"
        )
        second = (
            "MODEL        2\n"
            + _pdb_atom(1, "C", 1)
            + _pdb_atom(2, "O", 2.3)
            + "ENDMDL\nCONECT    1    2    2\nEND\n"
        )
    data = (first + second).replace("\n", "\r\n").encode("utf-8-sig")
    parsed = AutoBytesParser(
        data, only_last_frame=last, capture_source_evidence=True, release_file_content=False
    )
    assert parsed.source_format == kind
    assert parsed.source_segments[0].frame_count == 2
    assert parsed.source_segments[0].captured_frame_indices == [int(last)]
    frame = parsed[0]
    assert frame.file_frame_index == frame._source_frame_index == int(last)
    assert frame.frame_content == (second if last else first).replace("\n", "\r\n")
    assert frame.bonds == [(0, 1, 2, 0)]


def test_openbabel_header_does_not_claim_a_gaussian_input_or_include():
    from molop.io.logic.coords.parsers.OpenBabelFileParser import confirm_header

    job = "#p HF/STO-3G\n\n" + _pdb_atom(1, "H", 1) + "\n0 2\nH 0 0 0\n\n"
    assert not confirm_header(job)
    assert not confirm_header("#p HF/STO-3G\n\n@<TRIPOS>MOLECULE\n\n0 1\nC 0 0 0\n")
    assert AutoTextParser(job).source_format == "gjf"
    assert not confirm_header("@other.gjf\n")
    with pytest.raises(ValueError, match="GJF_INCLUDE"):
        AutoTextParser("@other.gjf\n")


@pytest.mark.parametrize(
    "name", ["wavefunction/water.molden", "wavefunction/water.wfn", "pyscf/water_cube.cube"]
)
def test_nuclear_charges_and_grids_do_not_supply_a_molecular_graph(name):
    path = Path(__file__).parent / "test_files" / name
    for file in (AutoFileParser(path), AutoBytesParser(path.read_bytes())):
        frame = file[0]
        assert frame.topology_reconstruction_status is None
        assert not frame.formal_charges and not frame.formal_num_radicals and not frame.bonds
        assert "bonds" not in frame.model_fields_set
        assert frame.grid is not None or frame.wavefunction is not None


@pytest.mark.parametrize("smiles", ["F/C=C/F", r"F/C=C\F", "C[C@@H](F)Cl"])
def test_three_dimensional_bond_tables_keep_stereochemistry(smiles, tmp_path):
    from rdkit.Chem.rdDistGeom import EmbedMolecule

    from molop.structure.FormatConverter import rdmol_to_omol

    source = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert EmbedMolecule(source, randomSeed=125) == 0
    expected = Chem.MolToSmiles(Chem.RemoveHs(source))
    for fmt, text in (
        ("pdb", Chem.MolToPDBBlock(source)),
        ("mol2", rdmol_to_omol(source).write("mol2")),
    ):
        path = tmp_path / f"example.{fmt}"
        path.write_text(text)
        for file in (AutoTextParser(text), AutoFileParser(path)):
            assert file.source_format == fmt
            assert file[0].topology_reconstruction_status == "provided"
            assert Chem.MolToSmiles(Chem.RemoveHs(file[0].rdmol)) == expected


@pytest.mark.parametrize("without_plugin", [False, True])
def test_inchi_filename_keeps_the_selected_plugin_graph(tmp_path, monkeypatch, without_plugin):
    from openbabel import pybel

    if without_plugin:
        monkeypatch.delitem(pybel.informats, "inchi", raising=False)
    path = tmp_path / "sample.inchi"
    path.write_text(
        "InChI=1S/CH4/h1H4\nInChI=1S/C2H4ClF/c1-2(3)4/h2H,1H3/t2-/m0/s1\n",
        encoding="utf-8",
    )
    assert AutoFileParser(path)[0].format_transform("smi").strip() == "C"
    file = AutoFileParser(path, only_last_frame=True)
    assert file.source_format == "inchi"
    assert file[0].topology_reconstruction_status == "provided"
    assert file[0].format_transform("smi", keep_hydrogens=False).strip() == "C[C@H](F)Cl"
    if without_plugin:
        assert "[H]" in file[0].format_transform("smi")


def test_non_graph_plugin_must_not_mark_distance_bonds_as_supplied(tmp_path, monkeypatch):
    from openbabel import pybel

    from molop.io.logic.coords.parsers import OpenBabelFileParser

    path = tmp_path / "source.unmarked"
    path.write_bytes(b"binary")
    inferred = pybel.readstring("xyz", "2\ninput\nC 0 0 0\nO 1.28 0 0\n")
    assert inferred.OBMol.NumBonds() == 1
    monkeypatch.setattr(OpenBabelFileParser, "_candidate_formats", lambda _: ["other"])
    monkeypatch.setattr(pybel, "readfile", lambda fmt, source: iter([inferred]))
    frame = AutoFileParser(path)[0]
    assert frame.topology_reconstruction_status is None
    assert "bonds" not in frame.model_fields_set
    assert not frame.bonds


@pytest.mark.parametrize(
    "kind, expected", [("nc", []), ("un", [(0, 1, 0, 0)]), ("am", [(0, 1, 1, 0)])]
)
def test_mol2_non_numeric_bond_types_do_not_all_mean_single(kind, expected):
    text = _mol2(["1 C 0 0 0 C.3", "2 N 1.3 0 0 N.am"], [f"1 1 2 {kind}"])
    frame = AutoTextParser(text)[0]
    assert frame.bonds == expected
    assert frame.topology_reconstruction_status == "provided"


@pytest.mark.parametrize(
    "smiles, state", [("[NH4+]", {"total_charge": 0}), ("[CH3]", {"total_multiplicity": 1})]
)
def test_fallback_graph_rejects_incompatible_forced_state(tmp_path, smiles, state):
    path = tmp_path / "source.unknown"
    path.write_text(smiles + "\n")
    with pytest.raises(ValueError, match="conflicts with"):
        AutoFileParser(path, **state)
    with pytest.raises(ValueError, match="conflicts with"):
        AutoTextParser(smiles, parser_detection="openbabel", **state)


@pytest.mark.parametrize("source", ["pdb", "mol2"])
@pytest.mark.parametrize("pattern", ["121212", "212121", "111111"])
def test_fallback_keeps_the_actual_ring_orders_and_implicit_hydrogens(source, pattern):
    if source == "pdb":
        text = "".join(_pdb_atom(i, "C", i) for i in range(1, 7))
        text += (
            "".join(
                f"CONECT{i:5d}" + f"{i % 6 + 1:5d}" * int(order) + "\n"
                for i, order in enumerate(pattern, 1)
            )
            + "END\n"
        )
    else:
        text = _mol2(
            [f"{i} C{i} {i}.0 0 0 C.2" for i in range(1, 7)],
            [f"{i} {i} {i % 6 + 1} {t}" for i, t in enumerate(pattern, 1)],
        )
    initial = AutoTextParser(text)[0]
    count = 2 if pattern == "111111" else 1
    for frame in (
        initial,
        *(
            AutoTextParser(
                initial.format_transform(target, engine=engine), parser_detection=target
            )[0]
            for target, engine in SDF_CML_ENGINES
        ),
    ):
        assert frame.topology_reconstruction_status == "provided"
        graph = frame.rdmol
        for i, expected in enumerate(pattern):
            bond = graph.GetBondBetweenAtoms(i, (i + 1) % 6)
            assert bond.GetBondTypeAsDouble() == int(expected)
            assert not bond.GetIsAromatic()
            assert not graph.GetAtomWithIdx(i).GetIsAromatic()
            assert graph.GetAtomWithIdx(i).GetNumImplicitHs() == count


def test_mol2_aromatic_and_alternating_components_remain_distinct():
    atoms = [f"{i} C{i} {i}.0 0 0 C.ar" for i in range(1, 13)]
    bonds = [f"{i} {i} {i % 6 + 1} ar" for i in range(1, 7)]
    bonds.extend(f"{i} {i} {i % 6 + 7} {1 + i % 2}" for i in range(7, 13))
    frame = AutoTextParser(_mol2(atoms, bonds))[0]
    for model in (
        frame,
        AutoTextParser(frame.format_transform("cml"))[0],
        AutoTextParser(frame.format_transform("sdf"))[0],
    ):
        graph = model.rdmol
        assert [a.GetIsAromatic() for a in graph.GetAtoms()] == [True] * 6 + [False] * 6
        assert [b.GetBondTypeAsDouble() for b in graph.GetBonds()] == [1.5] * 6 + [2, 1] * 3
