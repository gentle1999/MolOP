"""Compare CML source declarations with the stored graph and independent readers."""

import pickle
import warnings
from types import SimpleNamespace
from xml.etree import ElementTree as ET

import numpy as np
import pytest
from _helpers_export import CML_ENGINES, CML_WRITERS, requires_openbabel_cml
from rdkit import Chem
from rdkit.Chem import AllChem

from molop import AutoBytesParser, AutoFileParser, AutoTextParser
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_exceptions import ParseError
from molop.io.codec_registry import write_frame
from molop.io.logic.coords.frame_parsers.CMLFileFrameParser import CMLFileFrameParserMemory


def _molecule(atoms, edges=None, attributes=""):
    table = "".join(
        f'<atom id="{key}" elementType="{symbol}" {data}/>' for key, symbol, data in atoms
    )
    bonds = ""
    if edges is not None:
        rows = "".join(f'<bond atomRefs2="{pair}" order="{order}"/>' for pair, order in edges)
        bonds = f"<bondArray>{rows}</bondArray>"
    return f"<molecule {attributes}><atomArray>{table}</atomArray>{bonds}</molecule>"


_TWO_C = [
    ("right", "C", 'x3="0" y3="0" z3="0"'),
    ("left", "C", 'x3="1.20" y3="0" z3="0"'),
]


def _read(text, **options):
    return AutoTextParser(text, parser_detection="cml", **options)[0]


def _smiles(frame):
    assert frame.topology_reconstruction_status == "provided"
    return Chem.MolToSmiles(frame.rdmol)


@pytest.mark.parametrize(
    "numeric,symbol,kind,expected",
    [("1", "S", 1, "CC"), ("2.00", "D", 2, "C=C"), ("3", "T", 3, "C#C")],
)
def test_identical_geometries_use_the_supplied_graph(monkeypatch, numeric, symbol, kind, expected):
    def no_inference(self):
        pytest.fail("a supplied CML graph must never trigger reconstruction")

    def check_graph(frame):
        assert frame.bonds == [(0, 1, kind, 0)]
        assert frame.formal_charges == frame.formal_num_radicals == [0, 0]
        assert _smiles(frame) == expected
        assert [a.GetNumImplicitHs() for a in frame.rdmol.GetAtoms()] == [4 - kind] * 2

    monkeypatch.setattr(Molecule, "_reconstruct_single_topology", no_inference)
    # Numeric and symbolic spellings must give the same graph before export.
    frame = _read(_molecule(_TWO_C, [("right left", numeric)]))
    alias = _read(_molecule(_TWO_C, [("right left", symbol)]))
    check_graph(frame)
    check_graph(alias)
    assert frame.to_SMILES() == alias.to_SMILES() == expected

    for target, options in (
        ("smi", {}),
        ("sdf", {}),
        *CML_WRITERS,
    ):
        plan = frame.check_export(target, **options)
        assert plan.ok and plan.writer_modes == ("graph",)
        text = frame.format_transform(plan)
        check_graph(AutoTextParser(text, parser_detection=target)[0])


def test_native_graph_survives_disk_byte_frame_and_model_paths(tmp_path):
    xml = _molecule(
        [
            ("a4", "C", 'isotopeNumber="13" hydrogenCount="3"'),
            ("a3", "C", 'hydrogenCount="0"'),
            ("a2", "O", 'hydrogenCount="0" formalCharge="-1"'),
            ("a1", "O", 'hydrogenCount="0"'),
        ],
        [("a4 a3", "S"), ("a3 a2", "S"), ("a3 a1", "D")],
        'formalCharge="-1" spinMultiplicity="1"',
    )
    raw = ('<cml xmlns="http://www.xml-cml.org/schema"><!-- 乙酸根 -->' + xml + "</cml>").encode(
        "utf-16"
    )
    path = tmp_path / "acetate.cml"
    path.write_bytes(raw)
    text = _read(xml)
    assert text.coords.shape == (0, 3)
    assert not text.check_export("xyz").ok
    for frame in (
        text,
        CMLFileFrameParserMemory().parse(xml),
        AutoBytesParser(raw, source_encoding="utf-16")[0],
        AutoFileParser(path, source_encoding="utf-16")[0],
        Molecule.model_validate(text.model_dump()),
        pickle.loads(pickle.dumps(text)),
    ):
        assert _smiles(frame) == "[13CH3]C(=O)[O-]"
        assert frame.atoms == [6, 6, 8, 8]
        assert (frame.charge, frame.multiplicity) == (-1, 1)
        assert frame.formal_charges == [0, 0, -1, 0]
        assert frame.bonds == [(0, 1, 1, 0), (1, 2, 1, 0), (1, 3, 2, 0)]
    with pytest.raises(ParseError, match="total_charge=0 conflicts"):
        _read(xml, total_charge=0)
    with pytest.raises(ParseError, match="total_multiplicity=2 conflicts"):
        _read(xml, total_multiplicity=2)


def test_missing_bond_table_and_explicit_empty_table_are_distinct():
    geometry = _read(_molecule(_TWO_C))
    assert geometry.topology_reconstruction_status is None
    assert geometry.check_export("smi").writer_modes == ("infer",)
    assert geometry.topology_reconstruction_status is None
    separate = _read(_molecule(_TWO_C, []))
    assert separate.bonds == []
    assert _smiles(separate) == "C.C"
    assert separate.check_export("smi").writer_modes == ("graph",)
    assert _smiles(_read(separate.format_transform("cml"))) == "C.C"


@pytest.mark.parametrize("count", [0, 1, 2])
def test_cml_hydrogen_count_includes_explicit_hydrogen_neighbors(count):
    rows = [("o", "O", 'hydrogenCount="2"')]
    edges = []
    for i in range(count):
        rows.append((f"h{i}", "H", ""))
        edges.append((f"o h{i}", "S"))
    source = _read(_molecule(rows, edges))
    for frame in (
        source,
        *(_read(source.format_transform("cml", engine=e)) for e in CML_ENGINES),
    ):
        assert frame.atoms == [8] + [1] * count
        assert len(frame.bonds) == count
        atom = frame.rdmol.GetAtomWithIdx(0)
        assert atom.GetTotalNumHs() == 2 - count
        assert atom.GetTotalNumHs(includeNeighbors=True) == 2
        assert Chem.MolToSmiles(Chem.RemoveHs(frame.rdmol)) == "O"


@pytest.mark.parametrize("order", ["A", "1.5"])
def test_aromatic_bonds_and_pyrrolic_hydrogen(order):
    rows = [(f"i{n}", atom, 'hydrogenCount="1"') for n, atom in enumerate("CCNCC")]
    edges = [(f"i{n} i{(n + 1) % 5}", order) for n in range(5)]
    frame = _read(_molecule(rows, edges))
    assert _smiles(frame) == "c1cc[nH]c1"
    assert all(b.GetIsAromatic() for b in frame.rdmol.GetBonds())
    assert frame.rdmol.GetAtomWithIdx(2).GetTotalNumHs() == 1
    assert len(frame.atoms) == 5


@pytest.mark.parametrize(
    ("value", "refs", "smiles"),
    [
        ("1", "f cl br center", "F[C@@H](Cl)Br"),
        ("-1", "f cl br center", "F[C@H](Cl)Br"),
        ("1.25", "cl f br center", "F[C@H](Cl)Br"),
        ("-2", "center f cl br", "F[C@@H](Cl)Br"),
    ],
)
def test_signed_volume_parity_uses_the_reference_order(value, refs, smiles):
    xml = _molecule(
        [("f", "F", ""), ("center", "C", 'hydrogenCount="1"'), ("cl", "Cl", ""), ("br", "Br", "")],
        [("f center", "S"), ("center cl", "S"), ("center br", "S")],
    ).replace(
        'hydrogenCount="1"/>',
        f'hydrogenCount="1"><atomParity atomRefs4="{refs}">{value}</atomParity></atom>',
    )
    _assert_stereo_roundtrip(xml, smiles)


def _assert_stereo_roundtrip(xml, expected):
    frame = _read(xml)
    assert _smiles(frame) == expected
    for engine in CML_ENGINES:
        assert _smiles(_read(frame.format_transform("cml", engine=engine))) == expected


@pytest.mark.parametrize("parent", ["me center", "center me"])
@pytest.mark.parametrize(("stereo", "expected"), [("W", "C[C@H](F)Cl"), ("H", "C[C@@H](F)Cl")])
def test_wedge_sharp_end_comes_from_bond_stereo(parent, stereo, expected):
    xml = _molecule(
        [
            ("me", "C", 'x2="-1" y2="-1"'),
            ("center", "C", 'x2="0" y2="0"'),
            ("f", "F", 'x2="1" y2="-1"'),
            ("cl", "Cl", 'x2="0" y2="1"'),
        ],
        [(parent, "S"), ("center f", "1"), ("center cl", "1")],
    ).replace(
        'order="S"/>', f'order="S"><bondStereo atomRefs2="center me">{stereo}</bondStereo></bond>'
    )
    _assert_stereo_roundtrip(xml, expected)
    with pytest.raises(ParseError, match="bondStereo references"):
        _read(xml.replace('bondStereo atomRefs2="center me"', 'bondStereo atomRefs2="center f"'))


@pytest.mark.parametrize("refs", ["f a b cl", "cl b a f"])
@pytest.mark.parametrize(("tag", "expected"), [("T", "F/C=C/Cl"), ("C", "F/C=C\\Cl")])
def test_cis_trans_are_relative_to_the_declared_ligands(refs, tag, expected):
    xml = _molecule(
        [("f", "F", ""), ("a", "C", ""), ("b", "C", ""), ("cl", "Cl", "")],
        [("f a", "1"), ("a b", "2"), ("b cl", "1")],
    ).replace('order="2"/>', f'order="2"><bondStereo atomRefs4="{refs}">{tag}</bondStereo></bond>')
    frame = _read(xml)
    assert _smiles(frame) == expected
    assert list(frame.rdmol.GetBondWithIdx(1).GetStereoAtoms()) == [0, 3]
    assert (
        _smiles(AutoTextParser(frame.format_transform("sdf"), parser_detection="sdf")[0])
        == expected
    )


@pytest.mark.parametrize("engine", CML_ENGINES)
@pytest.mark.parametrize("geometry", ["absent", "line", "3d"])
@pytest.mark.parametrize(
    "smiles",
    [
        "F[C@](Cl)(Br)I",
        "F[C@@H](Cl)Br",
        "CC(Cl)Br",
        "F/C=C/Cl",
        "F/C=C\\Cl",
        "FC=CCl",
        "F/C(Cl)=C(/Br)I",
        "C/C=C\\C=C/C",
        "[NH3+][C@H](C)C(=O)[O-]",
        "[O-].[Na+]",
        "[CH3:10][OH:3]",
        "c1cc[nH]c1",
    ],
)
def test_specified_and_unspecified_stereo_are_independent_of_the_drawing(engine, geometry, smiles):
    graph = Chem.MolFromSmiles(smiles)
    if geometry == "line":
        conf = Chem.Conformer(graph.GetNumAtoms())
        conf.Set3D(False)
        for i in range(graph.GetNumAtoms()):
            conf.SetAtomPosition(i, (i, 0.0, 0.0))
        graph.AddConformer(conf)
    elif geometry == "3d":
        hydrogenated = Chem.AddHs(graph)
        assert AllChem.EmbedMolecule(hydrogenated, randomSeed=123) == 0
        graph = Chem.RemoveHs(hydrogenated)
    expected = Chem.MolToSmiles(graph)
    text = write_frame("cml", graph, engine=engine)
    frame = _read(text)
    assert _smiles(frame) == expected
    assert frame.charge == Chem.GetFormalCharge(graph)
    assert frame.multiplicity == 1 + sum(a.GetNumRadicalElectrons() for a in graph.GetAtoms())
    assert [a.GetAtomMapNum() for a in frame.rdmol.GetAtoms()] == [
        a.GetAtomMapNum() for a in graph.GetAtoms()
    ]
    if geometry == "absent":
        assert frame.coords.shape == (0, 3)
        assert frame.rdmol.GetNumConformers() == 0
        assert not frame.check_export("xyz").ok
    elif geometry == "3d":
        np.testing.assert_allclose(frame.coords.m, graph.GetConformer().GetPositions(), atol=6e-5)


@pytest.mark.parametrize("engine", CML_ENGINES)
@pytest.mark.parametrize(
    "smiles",
    [
        "[Pt@SP2](Cl)(Br)(F)I",
        "[P@TB12](F)(Cl)(Br)(I)N",
        "[Co@OH15](F)(Cl)(Br)(I)(O)N",
        "N->[Cu+2]<-N",
    ],
)
def test_coordination_graphs_survive_with_interoperability_warning(engine, smiles):
    graph = Chem.MolFromSmiles(smiles)
    with pytest.warns(RuntimeWarning, match="Use SDF"):
        text = write_frame("cml", graph, engine=engine)
    assert _smiles(_read(text)) == Chem.MolToSmiles(graph)
    if "@" in smiles:
        assert "MolOP_COORDINATION_STEREO" in text


@pytest.mark.parametrize("engine", CML_ENGINES)
def test_selected_molecules_keep_local_stereo_and_hydrogen_references(engine):
    source = AutoTextParser("F/C=C/F\nF[C@H](Cl)Br", parser_detection="smi")
    document = source.format_transform("cml", engine=engine, frame=[1, 0])
    for last in (False, True):
        selected = _read(document, only_last_frame=last, capture_source_evidence=True)
        assert _smiles(selected) == ("F/C=C/F" if last else "F[C@H](Cl)Br")
        assert selected.file_frame_index == int(last)
    ids = [node.attrib["id"] for node in ET.fromstring(document).findall(".//{*}atom")]
    assert len(ids) == len(set(ids))


@pytest.mark.parametrize("smiles", ["F[C@@](Cl)(Br)I", "F[C@H](Cl)Br", "C[C@@H](N)C(=O)O"])
def test_external_rdkit_and_marvin_parity_conventions(smiles):
    graph = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(graph)
    for serializer in (Chem.MolToCMLBlock, Chem.MolToMrvBlock):
        assert _smiles(_read(serializer(graph))) == Chem.MolToSmiles(graph)


def test_rdkit_cml_placeholder_for_a_non_vertex_hydrogen_is_not_an_atom_id():
    graph = Chem.MolFromSmiles("F[C@H](Cl)Br")
    root = ET.fromstring(Chem.MolToCMLBlock(graph))
    parity = root.find(".//{*}atomParity")
    # The Windows serializer can emit a numeric ID outside the atom table.
    parity.set("atomRefs4", "a0 a2 a3 a623")
    text = ET.tostring(root, encoding="unicode")
    _assert_stereo_roundtrip(text, Chem.MolToSmiles(graph))
    for malformed in (
        text.replace('id="m-1"', 'id="ordinary"'),
        text.replace("a0 a2 a3 a623", "a0 a2 a623 a1"),
        text.replace("a623", "ghost"),
        text.replace("a623", "a2"),
        text.replace('hydrogenCount="1"', 'hydrogenCount="0"'),
    ):
        with pytest.raises(ParseError, match="atomRefs4|atomParity"):
            _read(malformed)


def test_explicit_spin_coupling_survives_with_local_radicals():
    text = _molecule(
        [
            ("left", "O", 'hydrogenCount="0" spinMultiplicity="2"'),
            ("right", "O", 'hydrogenCount="0" spinMultiplicity="2"'),
        ],
        [("left right", "S")],
        'spinMultiplicity="1"',
    )
    original = _read(text)
    assert original.formal_num_radicals == [1, 1] and original.multiplicity == 1
    for engine in CML_ENGINES:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            restored = _read(original.format_transform("cml", engine=engine))
        assert (restored.formal_num_radicals, restored.multiplicity) == ([1, 1], 1)


@pytest.mark.parametrize(
    ("text", "error"),
    [
        (_molecule(_TWO_C, [("right left", "S"), ("left right", "D")]), "Duplicate"),
        (_molecule(_TWO_C, [("left left", "S")]), "self-referential"),
        (_molecule(_TWO_C, [("right ghost", "S")]), "atomRefs2"),
        (_molecule(_TWO_C, [("right left", "1..")]), "bond order"),
        (_molecule(_TWO_C, [("right left", "1")], 'formalCharge="1"'), "charge"),
        (_molecule([("c", "C", 'hydrogenCount="-1"')], []), "hydrogenCount"),
        (_molecule([("c", "C", 'formalCharge="1.5"')], []), "formalCharge"),
        (_molecule([("c", "C", ""), ("c", "N", "")], []), "atom id"),
        (
            _molecule(_TWO_C, [("right left", "2")]).replace(
                'order="2"/>',
                'order="2"><bondStereo atomRefs4="right left bogus ghost">T</bondStereo></bond>',
            ),
            "atomRefs4",
        ),
    ],
)
def test_inconsistent_graph_is_never_replaced_by_a_distance_guess(text, error):
    with pytest.raises(ParseError, match=error):
        _read(text)


@pytest.mark.parametrize("engine", CML_ENGINES)
@pytest.mark.parametrize("alternating", [True, False])
def test_aromatic_and_kekule_orders_are_not_interchanged(alternating, engine):
    rows = [(f"x{i}", "C", "") for i in range(6)]
    orders = ["1", "2"] * 3 if alternating else ["A"] * 6
    edges = [(f"x{i} x{(i + 1) % 6}", value) for i, value in enumerate(orders)]
    source = _read(_molecule(rows, edges))
    expected = [1.0, 2.0] * 3 if alternating else [1.5] * 6
    for frame in (source, _read(source.format_transform("cml", engine=engine))):
        assert [b.GetBondTypeAsDouble() for b in frame.rdmol.GetBonds()] == expected
        assert all(a.GetIsAromatic() != alternating for a in frame.rdmol.GetAtoms())


@pytest.mark.parametrize("engine", CML_ENGINES)
@pytest.mark.parametrize(
    ("order", "expected"),
    [
        ("4", Chem.BondType.QUADRUPLE),
        ("0", Chem.BondType.ZERO),
        ("unknown", Chem.BondType.UNSPECIFIED),
    ],
)
def test_unusual_orders_survive_mixed_documents(engine, order, expected):
    from types import SimpleNamespace

    from molop.io.codec_registry import write

    frames = [
        AutoTextParser("F[C@H](Cl)Br", parser_detection="smi")[0],
        _read(_molecule(_TWO_C, [("right left", order)])),
    ]
    with pytest.warns(RuntimeWarning, match="standard CML"):
        text = write("cml", SimpleNamespace(frames=frames), engine=engine, frame=[0, 1])
    assert _smiles(_read(text)) == "F[C@H](Cl)Br"
    last = _read(text, only_last_frame=True)
    assert last.rdmol.GetBondWithIdx(0).GetBondType() == expected
    assert last.bonds == frames[1].bonds


@pytest.mark.parametrize("engine", CML_ENGINES)
@pytest.mark.parametrize(
    "smiles", ["C[13CH3]", "[NH4+].[Cl-]", "[CH3]", "c1cc[nH]c1", "[nH+]1ccccc1", "F[C@@H](Cl)Br"]
)
def test_bracket_hydrogens_are_distinct_from_implicit_h_and_vertices(engine, smiles):
    def sites(frame):
        return [
            (a.GetAtomicNum(), a.GetIsotope(), a.GetNumExplicitHs(), a.GetNumImplicitHs())
            for a in frame.rdmol.GetAtoms()
        ]

    source = AutoTextParser(smiles, parser_detection="smi")[0]
    restored = _read(source.format_transform("cml", engine=engine))
    assert _smiles(restored) == _smiles(source)
    assert sites(restored) == sites(source)
    assert restored.formal_charges == source.formal_charges
    assert restored.formal_num_radicals == source.formal_num_radicals


@pytest.mark.parametrize("detection", ["auto", "openbabel"])
@pytest.mark.parametrize("last", [True, False])
def test_component_ids_are_local_to_the_selected_outer_molecule(detection, last):
    fragments = (
        '<molecule formalCharge="0">'
        + _molecule([("a", "Cl", "")], attributes='formalCharge="-1"')
        + _molecule([("a", "N", 'hydrogenCount="4"')], attributes='formalCharge="1"')
        + "</molecule>"
    )
    other = _molecule(_TWO_C, [("right left", "D")])
    records = [other, fragments] if last else [fragments, other]
    text = "<cml>" + "".join(records) + "</cml>"
    model = AutoTextParser(
        text, parser_detection=detection, only_last_frame=last, capture_source_evidence=True
    )
    assert model.source_segments[0].frame_count == 2
    assert _smiles(model[0]) == "[Cl-].[NH4+]"
    assert model[0].formal_charges == [-1, 1]
    assert model[0].atoms == [17, 7] and model[0].bonds == []
    assert model[0].file_frame_index == int(last)
    assert _smiles(_read(model[0].format_transform("cml"))) == "[Cl-].[NH4+]"


@pytest.mark.parametrize(
    "xml",
    [
        '<molecule><atomArray atomID="me ox" elementType="C O" hydrogenCount="2 0" x2="0 1" y2="0 1"/><bondArray atomRef1="me" atomRef2="ox" order="2"/></molecule>',
        '<molecule><atomArray><stringArray builtin="atomId">me ox</stringArray><stringArray builtin="elementType">C O</stringArray></atomArray><bondArray><stringArray builtin="atomRef">me</stringArray><stringArray builtin="atomRef">ox</stringArray><stringArray builtin="order">2</stringArray></bondArray></molecule>',
        '<molecule><atomArray><atom id="me"><string builtin="elementType">C</string></atom><atom id="ox"><string builtin="elementType">O</string></atom></atomArray><bondArray><bond><string builtin="atomRef">me</string><string builtin="atomRef">ox</string><string builtin="order">2</string></bond></bondArray></molecule>',
        '<c:cml xmlns:c="http://www.xml-cml.org/schema"><c:molecule><c:atomArray><c:atom id="me" elementType="C"/><c:atom id="ox" elementType="O"/></c:atomArray><c:bondArray><c:bond atomRefs2="me ox" order="D"/></c:bondArray></c:molecule></c:cml>',
    ],
)
def test_compact_legacy_and_namespaced_atom_tables(xml):
    frame = _read(xml)
    assert _smiles(frame) == "C=O"
    assert frame.atoms == [6, 8] and frame.bonds == [(0, 1, 2, 0)]
    assert [a.GetTotalNumHs() for a in frame.rdmol.GetAtoms()] == [2, 0]
    if "x2=" in xml:
        np.testing.assert_array_equal(frame.coords.m, [[0, 0, 0], [1, 1, 0]])


@pytest.mark.parametrize(
    ("xml", "issue"),
    [
        (
            '<molecule><atomArray atomID="c o" elementType="C O" x2="0 1" y2="0"/></molecule>',
            "columns",
        ),
        (_molecule(_TWO_C[:1] + [("b", "C", "")], []), "cover every atom"),
        (_molecule([("a", "C", 'xyz3="0 1 NaN"')]), "coordinate"),
        (_molecule([("a", "C", 'xy2="3"')]), "coordinate"),
        (_molecule(_TWO_C, [("right left", "A")]), "outside a ring"),
        ("<molecule>" + _molecule(_TWO_C) + "</molecule>", "Incomplete nested"),
        ("<molecule>" + _molecule(_TWO_C, [], 'count="2"') + "</molecule>", "non-unit"),
        (
            "<molecule>"
            + _molecule([("a", "Cl", 'formalCharge="-1"')], [], 'formalCharge="0"')
            + "</molecule>",
            "component charge",
        ),
    ],
)
def test_incomplete_tables_or_components_cannot_be_silently_truncated(xml, issue):
    with pytest.raises(ParseError, match=issue):
        _read(xml)


def test_we_do_not_add_hydrogens_to_ions_or_an_isolated_spin_site():
    ions = _read(_molecule([("a", "Na", 'formalCharge="1"'), ("b", "Cl", 'formalCharge="-1"')]))
    assert _smiles(ions) == "[Cl-].[Na+]"
    assert not ions.bonds and ions.formal_charges == [1, -1]
    ox = _read(_molecule([("o", "O", 'hydrogenCount="0" spinMultiplicity="1"')]))
    for frame in (ox, _read(ox.format_transform("cml"))):
        assert frame.rdmol.GetAtomWithIdx(0).GetTotalNumHs() == 0
        assert frame.formal_num_radicals == [0] and frame.multiplicity == 1
        assert frame.to_SMILES() == "[O]"


def test_unlocated_molecular_spin_does_not_get_recomputed_from_zero_atomic_spins():
    source = _read(_molecule(_TWO_C, [("right left", "S")], 'spinMultiplicity="3"'))
    for engine in CML_ENGINES:
        recovered = _read(source.format_transform("cml", engine=engine))
        assert recovered.multiplicity == 3
        assert recovered.formal_num_radicals == source.formal_num_radicals


@pytest.mark.parametrize("engine", CML_ENGINES)
@pytest.mark.parametrize(
    "smiles",
    [
        "C=CC1=C(C)c2cc3[nH]c(cc4nc(cc5[nH]c(cc1n2)c(C)c5CCC(=O)O)C(CCC(=O)O)=C4C)c(C)c3C=C",
        "[O-][N+]1=Cc2ccc[o+]2[Cu]12[N+]([O-])=Cc1ccc[o+]12",
        "CCc1cc[c-](C)[n+](=O)c1",
    ],
)
def test_aromatic_edges_never_inherit_kekule_double_bond_stereo(smiles, engine):
    # Three structures from the NCI collection distributed with RDKit.
    graph = Chem.MolFromSmiles(smiles)
    text = write_frame("cml", graph, engine=engine)
    root = ET.fromstring(text)
    aromatic = root.findall(".//{*}bond[@order='A']")
    assert len(aromatic) == sum(b.GetIsAromatic() for b in graph.GetBonds())
    assert all(row.find("{*}bondStereo") is None for row in aromatic)
    assert _smiles(_read(text)) == Chem.MolToSmiles(graph)


@pytest.mark.parametrize("smiles", ["F[C@@H](Cl)Br", "F/C=C/Cl"])
def test_mrv_drawing_keeps_external_stereo_and_does_not_replace_absent_geometry(smiles):
    graph = Chem.MolFromSmiles(smiles)
    xml = write_frame("cml", graph)
    assert Chem.MolToSmiles(Chem.MolFromMrvBlock(xml)) == smiles
    frame = _read(xml)
    assert _smiles(frame) == smiles
    assert frame.coords.shape == (0, 3)
    root = ET.fromstring(xml)
    root.find(".//{*}atom").set("x2", "2.457")
    edited = _read(ET.tostring(root, encoding="unicode"))
    assert edited.coords.m[0, 0] == pytest.approx(2.457)
    assert _smiles(edited) == smiles


@pytest.mark.parametrize("tag", ["W", "H"])
def test_wedge_without_positions_has_direction_but_no_assigned_chirality(tag):
    xml = _molecule(
        [("me", "C", ""), ("ctr", "C", ""), ("f", "F", ""), ("cl", "Cl", "")],
        [("me ctr", "S"), ("ctr f", "1"), ("ctr cl", "1")],
    ).replace('order="S"/>', f'order="S"><bondStereo atomRefs2="ctr me">{tag}</bondStereo></bond>')
    original = _read(xml)
    for frame in (
        original,
        *(_read(original.format_transform("cml", engine=e)) for e in CML_ENGINES),
    ):
        assert _smiles(frame) == "CC(F)Cl"
        bond = frame.rdmol.GetBondBetweenAtoms(0, 1)
        assert bond.GetBeginAtomIdx() == 1
        assert bond.GetBondDir() == (
            Chem.BondDir.BEGINWEDGE if tag == "W" else Chem.BondDir.BEGINDASH
        )


@pytest.mark.parametrize(
    "smiles, multiplicity",
    [("N", 1), ("[CH3]", 2), ("c1cc[nH]c1", 1), ("F[C@@H](Cl)Br", 1), ("F/C=C/Cl", 1)],
)
@requires_openbabel_cml
def test_openbabel_native_graph_preserves_aromaticity_and_does_not_guess_spin(smiles, multiplicity):
    from openbabel import openbabel as ob
    from openbabel import pybel

    source = pybel.readstring("smi", smiles)
    source.OBMol.UnsetFlag(ob.OB_TSPIN_MOL)
    source.title = "sample"
    xml = write_frame("cml", SimpleNamespace(omol=source), engine="openbabel")
    assert not source.OBMol.HasFlag(ob.OB_TSPIN_MOL)
    assert "sample" in xml
    restored = _read(xml)
    assert _smiles(restored) == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
    assert restored.multiplicity == multiplicity


@requires_openbabel_cml
def test_native_openbabel_singlet_coupling_is_explicit():
    from openbabel import openbabel as ob
    from openbabel import pybel

    source = pybel.readstring("smi", "[O][O]")
    for atom in ob.OBMolAtomIter(source.OBMol):
        atom.SetSpinMultiplicity(2)
    source.OBMol.SetTotalSpinMultiplicity(1)
    xml = write_frame("cml", SimpleNamespace(omol=source), engine="openbabel")
    restored = _read(xml)
    assert (restored.multiplicity, restored.formal_num_radicals) == (1, [1, 1])


@pytest.mark.parametrize("permutation", [1, 2, 3])
@requires_openbabel_cml
def test_native_openbabel_coordination_stereo_remains_available(permutation):
    from molop.structure.FormatConverter import rdmol_to_omol

    graph = Chem.MolFromSmiles(f"[Pt@SP{permutation}](Cl)(Br)(F)I")
    omol = rdmol_to_omol(graph)
    with pytest.warns(RuntimeWarning, match="Use SDF"):
        xml = write_frame("cml", SimpleNamespace(omol=omol), engine="openbabel")
    restored = _read(xml)
    assert _smiles(restored) == Chem.MolToSmiles(graph)
    assert restored.rdmol.GetAtomWithIdx(0).GetIntProp("_chiralPermutation") == permutation
