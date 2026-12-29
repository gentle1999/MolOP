"""Exercise the alternative inputs advertised by structure writers."""

from xml.etree import ElementTree as ET

import numpy as np
import pytest


# Load RDKit's native Chem extension before Open Babel.
# isort: off
from rdkit import Chem
from openbabel import openbabel as ob
from openbabel import pybel
# isort: on

from molop import AutoMemoryParser
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_registry import get_writer_requirements, write, write_frame
from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameMemory
from molop.unit import atom_ureg

from .conversion_matrix import _File, _Frame


GRAPH_WRITERS = [
    ("smi", {}),
    ("sdf", {"engine": "rdkit"}),
    ("sdf", {"engine": "openbabel"}),
    ("cml", {"engine": "rdkit"}),
    ("cml", {"engine": "openbabel"}),
]
POSITIONS = np.array([[0.31, -0.25, 1.70], [1.56, 0.01, 1.74]])
CELL = 'Lattice="4 0 0 0 5 0 0 0 6" pbc="T F T"'


def _render(frame, target, options, mode):
    """All four public paths must select the same projection."""

    def comparable(text):
        # Open Babel includes the wall-clock minute in the program header.
        return text.splitlines()[2:] if target == "sdf" else text

    job = _File(frames=[frame])
    out = write_frame(target, frame, **options)
    assert comparable(write(target, job, **options)) == comparable(out)
    for model in (frame, job):
        check = model.check_export(target, **options)
        result = model.format_transform(target, return_report=True, **options)
        assert check.ok and result.ok, (check.failure, result.failure)
        assert check.writer_modes == result.writer_modes == (mode,)
        assert check.warnings == result.warnings
        assert comparable(result.value) == comparable(out)
    return out


def _assert_carbonyl(text, target, options, *, coords=False):
    if target == "cml" and options["engine"] == "openbabel":
        root = ET.fromstring(text)
        atoms = root.findall(".//{*}atom")
        assert [a.get("elementType") for a in atoms] == ["C", "O"]
        (bond,) = root.findall(".//{*}bond")
        assert bond.get("order") in ("2", "D")
        assert set(bond.get("atomRefs2").split()) == {a.get("id") for a in atoms}
        if coords:
            positions = [[float(a.get(v)) for v in ("x3", "y3", "z3")] for a in atoms]
            np.testing.assert_allclose(positions, POSITIONS, atol=1e-6)
    else:
        if target == "cml":
            graph = Chem.MolFromMrvBlock(text)
        else:
            graph = AutoMemoryParser(text, parser_detection=target)[0].rdmol
        assert Chem.MolToSmiles(graph) == "C=O"
        if coords and target != "smi":
            np.testing.assert_allclose(graph.GetConformer().GetPositions(), POSITIONS, atol=1e-5)


@pytest.mark.parametrize(("target", "options"), GRAPH_WRITERS)
@pytest.mark.parametrize(
    "representation", ["rdmol", "omol", "raw", "atoms", "atom_symbols", "native"]
)
def test_graph_alternatives_need_no_positions_or_state(target, options, representation):
    rd = Chem.MolFromSmiles("C=O")
    py = pybel.readstring("smi", "C=O")
    if representation == "rdmol":
        data = {"rdmol": rd}
    elif representation in ("omol", "raw"):
        data = {"omol": py if representation == "omol" else py.OBMol}
    else:
        data = {
            "bonds": [(0, 1, 2, 0)],
            "formal_charges": [0, 0],
            "formal_num_radicals": [0, 0],
        }
        if representation == "atom_symbols":
            data["atom_symbols"] = ["C", "O"]
        else:
            data["atoms"] = [6, 8]
    provided, _ = get_writer_requirements(target)
    assert not provided.missing_fields(data, options)
    frame = XYZFileFrameMemory(**data) if representation == "native" else _Frame(**data)
    _assert_carbonyl(_render(frame, target, options, "graph"), target, options)
    assert not rd.GetNumConformers() and py.dim == 0


@pytest.mark.parametrize(("target", "options"), GRAPH_WRITERS)
@pytest.mark.parametrize("kind", ["atoms", "atom_symbols", "native"])
def test_inference_accepts_just_positions_elements_and_state(target, options, kind):
    data = {
        "charge": 0,
        "multiplicity": 1,
        "coords": np.array([[0, 0, 0], [0, 0, 0.096], [0.093, 0, -0.024]]) * atom_ureg.nanometer,
    }
    if kind == "atom_symbols":
        data["atom_symbols"] = ["O", "H", "H"]
    else:
        data["atoms"] = [8, 1, 1]
    _, infer = get_writer_requirements(target)
    assert not infer.missing_fields(data, options)
    model = XYZFileFrameMemory(**data) if kind == "native" else _Frame(**data)
    text = _render(model, target, options, "infer")
    if target == "cml":
        root = ET.fromstring(text)
        assert [a.get("elementType") for a in root.findall(".//{*}atom")] == ["O", "H", "H"]
        assert len(root.findall(".//{*}bond")) == 2
    else:
        graph = AutoMemoryParser(text, parser_detection=target)[0].rdmol
        assert Chem.MolToSmiles(Chem.RemoveHs(graph)) == "O"
    assert data["coords"].units == atom_ureg.nanometer


@pytest.mark.parametrize(("target", "options"), GRAPH_WRITERS)
@pytest.mark.parametrize("wrapped", [True, False])
def test_openbabel_graph_accepts_optional_positions_without_mutating_the_graph(
    target, options, wrapped
):
    py = pybel.readstring("smi", "C=O")
    before = [a.coords for a in py.atoms]
    frame = _Frame(
        omol=py if wrapped else py.OBMol,
        coords=(POSITIONS * atom_ureg.angstrom).to("bohr"),
        atom_symbols=["C", "O"],
    )
    text = _render(frame, target, options, "graph")
    _assert_carbonyl(text, target, options, coords=True)
    assert py.dim == 0 and [a.coords for a in py.atoms] == before
    frame.atom_symbols.reverse()
    if target == "smi":
        assert write_frame(target, frame, **options) == text
    else:
        with pytest.raises(ValueError, match="atom order"):
            write_frame(target, frame, **options)


@pytest.mark.parametrize(("target", "options"), GRAPH_WRITERS)
def test_graph_absence_is_distinct_from_an_explicit_empty_bond_table(target, options):
    frame = _Frame(atoms=[2], formal_charges=[0], formal_num_radicals=[0])
    for status in ("provided", "succeeded"):
        frame.topology_reconstruction_status = status
        check = frame.check_export(target, **options)
        assert check.writer_modes == ("graph",) and check.missing == ("bonds",)
        with pytest.raises(MissingExportData, match="bond table"):
            write_frame(target, frame, **options)
    frame.bonds = []
    assert _render(frame, target, options, "graph")
    frame.omol = pybel.Molecule(ob.OBMol())
    assert frame.check_export(target, **options).missing == ("graph",)


@pytest.mark.parametrize("engine", ["rdkit", "openbabel"])
@pytest.mark.parametrize("multiplicity", [None, 1, 3])
def test_sdf_table_preserves_coupling_only_when_specified(engine, multiplicity):
    frame = _Frame(
        atoms=[8, 8], bonds=[(0, 1, 1, 0)], formal_charges=[0, 0], formal_num_radicals=[1, 1]
    )
    if multiplicity is not None:
        frame.multiplicity = multiplicity
    text = _render(frame, "sdf", {"engine": engine}, "graph")
    restored = AutoMemoryParser(text, parser_detection="sdf")[0]
    assert restored.formal_num_radicals == [1, 1]
    assert restored.multiplicity == (multiplicity or 3)
    assert ("MolOP_COUPLED_SPIN" in text) == (multiplicity == 1)


@pytest.mark.parametrize("key", ["charge", "multiplicity"])
def test_conflicting_total_state_does_not_replace_a_supplied_bond_table(key):
    frame = _Frame(atoms=[11], bonds=[], formal_charges=[1], formal_num_radicals=[0])
    assert AutoMemoryParser(write_frame("sdf", frame))[0].charge == 1
    setattr(frame, key, 0 if key == "charge" else 2)
    with pytest.raises(ValueError, match="disagrees"):
        write_frame("sdf", frame)
    assert frame.check_export("sdf").failure.code == "writer_error"


@pytest.mark.parametrize("bad", ["Lattice=bad", ["old comment"]])
def test_xyz_explicit_comment_replaces_even_unusable_old_metadata(bad):
    frame = _Frame(atom_symbols=["He"], coords=[[1, 2, 3]], comment=bad, pbc=(False,) * 3)
    text = _render(frame, "xyz", {"comment": "fresh title"}, "geometry")
    assert text.splitlines()[1] == "comment fresh title"
    assert frame.comment == bad
    assert not frame.check_export("xyz").ok
    assert not frame.check_export("xyz", comment="pbc=invalid").ok


def test_xyz_without_independent_cell_fields_preserves_the_supplied_comment():
    frame = _Frame(atoms=[2], coords=[[1, 2, 3]], comment=CELL)
    text = _render(frame, "xyz", {}, "geometry")
    assert "charge" not in text
    restored = AutoMemoryParser(text)[0]
    assert restored.pbc == (True, False, True)
    np.testing.assert_array_equal(restored.cell.m, np.diag([4, 5, 6]))
    frame.charge = 1
    options = {"comment": "charge 1 multiplicity 2"}
    restored = AutoMemoryParser(_render(frame, "xyz", options, "geometry"))[0]
    assert (restored.charge, restored.multiplicity) == (1, 2)


@pytest.mark.parametrize(
    ("target", "options"),
    [("smi", {}), ("cml", {"engine": "rdkit"}), ("cml", {"engine": "openbabel"})],
)
def test_loss_of_declared_spin_coupling_is_reported_once_per_selection(target, options):
    frame = _Frame(
        atoms=[8, 8],
        bonds=[(0, 1, 1, 0)],
        formal_charges=[0, 0],
        formal_num_radicals=[1, 1],
        multiplicity=1,
    )
    job = _File(frames=[frame])
    with pytest.warns(RuntimeWarning, match="Use SDF") as direct:
        text = write_frame(target, frame, **options)
    assert len(direct) == 1
    if target == "smi":
        assert AutoMemoryParser(text)[0].multiplicity == 3
    else:
        molecule = ET.fromstring(text)
        if options["engine"] == "rdkit":
            graph = Chem.MolFromMrvBlock(text)
            assert [a.GetNumRadicalElectrons() for a in graph.GetAtoms()] == [1, 1]
            assert not graph.HasProp("MolOP_COUPLED_SPIN")
            molecule = molecule.find(".//{*}molecule")
        assert molecule.get("spinMultiplicity") == "1"
        # Other readers can ignore the coupling, but both MolOP paths
        # must restore the molecular state and the two local spins.
        restored = AutoMemoryParser(text)[0]
        assert restored.multiplicity == 1
        assert restored.formal_num_radicals == [1, 1]
    for method, extra in ((job.check_export, {}), (job.format_transform, {"return_report": True})):
        with pytest.warns(RuntimeWarning, match="Use SDF") as caught:
            result = method(target, frame=[0, 0], **options, **extra)
        assert result.ok and len(caught) == 1
        (note,) = result.warnings
        assert note.code == f"{target}_spin" and note.fields == ("multiplicity",)
    frame.multiplicity = 3
    assert frame.check_export(target, **options).warnings == ()


def test_graph_inference_uses_job_state_but_preserves_atoms_and_provided_graphs():
    frame = _Frame(atoms=[1, 1], coords=[[0, 0, 0], [0, 0, 0.74]], multiplicity=3)
    options = {"add_gjf_connectivity": True, "charge": 0, "multiplicity": 1}
    text = write_frame("gjf", frame, **options)
    inferred = AutoMemoryParser(text, parser_detection="gjf")[0]
    assert (inferred.charge, inferred.multiplicity) == (0, 1)
    assert inferred.atoms == [1, 1] and "\n1 2 1.0\n2\n" in text
    assert not hasattr(frame, "charge") and frame.multiplicity == 3
    assert frame.check_export("gjf", add_gjf_connectivity=True, charge=None).missing == ("charge",)
    with pytest.raises(TypeError, match="atoms"):
        write_frame("gjf", frame, atoms=[2], coords=None, **options)
    frame.rdmol = Chem.MolFromSmiles("[H].[H]")
    provided = write_frame("gjf", frame, **options)
    assert "\n1\n2\n" in provided and frame.rdmol.GetNumBonds() == 0


@pytest.mark.parametrize("comment", ["", None])
def test_empty_xyz_override_retains_stored_title_or_geometry_default(comment):
    (mode,) = get_writer_requirements("xyz")
    field = next(item for item in mode.optional if item.name == "metadata")
    assert field.arguments == ("comment",)
    options = {"comment": comment}
    base = {"atoms": [2], "coords": [[0, 0, 0]]}
    plain = _Frame(**base)
    assert _render(plain, "xyz", options, "geometry").splitlines()[1] == "comment MolOP"
    container = AutoMemoryParser("1\nold title\nHe 0 0 0\n")[0].comments
    for metadata in ({"comment": "old title"}, {"comments": container}):
        frame = _Frame(**base, **metadata)
        assert not field.missing(vars(frame))
        text = _render(frame, "xyz", options, "geometry")
        assert text.splitlines()[1] == "comment old title"
        override = {"comment": "replacement"}
        assert not field.missing({}, override)
        assert _render(frame, "xyz", override, "geometry").splitlines()[1] == "comment replacement"


def test_xyz_override_avoids_loading_a_stale_comment_even_with_a_cell():
    class Host(_Frame):
        @property
        def comment(self):
            raise AssertionError("This native field was explicitly replaced")

    frame = Host(atoms=[2], coords=[[0, 0, 0]], cell=np.diag([4, 5, 6]), pbc=(True, False, True))
    assert _render(frame, "xyz", {"comment": CELL}, "geometry").splitlines()[1] == f"comment {CELL}"


@pytest.mark.parametrize("engine", ["rdkit", "openbabel"])
def test_cml_only_requests_a_missing_backend_representation_once(engine):
    class Frame(_Frame):
        calls = 0

        def unavailable(self):
            self.calls += 1
            return None

        if engine == "rdkit":
            rdmol = property(unavailable)
            omol = pybel.readstring("smi", "C=O")
        else:
            omol = property(unavailable)
            rdmol = Chem.MolFromSmiles("C=O")

    frame = Frame()
    result = frame.format_transform("cml", engine=engine, return_report=True)
    assert result.ok and result.writer_modes == ("graph",) and frame.calls == 1
    _assert_carbonyl(result.value, "cml", {"engine": engine})


def test_openbabel_only_graph_can_fall_back_to_standard_cml_without_the_xml_plugin(monkeypatch):
    original = ob.OBConversion.SetOutFormat

    def without_cml(conversion, fmt, *args):
        return False if fmt == "cml" else original(conversion, fmt, *args)

    monkeypatch.setattr(ob.OBConversion, "SetOutFormat", without_cml)
    frame = _Frame(omol=pybel.readstring("smi", "C=O"), coords=POSITIONS)
    with pytest.warns(RuntimeWarning, match="Open Babel has no CML writer"):
        result = frame.format_transform("cml", engine="openbabel", return_report=True)
    assert result.ok and result.writer_modes == ("graph",)
    _assert_carbonyl(result.value, "cml", {"engine": "openbabel"}, coords=True)


@pytest.mark.parametrize("replacement", ["replacement", CELL])
def test_xyz_replacing_an_invalid_unused_cell_still_reports_the_loss(replacement):
    frame = _Frame(
        atoms=[2], coords=[[0, 0, 0]], cell=np.ones((3, 3)), pbc=(True,), comment="Lattice=bad"
    )
    options = {"comment": replacement}
    _render(frame, "xyz", options, "geometry")
    check = frame.check_export("xyz", **options)
    assert {field for note in check.warnings for field in note.fields} == {"cell", "pbc"}


@pytest.mark.parametrize(
    ("fields", "override", "expected", "lost"),
    [
        ({"charge": 1}, None, (0, 1), {"charge"}),
        ({"multiplicity": 2}, "", (0, 1), {"multiplicity"}),
        ({"charge": 0}, None, (0, 1), set()),
        ({"charge": 1, "comment": "charge 2 multiplicity 1"}, None, (2, 1), {"charge"}),
        ({"charge": 1}, "charge 1 multiplicity 2", (1, 2), set()),
        ({"charge": 1, "multiplicity": 2}, None, (1, 2), set()),
        ({"charge": 1, "multiplicity": 2}, "new", (0, 1), {"charge", "multiplicity"}),
    ],
)
def test_partial_xyz_state_is_optional_and_reports_the_actual_readback(
    fields, override, expected, lost
):
    frame = _Frame(atoms=[8], coords=[[0, 0, 0]], **fields)
    options = {"comment": override}
    text = _render(frame, "xyz", options, "geometry")
    if len(fields) == 1 and not override:
        assert "charge" not in text and "multiplicity" not in text
    restored = AutoMemoryParser(text)[0]
    assert (restored.charge, restored.multiplicity) == expected
    notes = frame.check_export("xyz", **options).warnings
    assert {field for note in notes for field in note.fields} == lost
