"""Reusable coordinate and graph exports watch the representation they consume."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest
from _helpers_export import CML_ENGINES, SDF_CML_ENGINES, requires_openbabel_cml, watch_preparations
from _helpers_export import File as _File
from _helpers_export import Frame as _Frame
from rdkit import Chem

from molop import AutoFileParser, AutoMemoryParser
from molop.io import codec_registry
from molop.io.base_models.data_classes.comments import Comment, CommentContainer
from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.base_models.data_classes.populations import (
    AtomicPopulationSeries,
    ChargeSpinPopulations,
)
from molop.io.base_models.data_classes.properties import BondOrderMatrix, BondOrders
from molop.io.base_models.Molecule import Molecule
from molop.structure.topology import COUPLED_SPIN_FIELD
from molop.unit import atom_ureg


@pytest.fixture
def prepare():
    with watch_preparations() as call:
        yield call


@pytest.mark.parametrize(
    "options", [{}, {"comment": ""}, {"comment": "override"}, {"blank_comment": True}]
)
def test_xyz_tracks_the_selected_element_and_comment_columns(prepare, options):
    display = Comment(text="shared")
    source = _Frame(
        atoms=[2],
        atom_symbols=["O"],
        coords=np.zeros((1, 3)),
        comment="native",
        comments=CommentContainer(items=[display]),
    )
    checked = source.check_export("xyz", **options)
    first = source.format_transform(checked)
    source.atom_symbols[0] = "F"
    display.text = "replacement"
    assert source.format_transform(checked) == first and prepare.call_count == 1
    source.comment = ""
    if options.get("comment") or options.get("blank_comment"):
        assert source.format_transform(checked) == first and prepare.call_count == 1
    else:
        assert "replacement" in source.format_transform(checked)
        display.metadata["unused"] = "not part of the comment text"
        assert "replacement" in source.format_transform(checked) and prepare.call_count == 2
        display.text = "latest"
        assert "latest" in source.format_transform(checked)
        assert prepare.call_count == 3
    source.atoms = None
    assert source.format_transform(checked).splitlines()[-1].startswith("F")


@pytest.mark.parametrize(
    "target,kind", [("xyz", "comment"), ("poscar", "title"), ("xdatcar", "title")]
)
def test_only_the_first_matching_comment_affects_the_header(prepare, target, kind):
    source = _Frame(
        atoms=[2],
        coords=np.zeros((1, 3)),
        cell=PeriodicCell(vectors=np.eye(3), pbc=(True,) * 3),
        comments=CommentContainer(),
    )
    first = source.comments.add("first", kind="annotation")
    used = source.comments.add("second", kind=kind)
    last = source.comments.add("third", kind=kind)
    plan = source.check_export(target, strict=True)
    initial = source.format_transform(plan)
    first.text, last.text = "unused", "also unused"
    source.comments.add("more", kind=kind)
    assert "second" in initial and source.format_transform(plan) == initial
    assert prepare.call_count == 1
    used.text = "changed"
    assert "changed" in source.format_transform(plan)
    first.kind = kind
    assert "unused" in source.format_transform(plan)
    source.comments.items.pop(0)
    assert "changed" in source.format_transform(plan)
    assert prepare.call_count == 4


def test_repeated_bad_diagnostic_inputs_do_not_leave_an_old_error(prepare):
    source = _Frame(atoms=[2], coords=np.zeros((1, 3)), topology_reconstruction_status=[])
    checked = source.check_export("xyz")
    assert not checked.ok and "list" in checked.failure.message
    assert source.format_transform(checked, return_report=True) == checked
    assert prepare.call_count == 1
    source.topology_reconstruction_status = {}
    changed = source.format_transform(checked, return_report=True)
    assert not changed.ok and "dict" in changed.failure.message
    assert source.format_transform(checked, return_report=True) == changed
    assert prepare.call_count == 2
    source.topology_reconstruction_status = "provided"
    repaired = source.format_transform(checked, return_report=True)
    assert repaired.ok and any("bonds" in w.fields for w in repaired.warnings)
    assert prepare.call_count == 3


def test_xyz_selects_the_lattice_when_a_stored_declaration_appears(prepare):
    cell = PeriodicCell(vectors=np.eye(3))
    source = _Frame(atoms=[2], coords=np.zeros((1, 3)), cell=cell, comment="plain")
    checked = source.check_export("xyz", strict=True)
    original = source.format_transform(checked, return_report=True)
    cell.vectors.m[0, 0] = 2
    assert source.format_transform(checked, return_report=True) == original
    assert prepare.call_count == 1
    source.comment = 'Lattice="1 0 0 0 1 0 0 0 1"'
    assert 'Lattice="2.0 ' in source.format_transform(checked)
    np.asarray(cell.vectors.m)[0, 0] = 3
    assert 'Lattice="3.0 ' in source.format_transform(checked)
    assert prepare.call_count == 3


def test_xyz_explicit_comment_can_hide_an_original_lattice(prepare):
    source = _Frame(atoms=[2], coords=np.zeros((1, 3)), comment="plain")
    checked = source.check_export("xyz", comment="replacement")
    first = source.format_transform(checked, return_report=True)
    source.comment = "also plain"
    assert source.format_transform(checked, return_report=True) == first
    assert not first.warnings and prepare.call_count == 1
    source.comment = 'Lattice="1 0 0 0 1 0 0 0 1"'
    after = source.format_transform(checked, return_report=True)
    assert after.value == first.value and after.warnings[0].fields == ("cell", "pbc")
    source.comment = "plain"
    assert source.format_transform(checked, return_report=True) == first
    assert prepare.call_count == 3


def test_xyz_explicit_lattice_compares_only_the_effective_cell(prepare):
    cell = PeriodicCell(vectors=np.eye(3))
    source = _Frame(atoms=[2], coords=np.zeros((1, 3)), cell=cell, pbc=(False,) * 3)
    checked = source.check_export("xyz", comment='Lattice="1 0 0 0 1 0 0 0 1"')
    first = source.format_transform(checked, return_report=True)
    source.pbc = (True,) * 3
    source.comment = 'Lattice="4 0 0 0 4 0 0 0 4"'
    assert source.format_transform(checked, return_report=True) == first
    assert not first.warnings and prepare.call_count == 1
    cell.vectors.m[0, 0] += 1
    after = source.format_transform(checked, return_report=True)
    assert after.value == first.value and after.warnings[0].fields == ("cell",)
    assert prepare.call_count == 2


@pytest.mark.parametrize("options", [{}, {"comment": "plain"}, {"blank_comment": True}])
def test_xyz_omitted_axes_follow_the_effective_cell(prepare, options):
    cell = PeriodicCell(vectors=np.eye(3), pbc=None)
    source = _Frame(atoms=[2], coords=np.zeros((1, 3)), cell=cell, pbc=(True,) * 3, comment="plain")
    checked = source.check_export("xyz", strict=True, **options)
    original = source.format_transform(checked, return_report=True)
    blank = options.get("blank_comment")
    assert original.warnings[0].fields == (("cell", "pbc") if blank else ("cell",))
    cell.pbc = (True,) * 3
    after = source.format_transform(checked, return_report=True)
    assert after.value == original.value and after.warnings[0].fields == ("cell", "pbc")
    assert prepare.call_count == (1 if blank else 2)
    cell.pbc = (False,) * 3
    assert source.format_transform(checked, return_report=True) == after
    assert prepare.call_count == (1 if blank else 2)
    cell.pbc = None
    assert source.format_transform(checked, return_report=True) == original
    assert prepare.call_count == (1 if blank else 3)


def test_xyz_replaced_declaration_distinguishes_removed_and_absent_boundaries(prepare):
    source = _Frame(atoms=[2], coords=np.zeros((1, 3)), comment='Lattice="1 0 0 0 1 0 0 0 1"')
    checked = source.check_export("xyz", comment="replacement")
    first = source.format_transform(checked, return_report=True)
    assert first.warnings[0].fields == ("cell", "pbc")
    source.cell = None
    assert source.format_transform(checked, return_report=True).warnings[0].fields == ("pbc",)
    source.pbc = None
    assert not source.format_transform(checked, return_report=True).warnings
    assert prepare.call_count == 3


@pytest.mark.parametrize(
    ("target", "options", "preferred"),
    [
        ("smi", {}, "rdmol"),
        ("sdf", {}, "rdmol"),
        ("sdf", {"engine": "openbabel"}, "rdmol"),
        ("cml", {}, "rdmol"),
        pytest.param("cml", {"engine": "openbabel"}, "omol", marks=requires_openbabel_cml),
    ],
)
def test_supplied_graph_priority_and_fallback(prepare, target, options, preferred):
    from openbabel import pybel

    source = _Frame(rdmol=Chem.MolFromSmiles("CC"), omol=pybel.readstring("smi", "CO"))
    checked = source.check_export(target, strict=True, **options)
    first = source.format_transform(checked)
    # There is no separate conformer, so even a conflicting atom table is unused.
    source.atoms = [7]
    source.bonds = [(0, 7, 1, 0)]
    source.charge = 99
    source.multiplicity = -2
    source.topology_make_stereochemistry = False
    if preferred == "rdmol":
        source.omol = pybel.readstring("smi", "CCO")
    else:
        source.rdmol = Chem.MolFromSmiles("CCO")
    assert source.format_transform(checked) == first and prepare.call_count == 1
    selected = getattr(source, preferred)
    setattr(source, preferred, None)
    fallback = source.format_transform(checked)
    assert fallback and fallback != first and prepare.call_count == 2
    setattr(source, preferred, selected)
    assert source.format_transform(checked) == first and prepare.call_count == 3


@pytest.mark.parametrize("target", ["smi", "sdf", "cml"])
def test_separate_coordinates_validate_atom_order_only_when_used(prepare, target):
    source = _Frame(
        rdmol=Chem.MolFromSmiles("CO"),
        coords=np.array([[0.0, 0.0, 0.0], [1.4, 0.0, 0.0]]),
        atoms=[6, 8],
        atom_symbols=["C", "O"],
    )
    checked = source.check_export(target, strict=True)
    initial = source.format_transform(checked, return_report=True)
    source.atom_symbols.reverse()
    assert source.format_transform(checked, return_report=True) == initial
    assert prepare.call_count == 1
    source.coords[1, 1] = 0.125
    source.atoms.reverse()
    result = source.format_transform(checked, return_report=True)
    if target == "smi":
        assert result == initial and prepare.call_count == 1
        source.coords = None
        assert not source.format_transform(checked, return_report=True).warnings
    else:
        assert result.failure and "atom order" in result.failure.message
    assert prepare.call_count == 2


@pytest.mark.parametrize("native", [False, True])
def test_strict_tracks_the_original_graph_without_reconstructing_it(prepare, native):
    graph = Chem.MolFromSmiles("CC")
    if native:
        source = Molecule.from_rdmol(graph)
        graph = source._rdmol
    else:
        source = _File(frames=[graph])
    checked = source.check_export("sdf", strict=True)
    first = source.format_transform(checked)
    assert source.format_transform(checked) == first and prepare.call_count == 1
    graph.SetProp("observer", "changed")
    assert "changed" in source.format_transform(checked) and prepare.call_count == 2


@pytest.mark.parametrize(
    ("first", "other"),
    [
        ("N[C@H](C)O", "N[C@@H](C)O"),
        ("F/C=C/F", r"F/C=C\F"),
        ("[Pt@SP1](Cl)(Br)(I)F", "[Pt@SP2](Cl)(Br)(I)F"),
    ],
)
def test_strict_detects_stereo_replacement_on_the_same_openbabel_graph(prepare, first, other):
    from openbabel import openbabel as ob
    from openbabel import pybel

    source = _Frame(omol=pybel.readstring("smi", first))
    checked = source.check_export("smi", strict=True)
    original = source.format_transform(checked)
    conversion = ob.OBConversion()
    assert conversion.SetInFormat("smi")
    assert conversion.ReadString(source.omol.OBMol, other)
    edited = source.format_transform(checked)
    assert edited != original and prepare.call_count == 2
    assert edited == source.format_transform("smi")


@pytest.mark.parametrize("engine", CML_ENGINES)
def test_strict_openbabel_metadata_updates_the_cml_diagnostic(prepare, engine):
    from openbabel import openbabel as ob
    from openbabel import pybel

    source = _Frame(omol=pybel.readstring("smi", "CC"))
    checked = source.check_export("cml", strict=True, engine=engine)
    initial = source.format_transform(checked, return_report=True)
    data = ob.OBPairData()
    data.SetAttribute("irrelevant")
    data.SetValue("1")
    source.omol.OBMol.CloneData(data)
    assert source.format_transform(checked, return_report=True) == initial
    assert prepare.call_count == 1
    data.SetAttribute(COUPLED_SPIN_FIELD)
    source.omol.OBMol.CloneData(data)
    with pytest.warns(RuntimeWarning, match="coupling of local spins"):
        current = source.format_transform(checked, return_report=True)
    assert [note.code for note in current.warnings] == ["cml_spin"]
    assert prepare.call_count == 2


@pytest.mark.parametrize("wrapped", [False, True])
@requires_openbabel_cml
def test_strict_openbabel_cml_follows_explicit_molecular_state_without_perception(prepare, wrapped):
    from openbabel import openbabel as ob
    from openbabel import pybel

    if not ob.OBConversion().SetOutFormat("cml"):
        pytest.skip("The Open Babel CML plugin is not installed")
    molecule = pybel.readstring("smi", "CO")
    graph = molecule.OBMol
    graph.UnsetFlag(ob.OB_TCHARGE_MOL)
    graph.UnsetFlag(ob.OB_TSPIN_MOL)
    source = _Frame(omol=molecule if wrapped else graph)
    assert not graph.HasFlag(ob.OB_TCHARGE_MOL) and not graph.HasFlag(ob.OB_TSPIN_MOL)
    checked = source.check_export("cml", strict=True, engine="openbabel")
    first = source.format_transform(checked)
    assert source.format_transform(checked) == first and prepare.call_count == 1
    assert not graph.HasFlag(ob.OB_TCHARGE_MOL) and not graph.HasFlag(ob.OB_TSPIN_MOL)
    graph.SetTotalCharge(1)
    charged = source.format_transform(checked)
    assert 'formalCharge="1"' in charged and prepare.call_count == 2
    assert not graph.HasFlag(ob.OB_TSPIN_MOL)
    graph.SetTotalSpinMultiplicity(4)
    quartet = source.format_transform(checked)
    assert 'spinMultiplicity="4"' in quartet and prepare.call_count == 3
    assert quartet == source.format_transform("cml", engine="openbabel")


def test_lazy_graph_is_never_read_to_choose_its_dependencies(prepare):
    from openbabel import pybel

    reads = []

    class Lazy(_Frame):
        @property
        def rdmol(self):
            reads.append(self.smiles)
            return Chem.MolFromSmiles(self.smiles) if self.smiles else None

    source = Lazy(smiles="CC", omol=pybel.readstring("smi", "CO"))
    checked = source.check_export("smi", strict=True)
    assert checked.ok and reads == []
    assert source.format_transform(checked) == "CC"
    source.notes = "irrelevant"
    assert source.format_transform(checked) == "CC"
    assert reads == ["CC"] and prepare.call_count == 1
    source.smiles = ""
    assert source.format_transform(checked) == "CO"
    assert reads == ["CC", ""] and prepare.call_count == 2


def test_invalid_table_recovers_through_an_explicit_graph_then_inference(prepare):
    source = _Frame(
        atoms=[6, 8],
        bonds=[(0, 1, 2, 0)],
        formal_charges=[0, 0],
        formal_num_radicals=[0, 0],
        charge=1,
        multiplicity=1,
    )
    checked = source.check_export("smi")
    assert not checked.ok
    source.charge = 0
    assert source.format_transform(checked) == "C=O"
    source.rdmol = Chem.MolFromSmiles("CC")
    assert source.format_transform(checked) == "CC"
    source.formal_charges.clear()
    source.formal_num_radicals.clear()
    source.bonds.clear()
    assert source.format_transform(checked) == "CC" and prepare.call_count == 3
    source.rdmol = None
    source.atoms = [8, 1, 1]
    source.coords = np.array([[0, 0, 0], [0, 0, 0.96], [0.93, 0, -0.24]])
    recovered = source.format_transform(checked, return_report=True)
    assert recovered.writer_modes == ("infer",)
    assert AutoMemoryParser(recovered.value)[0].atoms == [1, 8, 1]
    assert prepare.call_count == 4


def test_failed_graph_refreshes_its_hint_and_accepts_a_replacement(prepare):
    diagnostics = {"code": "INVALID_ELECTRONIC_TARGET", "message": "initial"}
    source = _Frame(
        atoms=[2],
        coords=np.zeros((1, 3)),
        topology_reconstruction_status="failed",
        topology_reconstruction_diagnostics=diagnostics,
    )
    checked = source.check_export("smi")
    assert checked.failure and "initial" in checked.failure.hint
    diagnostics["detail"] = "not part of the hint"
    assert source.format_transform(checked, return_report=True) == checked
    assert prepare.call_count == 1
    diagnostics["message"] = "modified"
    assert "modified" in source.format_transform(checked, return_report=True).failure.hint
    source.topology_reconstruction_status = "provided"
    source.rdmol = Chem.MolFromSmiles("[He]")
    assert source.format_transform(checked) == "[He]"
    assert prepare.call_count == 3


def test_inference_observes_native_controls(prepare):
    source = AutoMemoryParser("2\nhydrogen\nH 0 0 0\nH 0 0 0.74\n")[0]
    checked = source.check_export("smi")
    initial = source.format_transform(checked)
    source.topology_make_stereochemistry = False
    assert source.format_transform(checked) == initial and prepare.call_count == 2
    assert source.topology_reconstruction_status is None


def test_finite_graph_screen_depends_on_periodic_image_shifts_not_orders(prepare):
    edge = {"image_shift": [1, 0, 0], "order": 1}
    source = _Frame(
        atoms=[8, 1, 1],
        coords=np.array([[0, 0, 0], [0, 0, 0.96], [0.93, 0, -0.24]]),
        multiplicity=1,
        charge=0,
        periodic_bonds=[edge],
    )
    checked = source.check_export("smi", strict=True)
    assert checked.failure and "Periodic contacts" in checked.failure.message
    edge["order"] = 2
    assert source.format_transform(checked, return_report=True) == checked
    assert prepare.call_count == 1
    edge["image_shift"] = [0, 0, 0]
    assert AutoMemoryParser(source.format_transform(checked))[0].atoms == [1, 8, 1]
    assert prepare.call_count == 2


@pytest.mark.parametrize(
    ("target", "option"),
    [("xyz", "comment"), ("xyz", "blank_comment"), ("sdf", "engine"), ("cml", "engine")],
)
def test_invalid_writer_options_still_produce_a_report(target, option):
    source = _Frame(rdmol=Chem.MolFromSmiles("CO"), atoms=[6, 8], coords=np.zeros((2, 3)))
    checked = source.check_export(target, **{option: np.array([True, False])})
    assert not checked.ok
    assert source.format_transform(checked, return_report=True) == checked


@pytest.mark.parametrize("embed", ["populations", "bond_orders"])
def test_sdf_embeds_only_selected_annotations(prepare, embed):
    pop = AtomicPopulationSeries(scheme="mock", quantity="charge", values=[0.0, 0.0])
    matrix = BondOrderMatrix(scheme="mock", values=np.array([[0.0, 1.0], [1.0, 0.0]]))
    source = _Frame(
        rdmol=Chem.MolFromSmiles("CC"),
        charge_spin_populations=ChargeSpinPopulations(populations={"charges": pop}),
        bond_orders=BondOrders(bond_orders={"orders": matrix}),
        source_to_topology_atom_permutation=[0, 1],
        qm_software="native",
    )
    checked = source.check_export("sdf", **{f"embed_{embed}": True})
    initial = source.format_transform(checked)
    unused, included = (
        (matrix.values[0], pop.values) if embed == "populations" else (pop.values, matrix.values[0])
    )
    unused[1] += 0.25
    assert source.format_transform(checked) == initial and prepare.call_count == 1
    included[1] += 0.25
    edited = source.format_transform(checked)
    assert edited != initial and prepare.call_count == 2
    source.qm_software = "edited"
    assert "BY_EDITED" in source.format_transform(checked)
    source.source_to_topology_atom_permutation.reverse()
    assert not source.format_transform(checked, return_report=True).ok
    assert prepare.call_count == 4


@pytest.mark.parametrize(
    ("target", "kwargs", "annotated"),
    [
        ("sdf", {}, False),
        ("sdf", {"embed_nmr": True}, True),
        ("cml", {}, True),
        pytest.param("cml", {"engine": "openbabel"}, False, marks=requires_openbabel_cml),
    ],
)
def test_only_selected_shieldings_are_dependencies_of_graph_exports(
    prepare, target, kwargs, annotated
):
    data = Path(__file__).parent / "test_files/g16log/test_nmr.log"
    source = AutoFileParser(data, only_last_frame=True)[0]
    checked = source.check_export(target, strict=True, **kwargs)
    original = source.format_transform(checked, return_report=True)
    assert original.ok
    source.nmr.spin_spin_coupling_j = atom_ureg.Quantity(np.eye(len(source.atoms)), "Hz")
    assert source.format_transform(checked, return_report=True) == original
    assert prepare.call_count == 1
    source.nmr.shielding_tensors[0].atom_symbol = "Ne"
    result = source.format_transform(checked, return_report=True)
    if annotated:
        assert result.failure and "NMR shielding atom symbol" in result.failure.message
        assert prepare.call_count == 2
    else:
        assert result == original and prepare.call_count == 1


@pytest.mark.parametrize(
    ("target", "options"),
    [
        ("smi", {}),
        ("sdf", {}),
        ("sdf", {"engine": "openbabel"}),
        ("cml", {}),
        pytest.param("cml", {"engine": "openbabel"}, marks=requires_openbabel_cml),
    ],
)
def test_graph_without_annotations_ignores_qm_site_permutation(prepare, target, options):
    frame = AutoMemoryParser("2\nhydrogen\nH 0 0 0\nH 0 0 0.74\n")[0]
    assert frame.rdmol is not None and frame.topology_reconstruction_status == "succeeded"
    checked = frame.check_export(target, strict=True, **options)
    original = frame.format_transform(checked)
    frame.source_to_topology_atom_permutation = [1, 0]
    assert frame.format_transform(checked) == original
    frame.source_to_topology_atom_permutation = [0]
    assert frame.format_transform(checked) == original and prepare.call_count == 1
    assert frame.format_transform(frame.check_export(target, **options)) == original
    assert frame.format_transform(target, **options) == original


@pytest.mark.parametrize("keep", [False, True])
@pytest.mark.parametrize("status", ["failed", "suspicious_fallback"])
def test_smiles_rejects_a_graph_now_marked_untrusted(keep, status):
    frame = Molecule.from_rdmol(Chem.MolFromSmiles("CO"))
    checked = frame.check_export("smi", keep_hydrogens=keep)
    assert frame.format_transform(checked) == frame.format_transform("smi", keep_hydrogens=keep)
    frame.topology_reconstruction_status = status
    assert frame.format_transform(checked, return_report=True).missing == ("graph",)
    assert frame.format_transform("smi", keep_hydrogens=keep, return_report=True).missing == (
        "graph",
    )
    assert frame.format_transform("smi", keep_hydrogens=keep) == ""


@pytest.mark.parametrize(
    ("target", "options"),
    [("sdf", {"embed_nmr": True}), ("sdf", {"embed_populations": True}), ("cml", {})],
)
def test_annotations_cannot_reinstate_a_rejected_cached_graph(target, options):
    data = Path(__file__).parent / "test_files/g16log/test_nmr.log"
    frame = AutoFileParser(data, only_last_frame=True)[0]
    assert frame.format_transform(target, **options)
    checked = frame.check_export(target, **options)
    assert frame.format_transform(checked)
    frame.topology_reconstruction_status = "failed"
    assert frame.format_transform(checked, return_report=True).missing == ("graph",)
    assert frame.format_transform(target, **options, return_report=True).missing == ("graph",)


@pytest.mark.parametrize("engine", CML_ENGINES)
def test_scalar_engine_selection_follows_cml_graph_edits(prepare, engine):
    source = _Frame(rdmol=Chem.MolFromSmiles("CO"))
    checked = source.check_export("cml", engine=np.array(engine))
    first = source.format_transform(checked)
    source.rdmol = Chem.MolFromSmiles("CN")
    second = source.format_transform(checked)
    assert second != first and prepare.call_count == 2
    assert second == source.format_transform("cml", engine=engine)


@pytest.mark.parametrize("engine", ["rdkit", np.array("rdkit")])
@pytest.mark.parametrize("group", ["populations", "bond_orders"])
def test_sdf_tracks_keyed_qm_columns_without_their_metadata(prepare, monkeypatch, engine, group):
    from molop.io.codecs._export import revision

    scratch = np.ones(100_000)
    chunks = revision.iter_array_chunks

    def guard(values):
        assert not np.shares_memory(values, scratch)
        return chunks(values)

    monkeypatch.setattr(revision, "iter_array_chunks", guard)
    source = _Frame(
        rdmol=Chem.MolFromSmiles("CO"),
        charge_spin_populations=ChargeSpinPopulations(),
        bond_orders=BondOrders(),
        qm_software="source",
        source_to_topology_atom_permutation=[0, 1],
    )
    options = {"engine": engine, f"embed_{group}": True}
    checked = source.check_export("sdf", strict=True, **options)
    first = source.format_transform(checked)
    if group == "populations":
        records = source.charge_spin_populations.populations
        record = AtomicPopulationSeries(scheme="charge", quantity="charge", values=[0.1, -0.1])
        change = record.values
    else:
        records = source.bond_orders.bond_orders
        record = BondOrderMatrix(scheme="bond", values=np.eye(2))
        change = record.values[0]
    records["a.b"] = record
    record.metadata["scratch"] = scratch
    annotated = source.format_transform(checked)
    assert annotated != first and "A.B_BY_SOURCE" in annotated and prepare.call_count == 2
    record.source_label = "not emitted"
    scratch[0] += 1
    assert source.format_transform(checked) == annotated and prepare.call_count == 2
    change[1] += 0.25
    assert source.format_transform(checked) != annotated and prepare.call_count == 3
    records["7"] = record
    two = source.format_transform(checked)
    assert "7_BY_SOURCE" in two and prepare.call_count == 4
    records["a.b"] = records.pop("a.b")
    reordered = source.format_transform(checked)
    assert reordered != two and prepare.call_count == 5
    assert reordered == source.format_transform("sdf", **options)
    records.clear()
    assert source.format_transform(checked) == first


@pytest.mark.parametrize("options", [{}, {"comment": "note='pbc=F'"}])
def test_xyz_quoted_boundary_names_do_not_select_cell_values(prepare, options):
    source = _Frame(
        atoms=[2],
        coords=np.zeros((1, 3)),
        comment='note="Lattice=metadata pbc=F"',
        cell=PeriodicCell(vectors=np.eye(3)),
    )
    check = source.check_export("xyz", strict=True, **options)
    original = source.format_transform(check, return_report=True)
    source.cell.vectors.m[0, 0] = 2
    source.cell.pbc = (False,) * 3
    assert source.format_transform(check, return_report=True) == original
    assert prepare.call_count == 1


@pytest.mark.parametrize("target", ["smi", "sdf", "cml"])
def test_higher_priority_graph_provider_can_read_the_state_with_an_eager_fallback(prepare, target):
    from openbabel import pybel

    reads = []

    class Lazy(_Frame):
        @property
        def rdmol(self):
            reads.append(self.charge)
            return Chem.MolFromSmiles("CO" if self.charge == 0 else "C[NH3+]")

    source = Lazy(charge=0, omol=pybel.readstring("smi", "CN"))
    checked = source.check_export(target, strict=True)
    assert not reads
    first = source.format_transform(checked)
    assert first == source.format_transform(checked)
    assert reads == [0] and prepare.call_count == 1
    source.charge = 1
    assert source.format_transform(checked) != first
    assert reads == [0, 1] and prepare.call_count == 2


@pytest.mark.parametrize("target,engine", SDF_CML_ENGINES)
def test_lazy_coordinates_still_require_consistent_source_atom_order(prepare, target, engine):
    reads = []

    class Lazy(_Frame):
        @property
        def coords(self):
            reads.append("coords")
            return np.array([[0, 0, 0], [0, 1.4, 0]])

    source = Lazy(rdmol=Chem.MolFromSmiles("CO"), atoms=[6, 8])
    checked = source.check_export(target, engine=engine)
    assert checked.ok and reads == ["coords"]
    first = source.format_transform(checked)
    assert source.format_transform(checked) == first and reads == ["coords"]
    source.atoms.reverse()
    rejected = source.format_transform(checked, return_report=True)
    assert "atom order" in rejected.failure.message and prepare.call_count == 2
    assert reads == ["coords", "coords"]


def test_lazy_qm_values_need_verified_order_and_software_only_when_selected(prepare):
    reads = []

    class Lazy(_Frame):
        @property
        def charge_spin_populations(self):
            reads.append(self.qm_software)
            return ChargeSpinPopulations(
                populations={
                    "charge": AtomicPopulationSeries(scheme="x", quantity="charge", values=[0.0])
                }
            )

    source = Lazy(
        rdmol=Chem.MolFromSmiles("[He]"), qm_software="old", source_to_topology_atom_permutation=[0]
    )
    plain = source.check_export("sdf")
    checked = source.check_export("sdf", embed_populations=True)
    assert "CHARGE_BY_OLD" in source.format_transform(checked)
    source.qm_software = "new"
    assert "CHARGE_BY_NEW" in source.format_transform(checked)
    source.source_to_topology_atom_permutation[0] = 1
    rejected = source.format_transform(checked, return_report=True)
    assert "verified source atom order" in rejected.failure.message
    assert "CHARGE_BY" not in source.format_transform(plain)
    assert reads == ["old", "new", "new"] and prepare.call_count == 4


def test_xyz_lazy_comment_precedes_a_common_comment_container(prepare):
    reads = []

    class Lazy(_Frame):
        @property
        def comment(self):
            reads.append("comment")
            return 'Lattice="1 0 0 0 1 0 0 0 1"'

    source = Lazy(
        atoms=[2],
        coords=np.zeros((1, 3)),
        cell=PeriodicCell(vectors=np.eye(3)),
        comments=CommentContainer(),
    )
    checked = source.check_export("xyz", strict=True)
    assert 'Lattice="1 ' in source.format_transform(checked)
    source.cell.vectors.m[0, 0] = 2
    assert 'Lattice="2.0 ' in source.format_transform(checked)
    assert reads == ["comment", "comment"] and prepare.call_count == 2


@pytest.mark.parametrize("engine", CML_ENGINES)
def test_rejected_cml_graph_stops_before_lazy_providers(prepare, engine):
    from openbabel import pybel

    reads = []

    class Source(_Frame):
        @property
        def omol(self):
            reads.append("omol")
            return pybel.readstring("smi", "CO")

        def qm_embedded_rdmol(self):
            reads.append("rdmol")
            return Chem.MolFromSmiles("CO")

    frame = Source(topology_reconstruction_status="failed")
    checked = frame.check_export("cml", engine=engine)
    assert checked.missing == ("graph",)
    frame.charge = 1
    assert frame.format_transform(checked, return_report=True).missing == ("graph",)
    assert not reads and prepare.call_count == 1
    frame.topology_reconstruction_status = "provided"
    assert frame.format_transform(checked)
    assert reads == ["rdmol" if engine == "rdkit" else "omol"] and prepare.call_count == 2


@pytest.mark.parametrize("direct", [False, True])
def test_cml_resumes_qm_checks_when_a_coordinate_alias_invalidates_an_old_failure(direct):
    data = Path(__file__).parent / "test_files/g16log/test_nmr.log"
    source = AutoFileParser(data, only_last_frame=True)[0]
    assert source.format_transform("cml")
    alias = np.asarray(source.coords.m)
    source.topology_reconstruction_status = "failed"
    checked = source.check_export("cml", strict=True)
    assert checked.missing == ("graph",)
    source.nmr.shielding_tensors[0].atom_symbol = "Ne"
    alias[0, 0] += 1.0e-5
    report = source.format_transform("cml" if direct else checked, return_report=True)
    assert report.failure and "NMR shielding atom symbol" in report.failure.message


@pytest.mark.parametrize("domain", ["frame", "file"])
@pytest.mark.parametrize("target", ["xyz", "smi", "sdf", "cml"])
def test_structure_writers_share_their_declarations_and_prepare_once(domain, target):
    from molop.io.logic.coords import _diagnostics, _requirements

    writer = codec_registry.default_registry.resolve_writer(target, domain=domain)
    assert writer.writer_requirements is getattr(_requirements, f"{target.upper()}_MODES")
    assert writer.export_profile is getattr(_diagnostics, f"{target.upper()}_PROFILE")
    job = AutoMemoryParser("2\nhydrogen\nH 0 0 0\nH 0 0 0.74\n")
    assert job[0].rdmol is not None
    source = job if domain == "file" else job[0]
    options = {"frame": [0, 0], "embed_in_one_file": False} if domain == "file" else {}
    expected = source.format_transform(source.check_export(target, **options))
    cls = type(writer)
    with patch.object(cls, "prepare", autospec=True, side_effect=cls.prepare) as prepared:
        assert writer.write(source, **options) == expected
    assert prepared.call_count == 1


@pytest.mark.parametrize("engine", CML_ENGINES)
def test_cml_codec_adapters_do_not_bypass_checked_graph_validation(engine):
    from molop.io.codec_exceptions import MissingExportData
    from molop.io.codecs.cml_codec import CMLFrameWriter

    graph = SimpleNamespace(write=lambda fmt: "<cml/>")
    source = _Frame(rdmol=graph, omol=graph)
    writer = CMLFrameWriter()
    with pytest.raises(MissingExportData):
        writer.prepare(source, engine=engine)
    assert source.check_export("cml", engine=engine).missing == ("graph",)
    source.topology_reconstruction_status = "failed"
    with pytest.raises(MissingExportData):
        writer.write(source, engine=engine)


@pytest.mark.parametrize("engine", CML_ENGINES)
def test_cml_preserves_a_rejection_reported_during_lazy_graph_loading(engine):
    from openbabel import pybel

    from molop.io.codec_exceptions import MissingExportData
    from molop.io.codecs.cml_codec import CMLFrameWriter

    reads = []

    class Provider(_Frame):
        def qm_embedded_rdmol(self):
            reads.append("rdkit")
            self.topology_reconstruction_status = "failed"
            return Chem.MolFromSmiles("CO")

        @property
        def omol(self):
            reads.append("openbabel")
            self.topology_reconstruction_status = "suspicious_fallback"
            return pybel.readstring("smi", "CO")

    source = Provider()
    checked = source.check_export("cml", engine=engine)
    assert checked.ok and not reads
    assert source.format_transform(checked, return_report=True).missing == ("graph",)
    assert not vars(source)
    with pytest.raises(MissingExportData):
        CMLFrameWriter().write(source, engine=engine)
    assert reads == [engine, engine]
    assert source.topology_reconstruction_status in ("failed", "suspicious_fallback")
