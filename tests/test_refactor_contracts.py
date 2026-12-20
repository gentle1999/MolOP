from __future__ import annotations

import operator
import os
import pickle
import subprocess
import sys
from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

from molop import BatchParseError, iter_parse_outcomes
from molop.io.base_models import DataClasses
from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.DataClasses import QMModelChemistry
from molop.io.base_models.Molecule import Molecule
from molop.unit import atom_ureg


ROOT = Path(__file__).resolve().parents[1]
XYZ_FIXTURE = ROOT / "tests" / "test_files" / "xyz" / "dsgdb9nsd_125600-5" / "0.xyz"


@pytest.mark.parametrize("value", [-1, 119, 256, True, np.bool_(False), 1.0, "Xx"])
def test_invalid_atoms_cannot_be_coerced_to_another_element(value):
    with pytest.raises(ValueError, match="atomic number|element"):
        Molecule.from_coords([value], np.zeros((1, 3)))
    with pytest.raises(ValueError, match="atomic number|element"):
        Molecule(atoms=[value])


def test_coordinate_constructor_accepts_numpy_numbers_and_preserves_dummy_centers():
    molecule = Molecule.from_coords(np.array([0, 6, 1]), np.eye(3))
    assert molecule.atom_symbols == ["*", "C", "H"]
    assert molecule.total_electrons == 7
    molecule.atoms[1] = np.int32(8)
    assert molecule.atom_symbols == ["*", "O", "H"]
    assert type(molecule.atoms[1]) is int


@pytest.mark.parametrize("edit", ["replace", "append", "extend", "insert", "assign", "slice"])
def test_invalid_atom_edit_leaves_the_provided_graph_unchanged(edit):
    molecule = Molecule.from_coords(
        ["H", "H"],
        np.array([[0, 0, 0], [0, 0, 0.76]]),
        bonds=[(0, 1, 1, 0)],
        formal_charges=[0, 0],
        formal_num_radicals=[0, 0],
    )
    assert molecule.rdmol is not None
    with pytest.raises(ValueError, match="atomic number"):
        if edit == "assign":
            molecule.atoms = [1, 257]
        elif edit == "replace":
            molecule.atoms[0] = True
        elif edit == "slice":
            molecule.atoms[:] = [8, -1]
        elif edit == "append":
            molecule.atoms.append(256)
        elif edit == "extend":
            molecule.atoms.extend([6, 512])
        else:
            molecule.atoms.insert(0, False)
    assert molecule.atoms == [1, 1]
    assert molecule.bonds == [(0, 1, 1, 0)]
    assert molecule.topology_reconstruction_status == "provided"


@pytest.mark.parametrize(
    "edit",
    [
        lambda m: setattr(m, "atoms", [1]),
        lambda m: m.atoms.append(8),
        lambda m: m.atoms.pop(),
        lambda m: m.atoms.remove(1),
        lambda m: m.atoms.clear(),
        lambda m: operator.imul(m.atoms, 2),
        lambda m: operator.delitem(m.atoms, slice(None, 1)),
        lambda m: operator.setitem(m.atoms, slice(None), [8, 1, 1]),
    ],
)
def test_atom_count_edits_cannot_detach_coordinates_from_their_atoms(edit):
    molecule = Molecule.from_coords(
        [1, 1],
        np.array([[0, 0, 0], [0, 0, 0.76]]),
        bonds=[(0, 1, 1, 0)],
        formal_charges=[0, 0],
        formal_num_radicals=[0, 0],
    )
    assert molecule.rdmol is not None
    with pytest.raises(ValueError, match="one .*vector per atom"):
        edit(molecule)
    assert molecule.atoms == [1, 1]
    assert molecule.bonds == [(0, 1, 1, 0)]
    assert molecule.topology_reconstruction_status == "provided"
    assert molecule.coords.shape == (2, 3)


def test_can_build_and_reorder_atom_lists_without_coordinates():
    molecule = Molecule()
    molecule.atoms.extend([8, 1])
    molecule.atoms.append(1)
    molecule.atoms.sort()
    assert molecule.atoms == [1, 1, 8]
    molecule.atoms.reverse()
    assert molecule.atoms == [8, 1, 1]
    molecule.atoms.clear()
    assert not molecule.atoms


@pytest.mark.parametrize(
    "edit",
    [
        lambda f: setattr(f, "charge", True),
        lambda f: setattr(f, "multiplicity", 0),
        lambda f: setattr(f, "coords", np.zeros((3, 3)) * atom_ureg.gram),
        lambda f: setattr(f, "coords", np.ones((1, 3)) * atom_ureg.bohr),
        lambda f: setattr(f, "coords", np.eye(3, dtype=complex) * atom_ureg.angstrom),
        lambda f: setattr(f, "formal_charges", [0, 0, 128]),
        lambda f: f.coords.m[0].fill(np.inf),
        lambda f: f.coords.m.put([0, 42], [5, 0]),
        lambda f: operator.setitem(f.coords.m, 1, [0.1, 0.2, np.nan]),
        lambda f: operator.setitem(f.formal_charges, slice(0, 2), [1]),
        lambda f: f.formal_charges.pop(),
        lambda f: f.formal_num_radicals.remove(0),
        lambda f: operator.delitem(f.formal_num_radicals, 1),
        lambda f: operator.setitem(f.formal_num_radicals, 0, -1),
        lambda f: f.bonds.extend([(0, 2, 1, 0), (2, 0, 2, 0)]),
        lambda f: f.bonds.append((1, 0, 1, 0)),
        lambda f: operator.imul(f.bonds, 2),
    ],
)
def test_invalid_edits_leave_atom_properties_geometry_and_graph_intact(edit):
    from molop import AutoTextParser

    frame = AutoTextParser("CCO", parser_detection="smi")[0]
    before = frame.coords.m.copy()
    assert frame.canonical_smiles == "CCO"
    with pytest.raises((ValueError, IndexError, TypeError)):
        edit(frame)
    assert frame.charge == 0 and frame.multiplicity == 1
    assert frame.coords.units == atom_ureg.angstrom
    np.testing.assert_array_equal(frame.coords.m, before)
    assert frame.formal_charges == frame.formal_num_radicals == [0, 0, 0]
    assert frame.bonds == [(0, 1, 1, 0), (1, 2, 1, 0)]
    assert frame.topology_reconstruction_status == "provided"
    assert frame.canonical_smiles == "CCO"


def test_unchanged_values_and_coordinate_unit_changes_retain_supplied_stereo():
    from molop import AutoTextParser

    frame = AutoTextParser("F[C@](Cl)(Br)I", parser_detection="smi")[0]
    original = frame.canonical_smiles
    assert "@" in original
    frame.charge = np.int32(0)
    frame.multiplicity = np.int64(1)
    frame.atoms = frame.atom_symbols
    frame.coords = frame.coords.to("bohr")
    frame.coords.m[0] = frame.coords.m[0].copy()
    frame.coords = frame.coords.to("angstrom")
    frame.formal_charges[:] = np.zeros(5, dtype=int)
    frame.bonds[:] = list(frame.bonds)
    assert frame.topology_reconstruction_status == "provided"
    assert frame.canonical_smiles == original
    frame.coords.m.put([0], [frame.coords.m[0, 0] + 0.5])
    assert frame.topology_reconstruction_status is None
    assert frame.bonds == []


@pytest.mark.parametrize("units", [("bohr",), ("nanometer", "bohr", "angstrom")])
def test_in_place_unit_conversion_keeps_supplied_stereo_until_a_real_edit(units):
    from molop import AutoTextParser

    frame = AutoTextParser("F[C@](Cl)(Br)I", parser_detection="smi")[0]
    original = frame.canonical_smiles
    assert "@" in original
    for unit in units:
        frame.coords.ito(unit)
    assert frame.topology_reconstruction_status == "provided"
    assert frame.canonical_smiles == original
    np.asarray(frame.coords.m)[0, 0] += 1e-9
    assert frame.topology_reconstruction_status is None
    assert not frame.bonds


@pytest.mark.parametrize(
    "path,fmt",
    [
        ("g16gjf/spec_zmat_alt_marker.gjf", "gjf"),
        ("orca/excited_state_inputs/cis_iroot1_int.inp", "orcainp"),
    ],
)
def test_coordinate_units_do_not_turn_internal_references_into_cartesian_rows(path, fmt):
    from molop import AutoFileParser

    frame = AutoFileParser(ROOT / "tests" / "test_files" / path)[0]
    original = frame.format_transform(fmt)
    frame.coords = frame.coords.to("bohr")
    assert frame.format_transform(fmt) == original
    frame.coords.ito("angstrom")
    assert frame.format_transform(fmt) == original
    frame.coords.m[0, 1] += 1e-5
    assert frame.format_transform(fmt) != original


def test_coordinate_alias_cannot_send_nonfinite_positions_to_reconstruction():
    model = Molecule.from_coords([1, 1], np.zeros((2, 3)))
    np.asarray(model.coords.m)[0, 0] = np.inf
    with pytest.raises(ValueError, match="finite"):
        model.to_XYZ()


@pytest.mark.parametrize("order", ["coords_first", "bonds_first"])
def test_consecutive_edits_through_coordinate_and_bond_aliases_clear_outdated_records(order):
    model = Molecule.from_coords(
        [6, 8],
        np.array([[0, 0, 0], [1.2, 0, 0]]),
        bonds=[(0, 1, 1, 0)],
        formal_charges=[0, 0],
        formal_num_radicals=[0, 0],
    )
    assert model.rdmol.GetNumBonds() == 1
    coords = np.asarray(model.coords.m)
    bonds = model.bonds
    if order == "coords_first":
        coords[1, 0] = 4.0
    bonds[0] = (0, 1, 2, 0)
    if order == "bonds_first":
        coords[1, 0] = 4.0
    payload = model.model_dump(round_trip=True)
    assert model.topology_reconstruction_status is None
    assert model.bonds == model.formal_charges == model.formal_num_radicals == []
    assert not payload["bonds"]


def test_explicit_new_bonds_after_coordinate_alias_edit_replace_old_topology():
    model = Molecule.from_coords(
        [6, 8],
        np.array([[0, 0, 0], [1.4, 0, 0]]),
        bonds=[(0, 1, 1, 0)],
        formal_charges=[0, 0],
        formal_num_radicals=[0, 0],
    )
    assert model.rdmol.GetNumBonds() == 1
    np.asarray(model.coords.m)[1, 0] = 1.21
    model.bonds = [(0, 1, 2, 0)]
    assert model.formal_charges == model.formal_num_radicals == []
    model.formal_charges = [0, 0]
    model.formal_num_radicals = [0, 0]
    assert model.bonds == [(0, 1, 2, 0)]
    assert model.canonical_smiles == "C=O"


@pytest.mark.parametrize(
    "bad",
    [
        {"multiplicity": 0},
        {"multiplicity": True},
        {"charge": np.bool_(True)},
        {"formal_charges": [0, True]},
        {"formal_charges": [128, 0]},
        {"formal_num_radicals": [0, 256]},
        {"formal_num_radicals": [False, 1]},
        {"source_to_topology_atom_permutation": [0, True]},
        {"bonds": [(False, 1, 1, 0)]},
        {"bonds": [(0, 1, 1.0, 0)]},
        {"coords": np.ones((2, 3), dtype=complex) * atom_ureg.angstrom},
        {"coords": np.zeros((1, 3)) * atom_ureg.angstrom},
        {"coords": np.full((2, 3), np.nan) * atom_ureg.angstrom},
        {"formal_charges": [0]},
        {"formal_num_radicals": [0, 1, 0]},
        {"formal_num_radicals": [-1, 0]},
        {"bonds": [(0, 2, 1, 0)]},
        {"bonds": [(1, 1, 1, 0)]},
        {"bonds": [(0, 1, 1, 0), (1, 0, 1, 0)]},
    ],
)
def test_molecule_rejects_invalid_geometry_or_topology_at_construction(bad):
    with pytest.raises(ValueError):
        Molecule(atoms=[1, 1], **bad)


def test_from_coords_accepts_numpy_integer_inputs_without_truncating_later_edits():
    model = Molecule.from_coords(
        np.array([6, 8]),
        np.array([[0, 0, 0], [1, 0, 0]], dtype=np.int32),
        charge=np.int32(0),
        multiplicity=np.int64(1),
        bonds=[(0, 1, np.int32(1), 0)],
        formal_charges=[0, 0],
        formal_num_radicals=[0, 0],
    )
    assert model.rdmol is not None
    model.coords.m[1, 0] = 1.65
    assert model.coords.m[1, 0] == pytest.approx(1.65)
    with pytest.raises(ValueError, match="coordinates"):
        Molecule.from_coords([6], np.empty((0, 3)))


def test_molecule_structure_edits_invalidate_cached_topology() -> None:
    molecule = Molecule.model_validate(
        {
            "atoms": [6, 1],
            "coords": np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]) * atom_ureg.angstrom,
            "bonds": [(0, 1, 1, 0)],
            "formal_charges": [0, 0],
            "formal_num_radicals": [0, 0],
        }
    )
    cached = molecule.rdmol
    assert cached is not None

    cached.GetAtomWithIdx(0).SetAtomicNum(8)
    assert molecule.rdmol is not None
    assert molecule.rdmol.GetAtomWithIdx(0).GetAtomicNum() == 6

    molecule.atoms[0] = 7
    assert molecule._rdmol is None
    assert molecule.rdmol is not None
    assert molecule.rdmol.GetAtomWithIdx(0).GetAtomicNum() == 7


def test_pickled_molecule_restores_tracking_state() -> None:
    molecule = Molecule.model_validate(
        {
            "atoms": [2],
            "coords": np.array([[0.0, 0.0, 0.0]]) * atom_ureg.angstrom,
        }
    )

    restored = pickle.loads(pickle.dumps(molecule))

    assert restored.rdmol is not None
    assert restored._structure_tracking_suspended == 0
    restored.atoms[0] = 1
    assert restored._rdmol is None


LEGACY_EXPORTS = {
    "vibrations": ("Vibration", "Vibrations"),
    "coordinates": (
        "AtomInInternalCoords",
        "CoordinateContainer",
        "CoordinateParameter",
        "CoordinateParameters",
        "InternalCoords",
    ),
    "qm_requests": (
        "ActiveSpace",
        "ExcitedStateRequest",
        "ExplicitSolventRequest",
        "MultireferenceRequest",
        "MultireferenceStateBlock",
        "QMBasisSet",
        "QMModelChemistry",
        "QMResourceRequest",
        "QMTaskRequest",
    ),
    "electronic": (
        "ElectronicConfiguration",
        "ElectronicState",
        "ElectronicStates",
        "MultireferenceResult",
    ),
    "thermochemistry": ("Energies", "EnergyObservation", "ThermalInformations"),
    "orbitals": (
        "MolecularOrbitals",
        "MoleculeOrbital",
        "NaturalAtomicOrbital",
        "NaturalAtomicOrbitals",
        "NaturalBondOrbital",
        "NaturalBondOrbitals",
    ),
    "populations": ("AtomicPopulationSeries", "ChargeSpinPopulations", "TotalSpin"),
    "properties": ("BondOrders", "Dispersions", "Polarizability", "SinglePointProperties"),
    "status": ("GeometryOptimizationStatus", "Status"),
    "spectroscopy": ("NMR", "ShieldingTensor"),
    "solvation": ("ImplicitSolvation",),
}


@pytest.mark.parametrize("domain", LEGACY_EXPORTS)
def test_domain_split_preserves_legacy_reexports(domain: str) -> None:
    canonical = import_module(f"molop.io.base_models.data_classes.{domain}")
    for name in LEGACY_EXPORTS[domain]:
        assert getattr(DataClasses, name) is getattr(canonical, name), name


def test_qm_refresh_projects_structured_values_after_legacy_backfill() -> None:
    frame = BaseQMInputFrame(
        model_chemistry=QMModelChemistry(method_family="DFT", functional="B3LYP"),
        functional="PBE0",
    )

    frame.refresh_common_qm_containers()

    assert frame.model_chemistry.functional == "B3LYP"
    assert frame.functional == "B3LYP"


def test_molop_import_has_no_file_log_or_host_recursion_side_effect(tmp_path: Path) -> None:
    source_root = ROOT / "src"
    environment = os.environ.copy()
    environment["PYTHONPATH"] = os.pathsep.join(
        filter(None, (str(source_root), environment.get("PYTHONPATH")))
    )
    script = """
import os
import sys

before = sys.getrecursionlimit()
import molop

assert sys.getrecursionlimit() == before
assert not os.path.exists("molop.log")
assert "rdkit_dof" not in sys.modules
assert molop.molopconfig.log_to_file is False
"""

    result = subprocess.run(
        [sys.executable, "-c", script],
        cwd=tmp_path,
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr


def test_iter_parse_outcomes_preserves_repeated_inputs_and_reports_failures(tmp_path: Path) -> None:
    missing = tmp_path / "missing.xyz"
    outcomes = list(
        iter_parse_outcomes(
            [XYZ_FIXTURE, XYZ_FIXTURE, missing],
            n_jobs=1,
            parser_detection="xyz",
        )
    )

    assert [outcome.input_index for outcome in outcomes] == [0, 1, 2]
    assert [outcome.status for outcome in outcomes] == ["ok", "ok", "missing"]
    assert outcomes[0].file_path == outcomes[1].file_path

    with pytest.raises(BatchParseError) as error:
        list(
            iter_parse_outcomes(
                [missing, XYZ_FIXTURE],
                n_jobs=1,
                parser_detection="xyz",
                fail_fast=True,
            )
        )
    assert error.value.outcome.status == "missing"
    assert error.value.outcome.input_index == 0

    restored = pickle.loads(pickle.dumps(error.value))
    assert isinstance(restored, BatchParseError)
    assert restored.outcome == error.value.outcome
    assert restored.args == error.value.args


def test_worker_parse_failure_preserves_path_and_diagnostic(tmp_path):
    from molop.utils.progressbar import parallel_map

    missing = tmp_path / "missing.xyz"

    def parse_one(path):
        return next(iter_parse_outcomes([path], n_jobs=1, fail_fast=True))

    with pytest.raises(BatchParseError) as exc:
        parallel_map(parse_one, [missing], n_jobs=2, disable=True)
    outcome = exc.value.outcome
    assert outcome.input_index == 0
    assert outcome.file_path == str(missing)
    assert outcome.status == "missing"
    assert outcome.failure.kind == "missing_file"


@pytest.mark.parametrize("stream", [False, True])
def test_single_parse_outcome_allows_lazy_topology_while_iterating(tmp_path, stream):
    path = tmp_path / "water.xyz"
    path.write_text("3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n")
    outcomes = iter_parse_outcomes(iter([path]) if stream else [path], n_jobs=2)
    try:
        outcome = next(outcomes)
        assert outcome.succeeded
        assert outcome.value[-1].rdmol.GetNumBonds() == 2
        assert list(outcomes) == []
    finally:
        outcomes.close()


def test_iter_parse_outcomes_does_not_drain_a_producer_in_advance(tmp_path):
    def paths():
        yield XYZ_FIXTURE
        yield tmp_path / "missing.xyz"
        raise AssertionError("fail_fast must stop requesting paths")

    outcomes = iter_parse_outcomes(paths(), n_jobs=1, fail_fast=True)
    assert next(outcomes).succeeded
    with pytest.raises(BatchParseError) as exc:
        next(outcomes)
    assert exc.value.outcome.input_index == 1


def test_independent_coordinate_arrays_cannot_invalidate_input_graph() -> None:
    from molop import AutoTextParser

    frame = AutoTextParser("F[C@](Cl)(Br)I", parser_detection="smi")[0]
    expected_smiles = frame.canonical_smiles
    assert "@" in expected_smiles
    for independent in (
        frame.coords.m.copy(),
        frame.coords.m + 1,
        frame.coords.m[[0, 1]],
        frame.coords.to("bohr").m,
    ):
        independent[0, 0] += 4.0
        assert frame.topology_reconstruction_status == "provided"
        assert len(frame.bonds) == 4
        assert frame.canonical_smiles == expected_smiles
    copied = frame.model_copy(deep=True)
    copied.coords.m[0, 0] += 1.0
    assert copied._rdmol is None
    assert frame.topology_reconstruction_status == "provided"
    assert frame.canonical_smiles == expected_smiles


@pytest.mark.parametrize(
    "field",
    [
        "bonds",
        "formal_charges",
        "source_to_topology_atom_permutation",
        "topology_reconstruction_status",
    ],
)
def test_array_alias_edits_invalidate_graph_before_reading_fields(field) -> None:
    from molop import AutoTextParser

    frame = AutoTextParser("CCO", parser_detection="smi")[0]
    assert frame.canonical_smiles == "CCO"
    assert getattr(frame, field)
    np.asarray(frame.coords.m)[0, 0] += 1.0
    assert not getattr(frame, field)
    assert frame._rdmol is None
    assert frame._canonical_smiles_cache is None


@pytest.mark.parametrize("normalize", [False, True])
def test_quantities_are_owned_by_molecule_and_geometry_uses_angstrom(normalize) -> None:
    shared = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.4]]) * atom_ureg.bohr
    payload = {
        "atoms": [1, 1],
        "coords": shared,
        "bonds": [(0, 1, 1, 0)],
        "formal_charges": [0, 0],
        "formal_num_radicals": [0, 0],
    }
    context = {"force_unit_transform": normalize}
    first = Molecule.model_validate(payload, context=context)
    second = Molecule.model_validate(payload, context=context)
    assert first.bonds == second.bonds == [(0, 1, 1, 0)]
    assert not np.shares_memory(first.coords.m, second.coords.m)
    shared.m[1, 2] = 3.0
    first.coords.m[1, 2] = 2.0
    expected = (1.4 * atom_ureg.bohr).m_as("angstrom")
    assert float(second.to_XYZ().split()[-1]) == pytest.approx(expected)
    assert second.rdmol.GetConformer().GetPositions()[1, 2] == pytest.approx(expected, abs=1e-6)
    assert second.source_to_topology_atom_permutation == [0, 1]


@pytest.mark.parametrize(
    "roundtrip",
    [lambda value: value.model_copy(deep=True), lambda value: pickle.loads(pickle.dumps(value))],
)
def test_copy_restores_only_links_inside_the_same_file(roundtrip) -> None:
    from molop import AutoTextParser

    original = AutoTextParser("F[C@](Cl)(Br)I\nCCO", parser_detection="smi")
    copied = roundtrip(original)
    assert copied[0] is not original[0]
    assert copied[0].prev is None
    assert copied[0].next is copied[1]
    assert copied[1].prev is copied[0]
    assert copied[1].next is None
    assert copied[0].canonical_smiles == original[0].canonical_smiles
    isolated = roundtrip(original[1])
    assert isolated.prev is isolated.next is None
    copied[0].coords.m[0, 0] += 2
    assert not copied[0].bonds
    assert len(original[0].bonds) == 4
    assert original[0].next is original[1]
    another = type(copied)()
    another.append(copied[1])
    assert another[0] is not copied[1]
    assert copied[1].prev is copied[0]
    assert another[0].prev is another[0].next is None


@pytest.mark.parametrize("text", ["CCO", "F[C@](Cl)(Br)I\nCCO"])
def test_file_append_preserves_original_frame_membership_and_order(text) -> None:
    from molop import AutoTextParser

    original = AutoTextParser(text, parser_detection="smi")
    target = type(original)()
    target.append(original[-1])
    target.append(target[0])
    assert original[-1].frame_id == len(original) - 1
    assert original[-1].next is None
    assert original[-1].prev is (original[0] if len(original) > 1 else None)
    assert target[0] is not original[-1] and target[1] is not target[0]
    assert target[0].prev is target[1].next is None
    assert target[0].next is target[1] and target[1].prev is target[0]
    assert [frame.frame_id for frame in target] == [0, 1]
    assert target[np.int64(1)] is target[1]
    with pytest.raises(TypeError):
        _ = target[1.5]
    target[0].coords.m[0, 0] += 2
    assert target[1].canonical_smiles == original[-1].canonical_smiles
    assert not np.shares_memory(target[0].coords.m, original[-1].coords.m)


def test_molecule_graph_exports_and_serialization_after_alias_edit() -> None:
    from molop import AutoTextParser

    frame = AutoTextParser("F[C@](Cl)(Br)I", parser_detection="smi")[0]
    molecule = Molecule.from_rdmol(frame.rdmol)
    assert "@" in molecule.format_transform("smi")
    assert "M  END" in molecule.format_transform("sdf")
    assert "<bondStereo>" in molecule.format_transform("cml")
    np.asarray(molecule.coords.m)[0, 0] += 1.0
    payload = molecule.model_dump(exclude_computed_fields=True)
    assert not payload["bonds"]
    assert "topology_reconstruction_status" not in payload
