from __future__ import annotations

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
