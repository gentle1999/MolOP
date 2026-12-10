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
