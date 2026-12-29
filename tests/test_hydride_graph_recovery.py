from __future__ import annotations

import importlib
import pickle
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
import pytest
from _helpers_export import CML_ENGINES
from molgr import (
    ReconstructionBatchResult,
    ReconstructionDiagnostics,
    ReconstructionError,
    ReconstructionFailureCode,
)
from rdkit import Chem

from molop import AutoFileParser, AutoTextParser
from molop.io.base_models.Molecule import Molecule, reconstruct_topologies_batch
from molop.io.logic.qm.periodic import PeriodicGeometryFields
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"
WATER = np.array([[0.0, 0.0, 0.96], [0.0, 0.0, 0.0], [0.929422, 0.0, -0.240365]])
REJECTED = ReconstructionDiagnostics(
    code=ReconstructionFailureCode.NO_VALID_ORGANIC_CANDIDATE,
    stage="no_metal.reconstruction",
    backend="cpp",
    message="No organic candidate",
)


def _check_water_ion(graph: Chem.Mol) -> None:
    # SMILES may reorder atoms. All three vertices must be present on readback.
    assert sorted(a.GetAtomicNum() for a in graph.GetAtoms()) == [1, 1, 8]
    for atom in graph.GetAtoms():
        is_oxygen = atom.GetAtomicNum() == 8
        assert atom.GetFormalCharge() == atom.GetNumRadicalElectrons() == int(is_oxygen)
        assert atom.GetDegree() == (2 if is_oxygen else 1)
    assert all(bond.GetBondType() == Chem.BondType.SINGLE for bond in graph.GetBonds())


@pytest.mark.parametrize("filename", ["ion.fchk", "ion.json"])
@pytest.mark.parametrize("backend", ["cpp", "python"])
@pytest.mark.parametrize("api", ["file", "frame"])
def test_doublet_wavefunction_graph_exports_roundtrip(filename, backend, api):
    job = AutoFileParser(DATA / "wavefunction" / filename, graph_reconstruction_backend=backend)
    frame = job[-1]
    original = frame.coords.m_as("angstrom").copy()
    source = frame if api == "frame" else job
    for fmt in ("sdf", "smi", "cml"):
        checked = source.check_export(fmt)
        result = source.format_transform(fmt, return_report=True)
        assert checked.ok and result.ok and checked.warnings == result.warnings
        restored = AutoTextParser(result.value, parser_detection=fmt)[0]
        assert (restored.charge, restored.multiplicity) == (1, 2)
        graph = restored.rdmol
        if fmt == "cml":
            _check_water_ion(Chem.MolFromMrvBlock(result.value, removeHs=False))
        _check_water_ion(graph)
        if fmt != "smi":
            np.testing.assert_allclose(graph.GetConformer().GetPositions(), original, atol=5.1e-5)

    # Open Babel and RDKit's standard CML fallback both encode total spin.
    if "openbabel" in CML_ENGINES:
        xml = ET.fromstring(source.format_transform("cml", engine="openbabel"))
        molecule = xml if xml.tag.endswith("}molecule") else xml.find(".//{*}molecule")
        assert molecule is not None
        assert molecule.get("formalCharge") == "1"
        assert molecule.get("spinMultiplicity") == "2"
        oxygen = molecule.find(".//{*}atom[@elementType='O']")
        assert oxygen is not None and oxygen.get("formalCharge") == "1"
    assert frame.source_to_topology_atom_permutation == [0, 1, 2]
    np.testing.assert_array_equal(frame.rdmol.GetConformer().GetPositions(), original)


def _reject(*args, **kwargs):
    raise ReconstructionError(REJECTED)


def test_recovery_preserves_native_evidence_source_order_and_cache(monkeypatch):
    module = importlib.import_module("molop.io.base_models.Molecule")
    monkeypatch.setattr(module, "xyz_to_rdmol", _reject)
    model = Molecule.from_coords(["H", "O", "H"], WATER.copy(), 1, 2)
    model.coords = model.coords.to("bohr")
    assert model.to_canonical_SMILES() == "[OH2+]"
    for saved in (
        model,
        pickle.loads(pickle.dumps(model)),
        Molecule.model_validate(model.model_dump()),
    ):
        assert saved.topology_reconstruction_status == "succeeded"
        assert saved.topology_reconstruction_diagnostics == {
            "recovery": "hydride_radical_cation",
            "molgr_failure": REJECTED.as_dict(),
        }
        assert saved.source_to_topology_atom_permutation == [0, 1, 2]
        assert saved.formal_charges == saved.formal_num_radicals == [0, 1, 0]
        np.testing.assert_allclose(saved.rdmol.GetConformer().GetPositions(), WATER)
    model.coords.m[0] *= 3
    assert model.rdmol is None
    assert model.topology_reconstruction_diagnostics == REJECTED.as_dict()


@pytest.mark.parametrize("backend", ["cpp", "python"])
def test_batch_results_match_cached_graph_for_other_hydrides(backend):
    hf = Molecule.from_coords(["H", "F"], np.array([[0.0, 0.0, 0.92], [0.0, 0.0, 0.0]]), 1, 2)
    ammonia = Molecule.from_coords(
        ["H", "N", "H", "H"],
        np.array([[0, 1.01, 0], [0, 0, 0], [-0.875, -0.505, 0], [0.875, -0.505, 0]]),
        1,
        2,
    )
    results = reconstruct_topologies_batch([hf, ammonia], backend=backend, max_workers=1)
    for result, model, smiles in zip(results, [hf, ammonia], ["[FH+]", "[NH3+]"], strict=True):
        assert result.status is None and result.result is not None
        assert model.to_canonical_SMILES() == smiles
        assert Chem.MolToSmiles(result.result) == Chem.MolToSmiles(model.rdmol)
        assert result.result.GetAtomWithIdx(1).GetNumRadicalElectrons() == 1
        assert model.formal_charges == model.formal_num_radicals
        assert model.formal_charges[1] == sum(model.formal_charges) == 1


def test_only_unambiguous_nonperiodic_hydrides_can_be_recovered(monkeypatch):
    module = importlib.import_module("molop.io.base_models.Molecule")
    monkeypatch.setattr(module, "xyz_to_rdmol", _reject)
    atoms = ["H", "O", "H"]
    periodic = PeriodicGeometryFields(
        atoms=atoms,
        coords=WATER * atom_ureg.angstrom,
        charge=1,
        multiplicity=2,
        cell=np.eye(3) * 6 * atom_ureg.angstrom,
        pbc=(True, True, True),
    )
    for model in (
        periodic,
        Molecule.from_coords(atoms, WATER, 1, 2, formal_charges=[1, 0, 0]),
        Molecule.from_coords(atoms, WATER, 1, 2, formal_num_radicals=[0, 0, 1]),
        Molecule.from_coords(atoms, WATER, 1, 4),
        Molecule.from_coords(atoms, WATER, -1, 2),
        Molecule.from_coords(atoms, WATER * 0.4, 1, 2),
        Molecule.from_coords(atoms, WATER[[0, 1, 0]], 1, 2),
        Molecule.from_coords(atoms, WATER * 1.5, 1, 2),
        Molecule.from_coords(["H", "N", "H"], WATER, 1, 2),
        Molecule.from_coords(["H", "O", "N"], WATER, 1, 2),
    ):
        assert model.rdmol is None
        assert model.topology_reconstruction_status == "failed"
        assert model.topology_reconstruction_diagnostics == REJECTED.as_dict()


def test_recovery_does_not_override_explicit_failure_policies(monkeypatch):
    module = importlib.import_module("molop.io.base_models.Molecule")

    def reject(requests, **kwargs):
        for request in requests:
            yield ReconstructionBatchResult(
                request, Chem.MolFromXYZBlock(request.xyz_block), REJECTED
            )

    monkeypatch.setattr(module, "iter_xyz_to_rdmol_batch", reject)
    strict = Molecule.from_coords(["H", "O", "H"], WATER, 1, 2)
    with pytest.raises(ReconstructionError) as caught:
        reconstruct_topologies_batch([strict], raise_on_error=True, max_workers=1)
    assert strict.topology_reconstruction_diagnostics == caught.value.diagnostics.as_dict()
    assert strict.rdmol is None

    suspect = Molecule.from_coords(["H", "O", "H"], WATER, 1, 2)
    reconstruct_topologies_batch([suspect], reconstruction_failure_policy="return_suspicious")
    assert suspect.rdmol is not None
    assert suspect.topology_reconstruction_status == "suspicious_fallback"
    assert suspect.to_canonical_SMILES() == ""


def test_single_hydrogen_requires_a_consistent_electronic_target():
    path = DATA / "g16gjf" / "spec_integer_cartesian_coords.gjf"
    invalid = AutoFileParser(path)[0]
    valid = AutoFileParser(path, total_multiplicity=2)[0]
    for fmt in ("sdf", "smi", "cml"):
        assert invalid.check_export(fmt).missing == ("graph",)
        text = valid.format_transform(fmt)
        graph = (
            Chem.MolFromMrvBlock(text, removeHs=False)
            if fmt == "cml"
            else AutoTextParser(text, parser_detection=fmt)[0].rdmol
        )
        assert graph.GetNumAtoms() == 1 and graph.GetNumBonds() == 0
        atom = graph.GetAtomWithIdx(0)
        assert atom.GetAtomicNum() == 1 and atom.GetFormalCharge() == 0
        assert atom.GetNumRadicalElectrons() == 1
    assert invalid.multiplicity == 1 and invalid.rdmol is None
    assert invalid.topology_reconstruction_diagnostics["code"] == "INVALID_ELECTRONIC_TARGET"
