from __future__ import annotations

import importlib
import pickle
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from molgr import (
    ReconstructionBatchResult,
    ReconstructionDiagnostics,
    ReconstructionError,
    ReconstructionFailureCode,
)
from molgr.config import CONFIG as MOLGR_CONFIG
from rdkit import Chem

from molop import AutoFileParser, AutoTextParser
from molop.io.base_models.Molecule import Molecule, reconstruct_topologies_batch
from molop.io.codec_types import ParseOptions
from molop.io.logic.gaussian.input.GaussianInput import GJFMoleculeSpecifications


ROOT = Path(__file__).parent / "test_files"
FIXTURE = ROOT / "g16log" / "dsgdb9nsd_042726-4+.log"
REJECTED = ReconstructionDiagnostics(
    code=ReconstructionFailureCode.NO_VALID_ORGANIC_CANDIDATE,
    stage="no_metal.reconstruction",
    backend="cpp",
    message="No organic candidate",
)


def _nitrogen() -> Molecule:
    return Molecule.from_coords(["N", "N"], np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.1]]))


def test_failed_frame_retains_geometry_and_cached_diagnostics(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    module = importlib.import_module("molop.io.base_models.Molecule")
    source = AutoFileParser(str(FIXTURE), parse_options=ParseOptions(capture_source_evidence=True))
    frame = source[0]
    xyz, digest = frame.to_XYZ(), frame.source_block_sha256
    calls: list[str] = []

    def reject(block: str, *_args: Any, **_kwargs: Any) -> None:
        calls.append(block)
        raise ReconstructionError(REJECTED)

    monkeypatch.setattr(module, "xyz_to_rdmol", reject)
    assert frame.geometry_analysis([6, 7], one_start=True) == pytest.approx(1.47441672)
    assert np.isfinite(frame.geometry_analysis([0, 1, 2]))
    assert np.isfinite(frame.geometry_analysis([0, 1, 2, 3]))
    assert frame.topology_reconstruction_status is None and not calls

    assert source.format_transform("smi", frame=0, embed_in_one_file=False) == [""]
    assert frame.topology_reconstruction_status == "failed"
    assert frame.topology_reconstruction_diagnostics == REJECTED.as_dict()
    assert frame.source_to_topology_atom_permutation is None
    assert frame.topology_v3000_molblock is None
    assert frame.rdmol is None and frame.omol is None
    assert frame.format_transform("sdf", engine="openbabel") == ""
    assert frame.format_transform("sdf") == ""
    assert frame.to_population_embedded_SDF_block() == ""
    path = tmp_path / "out.sdf"
    path.write_text("keep", encoding="utf-8")
    with pytest.raises(ValueError, match="without a molecular graph"):
        frame.to_population_embedded_SDF_file(path)
    assert path.read_text(encoding="utf-8") == "keep"
    with pytest.raises(ValueError, match="NO_VALID_ORGANIC_CANDIDATE"):
        frame.compare_rmsd(source[1])
    assert "charge 1 multiplicity 1" in frame.format_transform("xyz")
    assert frame.to_XYZ() == xyz and frame.source_block_sha256 == digest
    assert frame.geometry_analysis([5, 6]) == pytest.approx(1.47441672)
    assert frame.to_canonical_SMILES() == ""
    assert not frame.bonds and not frame.formal_charges and not frame.formal_num_radicals
    restored = pickle.loads(pickle.dumps(frame))
    assert (
        restored.rdmol is None
        and restored.topology_reconstruction_diagnostics == REJECTED.as_dict()
    )
    assert reconstruct_topologies_batch([restored, frame]) == []
    assert calls == [xyz]


@pytest.mark.parametrize("backend", ["python", "cpp"])
def test_batch_rejects_impossible_spin_even_under_return_suspicious(backend: str) -> None:
    initial = MOLGR_CONFIG.interface.reconstruction_failure_policy

    def hydrogen() -> Molecule:
        mol = Molecule.from_coords(["H"], np.zeros((1, 3)))
        mol.topology_reconstruction_backend = backend
        mol.topology_reconstruction_failure_policy = "return_suspicious"
        return mol

    single, batch = hydrogen(), hydrogen()
    assert single.rdmol is None
    models = [_nitrogen(), batch, _nitrogen()]
    results = reconstruct_topologies_batch(models, backend=backend, ordered=True, max_workers=1)
    assert [r.input.request_id for r in results] == ["0", "1", "2"]
    assert results[1].result is None and results[1].status.code.value == "INVALID_ELECTRONIC_TARGET"
    assert [m.topology_reconstruction_status for m in models] == [
        "succeeded",
        "failed",
        "succeeded",
    ]
    assert batch.rdmol is None and not batch.bonds
    assert (
        batch.topology_reconstruction_diagnostics["code"]
        == single.topology_reconstruction_diagnostics["code"]
    )
    assert MOLGR_CONFIG.interface.reconstruction_failure_policy == initial


def test_strict_batch_records_only_the_rejected_request_and_allows_remaining_work() -> None:
    invalid = Molecule.from_coords(["H"], np.zeros((1, 3)))
    first, last = _nitrogen(), _nitrogen()
    with pytest.raises(ReconstructionError) as caught:
        reconstruct_topologies_batch(
            [first, invalid, last],
            max_workers=1,
            ordered=True,
            raise_on_error=True,
            backend="python",
            make_stereochemistry=False,
        )
    assert caught.value.request.request_id == "1"
    assert invalid.topology_reconstruction_diagnostics == caught.value.diagnostics.as_dict()
    assert invalid.rdmol is None and invalid.topology_reconstruction_status == "failed"
    assert first.topology_reconstruction_status == "succeeded"
    assert last.topology_reconstruction_status is None
    assert invalid.topology_reconstruction_backend == "python"
    assert first.topology_make_stereochemistry is False
    assert (
        last.topology_reconstruction_backend is None and last.topology_make_stereochemistry is None
    )
    assert last.topology_reconstruction_config_sha256 is None
    assert len(reconstruct_topologies_batch([first, invalid, last], max_workers=1)) == 1
    assert last.topology_reconstruction_status == "succeeded"


@pytest.mark.parametrize("missing", [True, False])
def test_missing_or_unstructured_failures_have_machine_readable_evidence(
    monkeypatch: pytest.MonkeyPatch, missing: bool
) -> None:
    module = importlib.import_module("molop.io.base_models.Molecule")

    def fail(*_args: Any, **_kwargs: Any) -> None:
        if not missing:
            raise ValueError("broken candidate")

    monkeypatch.setattr(module, "xyz_to_rdmol", fail)
    mol = _nitrogen()
    payload = mol.model_dump()
    assert payload["topology_reconstruction_status"] == "failed"
    assert payload["topology_reconstruction_diagnostics"]["code"] == (
        "NO_VALID_RECONSTRUCTION" if missing else "BACKEND_EXCEPTION"
    )
    assert payload["smiles"] == payload["canonical_smiles"] == ""
    assert mol.rdmol is None


def test_batch_cache_checks_alias_edits_and_deduplicates_inputs() -> None:
    mol = _nitrogen()
    assert mol.rdmol is not None
    np.asarray(mol.coords.m)[1, 2] = 1.11
    results = reconstruct_topologies_batch([mol, mol])
    assert len(results) == 1
    assert results[0].result.GetConformer().GetPositions()[1, 2] == pytest.approx(1.11)
    assert mol.topology_reconstruction_status == "succeeded"


def test_batch_never_promotes_a_graph_returned_with_failure_diagnostics(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = importlib.import_module("molop.io.base_models.Molecule")

    def failed(requests: Any, **_kwargs: Any) -> Any:
        yield ReconstructionBatchResult(
            requests[0], Chem.MolFromXYZBlock(requests[0].xyz_block), REJECTED
        )
        yield ReconstructionBatchResult(requests[1], None)

    monkeypatch.setattr(module, "iter_xyz_to_rdmol_batch", failed)
    suspicious, missing = _nitrogen(), _nitrogen()
    results = reconstruct_topologies_batch(
        [suspicious, missing], reconstruction_failure_policy="return_suspicious"
    )
    assert suspicious.topology_reconstruction_status == "suspicious_fallback"
    assert suspicious.topology_v3000_molblock is None and not suspicious.bonds
    assert suspicious.topology_reconstruction_diagnostics == REJECTED.as_dict()
    for graph in [suspicious.rdmol, results[0].result]:
        wrapped = Molecule.from_rdmol(graph)
        assert wrapped.topology_reconstruction_status == "suspicious_fallback"
        assert wrapped.topology_reconstruction_diagnostics == REJECTED.as_dict()
        assert wrapped.topology_v3000_molblock is None and not wrapped.bonds
        assert wrapped.rdmol is not None and wrapped.omol is None
        assert wrapped.smiles == wrapped.canonical_smiles == wrapped.to_InChI() == ""
    assert results[1].status.code.value == "NO_VALID_RECONSTRUCTION"
    assert missing.topology_reconstruction_diagnostics == results[1].status.as_dict()
    default, other = _nitrogen(), _nitrogen()
    results = reconstruct_topologies_batch([default, other], reconstruction_failure_policy="raise")
    assert results[0].result is None and default.rdmol is None
    assert default.topology_reconstruction_status == "failed"
    assert default.topology_reconstruction_diagnostics == REJECTED.as_dict()


def test_connectivity_failure_cannot_replace_an_existing_file_or_leak_into_overrides(
    tmp_path: Path,
) -> None:
    frame = AutoTextParser("1\ncharge 0 multiplicity 1\nH 0 0 0\n", parser_detection="xyz")[0]
    assert "0 1" in frame.format_transform("gjf")
    assert frame.topology_reconstruction_status is None
    output = tmp_path / "hydrogen.gjf"
    output.write_text("existing", encoding="utf-8")
    with pytest.raises(ValueError, match="INVALID_ELECTRONIC_TARGET"):
        frame.format_transform(
            "gjf", add_gjf_connectivity=True, write_to_disk=True, file_path=output
        )
    assert output.read_text(encoding="utf-8") == "existing"
    assert frame.topology_reconstruction_status == "failed"
    assert "0 1" in frame.format_transform("gjf")
    replacement = frame.format_transform(
        "gjf", add_gjf_connectivity=True, molecule_specifications="0 1\nH 0 0 0\nH 0 0 0.74\n"
    )
    assert "\n1 2 1.0\n2\n" in replacement


def test_gaussian_cannot_merge_only_the_fragments_that_succeeded() -> None:
    specs = GJFMoleculeSpecifications.from_str(
        "0 2 0 1 0 1\nH(Fragment=1) 0 0 0\nH(Fragment=1) 0 0 0.74\nH(Fragment=2) 0 0 5\n"
    )
    with pytest.raises(ValueError, match="fragment 2"):
        specs.connectivity()


def test_strict_truncated_batch_records_all_missing_results(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = importlib.import_module("molop.io.base_models.Molecule")
    monkeypatch.setattr(module, "iter_xyz_to_rdmol_batch", lambda *_args, **_kwargs: iter(()))
    frames = [_nitrogen(), _nitrogen()]
    with pytest.raises(RuntimeError, match="returned no result"):
        reconstruct_topologies_batch(frames, raise_on_error=True)
    for frame in frames:
        assert frame.topology_reconstruction_status == "failed"
        assert frame.topology_reconstruction_diagnostics["stage"] == "batch.iterator"
        assert frame.rdmol is None


def test_mixed_batch_isolates_policies_and_preserves_first_input_positions(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = importlib.import_module("molop.io.base_models.Molecule")
    initial = MOLGR_CONFIG.interface.reconstruction_failure_policy
    calls = []

    def reject(requests: Any, *, config: Any, **_kwargs: Any) -> Any:
        assert MOLGR_CONFIG.interface.reconstruction_failure_policy == initial
        policy = config.interface.reconstruction_failure_policy
        calls.append((policy, [r.request_id for r in requests]))
        for request in reversed(requests):
            graph = (
                Chem.MolFromXYZBlock(request.xyz_block) if policy == "return_suspicious" else None
            )
            yield ReconstructionBatchResult(request, graph, REJECTED)

    monkeypatch.setattr(module, "iter_xyz_to_rdmol_batch", reject)
    a, b, c = _nitrogen(), _nitrogen(), _nitrogen()
    a.topology_reconstruction_failure_policy = "raise"
    b.topology_reconstruction_failure_policy = "return_suspicious"
    c.topology_reconstruction_failure_policy = "raise"
    results = reconstruct_topologies_batch([a, b, a, c])
    assert calls == [("raise", ["0", "3"]), ("return_suspicious", ["1"])]
    assert [r.input.request_id for r in results] == ["0", "1", "3"]
    assert a.topology_reconstruction_status == c.topology_reconstruction_status == "failed"
    assert b.topology_reconstruction_status == "suspicious_fallback"
    assert a.topology_reconstruction_config_sha256 == c.topology_reconstruction_config_sha256
    assert a.topology_reconstruction_config_sha256 != b.topology_reconstruction_config_sha256
    assert MOLGR_CONFIG.interface.reconstruction_failure_policy == initial
