"""Calculation integrity, frame selection and field-level sources."""

from __future__ import annotations

import pickle
from hashlib import sha256
from pathlib import Path
from shutil import copyfile

import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser, Calculation


FILES = Path(__file__).parent / "test_files"
WF = FILES / "wavefunction"
XTB = FILES / "xtbaux" / "optimized"
ORCA = FILES / "orca" / "test_ts_reopt_optts_orca.out"


def _kinds(view: Calculation, field: str, **kwargs) -> list[str]:
    return [s.kind for s in view.sources_for(field, **kwargs)]


def test_xtb_field_origins_without_reopening_or_rebuilding(tmp_path, monkeypatch):
    for name in ("stdout.out", "xtbopt.xyz", "g98.out", "vibspectrum", "hessian", "molden.input"):
        copyfile(XTB / name, tmp_path / name)
    file = AutoFileParser(tmp_path / "stdout.out", sidecars=True, capture_source_evidence=True)
    digest = sha256((tmp_path / "hessian").read_bytes()).hexdigest()
    monkeypatch.setattr(Path, "read_bytes", lambda p: pytest.fail(f"reopened {p}"))
    view = file.calculation
    assert isinstance(view, Calculation)
    assert view.primary is file and view.results is file[-1]
    assert view.input is file[0]
    assert view.sources[1] is file[0].sidecar_sources[0]
    assert view.input.model_chemistry.method == "g-xTB"
    assert view.stages[0].evidence is file.source_segments[0]
    assert view.sources[0].sha256 == file.artifact_sha256
    assert view.sources[0].role == "primary"
    assert _kinds(view, "energies.total_energy") == ["xtbout"]
    assert _kinds(view, "hessian") == ["hessian"]
    assert view.sources_for("hessian")[0].sha256 == digest
    assert _kinds(view, "wavefunction.basis") == ["molden"]
    assert _kinds(view, "vibrations.frequencies") == ["g98"]
    assert _kinds(view, "vibrations.IR_intensities") == ["vibspectrum"]
    assert _kinds(view, "vibrations.vibration_modes") == ["g98"]
    assert _kinds(view, "vibrations") == ["xtbout", "vibspectrum", "g98"]
    assert (
        "energies.total_energy" in next(s for s in view.sources if s.kind == "xyz").checked_fields
    )
    assert view.sources_for("rdmol") == view.sources_for("missing") == ()
    assert file[-1].topology_reconstruction_status is None
    assert "calculation" not in file.model_dump()
    restored = pickle.loads(pickle.dumps(view))
    assert restored.sources == view.sources
    assert restored.results is restored.primary[-1]


@pytest.mark.parametrize("capture", [False, True])
def test_orca_companion_is_scoped_to_its_frame(capture):
    file = AutoFileParser(ORCA, sidecars=True, capture_source_evidence=capture)
    view = file.calculation
    assert len(view.frames) == view.stages[0].frame_count == 3
    assert view.stages[0].frames[1] is file[1]
    assert view.stages[0].results is file[-1]
    assert _kinds(view, "hessian", frame=0) == []
    assert _kinds(view, "hessian") == ["orcahess"]
    assert _kinds(view, "vibrations.frequencies") == ["orcahess"]
    assert "vibrations.frequencies" in view.sources[1].checked_fields
    assert bool(view.sources[1].sha256) == capture
    assert bool(view.stages[0].evidence) == capture
    with pytest.raises(IndexError):
        view.sources_for("forces", frame=3)
    last = AutoFileParser(ORCA, only_last_frame=True, sidecars=True).calculation
    assert last.stages[0].frame_count == 3 and len(last.stages[0].frames) == 1
    assert last.sources_for("hessian")[0].path == str(ORCA.with_suffix(".hess"))


def test_orca_density_and_gaussian_natural_orbitals_are_attributed_separately():
    orca = AutoFileParser(WF / "ion.out", sidecars=True).calculation
    assert _kinds(orca, "wavefunction.coefficients") == ["orcaout"]
    assert _kinds(orca, "wavefunction.density_matrices.Alpha Density Matrix") == ["orcaout"]
    assert _kinds(orca, "wavefunction.density_matrices.scfp") == ["orcajson"]
    assert _kinds(orca, "wavefunction") == ["orcaout", "orcajson"]
    gaussian = AutoFileParser(WF / "natural.log", sidecars=True).calculation
    assert _kinds(gaussian, "wavefunction.coefficients") == ["g16log"]
    assert _kinds(gaussian, "molecular_orbitals") == ["g16fchk"]
    assert _kinds(gaussian, "wavefunction.density_matrices.Total MP2 Density") == ["g16fchk"]
    assert _kinds(gaussian, "energies") == ["g16log"]
    assert "energies" in gaussian.sources[1].checked_fields


@pytest.mark.parametrize("capture", [False, True])
@pytest.mark.parametrize("last_only", [False, True])
def test_interrupted_job_has_no_final_result_or_companions(tmp_path, capture, last_only):
    source = (WF / "ion.out").read_text(encoding="utf-8")
    log = tmp_path / "job.out"
    log.write_text(source + "\n" + source.partition("CARTESIAN COORDINATES")[0], encoding="utf-8")
    copyfile(WF / "ion.json", tmp_path / "job.json")
    view = AutoFileParser(
        log, sidecars=True, only_last_frame=last_only, capture_source_evidence=capture
    ).calculation
    assert [(s.index, s.frame_count) for s in view.stages] == [(0, 1), (1, 0)]
    assert view.results is None and view.stages[1].input is None
    assert view.stages[0].results is view.frames[0]
    assert len(view.sources) == 1
    assert view.sources_for("energies") == ()
    assert _kinds(view, "energies", frame=0) == ["orcaout"]


def test_memory_view_carries_no_invented_path_or_request():
    raw = (WF / "water.molden").read_bytes()
    view = AutoMemoryParser(raw).calculation
    assert view.input is None
    assert not view.sources_for("model_chemistry")
    assert view.sources[0].path is None and view.sources[0].size_bytes == len(raw)
    assert _kinds(view, "wavefunction") == ["molden"]
    assert _kinds(view, "hessian") == []


@pytest.mark.parametrize("capture", [False, True])
def test_retained_frames_are_assigned_to_their_own_stage(capture):
    job = (WF / "ion.out").read_text(encoding="utf-8")
    text = job + "\n" + job
    view = AutoMemoryParser(text, capture_source_evidence=capture).calculation
    first, second = view.stages
    assert view.input is first.input is first.results is view.frames[0]
    assert view.results is second.input is second.results is view.frames[1]
    last = AutoMemoryParser(text, only_last_frame=True, capture_source_evidence=capture).calculation
    first, second = last.stages
    assert first.frame_count == second.frame_count == 1
    assert first.frames == () and last.input is first.input is first.results is None
    assert last.results is second.results is last.frames[0]


def test_explicit_companion_is_linked_by_normalized_path(tmp_path):
    log = tmp_path / "job.log"
    fchk = tmp_path / "elsewhere.fchk"
    copyfile(WF / "ion.log", log)
    copyfile(WF / "ion.fchk", fchk)
    (tmp_path / "subdir").mkdir()
    batch = AutoParser([log], sidecars="subdir/../elsewhere.fchk", n_jobs=1)
    batch[fchk] = AutoFileParser(fchk)
    assert len(batch) == 2
    (view,) = batch.calculations
    assert [s.path for s in view.sources] == [str(log), str(fchk)]


@pytest.mark.parametrize("jobs", [1, 2])
def test_batch_groups_consumed_paths_only_and_keeps_independent_calculations(tmp_path, jobs):
    for extension in ("log", "fchk", "out", "json", "wfn"):
        copyfile(WF / f"ion.{extension}", tmp_path / f"job.{extension}")
    inputs = str(tmp_path / "job.*")
    raw = AutoParser(inputs, n_jobs=jobs)
    assert len(raw.calculations) == len(raw) == 5
    batch = AutoParser(inputs, sidecars=True, n_jobs=jobs)
    assert len(batch) == 5
    assert [view.primary.filename for view in batch.calculations] == [
        "job.log",
        "job.out",
        "job.wfn",
    ]
    assert [[s.kind for s in v.sources] for v in batch.calculations] == [
        ["g16log", "g16fchk"],
        ["orcaout", "orcajson"],
        ["wfn"],
    ]
    assert batch.calculations[0].primary is batch[tmp_path / "job.log"]
    # A filtered batch can contain the standalone artifact without its parent.
    assert [v.primary.filename for v in batch[:1].calculations] == ["job.fchk"]
