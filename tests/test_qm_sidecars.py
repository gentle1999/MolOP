"""Companion selection, provenance and validation across disk-backed QM readers."""

from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path
from shutil import copyfile

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser, ParseOptions, iter_parse_outcomes
from molop.io.codec_exceptions import ParseError


FILES = Path(__file__).parent / "test_files"
ORCA = FILES / "orca"
WF = FILES / "wavefunction"
XTB = FILES / "xtbaux" / "optimized"
WATER = "water_raman_hf_sto3g"


def test_direct_parse_settings_and_reusable_snapshot():
    names = ["hessian", Path("vibspectrum")]
    options = ParseOptions(sidecars=names, capture_source_evidence=True)
    names.clear()
    assert options.sidecars == ("hessian", "vibspectrum")
    path = XTB / "stdout.out"
    first = AutoFileParser(path, parse_options=options)
    second = AutoFileParser(path, sidecars=["hessian", "vibspectrum"], capture_source_evidence=True)
    assert first.parser_provenance == second.parser_provenance
    assert first[-1].sidecar_sources == second[-1].sidecar_sources
    assert first[-1].hessian.shape == (9, 9)
    assert first[-1].sidecar_sources[0].sha256 == sha256((XTB / "hessian").read_bytes()).hexdigest()

    changed = AutoFileParser(
        path, parse_options=options, sidecars="hessian", make_dative_bonds=False
    )
    assert [s.kind for s in changed[-1].sidecar_sources] == ["hessian"]
    assert changed.parser_provenance.effective_config["molop"]["make_dative_bonds"] is False
    assert options.sidecars == ("hessian", "vibspectrum")
    assert options.make_dative_bonds is None
    for parse, source in [(AutoFileParser, path), (AutoMemoryParser, path.read_bytes())]:
        result = parse(
            source,
            source_decode_errors="surrogateescape",
            reconstruction_failure_policy="return_suspicious",
            graph_reconstruction_backend="python",
            force_unit_transform=False,
            make_stereochemistry=False,
            make_dative_bonds=False,
        )
        config = result.parser_provenance.effective_config
        assert config["parser"]["source_decode_errors"] == "surrogateescape"
        assert config["molop"]["graph_reconstruction_backend"] == "python"
        assert config["molop"]["reconstruction_failure_policy"] == "return_suspicious"
        for flag in ("force_unit_transform", "make_stereochemistry", "make_dative_bonds"):
            assert config["molop"][flag] is False


def test_mixed_batch_and_stream_choose_per_log(tmp_path):
    xyz = tmp_path / "water.xyz"
    xyz.write_text("1\nhelium\nHe 0 0 0\n", encoding="utf-8")
    paths = [WF / "ion.log", WF / "ion.out", XTB / "stdout.out", xyz]
    expected = {"g16log": "g16fchk", "orcaout": "orcajson", "xtbout": "hessian"}
    result = AutoParser(paths, n_jobs=1, sidecars=True, return_report=True)
    assert len(result.succeeded) == len(paths)
    assert not result.failures
    for outcomes in (result.outcomes, iter_parse_outcomes(paths, n_jobs=1, sidecars=True)):
        entries = {item.detected_format: item.value for item in outcomes}
        assert entries.keys() == {*expected, "xyz"}
        for fmt, kind in expected.items():
            assert kind in {s.kind for s in entries[fmt][-1].sidecar_sources}
    with pytest.raises(ParseError, match="does not support explicit"):
        AutoFileParser(xyz, sidecars=WF / "ion.json")
    with pytest.raises(ValueError, match="disk-backed"):
        AutoMemoryParser(paths[0].read_bytes(), parse_options=ParseOptions(sidecars=True))


def test_gaussian_checkpoint_only_updates_last_geometry(tmp_path):
    log = copyfile(FILES / "g16log" / f"{WATER}.log", tmp_path / "job.log")
    fchk = copyfile(FILES / "g16fchk" / f"{WATER}.fchk", tmp_path / "job.fch")
    baseline = AutoFileParser(log)
    assert not baseline[-1].sidecar_sources
    assert baseline[-1].wavefunction is None
    enriched = AutoFileParser(log, sidecars=True, capture_source_evidence=True)
    assert len(enriched) == len(baseline) == 6
    for frame in enriched.frames[:-1]:
        assert not frame.sidecar_sources
        assert frame.wavefunction is None
    last = enriched[-1]
    assert enriched.source_format == "g16log"
    assert last.wavefunction.source_format == "g16fchk"
    assert last.wavefunction.orientation == "input"
    assert last.wavefunction.coefficients.shape == (7, 7)
    assert last.hessian.shape == (9, 9)
    assert len(last.vibrations) == 3
    assert enriched.artifact_sha256 == sha256(log.read_bytes()).hexdigest()
    (source,) = last.sidecar_sources
    assert source.kind == "g16fchk"
    assert source.path == str(fchk)
    assert source.sha256 == sha256(fchk.read_bytes()).hexdigest()
    assert source.size_bytes == fchk.stat().st_size
    assert enriched.parser_provenance.effective_config["parser"]["sidecars"] is True

    other = AutoFileParser(
        FILES / "g16log/1.log", sidecars=FILES / "g16fchk/1.fchk", only_last_frame=True
    )
    assert len(other) == 1
    assert other[0].wavefunction.orientation == "standard"
    assert other[0].wavefunction.coefficients.shape == (46, 46)

    fchk.write_text("invalid checkpoint", encoding="utf-8")
    lean = AutoFileParser(log, sidecars=True, only_extract_structure=True)[-1]
    assert not lean.sidecar_sources and lean.wavefunction is None
    with pytest.raises(ParseError, match=r"g16fchk sidecar job.fch"):
        AutoFileParser(log, sidecars=True)


def test_gaussian_wfn_retains_virtual_levels_and_natural_orbitals(tmp_path):
    log = tmp_path / "job.log"
    log.write_text(
        (WF / "ion.log")
        .read_text(encoding="utf-8")
        .partition("Alpha Molecular Orbital Coefficients:")[0],
        encoding="utf-8",
    )
    wfn = copyfile(WF / "ion.wfn", tmp_path / "job.wfn")
    result = AutoFileParser(log, sidecars=True)[-1]
    assert result.wavefunction.source_format == "wfn"
    assert result.wavefunction.n_orbitals == 9
    assert len(result.molecular_orbitals) == 7
    assert result.molecular_orbitals[-1].alpha_energy is not None
    checkpoint = copyfile(WF / "ion.fchk", tmp_path / "job.fchk")
    assert AutoFileParser(log, sidecars=True)[-1].wavefunction.source_format == "g16fchk"
    with pytest.raises(ParseError, match="one wavefunction"):
        AutoFileParser(log, sidecars=[wfn, checkpoint])
    natural = AutoFileParser(WF / "natural.log", sidecars=True)[0]
    assert natural.wavefunction.orbital_kind == "natural"
    assert natural.wavefunction.source_format == "g16log"
    assert "Total MP2 Density" in natural.wavefunction.density_matrices
    np.testing.assert_array_equal(
        natural.wavefunction.coefficients,
        AutoFileParser(WF / "natural.log")[0].wavefunction.coefficients,
    )


def test_matching_native_exports_complete_the_printed_ao_matrices(tmp_path):
    log = AutoFileParser(WF / "ion.log", sidecars=True)[0]
    assert log.wavefunction.orthonormal_basis.shape == (7, 7)
    assert "Total SCF Density" in log.wavefunction.density_matrices
    assert "Alpha Density Matrix" in log.wavefunction.density_matrices
    out = AutoFileParser(WF / "ion.out", sidecars=True)[0]
    densities = out.wavefunction.density_matrices
    np.testing.assert_allclose(
        densities["Alpha Density Matrix"] + densities["Beta Density Matrix"],
        densities["scfp"],
        atol=1.1e-6,
        rtol=0,
    )
    doc = json.loads((WF / "ion.json").read_text(encoding="utf-8"))
    doc["Molecule"]["Atoms"][0]["BasisFunctions"][0]["Exponents"][0] += 1
    other = tmp_path / "other.json"
    other.write_text(json.dumps(doc), encoding="utf-8")
    with pytest.raises(ParseError, match="inconsistent basis primitives"):
        AutoFileParser(WF / "ion.out", sidecars=other)
    doc = json.loads((WF / "ion.json").read_text(encoding="utf-8"))
    labels = doc["Molecule"]["MolecularOrbitals"]["OrbitalLabels"]
    # Keep both spin blocks identical while swapping axes on the same center.
    for offset in (0, 7):
        i, j = offset + 2, offset + 3
        labels[i], labels[j] = labels[j], labels[i]
    other.write_text(json.dumps(doc), encoding="utf-8")
    with pytest.raises(ParseError, match="inconsistent AO labels"):
        AutoFileParser(WF / "ion.out", sidecars=other)


@pytest.mark.parametrize("last_only", [False, True])
def test_orca_interrupted_final_job_never_attaches_to_earlier_coordinates(tmp_path, last_only):
    source = (WF / "ion.out").read_text(encoding="utf-8")
    log = tmp_path / "job.out"
    log.write_text(source + "\n" + source.partition("CARTESIAN COORDINATES")[0], encoding="utf-8")
    copyfile(WF / "ion.json", tmp_path / "job.json")
    parsed = AutoFileParser(
        log, sidecars=True, only_last_frame=last_only, capture_source_evidence=True
    )
    assert len(parsed.source_segments) == 2
    assert len(parsed) == 1
    assert not parsed[0].sidecar_sources


def test_sidecar_selection_rejects_aliases_and_mismatched_states(tmp_path):
    log = copyfile(WF / "ion.log", tmp_path / "job.log")
    checkpoint = copyfile(WF / "ion.fchk", tmp_path / "job.fchk")
    alias = tmp_path / "alias.fch"
    alias.hardlink_to(checkpoint)
    for selection in (log, (checkpoint, alias), ["job.fchk", checkpoint]):
        with pytest.raises(ParseError, match="distinct"):
            AutoFileParser(log, sidecars=selection)
    with pytest.raises(ParseError, match="Cannot read sidecar"):
        AutoFileParser(log, sidecars="absent.fchk")
    with pytest.raises(ParseError, match="Unsupported sidecar"):
        AutoFileParser(log, sidecars=ORCA / "H2O_hess_orca.hess")
    with pytest.raises(ParseError, match="inconsistent"):
        AutoFileParser(log, sidecars=FILES / "g16fchk/1.fchk")

    checkpoint.write_text(
        checkpoint.read_text(encoding="utf-8").replace(
            "-7.465670267606066E+01", "-7.865670267606066E+01"
        ),
        encoding="utf-8",
    )
    result = AutoParser([log, WF / "ion.log"], sidecars=True, return_report=True, n_jobs=1)
    assert len(result.batch) == len(result.failures) == 1
    assert "inconsistent" in result.failures[0].failure.message
    assert "job.fchk" in result.failures[0].failure.message


def test_orca_hessian_sidecar_is_scoped_to_final_frame():
    path = ORCA / "test_ts_reopt_optts_orca.out"
    result = AutoFileParser(path, sidecars=True)
    assert len(result) == 3
    for frame in result.frames[:-1]:
        assert frame.hessian is None and not frame.sidecar_sources
    last = result[-1]
    assert last.hessian.shape == (18, 18)
    assert last.vibrations.frequencies.m[0] == pytest.approx(-511.814372)
    assert [s.kind for s in last.sidecar_sources] == ["orcahess"]
    assert last.sidecar_sources[0].sha256 is None
    standalone = AutoFileParser(path.with_suffix(".hess"))[0]
    np.testing.assert_array_equal(standalone.hessian.m, last.hessian.m)
    np.testing.assert_array_equal(
        standalone.vibrations.frequencies.m, last.vibrations.frequencies.m
    )
    with pytest.raises(ParseError, match="inconsistent atom"):
        AutoFileParser(path, sidecars="H2O_hess_orca.hess")


def test_orca_json_molden_discovery_and_incompatible_sources(tmp_path):
    log = tmp_path / "job.out"
    raw = (WF / "ion.out").read_text(encoding="utf-8")
    log.write_text(
        raw.partition("MOLECULAR ORBITALS")[0]
        + "FINAL SINGLE POINT ENERGY"
        + raw.rpartition("FINAL SINGLE POINT ENERGY")[2],
        encoding="utf-8",
    )
    companion = tmp_path / "job.json"
    companion.write_text('{"settings": {"program": "ORCA"}}', encoding="utf-8")
    assert not AutoFileParser(log, sidecars=True)[0].sidecar_sources
    with pytest.raises(ParseError, match="orcajson sidecar"):
        AutoFileParser(log, sidecars="job.json")
    copyfile(WF / "ion.molden.input", tmp_path / "job.molden.input")
    companion.write_text(
        json.dumps({"ORCA Header": {"Version": "6.1.1"}, "Properties": "x" * 30000}),
        encoding="utf-8",
    )
    molden = AutoFileParser(log, sidecars=True)[0]
    assert molden.wavefunction.source_format == "molden"
    assert molden.wavefunction.n_orbitals == 14
    copyfile(WF / "ion.json", companion)
    linked = AutoFileParser(log, sidecars=True)[0]
    assert linked.wavefunction.source_format == "orcajson"
    assert [s.kind for s in linked.sidecar_sources] == ["orcajson"]
    assert (
        AutoFileParser(log, sidecars=Path("job.molden.input"))[0].wavefunction.source_format
        == "molden"
    )
    for key, message in (
        ("Charge", "charge"),
        ("Multiplicity", "multiplicity"),
        ("Coords", "coordinates"),
        ("OrbitalEnergy", "orbital energies"),
        ("Occupancy", "orbital occupancies"),
    ):
        doc = json.loads((WF / "ion.json").read_text(encoding="utf-8"))
        mol = doc["Molecule"]
        if key == "Coords":
            mol["Atoms"][0][key][0] += 0.1
        elif key in ("Charge", "Multiplicity"):
            mol[key] += 1
        else:
            mol["MolecularOrbitals"]["MOs"][0][key] -= 0.2
        companion.write_text(json.dumps(doc), encoding="utf-8")
        with pytest.raises(ParseError, match=message):
            AutoFileParser(log, sidecars=True)
