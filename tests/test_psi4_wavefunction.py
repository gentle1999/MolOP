"""Cross-check Psi4 PRINT_MOS, its own exports and the shared readers and writers."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path
from shutil import copyfile

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser
from molop.io.codec_exceptions import ParseError


DATA = Path(__file__).parent / "test_files" / "psi4"
HF = DATA / "water_hf.out"


@pytest.mark.parametrize(
    "name,label,method,main_method,density",
    [
        ("water_hf", "RHF", None, "HF", "Total SCF Density"),
        ("water_cp_dft", "RHF", None, "DFT", "Total SCF Density"),
        ("water_cp_cc", "CCSD", None, "CCSD(T)", "Total CC Density"),
        ("water_cp_mp2", "DF-MP2", "MP2", "MP2", "Total MP2 Density"),
    ],
)
def test_checkpoint_labels_and_matching_calculation(name, label, method, main_method, density):
    path = DATA / f"{name}.fchk"
    source = path.read_bytes()
    log = AutoFileParser(path.with_suffix(".out"), sidecars=True, capture_source_evidence=True)
    result = log[0]
    assert log.method == main_method and log.source_format == "psi4out"
    assert result.wavefunction.source_format == "psi4fchk"
    (sidecar,) = result.sidecar_sources
    assert sidecar.kind == "psi4fchk" and sidecar.sha256 == sha256(source).hexdigest()
    assert {"atoms", "coords", "energies", "model_chemistry.basis_set"} <= set(
        sidecar.checked_fields
    )
    assert "wavefunction" in sidecar.provided_fields
    assert density in result.wavefunction.density_matrices
    for job in (AutoFileParser(path), AutoMemoryParser(source)):
        assert job.source_format == "psi4fchk" and job.qm_software == "Psi4"
        assert job.status.scf_converged is job.status.normal_terminated is None
        frame = job[0]
        assert frame.model_chemistry.options["fchk_method"] == label
        assert frame.model_chemistry.method == method
        assert frame.functional == ""
        assert frame.molecular_orbitals.orbital_basis == "shared_spatial"
        assert frame.molecular_orbitals.total_occupancies[:5] == [2] * 5
        assert frame.wavefunction.electron_count == 10
        assert frame.energies.total_energy.m_as("hartree") == pytest.approx(
            result.energies.total_energy.m_as("hartree"), abs=1e-10
        )
        np.testing.assert_allclose(
            frame.wavefunction.coefficients, result.wavefunction.coefficients
        )
        np.testing.assert_allclose(
            frame.coords.m_as("angstrom"), result.coords.m_as("angstrom"), atol=1e-7
        )


@pytest.mark.parametrize("suffix", [".fchk", ".fch", ".fck"])
def test_checkpoint_routing_and_validation(tmp_path, suffix):
    path = copyfile(HF.with_suffix(".fchk"), tmp_path / ("water" + suffix))
    assert AutoFileParser(path).source_format == "psi4fchk"
    gaussian = DATA.parent / "g16fchk" / "water_raman_hf_sto3g.fchk"
    qchem = DATA.parent / "qchem" / "water_hf_solvent_pcm_cpcm.fchk"
    for other in (gaussian, qchem):
        with pytest.raises(ParseError, match="Psi4"):
            AutoFileParser(HF, sidecars=other)
    path.write_text(
        path.read_text(encoding="utf-8").replace(
            "-7.496242341322915e+01", "-7.596242341322915e+01"
        ),
        encoding="utf-8",
    )
    with pytest.raises(ParseError, match="inconsistent .*energy"):
        AutoFileParser(HF, sidecars=path)


@pytest.mark.parametrize(
    "name,shape", [("oh_mo", (12, 6)), ("water_mopure", (24, 24)), ("water_mocart", (19, 19))]
)
def test_printed_orbitals_match_independent_psi4_molden_export(name, shape):
    path = DATA / f"{name}.out"
    frame = AutoFileParser(path)[0]
    wf = frame.wavefunction
    assert wf.coefficients.shape == shape and wf.source_format == "psi4out"
    assert wf.basis.normalization == "shell_normalized"
    assert wf.spin_resolved == (name == "oh_mo")
    assert wf.basis.n_functions == shape[1]
    if name == "water_mocart":
        assert wf.ao_labels[9:15] == ["dxx", "dxy", "dxz", "dyy", "dyz", "dzz"]
        assert wf.coefficients[14, 10] == pytest.approx(1.7320508)
    if name == "water_mopure":
        assert wf.ao_labels[9:14] == ["d0", "d+1", "d-1", "d+2", "d-2"]
        assert wf.ao_center_indices[-5:] == [2] * 5
    if name == "oh_mo":
        assert wf.spins == ["alpha"] * 6 + ["beta"] * 6
    written = AutoMemoryParser(frame.format_transform("molden"))[0].wavefunction
    original = AutoFileParser(path.with_suffix(".molden"))[0].wavefunction
    np.testing.assert_allclose(written.coefficients, original.coefficients, atol=5.1e-8, rtol=0)
    np.testing.assert_allclose(written.energies.m, original.energies.m, atol=5.1e-8, rtol=0)
    np.testing.assert_allclose(written.occupations, original.occupations)
    np.testing.assert_allclose(
        written.basis.contraction_coefficients, original.basis.contraction_coefficients, atol=5.1e-8
    )


@pytest.mark.parametrize("name", ["water_mopure", "water_mocart"])
def test_wfn_primitive_coefficients_agree_with_normalized_checkpoint(name):
    path = DATA / f"{name}.out"
    printed = AutoFileParser(path)[0]
    full = AutoFileParser(path, sidecars=True)[0]
    assert full.wavefunction.source_format == "psi4fchk"
    assert full.wavefunction.basis.normalization == "normalized_primitives"
    a, b = (AutoMemoryParser(f.format_transform("wfn"))[0].wavefunction for f in (printed, full))
    assert a.electron_count == b.electron_count == 10
    np.testing.assert_allclose(a.coefficients, b.coefficients, rtol=0, atol=2e-7)


def test_molden_companion_and_rejected_mismatched_wavefunction():
    path = DATA / "oh_uhf.out"
    assert AutoFileParser(path)[0].wavefunction is None
    frame = AutoFileParser(path, sidecars=True, capture_source_evidence=True)[0]
    assert frame.wavefunction.source_format == "molden" and frame.wavefunction.electron_count == 9
    assert frame.wavefunction.spin_resolved and frame.sidecar_sources[0].kind == "molden"
    with pytest.raises(ParseError, match="atom count or order"):
        AutoFileParser(path, sidecars=HF.with_suffix(".molden"))


@pytest.mark.parametrize(
    "old,new",
    [
        ("Ene   -20.5597700", "Ene   -29.5597700"),
        ("Occ             2", "Occ             0"),
        ("Sym             A", "Sym             B"),
    ],
)
def test_malformed_mo_table_keeps_independent_levels(old, new):
    text = (DATA / "water_mocart.out").read_text(encoding="utf-8")
    assert old in text
    frame = AutoMemoryParser(text.replace(old, new, 1))[0]
    assert frame.wavefunction is None and not frame.molecular_orbitals.coefficients
    assert frame.molecular_orbitals.HOMO_id == 4


def test_unverified_basis_does_not_prevent_reading_the_printed_coefficients():
    text = (DATA / "water_mopure.out").read_text(encoding="utf-8")
    frame = AutoMemoryParser(text.replace("atoms 2-3 entry H", "atoms 2-3 entry O"))[0]
    assert frame.wavefunction.basis is None and frame.wavefunction.coefficients.shape == (24, 24)
    with pytest.raises(ValueError, match="basis"):
        frame.format_transform("molden")


def test_uppercase_two_letter_atom_labels_and_linear_rotor():
    frame = AutoFileParser(DATA / "hbr.out")[0]
    assert frame.atoms == [35, 1] and frame.wavefunction.coefficients.shape == (19, 19)
    assert frame.wavefunction.basis.n_functions == 19
    assert frame.wavefunction.ao_center_indices == [0] * 18 + [1]
    a, b, c = frame.rotation_constants.m_as("MHz")
    assert np.isposinf(a) and b == c == pytest.approx(241550.02557)


def test_open_shell_checkpoint_keeps_spin_densities_and_shared_ao_order():
    for name in ("oh_cp_rohf", "oh_cp_uks"):
        log = AutoFileParser(DATA / f"{name}.out", sidecars=True)[0]
        wf = log.wavefunction
        assert wf.source_format == "psi4fchk" and wf.coefficients.shape == (12, 6)
        assert (
            wf.spin_resolved
            and wf.electron_count == 9
            and "Spin SCF Density" in wf.density_matrices
        )
        mo = log.molecular_orbitals
        if name == "oh_cp_rohf":
            assert mo.orbital_basis == "shared_spatial" and mo.total_occupancies == [
                2,
                2,
                2,
                2,
                1,
                0,
            ]
            np.testing.assert_array_equal(mo.coefficients, wf.coefficients[:6])
            np.testing.assert_array_equal(mo.coefficients, wf.coefficients[6:])
        else:
            assert log.functional == "PBE0" and mo.orbital_basis == "spin_resolved"
            assert not mo.coefficients and not np.array_equal(
                wf.coefficients[:6], wf.coefficients[6:]
            )


def test_rohf_distinct_spin_vectors_never_share_stale_log_coefficients(tmp_path):
    head, marker, tail = (
        (DATA / "oh_cp_rohf.fchk").read_text(encoding="utf-8").partition("Beta MO coefficients")
    )
    path = tmp_path / "open_shell.fchk"
    path.write_text(
        head + marker + tail.replace("9.94562638e-01", "9.94563638e-01", 1), encoding="utf-8"
    )
    for data in (AutoFileParser(path), AutoFileParser(DATA / "oh_cp_rohf.out", sidecars=path)):
        levels = data[0].molecular_orbitals
        assert levels.orbital_basis == "spin_resolved" and not levels.coefficients
