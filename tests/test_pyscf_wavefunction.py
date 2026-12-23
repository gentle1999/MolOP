"""PySCF orbitals, population analysis and checked Molden/WFN companions."""

from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser
from molop.io.codec_exceptions import MissingExportData, ParseError


DATA = Path(__file__).parent / "test_files" / "pyscf"
WATER = DATA / "water.out"


def _frame(stem, **kwargs):
    return AutoFileParser(DATA / f"{stem}.out", **kwargs)[-1]


def test_spatial_levels_fractional_occupations_and_linear_dependencies():
    rhf = _frame("water")
    mo = rhf.molecular_orbitals
    assert mo.orbital_basis == "shared_spatial"
    assert mo.total_occupancies == [2, 2, 2, 2, 2, 0, 0]
    assert mo.HOMO_id == mo.beta_HOMO_id == 4
    assert mo.alpha_energies.m_as("hartree")[4] == pytest.approx(-0.391073509828171, abs=1e-13)
    assert not mo.coefficients and rhf.wavefunction is None
    symmetric = _frame("water_sym").molecular_orbitals
    assert symmetric.alpha_symmetries[:5] == ["A1", "A1", "B2", "A1", "B1"]
    smeared = _frame("water_smear").molecular_orbitals
    assert smeared.total_occupancies[4:6] == [1.99039, 0.0102467]
    assert smeared.beta_occupancies[5] == pytest.approx(0.0102467 / 2)
    assert smeared.HOMO_id is None
    assert len(_frame("water_lin").molecular_orbitals) == 9
    basis = _frame("water_ecp").model_chemistry.basis_sets
    assert [(b.role, b.name, b.element_symbols) for b in basis] == [
        ("orbital", "lanl2dz", []),
        ("ecp", "lanl2dz", ["Na"]),
    ]


def test_paired_separate_and_shared_open_shell_tables():
    rohf = _frame("oh_rohf").molecular_orbitals
    assert rohf.orbital_basis == "shared_spatial" and rohf.occupancy_origin == "high_spin"
    assert rohf.total_occupancies == [2, 2, 2, 2, 1, 0]
    assert (rohf.alpha_occupancies[4], rohf.beta_occupancies[4]) == (1, 0)
    assert rohf.alpha_energies.m[4] == rohf.beta_energies.m[4] == pytest.approx(-0.0821771809675816)
    uhf = _frame("oh_uhf")
    levels = uhf.molecular_orbitals
    assert levels.orbital_basis == "spin_resolved"
    assert (levels.HOMO_id, levels.beta_HOMO_id) == (4, 3)
    assert levels.alpha_energies.m[4] == pytest.approx(-0.429667995799742)
    assert levels.beta_energies.m[4] == pytest.approx(0.360032081278922)
    assert uhf.total_spin.spin_square == pytest.approx(0.75326194)
    assert uhf.total_spin.spin_quantum_number == pytest.approx(0.50162965)
    negative = _frame("oh_neg")
    assert negative.multiplicity == 2
    assert (negative.molecular_orbitals.HOMO_id, negative.molecular_orbitals.beta_HOMO_id) == (3, 4)
    symmetric = _frame("oh_usym_raw")
    assert symmetric.molecular_orbitals.alpha_symmetries[3:5] == ["E1x", "E1y"]
    assert symmetric.molecular_orbitals.beta_occupancies == [1, 1, 1, 1, 0, 0]
    assert symmetric.wavefunction.spins == ["alpha"] * 6 + ["beta"] * 6
    assert symmetric.wavefunction.source_indices == [1, 2, 3, 4, 5, 6] * 2


def test_population_basis_and_molecular_dipole():
    rhf = _frame("water")
    assert rhf.charge_spin_populations["meta_lowdin_charges"].values == [-0.25862, 0.12931, 0.12931]
    assert _frame("water_raw").charge_spin_populations["mulliken_charges"].values == [
        -0.36369,
        0.18185,
        0.18185,
    ]
    np.testing.assert_allclose(rhf.polarizability.dipole.m_as("debye"), [1.36177, 0, 1.05440])
    dipole = _frame("water_moms").polarizability.dipole
    np.testing.assert_allclose(dipole.m_as("elementary_charge*bohr"), [0.53576, 0, 0.41483])
    populations = _frame("oh_uhf").charge_spin_populations
    assert populations["meta_lowdin_charges"].values == [-0.11296, 0.11296]
    assert populations["meta_lowdin_spins"].values == [1.05590, -0.05590]
    assert populations["mulliken_spins"].values == [1.06976, -0.06976]
    assert populations["meta_lowdin_alpha_electrons"].spin_channel == "alpha"
    assert populations["meta_lowdin_alpha_electrons"].values == [4.58443, 0.41557]
    assert populations["meta_lowdin_beta_electrons"].values == [3.52853, 0.47147]


@pytest.mark.parametrize("stem,companion", [("water_raw", "water"), ("oh_usym_raw", "oh_usym_raw")])
def test_raw_blocks_match_pyscf_molden_export_to_printed_precision(stem, companion):
    frame = _frame(stem)
    wf = frame.wavefunction
    assert wf.source_format == "pyscfout" and wf.basis is None
    assert wf.ao_labels[:3] == ["O 1s", "O 2s", "O 2px"]
    full = AutoFileParser(DATA / f"{companion}.molden")[0].wavefunction
    np.testing.assert_allclose(wf.coefficients, full.coefficients, atol=5.1e-6, rtol=0)
    np.testing.assert_allclose(wf.energies.m, full.energies.m, atol=1e-8, rtol=0)
    with pytest.raises(MissingExportData, match="basis"):
        frame.format_transform("molden")


def test_orthogonalized_coefficients_do_not_carry_a_raw_basis():
    printed = _frame("water_debug")
    assert printed.wavefunction.ao_labels[0] == "meta-Lowdin O 1s"
    assert printed.wavefunction.coefficients[0, 0] == 0.99997
    assert printed.wavefunction.basis is None
    full = _frame("water_debug", sidecars=WATER.with_suffix(".molden"))
    assert full.wavefunction.basis and full.wavefunction.source_format == "molden"
    assert full.wavefunction.coefficients[0, 0] == pytest.approx(0.99414, abs=5.1e-6)
    np.testing.assert_array_equal(
        full.molecular_orbitals.coefficients, full.wavefunction.coefficients
    )


@pytest.mark.parametrize(
    "stem,fmt,shape",
    [
        ("water", "molden", (7, 7)),
        ("water_raw", "wfn", (7, 21)),
        ("oh_uhf", "molden", (12, 6)),
        ("water_rks", "molden", (18, 18)),
        ("oh_usym_raw", "molden", (12, 6)),
    ],
)
def test_auto_sidecar_trace_and_export(stem, fmt, shape):
    frame = _frame(stem, sidecars=True, capture_source_evidence=True)
    wf = frame.wavefunction
    assert wf.source_format == fmt and wf.basis is not None
    assert wf.coefficients.shape == shape
    (trace,) = frame.sidecar_sources
    assert trace.kind == fmt
    assert trace.sha256 == sha256((DATA / f"{stem}.{fmt}").read_bytes()).hexdigest()
    assert "wavefunction" in trace.provided_fields
    assert {"atoms", "coords", "molecular_orbitals.alpha_energies"}.issubset(trace.checked_fields)
    if wf.spin_resolved:
        assert "molecular_orbitals.beta_occupancies" in trace.checked_fields
    else:
        np.testing.assert_array_equal(frame.molecular_orbitals.coefficients, wf.coefficients)
    restored = AutoMemoryParser(frame.format_transform(fmt))[0].wavefunction
    np.testing.assert_allclose(wf.coefficients, restored.coefficients, atol=1e-7)
    # The WFN writer formats orbital energies in an F12.6 field.
    np.testing.assert_allclose(
        wf.energies.m, restored.energies.m, atol=5.01e-7 if fmt == "wfn" else 1e-8, rtol=0
    )


def test_molden_and_density_grid_can_be_read_together():
    frame = _frame("water_cube", sidecars=True, capture_source_evidence=True)
    assert [source.kind for source in frame.sidecar_sources] == ["molden", "cube"]
    assert frame.wavefunction.basis.n_functions == 7
    assert frame.grid.values.shape == (4, 4, 4)
    assert frame.grid.values[0, 0, 0] == pytest.approx(3.47824e-9, rel=1e-7)


def test_explicit_wfn_and_mismatched_sidecars(tmp_path):
    wfn = _frame("water", sidecars="water.wfn")
    assert wfn.wavefunction.source_format == "wfn" and wfn.wavefunction.n_functions == 21
    with pytest.raises(ParseError, match="atom count or order"):
        _frame("water", sidecars="oh_uhf.molden")
    with pytest.raises(ParseError, match="coordinates|geometry"):
        _frame("water", sidecars="water_opt_freq.molden")
    with pytest.raises(ParseError, match="one wavefunction"):
        _frame("water", sidecars=["water.molden", "water.wfn"])
    changed = tmp_path / "changed.molden"
    changed.write_text(
        WATER.with_suffix(".molden")
        .read_text(encoding="utf-8")
        .replace("-20.24209782", "-21.24209782"),
        encoding="utf-8",
    )
    with pytest.raises(ParseError, match="orbital energies"):
        _frame("water", sidecars=changed)


def test_damaged_tables_keep_independent_results():
    text = (DATA / "water_raw.out").read_text(encoding="utf-8")
    for broken in (text.partition("MO #6")[0], text.replace("MO #3", "MO #2")):
        (partial,) = AutoMemoryParser(broken)
        assert partial.molecular_orbitals is partial.wavefunction is None
        assert partial.energies.reference_energy is not None
    for broken in (text.partition("0 O 2s  ")[0], text.replace("#6        #7", "#4        #7")):
        assert broken != text
        (partial,) = AutoMemoryParser(broken)
        assert len(partial.molecular_orbitals) == 7 and not partial.molecular_orbitals.coefficients
        assert partial.wavefunction is None
    (damaged,) = AutoMemoryParser(text.replace("charge of    1H", "charge of    2H"))
    assert damaged.charge_spin_populations is None and damaged.polarizability.dipole is not None
