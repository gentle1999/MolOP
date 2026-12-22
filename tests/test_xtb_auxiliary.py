"""End-to-end xTB and g-xTB output, companion and association tests."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser, ParseOptions
from molop.io.base_models.source import ParsePresence
from molop.io.logic.xtb.output.parsers.XTBAuxiliaryFileParser import XTBAuxiliaryFileParserDisk
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files" / "xtbaux"
OPT = DATA / "optimized"
OPEN = DATA / "open"
LINEAR = DATA / "linear"
LOCALIZED = DATA / "localized"
STANDALONE = DATA / "standalone"


def _associated(directory, sidecars=True, **kwargs):
    return AutoFileParser(directory / "stdout.out", sidecars=sidecars, **kwargs)[-1]


def test_gxtb_standalone_stdout():
    path = STANDALONE / "stdout.out"
    raw = path.read_text(encoding="utf-8").replace("\n", "\r\n").encode("utf-8")
    parsed = AutoMemoryParser(raw, capture_source_evidence=True)
    assert parsed.source_format == AutoFileParser(path).source_format == "gxtbout"
    assert parsed.artifact_sha256 == sha256(raw).hexdigest()
    f = parsed[0]
    assert f.method == f.qm_software == "g-xTB"
    assert f.qm_software_version == "Tue Aug 12 10:30:12 CEST 2025"
    assert f.model_chemistry.spin_treatment == "restricted"
    assert f.status.normal_terminated
    assert f.atoms == []
    assert f.wavefunction is None
    assert f.parse_presence["geometry"] == ParsePresence.ABSENT_IN_SOURCE
    assert f.energies.total_energy.m_as("hartree") == pytest.approx(-76.43747205)
    assert f.molecular_orbitals.HOMO_id == 3
    assert f.molecular_orbitals[3].alpha_energy.m_as("eV") == pytest.approx(-10.6973)
    np.testing.assert_allclose(
        f.charge_spin_populations.populations["eeq_bc_charges"].values, [-0.2801, 0.14, 0.14]
    )
    np.testing.assert_allclose(
        f.polarizability.dipole.m_as("elementary_charge*bohr"), [0.734614, 0, 0.569049]
    )
    assert f.bond_orders["wiberg_bond_order"].values[0, 2] == pytest.approx(0.891)
    assert f.vibrations.source_mode_indices == [None] * 3
    np.testing.assert_allclose(f.vibrations.frequencies.m, [1623.28, 3645.42, 3701.47])
    assert f.vibrations.source_program == "g-xTB"
    assert f.sidecar_sources == []


def test_gxtb_standalone_spin_and_concatenated_runs():
    first = (STANDALONE / "stdout.out").read_text(encoding="utf-8")
    second = """ coord file:ion.xyz
 preliminary g-xTB(EEQ BC) version: Tue Aug 12 10:30:12 CEST 2025
 charge            1
 nopen             1
 UKS ?   T
          alpha eigenvalues
 #    :           1          2          3          4          5          6
 occ. :        1.000      1.000      1.000      1.000      0.000      0.000
 eps  :      -49.6521   -26.3348   -25.0983   -23.8572    -2.7487    -2.1611

          beta eigenvalues
 #    :           1          2          3          4          5          6
 occ. :        1.000      1.000      1.000      0.000      0.000      0.000
 eps  :      -48.7471   -24.8236   -23.3263   -15.3768    -2.2252    -1.9019

total                          -75.96855970
norm of gradient                0.045
wall time for total    0.01 s
"""
    parsed = AutoMemoryParser(first + second)
    assert len(parsed) == 2
    f = parsed[-1]
    assert (f.charge, f.multiplicity) == (1, 2)
    assert f.input_file_name == "ion.xyz"
    assert f.model_chemistry.spin_treatment == "unrestricted"
    assert (f.molecular_orbitals.HOMO_id, f.molecular_orbitals.beta_HOMO_id) == (3, 2)
    assert f.molecular_orbitals[2].beta_energy.m_as("eV") == pytest.approx(-23.3263)
    assert f.final_gradient_norm.m_as("hartree/bohr") == pytest.approx(0.045)
    assert f.vibrations is None
    assert f.wall_time.m_as("s") == pytest.approx(0.01)
    assert not AutoMemoryParser(second + "error stop\n")[0].status.normal_terminated


def test_gxtb_standalone_vibspec_and_g98():
    v = AutoFileParser(STANDALONE / "vibspec")[0].vibrations
    np.testing.assert_allclose(v.frequencies.m, [1623.2763, 3645.4212, 3701.4695])
    assert v.source_mode_indices == [None] * 3
    f = _associated(STANDALONE)
    assert f.atoms == [8, 1, 1]
    assert {s.kind for s in f.sidecar_sources} == {"vibspec", "g98", "energy", "xyz"}
    np.testing.assert_array_equal(f.vibrations.frequencies.m, v.frequencies.m)
    assert len(f.vibrations.reduced_masses) == 0
    assert len(f.vibrations.vibration_modes) == 3
    assert f.hessian is None
    old = (
        (STANDALONE / "stdout.out")
        .read_text(encoding="utf-8")
        .replace(
            "eigval :        0.00     0.00     0.00     0.00     0.00     0.00\neigval :        0.00     0.00     0.00",
            "eigval :      114.32    82.19   161.47    42.01     2.59   102.77\neigval :       98.43     0.70     0.70",
        )
    )
    np.testing.assert_allclose(
        AutoMemoryParser(old)[0].vibrations.IR_intensities.m, [98.43, 0.70, 0.70]
    )


def test_xtb_gxtb_unrestricted_stdout():
    parsed = AutoFileParser(OPEN / "stdout.out")
    assert parsed.source_format == "xtbout"
    f = parsed[0]
    assert f.qm_software == "xTB"
    assert f.qm_software_version == "6.7.1"
    assert f.method == "g-xTB"
    assert f.model_chemistry.spin_treatment == "unrestricted"
    assert (f.charge, f.multiplicity) == (1, 2)
    assert f.atoms == []
    assert f.energies.total_energy.m_as("hartree") == pytest.approx(-75.961409123462)
    assert f.molecular_orbitals.orbital_basis == "spin_resolved"
    assert (f.molecular_orbitals.HOMO_id, f.molecular_orbitals.beta_HOMO_id) == (3, 2)
    assert f.molecular_orbitals[2].beta_energy.m_as("hartree") == pytest.approx(-0.8606207)
    pops = f.charge_spin_populations.populations
    np.testing.assert_allclose(pops["mulliken_charges"].values, [0.130015, 0.434993, 0.434993])
    np.testing.assert_allclose(pops["mulliken_spins"].values, [1.198736, -0.099368, -0.099368])
    np.testing.assert_allclose(
        pops["mulliken_spins"].metadata["shell_magnetizations"][0], [0.020442, 1.178295]
    )
    assert f.forces is f.wavefunction is None
    assert f.sidecar_sources == []
    text = (OPEN / "stdout.out").read_text(encoding="utf-8")
    missing = (
        text[: text.index("     1    8 O       0.130015")]
        + text[text.index("Atomic and shell magnetization") :]
    )
    assert AutoMemoryParser(missing)[0].charge_spin_populations is None


def test_xtb_gradient_engrad_and_energy():
    gradient = AutoFileParser(OPEN / "gradient", capture_source_evidence=True)[0]
    engrad = AutoMemoryParser((OPEN / "water.engrad").read_text(encoding="utf-8"))[0]
    for f in (gradient, engrad):
        assert f.atoms == [8, 1, 1]
        np.testing.assert_allclose(f.coords.m_as("angstrom")[1], [0, 0, 0.96], atol=1e-8)
        np.testing.assert_allclose(
            f.forces.m_as("hartree/bohr")[0], [-0.0261155305, 0, -0.0202211021], atol=1e-9
        )
        assert f.forces_orientation == "source"
        assert f.energies.total_energy.m_as("hartree") == pytest.approx(-75.96140912346)
    assert "negation" in gradient.force_transformation
    assert AutoFileParser(OPEN / "energy")[0].energies.total_energy.m == pytest.approx(
        -75.96140912346
    )
    coord = AutoMemoryParser("$coord\n0 0 0 O\n0 0 1D+00 H\n$end\n")[0]
    assert coord.atoms == [8, 1]
    assert coord.coords[1, 2].m_as("bohr") == pytest.approx(1)
    f = _associated(OPEN, ("water.engrad", OPEN / "energy", "gradient"))
    np.testing.assert_allclose(f.forces.m, engrad.forces.m)
    assert f.wavefunction is None


def test_xtb_open_shell_sidecars_and_molden():
    f = _associated(OPEN)
    assert f.atoms == [8, 1, 1]
    assert f.wavefunction.coefficients.shape == (12, 6)
    assert f.wavefunction.spin_resolved
    assert f.wavefunction.electron_count == pytest.approx(7)
    np.testing.assert_array_equal(f.wavefunction.nuclear_charges, [6, 1, 1])
    assert (f.molecular_orbitals.HOMO_id, f.molecular_orbitals.beta_HOMO_id) == (3, 2)
    assert f.forces.shape == (3, 3)
    assert f.charge_spin_populations.populations["mulliken_spins"].values[0] == pytest.approx(
        1.198736
    )
    for p in (f, AutoFileParser(OPEN / "charges")[0]):
        assert p.source_atom_count == 3
        np.testing.assert_array_equal(
            p.charge_spin_populations.populations["mulliken_charges"].values,
            [0.13001458, 0.43499267, 0.43499275],
        )
    for p in (f, AutoFileParser(OPEN / "wbo")[0]):
        assert p.source_atom_count == 3
        mat = p.bond_orders["wiberg_bond_order"].values
        assert mat[0, 1] == mat[1, 0] == pytest.approx(0.799411933639211)
        assert np.isnan(mat[1, 2])
    assert {s.kind for s in f.sidecar_sources} == {
        "molden",
        "gradient",
        "energy",
        "charges",
        "xyz",
        "wbo",
    }
    assert all(s.sha256 is None for s in f.sidecar_sources)


def test_xtb_cartesian_hessian_and_evidence():
    path = OPT / "hessian"
    disk = AutoFileParser(path, capture_source_evidence=True)
    raw = (path.read_text(encoding="utf-8") + "$end\n").replace("\n", "\r\n").encode("utf-8")
    memory = AutoMemoryParser(raw, capture_source_evidence=True)
    assert disk.source_format == memory.source_format == "xtbaux"
    for f in (disk[0], memory[0]):
        assert f.auxiliary_kind == "hessian"
        assert f.atoms == []
        assert f.source_atom_count == 3
        assert f.parse_presence["geometry"] == ParsePresence.ABSENT_IN_SOURCE
        assert f.hessian_axis_order == ("atom_cartesian", "atom_cartesian")
        assert f.hessian_orientation == f.hessian_atom_order == "source"
        assert f.hessian.units == atom_ureg.Unit("hartree / bohr**2")
        h = f.hessian.m
        assert h.shape == (9, 9)
        assert h[0, 0] == pytest.approx(0.4862668064)
        assert h[0, 2] == h[2, 0] == pytest.approx(-0.0972521905)
    assert AutoFileParser(path, only_extract_structure=True)[0].hessian is None
    body = "$hessian\n1D0 0 0\n0 2.0d0 0\n0 0 +3.0e0\n$end"
    np.testing.assert_array_equal(AutoMemoryParser(body)[0].hessian.m, np.diag([1, 2, 3]))


def test_xtb_vibrations_optimization_and_provenance():
    log = AutoFileParser(OPT / "xtbopt.log")
    assert log.source_format == "xtbaux"
    assert len(log) == 4
    assert log[0].energies.total_energy.m == pytest.approx(-76.437539966414)
    assert log[0].gradient_norm.m_as("hartree/bohr") == pytest.approx(0.005693635967)
    last = AutoFileParser(OPT / "xtbopt.xyz")[-1]
    assert log[-1].coords[2, 1].m == 0
    assert last.coords[2, 1].m == pytest.approx(-5.32433468e-6)
    f = _associated(OPT, capture_source_evidence=True)
    assert f.energies.total_energy.m == pytest.approx(-76.437641546185)
    assert f.hessian.shape == (9, 9)
    np.testing.assert_array_equal(f.coords.m, log[-1].coords.m)
    assert f.wavefunction.coefficients.shape == (6, 6)
    assert f.parse_presence["wavefunction"] == ParsePresence.PARSED
    assert f.molecular_orbitals[0].coefficient is not None
    for src in f.sidecar_sources:
        raw = Path(src.path).read_bytes()
        assert src.size_bytes == len(raw)
        assert src.sha256 == sha256(raw).hexdigest()
    v = f.vibrations
    assert v.source_mode_indices == [7, 8, 9]
    np.testing.assert_allclose(v.frequencies.m, [1602.7636, 3617.0268, 3673.3932])
    np.testing.assert_allclose(v.IR_intensities.m, [100.73092, 19.57245, 34.18753])
    np.testing.assert_allclose(v[-1].vibration_mode.m_as("angstrom")[0], [0.17, 0, -0.22])
    assert v.axis_order == ("mode", "atom", "cartesian")
    assert v.frequency_method == "g-xTB"
    assert AutoFileParser(OPT / "g98.out").source_format == "g16log"
    assert AutoFileParser(OPT / "vibspectrum")[0].vibrations.source_mode_indices == [7, 8, 9]


def test_xtb_linear_modes_and_json_properties():
    original = AutoFileParser(LINEAR / "stdout.out")[0]
    assert original.method == "GFN2-xTB"
    assert len(original.vibrations.IR_intensities) == 0
    assert original.vibrations.source_mode_indices == [6, 7, 8, 9]
    f = _associated(LINEAR)
    assert f.atoms == [8, 6, 8]
    assert f.vibrations.source_mode_indices == [6, 7, 8, 9]
    assert len(f.vibrations.vibration_modes) == 4
    auxiliary = AutoFileParser(LINEAR / "xtbout.json")[0]
    assert auxiliary.auxiliary_kind == "json"
    assert auxiliary.atoms == []
    assert auxiliary.qm_software_version == "6.7.1"
    assert auxiliary.method == "GFN2-xTB"
    for frame in (f, auxiliary):
        dipoles = frame.atomic_dipole_moments.m_as("elementary_charge * bohr")
        quadrupoles = frame.atomic_quadrupole_moments.m_as("elementary_charge * bohr**2")
        np.testing.assert_allclose(dipoles[:, 0], [0.10433667, 0, -0.10433667])
        np.testing.assert_allclose(
            quadrupoles[0], [-0.22966795, 0.00000180, 0.11483398, 0.00000120, 0, 0.11483398]
        )
        np.testing.assert_allclose(np.sum(quadrupoles[:, [0, 2, 5]], axis=1), 0, atol=2e-8)
        assert frame.molecular_orbitals.HOMO_id == 7
        assert frame.molecular_orbitals[0].alpha_energy.m_as("eV") == pytest.approx(-22.03100028)
        np.testing.assert_allclose(
            frame.vibrations.frequencies.m,
            [623.38113548, 623.38115283, 1393.26849187, 2535.15612049],
        )
        np.testing.assert_allclose(
            frame.vibrations.IR_intensities.m, [67.6241382, 67.62413613, 0.0, 1031.06557568]
        )
        assert frame.vibrations[0].reduced_mass.m_as("amu") == pytest.approx(13.09858848)
        assert frame.charge_spin_populations.populations["mulliken_charges"].values[
            0
        ] == pytest.approx(-0.23120485)


def test_xtb_ptb_raman_and_imaginary_modes():
    path = DATA.parent / "xtbout" / "water_raman_ptb_6_7_1.out"
    v = AutoFileParser(path, sidecars=True)[0].vibrations
    assert v.source_mode_indices == [7, 8, 9]
    np.testing.assert_allclose(v.raman_activities.m, [3.15295, 32.11812, 18.3747])
    assert v[1].raman_scattering_cross_section.m_as("angstrom**2/steradian") == pytest.approx(
        3.1970e-15, abs=1e-20
    )
    text = (
        path.with_suffix(".vibspectrum").read_text(encoding="utf-8").replace("1538.34", "-1538.34")
    )
    imaginary = AutoMemoryParser(text)[0].vibrations.imaginary_vibrations
    assert imaginary.source_mode_indices == [7]
    assert imaginary[0].raman_scattering_cross_section.m == pytest.approx(1.2283e-15, abs=1e-20)


def test_xtb_localized_orbitals_and_center_markers():
    main = AutoFileParser(LOCALIZED / "stdout.out")[-1]
    assert [mo.kind for mo in main.localized_orbitals] == ["sigma", "sigma", "LP", "LP"]
    assert main.localized_orbitals[0].contributions == {0: 0.63, 1: 0.37}
    lp = main.localized_orbitals[-1]
    assert lp.index == 3
    assert lp.fock_diagonal.m_as("eV") == pytest.approx(-13.87)
    np.testing.assert_allclose(lp.center.m_as("bohr"), [-0.71698, 1.48843, -0.55514])
    assert main.lmo_info is None
    frame = _associated(LOCALIZED)
    centers = AutoFileParser(LOCALIZED / "lmocent.coord")[0]
    info = AutoFileParser(LOCALIZED / "xtblmoinfo")[0]
    assert frame.atoms == info.atoms == centers.atoms == [8, 1, 1]
    assert info.energies is None
    assert frame.lmo_info == info.lmo_info
    assert frame.lmo_info.type_codes == [1, 1, 2, 2]
    assert frame.lmo_info.electronic_energy.m_as("hartree") == pytest.approx(-5.10459459)
    assert frame.lmo_info.occupied_energy.m_as("hartree") == pytest.approx(-0.44737145)
    np.testing.assert_allclose(frame.lmo_info.virtual_populations, [0.369014, 0.315492, 0.315494])
    np.testing.assert_allclose(
        frame.lmo_info.centers.m_as("bohr")[-1], [-0.2240562737, 0.4651328921, -0.1734827310]
    )
    np.testing.assert_allclose(
        centers.lmo_info.centers.m_as("bohr"), info.lmo_info.centers.m_as("bohr")
    )
    paired = _associated(LOCALIZED, ("lmocent.coord", "xtblmoinfo"))
    assert paired.lmo_info == frame.lmo_info
    for name in ("lmocent.coord", "xtblmoinfo"):
        geometry = AutoFileParser(LOCALIZED / name, only_extract_structure=True)[0]
        assert geometry.lmo_info is None
        assert geometry.atoms == [8, 1, 1]


def test_xtb_ceh_does_not_overwrite_mulliken(tmp_path):
    source = (LOCALIZED / "stdout.out").read_text(encoding="utf-8")
    (tmp_path / "stdout.out").write_text(
        source.replace("--lmo", "--ceh --tblite"), encoding="utf-8"
    )
    path = tmp_path / "ceh.charges"
    path.write_text("-0.28274280\n0.14137135\n0.14137146\n", encoding="utf-8")
    standalone = AutoFileParser(path)[0]
    assert standalone.auxiliary_kind == "ceh_charges"
    f = _associated(tmp_path)
    populations = f.charge_spin_populations.populations
    assert "mulliken_charges" in populations
    assert populations["ceh_charges"].scheme == "ceh"
    np.testing.assert_allclose(
        populations["ceh_charges"].values, [-0.28274280, 0.14137135, 0.14137146]
    )


def test_xtb_ptb_partial_orbital_table_and_response():
    directory = DATA / "ptb"
    text = (directory / "xtbout.json").read_text(encoding="utf-8")
    auxiliary = AutoMemoryParser(text.replace('"bond orders": [\n', '"bond orders": [\n,\n'))[0]
    assert auxiliary.source_orbital_count == 23
    assert len(auxiliary.molecular_orbitals) == 12
    assert auxiliary.energies is None
    assert auxiliary.bond_orders["wiberg_bond_order"].values[0, 1] == pytest.approx(1.0561)
    assert [len(row) for row in auxiliary.shell_charges] == [5, 3, 3]
    primary = AutoFileParser(directory / "stdout.out")[0]
    frame = _associated(directory)
    assert frame.energies is primary.energies is None
    for f in (primary, frame):
        assert f.method == "PTB"
        assert len(f.molecular_orbitals) == 23
        assert f.molecular_orbitals[15].alpha_energy is None
        assert f.molecular_orbitals[22].alpha_energy.m_as("hartree") == pytest.approx(27.6289988)
        q = f.charge_spin_populations.populations["mulliken_charges"]
        np.testing.assert_allclose(q.metadata["shell_populations"][1], [0.55678, 0.06992, 0.30267])
        np.testing.assert_allclose(
            f.polarizability.traceless_quadrupole.m_as("elementary_charge * bohr**2"),
            [0.769, -1.9238, 1.1548, 0, -0.9078, 0],
        )
        assert f.polarizability.isotropic_polarizability.m_as("bohr**3") == pytest.approx(7.2288)
        assert f.polarizability.polarizability_tensor.m_as("bohr**3")[0, 2] == pytest.approx(
            -0.4573
        )
    assert frame.molecular_orbitals[11].alpha_energy.m_as("eV") == pytest.approx(
        26.98647996, abs=1e-8
    )


def test_xtb_large_json_footer_probe(tmp_path):
    path = tmp_path / "large.json"
    text = (
        (LINEAR / "xtbout.json")
        .read_text(encoding="utf-8")
        .replace('"xtb version"', " " * 24000 + '"xtb version"')
    )
    path.write_text(text, encoding="utf-8")
    assert XTBAuxiliaryFileParserDisk.probe_file_format(path)
    assert AutoFileParser(path).source_format == AutoMemoryParser(text).source_format == "xtbaux"
    path.write_text(text.replace("xtb version", "other version"), encoding="utf-8")
    assert not XTBAuxiliaryFileParserDisk.probe_file_format(path)


def test_xtb_gfnff_internal_version_and_eeq(tmp_path):
    # GFN-FF has its own version box. The unused integer torsion table can
    # overflow in the JSON written by xTB 6.7.1 for water.
    log = """
     |                           x T B                           |
   * xtb version 6.7.1 (edcfbbe)
          program call               : xtb water.xyz --gfnff --json
          coordinate file            : water.xyz
          |                   G F N - F F                   |
          |          A general generic force-field          |
          |                  Version 1.0.3                  |
          | TOTAL ENERGY               -0.327656042604 Eh   |
"""
    (tmp_path / "stdout.out").write_text(log, encoding="utf-8")
    (tmp_path / "gfnff_charges").write_text(
        "-0.61372846\n0.30686423\n0.30686423\n", encoding="utf-8"
    )
    (tmp_path / "gfnff_lists.json").write_text(
        """{
        "total energy": -0.327656042603653,
        "gradient norm": 0.000228188541729,
        "tlist": [[0, 0, 0, 0,********, 5, 369, 0]],
        "eeq": [[-0.613728462213380],[0.306864231186319],[0.306864231027061]],
        "program call": "xtb water.xyz --gfnff --json",
        "method": "GFN-FF",
        "xtb version": "6.7.1 (edcfbbe)"
    }""",
        encoding="utf-8",
    )
    assert len(AutoMemoryParser(log + log)) == 2
    f = _associated(tmp_path)
    assert f.qm_software_version == "6.7.1"
    assert f.method == "GFN-FF"
    assert f.model_chemistry.method_family == "MM"
    assert f.final_gradient_norm.m_as("hartree / bohr") == pytest.approx(0.000228188541729)
    for frame in (
        f,
        AutoFileParser(tmp_path / "gfnff_charges")[0],
        AutoFileParser(tmp_path / "gfnff_lists.json")[0],
    ):
        assert frame.source_atom_count == 3
        assert set(frame.charge_spin_populations.populations) == {"eeq_charges"}
        np.testing.assert_allclose(
            frame.charge_spin_populations.populations["eeq_charges"].values,
            [-0.61372846, 0.30686423, 0.30686423],
        )


def test_xtb_namespace_discovery_and_explicit_selection(tmp_path):
    log = (OPT / "stdout.out").read_text(encoding="utf-8")
    assert "--ohess" in log
    (tmp_path / "stdout.out").write_text(
        log.replace("--ohess", "--namespace job --ohess"), encoding="utf-8"
    )
    (tmp_path / "job.hessian").write_bytes((OPT / "hessian").read_bytes())
    (tmp_path / "hessian").write_text("$hessian\n1", encoding="utf-8")
    (tmp_path / "job.xtbopt.xyz").write_bytes((OPT / "xtbopt.xyz").read_bytes())
    assert AutoFileParser(tmp_path / "job.xtbopt.xyz").source_format == "xtbaux"
    f = _associated(tmp_path)
    assert [s.kind for s in f.sidecar_sources] == ["xyz", "hessian"]
    assert f.hessian.shape == (9, 9)
    assert not f.vibrations.vibration_modes
    select = _associated(tmp_path, (OPT / "g98.out",))
    assert select.hessian is None
    assert len(select.vibrations.vibration_modes) == 3
    # Explicit relative paths are resolved against the log's directory.
    with pytest.raises(ValueError, match="hessian"):
        _associated(tmp_path, ("hessian",))
    with pytest.raises(ValueError, match="distinct"):
        _associated(tmp_path, ("job.hessian", tmp_path / "job.hessian"))
    with pytest.raises(ValueError, match="distinct"):
        _associated(tmp_path, ("stdout.out",))
    with pytest.raises(ValueError, match="namespace"):
        (tmp_path / "stdout.out").write_text(
            log.replace("--ohess", "--namespace ../job --ohess"), encoding="utf-8"
        )
        _associated(tmp_path)


def test_xtb_auto_discovery_selects_one_wavefunction(tmp_path):
    for name in ("stdout.out", "molden.input"):
        (tmp_path / name).write_bytes((OPT / name).read_bytes())
    (tmp_path / "stdout.wfn").write_text("unselected WFN", encoding="utf-8")
    frame = _associated(tmp_path)
    assert [source.kind for source in frame.sidecar_sources] == ["molden"]
    assert frame.wavefunction.source_format == "molden"


def test_xtb_occupied_wfn_preserves_virtual_levels(tmp_path):
    (tmp_path / "stdout.out").write_bytes((OPT / "stdout.out").read_bytes())
    # Minimal occupied-only export with the geometry and energies of this run.
    wfn = tmp_path / "stdout.wfn"
    text = """water
GAUSSIAN 4 MOL ORBITALS 4 PRIMITIVES 3 NUCLEI
O1 (CENTER 1) 0.01304867 -0.00000005 0.01010302 CHARGE = 6
H2 (CENTER 2) -0.01958504 0.00000329 1.82596213 CHARGE = 1
H3 (CENTER 3) 1.76289415 -0.00001006 -0.47615822 CHARGE = 1
CENTER ASSIGNMENTS 1 1 2 3
TYPE ASSIGNMENTS 1 2 1 1
EXPONENTS 2.0 1.5 1.0 1.0
MO 1 OCC NO = 2 ORB. ENERGY = -1.075929
1 0 0 0
MO 2 OCC NO = 2 ORB. ENERGY = -0.546220
0 1 0 0
MO 3 OCC NO = 2 ORB. ENERGY = -0.478136
0 0 1 0
MO 4 OCC NO = 2 ORB. ENERGY = -0.426096
0 0 0 1
END DATA
"""
    wfn.write_text(text, encoding="utf-8")
    frame = _associated(tmp_path)
    assert [source.kind for source in frame.sidecar_sources] == ["wfn"]
    assert frame.wavefunction.coefficients.shape == (4, 4)
    assert len(frame.molecular_orbitals) == 6
    assert frame.molecular_orbitals.LUMO_id == 4
    assert frame.molecular_orbitals[4].alpha_energy.m_as("hartree") == pytest.approx(0.3000400)
    wfn.write_text(text.replace("-0.426096", "-0.526096"), encoding="utf-8")
    with pytest.raises(ValueError, match="orbital energies"):
        _associated(tmp_path)


def test_xtb_occupied_open_shell_molden_keeps_both_spin_channels(tmp_path):
    raw = (OPEN / "molden.input").read_text(encoding="utf-8")
    start, *mos = raw.split("Sym=")
    path = tmp_path / "occupied.molden"
    path.write_text(
        start + "".join("Sym=" + mo for mo in mos if "Occup=     1.00000000" in mo),
        encoding="utf-8",
    )
    frame = _associated(OPEN, path)
    assert frame.wavefunction.coefficients.shape == (7, 6)
    assert frame.wavefunction.spins == ["alpha"] * 4 + ["beta"] * 3
    mo = frame.molecular_orbitals
    assert len(mo) == 6
    assert (mo.LUMO_id, mo.beta_LUMO_id) == (4, 3)
    assert mo[5].alpha_energy is not None and mo[5].beta_energy is not None


def test_xtb_auto_discovery_does_not_follow_directory_links(tmp_path):
    (tmp_path / "stdout.out").write_bytes((OPT / "stdout.out").read_bytes())
    (tmp_path / "hessian").symlink_to(OPT / "hessian")
    assert _associated(tmp_path).hessian is None


def test_xtb_structure_only_does_not_load_hessian(tmp_path, monkeypatch):
    original_read = Path.read_bytes

    def check_large_file(path):
        assert path.name not in {"hessian", "vibspectrum", "xtbout.json"}
        return original_read(path)

    monkeypatch.setattr(Path, "read_bytes", check_large_file)
    for directory in (OPT, LINEAR, OPEN, STANDALONE):
        f = _associated(directory, only_extract_structure=True)
        assert len(f.atoms) == 3
        assert f.vibrations is f.energies is f.forces is f.hessian is f.wavefunction is None
    f = _associated(OPT, ("hessian", "vibspectrum"), only_extract_structure=True)
    assert f.sidecar_sources == []


def test_xtb_association_requires_a_single_disk_run(tmp_path):
    log = (OPT / "stdout.out").read_text(encoding="utf-8")
    with pytest.raises(ValueError, match="disk-backed"):
        AutoMemoryParser(log, parse_options=ParseOptions(sidecars=True))
    (tmp_path / "stdout.out").write_text(log + log, encoding="utf-8")
    with pytest.raises(ValueError, match="one selected run"):
        _associated(tmp_path, (OPT / "hessian",))
    f = _associated(tmp_path, (OPT / "hessian",), only_last_frame=True)
    assert f.hessian.shape == (9, 9)
    assert len(f.sidecar_sources) == 1


def test_xtb_batch_auxiliary_names():
    paths = [
        OPT / "vibspectrum",
        OPT / "hessian",
        OPT / "xtbopt.log",
        OPEN / "gradient",
        OPEN / "water.engrad",
        OPEN / "charges",
        OPEN / "wbo",
        STANDALONE / "vibspec",
        LINEAR / "xtbout.json",
    ]
    batch = AutoParser(paths, n_jobs=1)
    assert len(batch) == len(paths)
    assert {file.source_format for file in batch} == {"xtbaux", "engrad"}
    assert {file[0].auxiliary_kind for file in batch if file.source_format == "xtbaux"} == {
        "vibspectrum",
        "hessian",
        "xyz",
        "gradient",
        "charges",
        "wbo",
        "vibspec",
        "json",
    }


@pytest.mark.parametrize(
    ("path", "before", "after", "error"),
    [
        (OPT / "vibspectrum", "1602.76", "2000.22", "frequencies"),
        (OPT / "vibspectrum", "100.73092", "110.73092", "IR_intensities"),
        (OPT / "xtbopt.xyz", "-0.01036395657306", "-1.01036395657306", "coordinates"),
        (OPT / "xtbopt.xyz", "O            ", "N            ", "atom order"),
        (OPT / "xtbopt.xyz", "-76.437641546186", "-70.437641546186", "total energy"),
        (OPEN / "charges", "    0.43499275", "", "atom count"),
        (OPEN / "charges", "0.13001458", "0.33001458", "mulliken_charges"),
        (OPEN / "wbo", "0.799411933639211", "0.12345678", "Wiberg"),
        (LINEAR / "xtbout.json", "GFN2-xTB", "GFN1-xTB", "method"),
        (
            LINEAR / "xtbout.json",
            'unpaired electrons": 0',
            'unpaired electrons": 1',
            "multiplicity",
        ),
        (LINEAR / "xtbout.json", "-22.03100028", "-99.111", "orbital energies"),
        (LINEAR / "xtbout.json", "2.00000000,", "1.00000000,", "orbital occupancies"),
    ],
)
def test_xtb_conflicting_sources_fail(tmp_path, path, before, after, error):
    source = path.read_text(encoding="utf-8")
    assert before in source
    modified = tmp_path / path.name
    modified.write_text(source.replace(before, after, 1), encoding="utf-8")
    with pytest.raises(ValueError, match=error):
        _associated(path.parent, (modified,))


@pytest.mark.parametrize(
    "body",
    [
        "$hessian\n0 1 2 3 4 5 6 7\n",
        "$hessian\n0 1 2 3 4 5 6 7 8\n",
        "$hessian\n1 2 2 1\n",
        "$hessian\n1 0 0 0 1 0 0 0 nan\n",
        "$hessian\n1 0 0 0 1 0 0 0 1_0\n",
        "$hessian\n1 0 0 0 1 0 0 0 1e400\n",
        "$hessian\n1 0 0 0 1 0 0 0 1abc\n",
        "$grad\n cycle = 1 SCF energy = -1.23 |dE/dxyz| = 0.50\n1 2 3 H\n$end\n",
        "$energy\n 1 -23.88\n",
        "$vibrational spectrum\n1 a 15 1\n3 a 20 2\n$end\n",
        "$vibrational spectrum\n1 a 22 1\n",
        '{"xtb version":"6.7.1","total energy":-1,"total energy":-2}',
        '{"xtb version":"6.7.1","partial charges":[NaN]}',
        '{"xtb version":"6.7.1","partial charges":[1,2],"atomic dipole moments":[[1,2,3]]}',
        '{"xtb version":"6.7.1","atomic quadrupole moments":[[1,2,3]]}',
        '{"xtb version":"6.7.1","number of electrons":1,"orbital energies/eV":[1],"fractional occupation":[2]}',
        '{"xtb version":"6.7.1","orbital energies/eV":[1],"fractional occupation":[0,1]}',
    ],
)
def test_xtb_rejects_malformed_memory_auxiliary(body):
    with pytest.raises(ValueError):
        AutoMemoryParser(body)


@pytest.mark.parametrize(
    ("name", "body"),
    [
        ("vibspec", "1 2\n3 4 5"),
        ("charges", "1.0\n-1.0 nan"),
        ("wbo", "1 2 0.8\n2 1 0.8"),
        ("wbo", "1 1 0.5"),
        ("wbo", "1 10 0.5"),
        ("wbo", "0 1 0.5"),
    ],
)
def test_xtb_rejects_malformed_numeric_table(tmp_path, name, body):
    path = tmp_path / name
    path.write_text(body, encoding="utf-8")
    with pytest.raises(ValueError):
        AutoFileParser(path)


@pytest.mark.parametrize("option", [1, b"hessian", [42], ("",), "   ", None])
def test_sidecar_options_are_unambiguous(option):
    with pytest.raises(TypeError, match="sidecars"):
        ParseOptions(sidecars=option)


@pytest.mark.parametrize(
    "call",
    [
        "xtb water.xyz --gxtb",
        "xtb water.xyz -gxtb",
        "xtb water.xyz\n                 --gxtb --ohess",
        "xtb water.xyz --driver /opt/bin/gxtb",
        "xtb water.xyz --driver '   '",
        "xtb water.xyz --g-xtb",
        "",
    ],
)
def test_xtb_gxtb_method_in_setup_summary_and_energy_evidence(call, tmp_path):
    text = (OPT / "stdout.out").read_text(encoding="utf-8")
    original = next(line for line in text.splitlines() if "program call" in line)
    text = text.replace(original, f"program call : {call}" if call else "")
    path = tmp_path / "job.out"
    path.write_text(text, encoding="utf-8")
    for job in (
        AutoFileParser(path, capture_source_evidence=True),
        AutoMemoryParser(text, capture_source_evidence=True, only_last_frame=True),
    ):
        frame = job[0]
        for model in (job, frame):
            assert model.method == model.model_chemistry.method == "g-xTB"
            assert model.model_chemistry.method_family == "SEMIEMPIRICAL"
            assert model.qm_software == "xTB"
        assert frame.to_summary_dict(brief=False)["Calc Parameter", "Method", ""] == "g-xTB"
        assert {entry.method for entry in frame.energies.observations} == {"g-xTB"}
        assert frame.vibrations.frequency_method == "g-xTB"
    assert AutoMemoryParser(text, only_extract_structure=True)[0].method == "g-xTB"


@pytest.mark.parametrize("title", ["Hamiltonian: G-XTB", "Hamiltonian = gxtb", "| g x T B |"])
def test_xtb_method_label_does_not_require_command_echo(title):
    text = (OPEN / "stdout.out").read_text(encoding="utf-8")
    text = "\n".join(
        line
        for line in text.splitlines()
        if "program call" not in line and "core increment energy" not in line
    )
    assert AutoMemoryParser(text)[0].model_chemistry.method is None
    assert AutoMemoryParser(text + "\n" + title + "\n")[0].method == "g-xTB"


def test_xtb_gxtb_citation_does_not_select_method_or_leak_between_runs():
    content = (OPEN / "stdout.out").read_text(encoding="utf-8")
    plain = content.replace("--gxtb", "--gfn 1 --tblite").replace(
        "core increment energy", "dispersion energy"
    )
    assert "for g-xTB:" in plain
    job = AutoMemoryParser(content + "\n" + plain)
    assert [f.method for f in job] == ["g-xTB", "GFN1-xTB"]
    assert AutoMemoryParser(plain.replace("--gfn 1", ""))[0].model_chemistry.method is None
    assert AutoMemoryParser(plain + "\nHamiltonian GFN2-xTB\n")[0].method == "GFN2-xTB"


@pytest.mark.parametrize("label", ["", "SEMIEMPIRICAL", "G-XTB", "gxtb"])
def test_xtb_json_can_identify_gxtb_without_a_specific_method_field(label):
    import json

    data = {"xtb version": "6.7.1", "program call": "xtb water.xyz --gxtb", "total energy": -75.9}
    if label:
        data["method"] = label
    parsed = AutoMemoryParser(json.dumps(data), capture_source_evidence=True)
    assert parsed.method == parsed[0].method == parsed[0].model_chemistry.method == "g-xTB"
    assert parsed[0].energies.observations[0].method == "g-xTB"
