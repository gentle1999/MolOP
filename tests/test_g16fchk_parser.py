from __future__ import annotations

from pathlib import Path
from typing import cast

import numpy as np
import pytest

from molop.io import AutoParser  # type: ignore[reportMissingImports]
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.logic.gaussian.fchk.output.models.G16FchkFile import G16FchkFileDisk
from molop.io.logic.gaussian.fchk.output.parsers._fchk_extractors import (
    extract_fchk_atomic_masses,
    extract_fchk_forces,
    extract_fchk_hessian,
    extract_fchk_populations,
    extract_fchk_structure,
    extract_fchk_vibrations,
    parse_fchk_frame_records,
)
from molop.io.logic.gaussian.fchk.output.parsers._fchk_records import (
    FCHKRecord,
    ensure_fchk_content,
    parse_fchk_header,
    parse_fchk_records,
)
from molop.io.logic.gaussian.fchk.output.parsers.G16FchkFileParser import (
    G16FchkFileParserDisk,
    G16FchkFileParserMemory,
)
from molop.io.logic.gaussian.log.parsers._g16log_archive_tail import extract_archive_tail_payload
from molop.io.logic.gaussian.log.parsers.G16LogFileParser import G16LogFileParserDisk
from molop.unit import atom_ureg


FIXTURE_DIR = Path(__file__).resolve().parent / "test_files" / "g16fchk"
LOG_FIXTURE_DIR = Path(__file__).resolve().parent / "test_files" / "g16log"


def test_g16fchk_all_maintained_fixtures_parse() -> None:
    fixture_paths = sorted(FIXTURE_DIR.glob("*.fchk"))

    assert len(fixture_paths) >= 13
    for fixture_path in fixture_paths:
        parsed = G16FchkFileParserDisk().parse(str(fixture_path), release_file_content=True)

        assert len(parsed.frames) == 1, fixture_path.name
        assert parsed.qm_software == "Gaussian", fixture_path.name
        assert parsed.frames[0].atoms, fixture_path.name
        assert parsed.frames[0].energies is not None, fixture_path.name
        assert parsed.frames[0].energies.total_energy is not None, fixture_path.name


def test_g16fchk_frequency_fixture_exposes_structured_results() -> None:
    parsed = G16FchkFileParserDisk(capture_source_evidence=True).parse(
        str(FIXTURE_DIR / "dsgdb9nsd_000007-6.fchk"),
        release_file_content=False,
    )
    frame = parsed.frames[0]

    assert parsed.qm_software_version == "ES64L-G16RevC.01"
    assert parsed.title_card == "dsgdb9nsd_000007-6"
    assert parsed.method == "DFT"
    assert parsed.functional == "B3LYP-GD3BJ"
    assert parsed.basis_set == "6-311+G(d,p)"
    assert parsed.charge == 0
    assert parsed.multiplicity == 2
    assert [task.task_type for task in parsed.task_requests] == ["opt", "freq"]
    assert frame.atoms == [6, 6, 1, 1, 1, 1, 1]
    assert frame.coords.shape == (7, 3)
    assert frame.atomic_masses_source == "gaussian_fchk_real_atomic_weights"
    assert frame.atomic_masses is not None
    np.testing.assert_allclose(
        frame.atomic_masses.m_as("amu"),
        [12.0, 12.0, 1.00782504, 1.00782504, 1.00782504, 1.00782504, 1.00782504],
    )
    assert frame.coordinate_source == "observed"
    assert frame.energies is not None
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(-79.1896514864202)
    assert {item.source_label for item in frame.energies.observations} >= {
        "SCF Energy",
        "Total Energy",
    }
    assert frame.forces is not None
    assert frame.forces.shape == (7, 3)
    assert frame.force_source_field == "Cartesian Gradient"
    assert frame.hessian is not None
    assert frame.hessian.shape == (21, 21)
    assert np.allclose(frame.hessian.magnitude, frame.hessian.magnitude.T)
    assert frame.molecular_orbitals is not None
    assert len(frame.molecular_orbitals.alpha_energies) == 74
    assert len(frame.molecular_orbitals.beta_energies) == 74
    assert frame.charge_spin_populations is not None
    assert len(frame.charge_spin_populations["mulliken_charges"].values) == 7
    assert frame.total_spin is not None
    assert frame.total_spin.spin_square == pytest.approx(0.7538265141283933)
    assert frame.polarizability is not None
    assert frame.polarizability.dipole.shape == (3,)
    assert frame.polarizability.polarizability_tensor.shape == (6,)
    assert frame.polarizability.traceless_quadrupole.shape == (6,)
    assert frame.vibrations is not None
    assert len(frame.vibrations) == 15
    assert frame.vibrations.frequencies[0].m_as("cm^-1") == pytest.approx(106.305208)
    assert frame.vibrations.reduced_masses[0].m_as("amu") == pytest.approx(1.00815858)
    assert len(frame.vibrations.vibration_modes) == 15
    assert frame.vibrations.vibration_modes[0].shape == (7, 3)
    assert frame.thermal_informations is not None
    assert frame.thermal_informations.U_T.m_as("hartree/particle") == pytest.approx(
        -79.12666220220767
    )
    assert frame.status is not None
    assert frame.status.scf_converged is True
    assert frame.status.normal_terminated is True
    assert frame.geometry_optimization_status is not None
    assert frame.geometry_optimization_status.geometry_optimized is True


def test_g16fchk_correlated_energy_fields_are_preserved() -> None:
    parsed = G16FchkFileParserDisk().parse(str(FIXTURE_DIR / "H_ccsd_t.fchk"))
    energies = parsed.frames[0].energies

    assert parsed.method == "CCSD(T)"
    assert parsed.model_chemistry.spin_treatment == "U"
    assert energies is not None
    assert energies.reference_energy.m_as("hartree") == pytest.approx(-0.499821176023958)
    assert energies.mp2_energy.m_as("hartree") == pytest.approx(-0.499821176023958)
    assert energies.mp3_energy.m_as("hartree") == pytest.approx(-0.499821176023958)
    assert energies.mp4_energy.m_as("hartree") == pytest.approx(-0.499821176023958)
    assert energies.ccsd_energy.m_as("hartree") == pytest.approx(-0.499821176023958)
    assert energies.ccsd_t_energy.m_as("hartree") == pytest.approx(-0.499821176023958)


def test_g16fchk_npa_population_is_structured_when_present() -> None:
    parsed = G16FchkFileParserDisk().parse(str(FIXTURE_DIR / "radical_0554_opt_g16_nbo_sp.fchk"))
    populations = parsed.frames[0].charge_spin_populations

    assert populations is not None
    assert len(populations["mulliken_charges"].values) == 27
    assert len(populations["npa_charges"].values) == 27


def test_g16fchk_population_records_support_spin_and_extensible_schemes() -> None:
    records = {
        label: FCHKRecord(label=label, data_type="R", value=values, count=2)
        for label, values in {
            "Mulliken Charges": [-0.2, 0.2],
            "Mulliken Spin Densities": [0.6, 0.4],
            "ESP Charges": [-0.3, 0.3],
            "NPA Charges": [-0.1, 0.1],
            "NPA Spins": [0.7, 0.3],
        }.items()
    }

    populations = extract_fchk_populations(records, num_atoms=2)

    assert populations is not None
    assert populations["mulliken_charges"].values == [-0.2, 0.2]
    assert populations["mulliken_spins"].values == [0.6, 0.4]
    assert populations["npa_charges"].values == [-0.1, 0.1]
    assert populations["esp_charges"].values == [-0.3, 0.3]
    assert populations["npa_spins"].values == [0.7, 0.3]


def test_g16fchk_atomic_mass_extractor_requires_one_mass_per_atom() -> None:
    records = {
        "Real atomic weights": FCHKRecord(
            label="Real atomic weights",
            data_type="R",
            value=[12.0, 1.00782504],
            count=2,
        )
    }

    masses = extract_fchk_atomic_masses(records, num_atoms=2)

    assert masses is not None
    assert masses.units == atom_ureg.amu
    np.testing.assert_allclose(masses.magnitude, [12.0, 1.00782504])
    assert extract_fchk_atomic_masses(records, num_atoms=1) is None
    assert extract_fchk_atomic_masses({}, num_atoms=2) is None


def test_gaussian_water_multipoles_agree_across_log_archive_and_checkpoint():
    log = G16LogFileParserDisk().parse(
        str(LOG_FIXTURE_DIR / "water_raman_hf_sto3g.log"), release_file_content=False
    )[-1]
    archive, _ = extract_archive_tail_payload(log.frame_content, include_coords=True)
    fchk = G16FchkFileParserDisk().parse(str(FIXTURE_DIR / "water_raman_hf_sto3g.fchk"))[-1]
    live = log.polarizability
    saved = fchk.polarizability
    assert saved.quadrupole is None
    assert live.quadrupole is not None
    assert np.linalg.norm(live.dipole.m_as("debye")) == pytest.approx(1.70936, abs=1e-5)
    for key, units in (
        ("dipole", "debye"),
        ("traceless_quadrupole", "debye * angstrom"),
        ("polarizability_tensor", "bohr**3"),
    ):
        reference = getattr(saved, key).m_as(units)
        np.testing.assert_allclose(getattr(live, key).m_as(units), reference, atol=6e-5)
        np.testing.assert_allclose(archive["polarizability"][key].m_as(units), reference, atol=2e-7)
    np.testing.assert_allclose(
        archive["hessian"].m_as("hartree / bohr**2"), fchk.hessian.magnitude, atol=6e-9
    )


def test_g16fchk_nonfinite_data_invalidates_only_the_affected_property():
    records = {
        "Number of Normal Modes": FCHKRecord("Number of Normal Modes", "I", 1),
        "Vib-E2": FCHKRecord("Vib-E2", "R", [-114.5, 1.2, -0.3, np.inf], 4),
        "Vib-Modes": FCHKRecord("Vib-Modes", "R", [np.nan] + [0.0] * 5, 6),
        "Cartesian Gradient": FCHKRecord("Cartesian Gradient", "R", [np.inf] * 6, 6),
        "Cartesian Force Constants": FCHKRecord(
            "Cartesian Force Constants", "R", [np.nan] * 21, 21
        ),
    }
    result = extract_fchk_vibrations(records, num_atoms=2)
    assert result is not None and result.num_imaginary == 1
    np.testing.assert_equal(result.reduced_masses.magnitude, [1.2])
    assert len(result.IR_intensities) == 0
    assert not result.vibration_modes
    assert extract_fchk_forces(records, num_atoms=2) is None
    assert extract_fchk_hessian(records, num_atoms=2) is None
    records["Vib-E2"] = FCHKRecord("Vib-E2", "R", [np.nan, 1.2, -0.3, 0.0], 4)
    assert extract_fchk_vibrations(records, num_atoms=2) is None


def test_fchk_adjacent_overflows_preserve_fixed_width_array_slots():
    text = (
        "Title\nSP RHF\n"
        f"{'Vib-E2':<43}R   N= 4\n"
        f"{1.0:16.8E}{'*' * 32}{2.0:16.8E}\n"
        f"{'Charge':<43}I   -1\n"
    )
    values = parse_fchk_records(text)["Vib-E2"].value
    np.testing.assert_equal(values, [1.0, np.nan, np.nan, 2.0])
    assert parse_fchk_records(text, wanted_labels={"Charge"})["Charge"].value == -1


@pytest.mark.parametrize("label", ["Coordinates of each shell", "Nuclear charges"])
def test_fchk_corrupt_center_data_cannot_be_replaced_on_export(label):
    path = FIXTURE_DIR.parent / "wavefunction" / "ion.fchk"
    lines = path.read_text().splitlines()
    i = next(i for i, line in enumerate(lines) if line.startswith(label))
    lines[i + 1] = "NaN " + lines[i + 1].split(maxsplit=1)[1]
    frame = G16FchkFileParserMemory().parse("\n".join(lines))[0]
    assert frame.atoms == [8, 1, 1] and frame.energies.total_energy is not None
    assert frame.molecular_orbitals is not None
    assert not frame.check_export("molden").ok
    assert not frame.check_export("wfn").ok


@pytest.mark.parametrize(
    ("fchk_name", "log_name", "atom_count"),
    [
        ("molecule.fchk", "test_nmr.log", 5),
        ("ethanol.fchk", "test_nmr_coupling.log", 9),
    ],
)
def test_g16fchk_nmr_shielding_matches_corresponding_log(
    fchk_name: str, log_name: str, atom_count: int
) -> None:
    fchk_frame = G16FchkFileParserDisk().parse(str(FIXTURE_DIR / fchk_name)).frames[0]
    log_frame = G16LogFileParserDisk().parse(str(LOG_FIXTURE_DIR / log_name)).frames[-1]

    assert fchk_frame.nmr is not None
    assert log_frame.nmr is not None
    assert fchk_frame.nmr.gauge == log_frame.nmr.gauge == "GIAO"
    assert len(fchk_frame.nmr.shielding_tensors) == atom_count
    assert len(log_frame.nmr.shielding_tensors) == atom_count
    for fchk_shielding, log_shielding in zip(
        fchk_frame.nmr.shielding_tensors,
        log_frame.nmr.shielding_tensors,
        strict=True,
    ):
        assert fchk_shielding.atom_index == log_shielding.atom_index
        assert fchk_shielding.atom_symbol == log_shielding.atom_symbol
        np.testing.assert_allclose(
            fchk_shielding.shielding_tensor.m_as("ppm"),
            log_shielding.shielding_tensor.m_as("ppm"),
            atol=6e-5,
        )
        assert fchk_shielding.isotropic is not None
        assert log_shielding.isotropic is not None
        assert fchk_shielding.isotropic.m_as("ppm") == pytest.approx(
            log_shielding.isotropic.m_as("ppm"), abs=6e-5
        )
        assert fchk_shielding.anisotropy is not None
        assert log_shielding.anisotropy is not None
        assert fchk_shielding.anisotropy.m_as("ppm") == pytest.approx(
            log_shielding.anisotropy.m_as("ppm"), abs=6e-5
        )
        assert fchk_shielding.principal_values is not None
        assert log_shielding.principal_values is not None
        np.testing.assert_allclose(
            fchk_shielding.principal_values.m_as("ppm"),
            log_shielding.principal_values.m_as("ppm"),
            atol=6e-5,
        )


def test_g16fchk_nmr_spin_spin_components_reconstruct_total_k() -> None:
    frame = G16FchkFileParserDisk().parse(str(FIXTURE_DIR / "ethanol.fchk")).frames[0]
    log_frame = (
        G16LogFileParserDisk().parse(str(LOG_FIXTURE_DIR / "test_nmr_coupling.log")).frames[-1]
    )

    assert frame.nmr is not None
    assert log_frame.nmr is not None
    assert frame.nmr.coupling_atom_indices == list(range(9))
    assert frame.nmr.spin_spin_coupling_k is not None
    assert log_frame.nmr.spin_spin_coupling_k is not None
    assert set(frame.nmr.spin_spin_coupling_k_components) == {"FC", "SD", "PSO", "DSO"}
    assert set(log_frame.nmr.spin_spin_coupling_k_components) == {"FC", "SD", "PSO", "DSO"}
    for component_name in ("FC", "SD", "PSO", "DSO"):
        np.testing.assert_allclose(
            frame.nmr.spin_spin_coupling_k_components[component_name].m_as("Hz"),
            log_frame.nmr.spin_spin_coupling_k_components[component_name].m_as("Hz"),
            atol=5e-5,
        )
    np.testing.assert_allclose(
        sum(
            component.m_as("Hz") for component in frame.nmr.spin_spin_coupling_k_components.values()
        ),
        frame.nmr.spin_spin_coupling_k.m_as("Hz"),
    )
    np.testing.assert_allclose(
        frame.nmr.spin_spin_coupling_k.m_as("Hz"),
        log_frame.nmr.spin_spin_coupling_k.m_as("Hz"),
        atol=5e-5,
    )
    assert frame.nmr.spin_spin_coupling_j is None
    assert frame.nmr.spin_spin_coupling_j_components == {}


def test_g16fchk_only_extract_structure_skips_property_arrays() -> None:
    parsed = G16FchkFileParserDisk(only_extract_structure=True).parse(
        str(FIXTURE_DIR / "dsgdb9nsd_000007-6.fchk")
    )
    frame = parsed.frames[0]

    assert frame.atoms == [6, 6, 1, 1, 1, 1, 1]
    assert frame.coords.shape == (7, 3)
    assert frame.energies is None
    assert frame.molecular_orbitals is None
    assert frame.vibrations is None


def test_g16fchk_autoparser_preserves_single_source_span(monkeypatch) -> None:
    fixture_path = FIXTURE_DIR / "dsgdb9nsd_000001-3.fchk"
    source = fixture_path.read_bytes().decode("utf-8")
    assert len(source) > G16FchkFileParserDisk.probe_bytes
    read_bytes = Path.read_bytes
    reads = []

    def track_read(path):
        if path == fixture_path:
            reads.append(path)
        return read_bytes(path)

    monkeypatch.setattr(Path, "read_bytes", track_read)
    batch = AutoParser(str(fixture_path), capture_source_evidence=True)
    parsed = cast(G16FchkFileDisk, batch[0])

    assert reads == [fixture_path]
    assert parsed.detected_format_id == "g16fchk"
    assert parsed.source_format == "g16fchk"
    assert parsed.source_segments[0].source_span.start_char == 0
    assert parsed.source_segments[0].source_span.end_char == len(source)
    assert parsed.frames[0].source_span == parsed.source_segments[0].source_span


def test_g16fchk_record_decoder_handles_fixed_width_character_arrays() -> None:
    source = (FIXTURE_DIR / "H_anion.fchk").read_text(encoding="utf-8")
    header = parse_fchk_header(source)
    records = parse_fchk_records(source, wanted_labels={"Full Title", "Route", "Gaussian Version"})

    assert header.job_type == "Freq"
    assert header.method == "RMP2-FC"
    assert header.basis_set == "def2SVP"
    assert records["Full Title"].value == "Title: H_anion"
    assert "scrf(SMD,solvent=ethanol)" in str(records["Route"].value)
    assert records["Gaussian Version"].value == "ES64L-G16RevC.01"


def test_g16fchk_probe_does_not_claim_gaussian_log() -> None:
    log_path = Path(__file__).resolve().parent / "test_files" / "g16log" / "H2O.log"

    assert G16FchkFileParserDisk.probe_file_format(log_path) is False
    with pytest.raises(FormatMismatchError):
        G16FchkFileParserMemory().parse(log_path.read_text(encoding="utf-8"))


@pytest.mark.parametrize("end", ["\r", "\r\n", "\n"])
def test_fchk_header_accepts_original_line_endings(end):
    text = (FIXTURE_DIR / "H_anion.fchk").read_text(encoding="utf-8")
    original = text.replace("\n", end)
    assert parse_fchk_header(original) == parse_fchk_header(text)
    ensure_fchk_content(original)
    with pytest.raises(FormatMismatchError, match="missing header"):
        parse_fchk_header(f"title{end}SP RHF{end}")


@pytest.mark.parametrize("structure_only", [False, True])
def test_fchk_reuses_records_for_metadata_and_the_frame(monkeypatch, structure_only):
    from molop.io.logic.gaussian.fchk.output.parsers import _fchk_extractors

    original = _fchk_extractors.parse_fchk_records
    calls = []

    def track_scan(source, *, wanted_labels, **options):
        calls.append(wanted_labels)
        return original(source, wanted_labels=wanted_labels, **options)

    monkeypatch.setattr(_fchk_extractors, "parse_fchk_records", track_scan)
    source = (FIXTURE_DIR / "H_anion.fchk").read_text(encoding="utf-8")
    parsed = G16FchkFileParserMemory(
        only_extract_structure=structure_only, capture_source_evidence=True
    ).parse(source)
    assert len(calls) == 1
    assert {"Atomic numbers", "Charge", "Route"}.issubset(calls[0])
    assert ("Cartesian Force Constants" in calls[0]) is not structure_only
    assert parsed.charge == parsed[0].charge == -1
    assert "_source_records" not in vars(parsed)
    assert "_source_records" not in vars(parsed[0])


def _fchk_array(label: str, kind: str, values: list[int]) -> str:
    rows = ["".join(f"{v:12}" for v in values[i : i + 6]) for i in range(0, len(values), 6)]
    return f"{label:<43}{kind}   N= {len(values)}\n" + "\n".join(rows) + "\n"


def test_large_fchk_is_identified_even_when_coordinates_follow_probe_window(tmp_path):
    n = 1800
    source = (
        "Large structure\nSP RHF STO-3G\n"
        f"{'Number of atoms':<43}I   {n}\n"
        + _fchk_array("Atomic numbers", "I", [1] * n)
        + _fchk_array("Current cartesian coordinates", "R", list(range(n * 3)))
    )
    assert source.index("Current cartesian coordinates") > G16FchkFileParserDisk.probe_bytes
    path = tmp_path / "large.fchk"
    path.write_text(source)
    assert G16FchkFileParserDisk.probe_file_format(path)
    parsed = G16FchkFileParserDisk(only_extract_structure=True).parse(path)
    assert parsed[0].atoms == [1] * n
    assert parsed[0].coords.shape == (n, 3)
    with pytest.raises(FormatMismatchError, match="atom count"):
        G16FchkFileParserMemory().parse(source.replace(f"I   {n}\n", "I   1\n", 1))
    path.write_text(source[: source.index("Current cartesian coordinates")])
    with pytest.raises(FormatMismatchError, match="missing required structure records"):
        G16FchkFileParserDisk(only_extract_structure=True).parse(path)


@pytest.mark.parametrize(("count", "message"), [(-1, "Invalid"), (1, "Too many"), (3, "Truncated")])
def test_fchk_rejects_inconsistent_array_counts_even_for_skipped_arrays(count, message):
    source = f"title\nSP RHF STO-3G\n{'Other':<43}R   N= {count}\n 1.0 2.0\n"
    with pytest.raises(FormatMismatchError, match=message):
        parse_fchk_records(source, wanted_labels={"Route"})


@pytest.mark.parametrize("structure_only", [True, False])
@pytest.mark.parametrize(
    "kind,number,coordinate",
    [
        ("I", 1, "NaN"),
        ("I", 1, "-1D+400"),
        ("I", 119, "0.0"),
        ("I", -1, "0.0"),
        ("R", 1.9, "0.0"),
    ],
)
def test_fchk_rejects_invalid_geometry_before_creating_a_frame(
    structure_only, kind, number, coordinate
):
    source = (
        "Geometry\nSP RHF STO-3G\n"
        f"{'Number of atoms':<43}I   1\n"
        + _fchk_array("Atomic numbers", kind, [number])
        + f"{'Current cartesian coordinates':<43}R   N= 3\n 0.0 0.0 {coordinate}\n"
    )
    with pytest.raises(FormatMismatchError, match="FCHK"):
        G16FchkFileParserMemory(only_extract_structure=structure_only).parse(source)


def _minimal_checkpoint():
    return (
        "Hydrogen\nSP RHF STO-3G\n"
        f"{'Number of atoms':<43}I   2\n"
        + _fchk_array("Atomic numbers", "I", [1, 1])
        + _fchk_array("Current cartesian coordinates", "R", [0, 0, 0, 0, 0, 1])
    )


@pytest.mark.parametrize(
    "path",
    [
        FIXTURE_DIR / "dsgdb9nsd_000007-6.fchk",
        FIXTURE_DIR.parent / "psi4/oh_cp_uks.fchk",
        FIXTURE_DIR.parent / "qchem/water_hf_solvent_pcm_cpcm.fchk",
    ],
)
def test_checkpoint_matrix_buffers_preserve_values_and_public_lists(monkeypatch, path):
    from molop.io.logic.gaussian.fchk.output.parsers import _fchk_records, _fchk_wavefunction

    text = path.read_text(encoding="utf-8")
    # Exercise the same multi-chunk path even for small Psi4 and Q-Chem fixtures.
    monkeypatch.setattr(_fchk_records, "_CHUNK_SIZE", 128)
    labels = _fchk_wavefunction.MATRIX_LABELS
    reference = parse_fchk_records(text, wanted_labels=labels)
    records = parse_fchk_frame_records(text)
    assert "Alpha MO coefficients" in reference
    for label, record in reference.items():
        assert isinstance(record.value, list)
        actual = _fchk_wavefunction._array(records, label)
        np.testing.assert_array_equal(actual, record.value)
        assert np.shares_memory(actual, np.asarray(records[label].value))
    atoms, _ = extract_fchk_structure(records)
    wavefunction = _fchk_wavefunction.extract_fchk_wavefunction(records, atoms)
    assert wavefunction is not None
    alpha = np.asarray(records["Alpha MO coefficients"].value)
    if "Beta MO coefficients" in records:
        beta = np.asarray(records["Beta MO coefficients"].value)
        np.testing.assert_array_equal(
            wavefunction.coefficients.ravel(), np.concatenate([alpha, beta])
        )
    else:
        assert np.shares_memory(wavefunction.coefficients, alpha)
    assert not labels.intersection(parse_fchk_frame_records(text, only_extract_structure=True))


def test_checkpoint_matrix_chunks_preserve_overflow_and_validate_declared_size(monkeypatch):
    from molop.io.logic.gaussian.fchk.output.parsers import _fchk_records, _fchk_wavefunction

    monkeypatch.setattr(_fchk_records, "_CHUNK_SIZE", 6)
    label = "Alpha MO coefficients"
    text = _minimal_checkpoint() + f"{label:<43}R N= 5\n 1.0D+01 -2d-1\n 0****************1\n"
    records = parse_fchk_frame_records(text)
    np.testing.assert_equal(np.asarray(records[label].value), [10.0, -0.2, 0.0, np.nan, 1.0])
    assert _fchk_wavefunction._array(records, label).size == 0
    for token in ("1_0", "１.0", "1D+", "2.0invalid"):
        with pytest.raises(FormatMismatchError, match="Invalid FCHK numeric array"):
            parse_fchk_frame_records(text.replace("1.0D+01", token))
    for count, message in [(4, "Too many"), (10**40, "Truncated")]:
        with pytest.raises(FormatMismatchError, match=message):
            parse_fchk_frame_records(text.replace("N= 5", f"N= {count}"))


@pytest.mark.parametrize("structure_only", [True, False])
@pytest.mark.parametrize(
    "label,entry",
    [
        ("Charge", "R 1.9"),
        ("Charge", "L T"),
        ("Charge", "I N= 1\n 1"),
        ("Multiplicity", "R 1.0"),
        ("Multiplicity", "I 0"),
        ("Multiplicity", "I -1"),
    ],
)
def test_fchk_invalid_charge_or_multiplicity_is_not_silently_replaced(structure_only, label, entry):
    text = _minimal_checkpoint() + f"{label:<43}{entry}\n"
    with pytest.raises(FormatMismatchError, match=label):
        G16FchkFileParserMemory(only_extract_structure=structure_only).parse(text)


@pytest.mark.parametrize("structure_only", [True, False])
def test_fchk_rejects_concatenated_geometry_instead_of_mixing_two_jobs(structure_only):
    source = (FIXTURE_DIR / "ethanol.fchk").read_text() + (FIXTURE_DIR / "H_anion.fchk").read_text()
    with pytest.raises(FormatMismatchError, match="Duplicate.*Number of atoms"):
        G16FchkFileParserMemory(only_extract_structure=structure_only).parse(source)


@pytest.mark.parametrize(
    "kind,data,count",
    [("R", " 1.0 2.0", 5), ("C", "short".ljust(12), 2), ("C", "0123456789ABextra", 1)],
)
@pytest.mark.parametrize("labels", [None, {"Charge"}])
def test_fchk_array_must_end_before_next_record_even_when_unrequested(kind, data, count, labels):
    text = (
        _minimal_checkpoint()
        + f"{'Other':<43}{kind}   N= {count}\n{data}\n"
        + f"{'Charge':<43}I  -1\n"
    )
    with pytest.raises(FormatMismatchError, match="Other"):
        parse_fchk_records(text, wanted_labels=labels)


@pytest.mark.parametrize("overflow", ["NaN", "-1D999", "********"])
def test_fchk_nonfinite_optional_properties_cannot_hide_valid_siblings(overflow):
    source = _minimal_checkpoint()
    for name, value in [
        ("Total Energy", overflow),
        ("SCF Energy", "-1.0"),
        ("S**2", overflow),
        ("Thermal Energy", overflow),
        ("Thermal Enthalpy", "-0.9"),
        ("Temperature", overflow),
    ]:
        source += f"{name:<43}R  {value}\n"
    for name, values in [
        ("Real atomic weights", f"1 {overflow}"),
        ("Mulliken Charges", f"{overflow} 0.2"),
        ("NPA Charges", "0 0"),
        ("Dipole Moment", f"0 0 {overflow}"),
        ("Polarizability", "1 0 1 0 0 1"),
        ("Quadrupole Moment", f"0 0 0 0 0 {overflow}"),
    ]:
        source += f"{name:<43}R   N= {len(values.split())}\n {values}\n"
    frame = G16FchkFileParserMemory().parse(source)[0]
    assert frame.status.scf_converged is None
    assert frame.energies.electronic_energy is None
    assert frame.energies.reference_energy.m_as("hartree") == -1
    assert frame.atomic_masses is None and frame.atomic_masses_source is None
    assert frame.total_spin is None
    assert frame.thermal_informations.temperature is None
    assert frame.thermal_informations.U_T is None and frame.thermal_informations.TCH is None
    assert frame.thermal_informations.H_T.m_as("hartree/particle") == pytest.approx(-0.9)
    assert frame.charge_spin_populations.population_names == ["npa_charges"]
    assert frame.polarizability.dipole is None and frame.polarizability.traceless_quadrupole is None
    np.testing.assert_allclose(
        frame.polarizability.polarizability_tensor.m_as("bohr**3"), [1, 0, 1, 0, 0, 1]
    )


@pytest.mark.parametrize("shielding", ["missing", "damaged", "valid"])
@pytest.mark.parametrize("valid_coupling", [True, False])
def test_fchk_shielding_and_coupling_are_independent(shielding, valid_coupling):
    source = _minimal_checkpoint()
    if shielding != "missing":
        first = "NaN" if shielding == "damaged" else "0"
        source += f"{'NMR shielding':<43}R   N= 18\n {first}" + " 0" * 17 + "\n"
    final = "1" if valid_coupling else "1d999"
    source += f"{'Isotropic Spin-Spin Couplings':<43}R   N= 12\n" + " 1" * 11 + f" {final}\n"
    nmr = G16FchkFileParserMemory().parse(source)[0].nmr
    if not valid_coupling and shielding == "missing":
        assert nmr is None
        return
    assert nmr is not None
    assert [t.atom_index for t in nmr.shielding_tensors] == {
        "valid": [0, 1],
        "damaged": [1],
        "missing": [],
    }[shielding]
    if valid_coupling:
        assert nmr.coupling_atom_indices == [0, 1]
        np.testing.assert_allclose(nmr.spin_spin_coupling_k.m_as("Hz"), np.full((2, 2), 4))
    else:
        assert nmr.spin_spin_coupling_k is None and not nmr.spin_spin_coupling_k_components


@pytest.mark.parametrize("tail", ["IRC=(CalcFC)", "Charge", "I am plain text", "RHF Mixed"])
def test_fchk_character_array_can_contain_a_type_letter_in_column_44(tail):
    value = "x" * 40 + "   " + tail
    text = (
        _minimal_checkpoint() + f"{'Route':<43}C   N= 5\n{value:<60}\n" + f"{'Charge':<43}I   -1\n"
    )
    result = parse_fchk_records(text)
    assert result["Route"].value == value
    assert result["Charge"].value == -1


def test_fchk_logical_arrays_do_not_consume_a_following_numeric_record():
    source = _minimal_checkpoint() + f"{'Flags':<43}L  N= 6\n TFFT\n TF\n" + f"{'Charge':<43}I -1\n"
    assert parse_fchk_records(source)["Flags"].value == [True, False, False, True, True, False]
    assert parse_fchk_records(source, wanted_labels={"Charge"})["Charge"].value == -1


def test_fchk_logical_words_accept_whole_flags():
    source = (
        _minimal_checkpoint()
        + f"{'Enabled':<43}L  .True.\n"
        + f"{'Flags':<43}L  N= 4\n 0 1 TRUE .false.\n"
    )
    records = parse_fchk_records(source)
    assert records["Enabled"].value is True
    assert records["Flags"].value == [False, True, True, False]


@pytest.mark.parametrize("array", [True, False])
@pytest.mark.parametrize(
    ("kind", "token"), [("I", "1_2"), ("R", "1_2.5"), ("L", "trash"), ("L", "?")]
)
def test_fchk_malformed_values_are_not_coerced(kind, token, array):
    value = f"N= 1\n {token}" if array else token
    with pytest.raises(FormatMismatchError, match="Invalid FCHK.*Other"):
        parse_fchk_records(_minimal_checkpoint() + f"{'Other':<43}{kind}   {value}\n")


def test_fchk_count_must_use_fortran_integer_syntax():
    with pytest.raises(FormatMismatchError, match="array count"):
        parse_fchk_records(_minimal_checkpoint() + f"{'Other':<43}I   N= 0_1\n 0\n")


@pytest.mark.parametrize("newline", ["\r", "\n", "\r\n"])
def test_fchk_record_boundaries_cross_numeric_chunks(monkeypatch, newline):
    from molop.io.logic.gaussian.fchk.output.parsers import _fchk_records

    # End a chunk in the middle of an exponent. The next header has no final newline.
    monkeypatch.setattr(_fchk_records, "_CHUNK_SIZE", 6)
    source = newline.join(
        [
            "Snapshot",
            "SP RHF STO-3G",
            f"{'Values':<43}R   N= 5",
            " 1.0D+01 -2d-1",
            " *****",
            " 0 1",
            f"{'Empty':<43}I   N= 0",
            f"{'Charge':<43}I   -1",
        ]
    )
    records = parse_fchk_records(source)
    np.testing.assert_equal(records["Values"].value, [10.0, -0.2, np.nan, 0.0, 1.0])
    assert records["Empty"].value == []
    assert records["Charge"].value == -1
    assert parse_fchk_records(source, wanted_labels={"Charge"}) == {"Charge": records["Charge"]}
    for count, message in [(4, "Too many"), (6, "Truncated")]:
        with pytest.raises(FormatMismatchError, match=message):
            parse_fchk_records(source.replace("N= 5", f"N= {count}"), wanted_labels={"Charge"})
