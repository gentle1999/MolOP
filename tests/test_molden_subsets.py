"""Molden geometry and frequency files without fabricated orbital records."""

from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, PeriodicCell, PeriodicStructure
from molop.io.codec_exceptions import MissingExportData
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"
WF = DATA / "wavefunction"
HESSIAN = DATA / "orca/H2O_hess_orca.hess"
GAUSSIAN = DATA / "g16log/H2O.log"
MODES = """[Molden Format]
[FREQ]
-17
3500
[FR-COORD]
H 0 0 0
H 0 0 1.4
[FR-NORM-COORD]
vibration 7
0 0 0.1
0 0 -0.1
vibration 9
0 0 0.125
0 0 -0.125
"""


def _assert_geometry(original, restored):
    assert restored.atoms == original.atoms
    assert (restored.charge, restored.multiplicity) == (original.charge, original.multiplicity)
    np.testing.assert_allclose(
        restored.coords.m_as("angstrom"), original.coords.m_as("angstrom"), atol=1e-14, rtol=0
    )
    assert restored.wavefunction is None and restored.molecular_orbitals is None


def _assert_modes(original, restored):
    assert restored.normalization == original.normalization
    assert restored.mass_weighting == original.mass_weighting
    assert restored.source_mode_indices == original.source_mode_indices
    for name in ("frequencies", "IR_intensities", "raman_activities"):
        expected = getattr(original, name)
        np.testing.assert_allclose(getattr(restored, name).m_as(expected.units), expected.m)
    for left, right in zip(original.vibration_modes, restored.vibration_modes, strict=True):
        np.testing.assert_allclose(left.m_as("bohr"), right.m_as("bohr"), rtol=1e-14, atol=0)


def test_molden_coordinates_are_explicit_and_keep_the_charge_and_spin(tmp_path):
    source = AutoFileParser(WF / "ion.fchk", only_extract_structure=True)
    assert (source[0].charge, source[0].multiplicity) == (1, 2)
    for obj in (source, source[0]):
        assert "structure_only=True" in obj.check_export("molden").failure.hint
        assert "structure_only" not in obj.check_export("wfn").failure.hint
        path = tmp_path / "structure.molden"
        text = obj.format_transform(
            "molden", structure_only=True, file_path=path, write_to_disk=True
        )
        assert "geometry only (no orbitals)" in text and "[Atoms] Angs" in text
        assert "[GTO]" not in text and "[MO]" not in text
        for copy in (AutoMemoryParser(text), AutoFileParser(path, only_extract_structure=True)):
            _assert_geometry(source[0], copy[0])
            assert not copy.check_export("molden").ok


def test_molden_geometry_selection_and_split_trajectory_keep_each_state():
    source = AutoMemoryParser(
        "1\ncharge -1 multiplicity 1\nH 0 0 0\n1\ncharge 0 multiplicity 2\nH 1.2345678901234 0 0\n"
    )
    text = source.format_transform("molden", frame=[1, 0], structure_only=True)
    assert text.count("[Molden Format]") == text.count("[GEOMETRIES] XYZ") == 1
    assert "[Atoms]" not in text and "[MO]" not in text
    restored = AutoMemoryParser(text.replace("\n", "\r\n"))
    assert len(restored) == 2
    _assert_geometry(source[1], restored[0])
    _assert_geometry(source[0], restored[1])
    _assert_geometry(source[0], AutoMemoryParser(text, only_last_frame=True)[0])
    split = restored.format_transform(
        "molden", frame="all", structure_only=True, embed_in_one_file=False
    )
    for frame, block in zip(restored, split, strict=True):
        assert "[Atoms] Angs" in block
        _assert_geometry(frame, AutoMemoryParser(block)[0])


@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_molden_periodic_structure_omits_unknown_state_in_atoms_and_xyz(tmp_path):
    structure = PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([3, 4, 5]), pbc=(True, True, False)),
        atoms=["H", "H"],
        coords=[[0, 0, 0], [0, 0.74, 0]],
    )
    path = tmp_path / "periodic.molden"
    check = structure.check_export("molden", structure_only=True)
    report = structure.format_transform(
        "molden", structure_only=True, file_path=path, write_to_disk=True, return_report=True
    )
    assert check.ok and report.ok and check.warnings == report.warnings
    assert {"cell", "pbc"} <= {
        field for w in report.warnings if w.code == "information_loss" for field in w.fields
    }
    assert "q=" not in report.value and "mult=" not in report.value
    single = AutoFileParser(path, total_charge=1, total_multiplicity=2)[0]
    assert (single.charge, single.multiplicity) == (1, 2)
    assert single.atoms == list(structure.atoms)
    np.testing.assert_allclose(single.coords.m, structure.coords.m)

    source = AutoMemoryParser("2\ncharge -1 multiplicity 2\nH 0 0 0\nH 1 0 0\n")
    source.frames.append(structure)
    text = source.format_transform("molden", frame="all", structure_only=True)
    assert "[GEOMETRIES] XYZ" in text
    assert text.count("charge") == text.count("multiplicity") == 1
    assert "charge -1 multiplicity 2" in text
    restored = AutoMemoryParser(text)
    _assert_geometry(source[0], restored[0])
    assert restored[1].atoms == list(structure.atoms)
    np.testing.assert_allclose(restored[1].coords.m, structure.coords.m)
    assert (restored[1].charge, restored[1].multiplicity) == (0, 1)  # Reader defaults


@pytest.mark.parametrize("path", [GAUSSIAN, HESSIAN])
def test_molden_complete_normal_modes_do_not_require_an_orbital_basis(path, tmp_path):
    source = AutoFileParser(path)
    frame = source[-1]
    assert frame.wavefunction is None and len(frame.vibrations) == 3
    for obj in (source, frame):
        path = tmp_path / "modes.molden"
        result = obj.format_transform(
            "molden", file_path=path, write_to_disk=True, return_report=True
        )
        assert result.ok
        assert obj.check_export("molden").warnings == result.warnings
        warnings = {w.code: w.fields for w in result.warnings}
        assert warnings["vibrations_only"] == ("wavefunction",)
        assert "vibrations" not in warnings["information_loss"]
        assert "hessian" in warnings["information_loss"]
        if frame.molecular_orbitals is not None:
            assert "molecular_orbitals" in warnings["information_loss"]
            assert "vibrations.reduced_masses" in warnings["information_loss"]
        assert "vibrations only (no orbitals)" in result.value and "[INT]" in result.value
        assert "[GTO]" not in result.value and "[MO]" not in result.value
        for copy in (AutoMemoryParser(result.value), AutoFileParser(path)):
            _assert_geometry(frame, copy[0])
            _assert_modes(frame.vibrations, copy[0].vibrations)
        assert not obj.check_export("wfn").ok
        assert not obj.check_export("molden", occupied_only=True).ok
        assert "[FREQ]" not in obj.format_transform("molden", structure_only=True)


@pytest.mark.parametrize("intensities", ["", "[INT]\n3\n4\n", "[INT]\n3 5\n4 6\n"])
def test_molden_vibration_roundtrip_preserves_sign_labels_state_and_optional_intensities(
    intensities,
):
    frame = AutoMemoryParser(MODES + intensities, total_charge=1, total_multiplicity=2)[0]
    text = frame.format_transform("molden")
    assert ("[INT]" in text) == bool(intensities)
    copy = AutoMemoryParser(text)[0]
    _assert_geometry(frame, copy)
    _assert_modes(frame.vibrations, copy.vibrations)
    assert copy.vibrations.num_imaginary == 1
    assert copy.vibrations.source_mode_indices == [7, 9]
    assert copy.coords.m_as("bohr")[1, 2] == pytest.approx(1.4)
    assert copy.vibrations.vibration_modes[0].m_as("bohr")[0, 2] == pytest.approx(0.1)
    geometry = AutoMemoryParser(text, only_extract_structure=True)[0]
    _assert_geometry(frame, geometry)
    assert geometry.vibrations is None


def test_molden_frequency_file_without_reported_mode_numbers():
    frame = AutoMemoryParser(MODES)[0]
    frame.vibrations.source_mode_indices = [None, None]
    text = frame.format_transform("molden")
    assert "vibration 1\n" in text and "vibration 2\n" in text
    _assert_modes(frame.vibrations, AutoMemoryParser(text)[0].vibrations)
    with pytest.raises(ValueError, match="FR-NORM-COORD"):
        AutoMemoryParser(text.partition("[FR-NORM-COORD]")[0], parser_detection="molden")
    with pytest.raises(ValueError, match="vibration numbers"):
        AutoMemoryParser(text.replace("vibration 2", "vibration 1"), parser_detection="molden")


def test_molden_modes_use_their_own_cartesian_frame():
    frame = AutoFileParser(GAUSSIAN)[-1]
    frame.vibrations.orientation = "standard"
    frame.standard_coords = None
    assert frame.check_export("molden").missing == ("standard_coords",)
    frame.standard_coords = frame.coords + 3.5 * atom_ureg.bohr
    copy = AutoMemoryParser(frame.format_transform("molden"))[0]
    np.testing.assert_allclose(copy.coords.m_as("bohr"), frame.standard_coords.m_as("bohr"))
    _assert_modes(frame.vibrations, copy.vibrations)
    frame.vibrations.orientation = "unknown"
    with pytest.raises(ValueError, match="Ambiguous orientation"):
        frame.format_transform("molden")
    frame.vibrations.orientation = "input"
    _assert_geometry(frame, AutoMemoryParser(frame.format_transform("molden"))[0])


@pytest.mark.parametrize("name", ["gfprint.log", "subset.log"])
def test_molden_normal_modes_cannot_hide_incomplete_orbitals(name):
    frame = AutoFileParser(WF / name)[-1]
    frame.vibrations = AutoFileParser(HESSIAN)[0].vibrations
    assert frame.wavefunction is not None
    with pytest.raises(MissingExportData, match="Gaussian basis and MO coefficients"):
        frame.format_transform("molden")


def test_molden_orbitals_take_priority_and_require_occupations_even_with_vibrations():
    frame = AutoFileParser(WF / "water.molden")[0]
    frame.vibrations = AutoFileParser(HESSIAN)[0].vibrations
    geometry = frame.check_export("molden", structure_only=True)
    warnings = {w.code: w.fields for w in geometry.warnings}
    assert "structure_only" in warnings
    assert {"wavefunction", "vibrations", "molecular_orbitals"} <= set(warnings["information_loss"])
    text = frame.format_transform("molden")
    assert "[MO]" in text and "[FREQ]" not in text
    np.testing.assert_array_equal(
        AutoMemoryParser(text)[0].wavefunction.coefficients, frame.wavefunction.coefficients
    )
    frame.wavefunction.occupations = None
    assert frame.check_export("molden").missing == ("wavefunction.occupations",)
    frame.wavefunction = None
    assert frame.molecular_orbitals.coefficients
    assert not frame.check_export("molden").ok
    assert frame.check_export("molden", structure_only=True).ok


@pytest.mark.parametrize(
    "bad", ["atom_count", "complex", "masked", "ir_shape", "weighting", "nan", "duplicate"]
)
def test_molden_revalidates_edited_mode_tables_before_writing(tmp_path, bad):
    frame = AutoFileParser(HESSIAN)[0]
    vib = frame.vibrations
    if bad == "atom_count":
        vib.vibration_modes = [row[:1] for row in vib.vibration_modes]
    elif bad == "complex":
        vib.vibration_modes[0] = vib.vibration_modes[0] * (1 + 1j)
    elif bad == "masked":
        masked = np.ma.array(vib.vibration_modes[0].m, mask=np.eye(3, dtype=bool))
        vib.vibration_modes[0] = atom_ureg.Quantity(masked, "angstrom")
    elif bad == "ir_shape":
        vib.IR_intensities = vib.IR_intensities.reshape(3, 1)
    elif bad == "weighting":
        vib.mass_weighting = "mass_weighted"
    elif bad == "nan":
        vib.frequencies.m[0] = np.nan
    else:
        vib.source_mode_indices[1] = vib.source_mode_indices[0]
    path = tmp_path / "prior.molden"
    path.write_bytes(b"prior")
    assert not frame.check_export("molden").ok
    with pytest.raises(ValueError):
        frame.format_transform("molden", file_path=path, write_to_disk=True)
    assert path.read_bytes() == b"prior"


def test_molden_raman_export_requires_ir_values_and_frequency_only_input_needs_modes():
    frame = AutoMemoryParser(MODES + "[INT]\n1 2\n3 4\n")[0]
    frame.vibrations.IR_intensities = np.array([]) * atom_ureg.Unit("km/mol")
    assert frame.check_export("molden").missing == ("vibrations.IR_intensities",)
    frame = AutoMemoryParser(MODES.partition("[FR-NORM-COORD]")[0])[0]
    missing = frame.check_export("molden")
    assert missing.missing == ("vibrations.vibration_modes",)
    assert "structure_only=True" in missing.failure.hint
    assert "wavefunction.basis" in frame.check_export("molden", occupied_only=True).missing
    assert frame.check_export("molden", structure_only=True).ok


def test_molden_gxtb_paired_sidecars_restore_the_complete_modes():
    path = DATA / "xtbaux/standalone/stdout.out"
    raw = AutoFileParser(path)[-1]
    assert len(raw.vibrations.frequencies) == 3 and not raw.vibrations.vibration_modes
    assert not raw.atoms and "wavefunction.basis" in raw.check_export("molden").missing
    paired = AutoFileParser(path, sidecars=True)[-1]
    assert len(paired.vibrations.vibration_modes) == len(paired.atoms) == 3
    report = paired.format_transform("molden", return_report=True)
    assert report.ok and "vibrations_only" in {w.code for w in report.warnings}
    restored = AutoMemoryParser(report.value)[0]
    _assert_geometry(paired, restored)
    _assert_modes(paired.vibrations, restored.vibrations)


def test_molden_structure_only_requires_valid_coordinates_and_excludes_occupied_only():
    frame = AutoFileParser(DATA / "xtbaux/standalone/stdout.out")[0]
    assert frame.check_export("molden", structure_only=True).missing == ("atoms", "coords")
    frame = AutoFileParser(WF / "water.molden")[0]
    assert not frame.check_export("molden", structure_only=True, occupied_only=True).ok
    assert not frame.check_export("molden", structure_only="false").ok
    points = np.array(frame.coords.m)
    points[0, 0] = np.inf
    broken = frame.model_copy(update={"coords": points * atom_ureg.angstrom})
    assert not broken.check_export("molden", structure_only=True).ok
