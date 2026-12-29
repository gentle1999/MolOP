"""Public wavefunction export paths, fixed fields and failure behavior."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from _helpers_export import Frame as _Frame
from click.testing import CliRunner

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.cli.app import app
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_registry import get_writer_option_specs, write_frame, writer_requires_graph
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files" / "wavefunction"


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_orbital_writers_use_available_fields_without_a_source_format(target):
    source = AutoFileParser(DATA / "ion.fchk")[0]
    payload = SimpleNamespace(
        atoms=source.atoms, coords=source.coords, wavefunction=source.wavefunction
    )
    text = write_frame(target, payload)
    assert " q=" not in text and " mult=" not in text
    frame = _Frame(**vars(payload))
    check = frame.check_export(target)
    result = frame.format_transform(target, return_report=True)
    assert check.ok and result.ok and result.warnings == check.warnings and result.value == text
    if target == "wfn":
        assert "no-total" in text
        assert any("energies.total_energy" in w.fields for w in result.warnings)
    copy = AutoMemoryParser(text)[0]
    assert copy.energies is None and copy.atoms == source.atoms
    np.testing.assert_allclose(copy.coords.m, source.coords.m, atol=1e-8)
    np.testing.assert_allclose(copy.wavefunction.occupations, source.wavefunction.occupations)
    assert copy.wavefunction.spins == source.wavefunction.spins
    frame.charge, frame.multiplicity = source.charge, source.multiplicity
    frame.energies = source.energies
    assert frame.format_transform(target) == source.format_transform(target)


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_minimal_orbital_attributes_are_revalidated_without_inventing_energies(target):
    source = AutoFileParser(DATA / "water.molden")[0]
    original = source.wavefunction
    wf = SimpleNamespace(
        basis=original.basis,
        coefficients=original.coefficients,
        occupations=original.occupations,
        nuclear_charges=original.nuclear_charges,
        symmetries=None,
    )
    frame = _Frame(
        atoms=source.atoms, coords=source.coords.m_as("angstrom").tolist(), wavefunction=wf
    )
    text = write_frame(target, frame, occupied_only=True)
    assert "no-mo-energy" in text and "no-spin" in text
    copy = AutoMemoryParser(text)[0]
    assert copy.energies is None and copy.wavefunction.energies is None
    assert copy.wavefunction.spin_assignment == "unknown"
    np.testing.assert_array_equal(copy.wavefunction.occupations, wf.occupations[wf.occupations > 0])
    check = frame.check_export(target, occupied_only=True)
    assert check.ok and any("wavefunction.energies" in w.fields for w in check.warnings)
    wf.basis.functions[0].primitive_count = 0
    with pytest.raises(ValueError, match="primitive_count"):
        write_frame(target, frame)
    del wf.nuclear_charges
    assert frame.check_export(target).missing == ("wavefunction.nuclear_charges",)


def test_molden_orbitals_do_not_require_access_to_total_energy():
    class OrbitalFrame(SimpleNamespace):
        @property
        def energies(self):
            raise AssertionError("Molden has no total energy record")

    source = AutoFileParser(DATA / "water.molden")[0]
    frame = OrbitalFrame(atoms=source.atoms, coords=source.coords, wavefunction=source.wavefunction)
    assert "[MO]" in write_frame("molden", frame)


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_duck_typed_wavefunction_still_requires_matching_axes_and_occupations(target):
    source = AutoFileParser(DATA / "water.molden")[0]
    wf = source.wavefunction
    frame = _Frame(atom_symbols=source.atom_symbols, coords=source.coords, wavefunction=wf)
    wf.orientation = "standard"
    assert frame.check_export(target).missing == ("standard_coords",)
    frame.standard_coords = source.coords[:0]
    assert frame.check_export(target).missing == ("standard_coords",)
    frame.standard_coords = source.coords
    assert frame.check_export(target).ok
    wf.coefficients[0, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        write_frame(target, frame)
    wf.occupations = None
    assert frame.check_export(target).missing == ("wavefunction.occupations",)
    with pytest.raises(MissingExportData, match="occupations"):
        write_frame(target, frame)


@pytest.mark.parametrize(
    ("path", "field", "target", "options"),
    [
        ("orca/H2O_hess_orca.hess", "vibrations", "molden", {}),
        ("pyscf/water_cube.cube", "grid", "cube", {}),
        ("wavefunction/water.molden", None, "molden", {"structure_only": True}),
    ],
)
def test_wavefunction_geometry_modes_and_grid_only_need_their_own_fields(
    path, field, target, options
):
    source = AutoFileParser(DATA.parent / path)[0]
    frame = _Frame(atoms=np.asarray(source.atoms), coords=source.coords.m_as("angstrom"))
    if field == "vibrations":
        frame.vibrations = SimpleNamespace(
            frequencies=source.vibrations.frequencies,
            vibration_modes=source.vibrations.vibration_modes,
            mode_indices=None,
            source_mode_indices=None,
            IR_intensities=None,
        )
    elif field == "grid":
        frame.grid = SimpleNamespace(
            origin=source.grid.origin, axes=source.grid.axes, values=source.grid.values
        )
    assert frame.check_export(target, **options).ok
    text = write_frame(target, frame, **options)
    copy = AutoMemoryParser(text)[0]
    assert copy.atoms == source.atoms and copy.wavefunction is None
    np.testing.assert_allclose(copy.coords.m, source.coords.m, atol=1e-12)
    if field == "grid":
        np.testing.assert_array_equal(copy.grid.values, source.grid.values)
    elif field == "vibrations":
        np.testing.assert_allclose(copy.vibrations.frequencies.m, source.vibrations.frequencies.m)
        assert len(copy.vibrations.vibration_modes) == 3
        frame.vibrations.vibration_modes = None
        assert frame.check_export(target).missing == ("vibrations.vibration_modes",)
        frame.vibrations.vibration_modes = source.vibrations.vibration_modes
    frame.coords = []
    assert frame.check_export(target, **options).missing == ("coords",)


@pytest.mark.parametrize("coords", [[], np.empty((0, 3))])
def test_cube_attributes_distinguish_empty_centers_from_missing_geometry(coords):
    frame = _Frame(
        atoms=[],
        coords=coords,
        grid=SimpleNamespace(
            origin=np.zeros(3), axes=np.eye(3), values=np.ones((1, 1, 1)), nuclear_charges=[]
        ),
    )
    assert frame.check_export("cube").ok
    restored = AutoMemoryParser(write_frame("cube", frame))[0]
    assert restored.atoms == [] and restored.grid.nuclear_charges == ()
    assert restored.grid.values.item() == 1
    frame.grid.nuclear_charges = None
    assert frame.check_export("cube").missing == ("coords",)


def test_wfn_fixed_columns():
    frame = AutoFileParser(DATA / "ion.fchk")[0]
    lines = frame.format_transform("wfn", occupied_only=True).splitlines()
    # Read by column offsets alone, independently of the free-form reader.
    assert all(len(line) <= 80 for line in lines)
    header = lines[1]
    assert header.startswith("GAUSSIAN")
    assert [int(header[a:b]) for a, b in [(16, 23), (36, 43), (54, 63)]] == [9, 21, 3]
    for atom, line in enumerate(lines[2:5]):
        assert int(line[19:22]) == atom + 1
        assert float(line[70:75]) == frame.atoms[atom]
        np.testing.assert_allclose(
            [float(line[i : i + 12]) for i in (24, 36, 48)],
            frame.coords.m_as("bohr")[atom],
            atol=5e-9,
        )
    assert lines[5][:20] == "CENTRE ASSIGNMENTS  "
    assert lines[7][:20] == "TYPE ASSIGNMENTS    "
    assert lines[9][:10] == "EXPONENTS "
    assert [len(line) for line in lines[5:14]] == [80, 23, 80, 23, 80, 80, 80, 80, 24]
    assert float(lines[9][10:24]) == pytest.approx(130.70932)
    occupied = frame.wavefunction.energies.m_as("hartree")[frame.wavefunction.occupations > 0]
    for i, energy in enumerate(occupied):
        start = 14 + 6 * i
        header = lines[start]
        assert int(header[2:7]) == i + 1
        assert float(header[34:47]) == 1
        assert float(header[62:74]) == pytest.approx(energy, abs=5.1e-7)
        assert [len(line) for line in lines[start + 1 : start + 6]] == [80, 80, 80, 80, 16]
    assert lines[-4] == "END DATA"
    assert float(lines[-3][17:37]) == pytest.approx(-74.656702676061)
    assert float(lines[-3][55:68]) == pytest.approx(2.02196726)
    assert lines[-2:] == [" $MOSPIN $END", " 1 1 1 1 1 2 2 2 2"]


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_wavefunction_writer_batch_frames_and_cli(tmp_path, target):
    assert not writer_requires_graph(target)
    assert not writer_requires_graph(target, domain="frame")
    options = {spec.option: spec for spec in get_writer_option_specs(target)}
    assert not options["--occupied-only"].takes_value
    batch = AutoParser([DATA / "ion.fchk", DATA / "water.molden"], n_jobs=1)
    results = batch.format_transform(
        target, n_jobs=1, output_dir=str(tmp_path), write_to_disk=True, occupied_only=True
    )
    assert len(results) == 2
    for name, count in (("ion", 9), ("water", 5)):
        path = tmp_path / f"{name}.{target}"
        assert path.read_text(encoding="utf-8") in results.values()
        assert AutoFileParser(path)[0].wavefunction.n_orbitals == count
    directory = tmp_path / "cli"
    result = CliRunner().invoke(
        app,
        [
            "-q",
            "parse",
            str(DATA / "ion.fchk"),
            "--n-jobs",
            "1",
            "format-transform",
            "--format",
            target,
            "--occupied-only",
            "--output-dir",
            str(directory),
        ],
    )
    assert result.exit_code == 0, result.output
    assert (directory / f"ion.{target}").read_bytes() == (tmp_path / f"ion.{target}").read_bytes()

    source = AutoFileParser(DATA / "water.molden")
    source.frames.append(AutoFileParser(DATA / "angular.molden")[0])
    with pytest.raises(ValueError, match="embed_in_one_file"):
        source.format_transform(target, frame="all")
    both = source.format_transform(
        target,
        frame=[1, 0],
        embed_in_one_file=False,
        file_path=tmp_path / "frames",
        write_to_disk=True,
    )
    assert [AutoMemoryParser(s)[0].wavefunction.n_orbitals for s in both] == [3, 7]
    for i, text in zip([1, 0], both, strict=True):
        assert (tmp_path / f"frames{i:03d}.{target}").read_text(encoding="utf-8") == text


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_wavefunction_writer_rejects_missing_or_inconsistent_data(tmp_path, target):
    path = tmp_path / f"output.{target}"
    path.write_text("existing", encoding="utf-8")
    for source in (
        AutoMemoryParser("1\nstructure\nHe 0 0 0\n"),
        AutoFileParser(DATA / "gfprint.log"),
        AutoFileParser(DATA / "subset.log"),
        AutoFileParser(DATA / "ion.fchk", only_extract_structure=True),
    ):
        with pytest.raises(ValueError, match="Gaussian basis and MO coefficients"):
            source.format_transform(target, file_path=path, write_to_disk=True)
        assert path.read_text(encoding="utf-8") == "existing"

    frame = AutoFileParser(DATA / "ion.fchk")[0]
    frame.wavefunction.basis.shell_coordinates[0, 0] += 1 * atom_ureg.bohr
    with pytest.raises(ValueError, match="shell coordinates"):
        frame.format_transform(target)
    frame = AutoFileParser(DATA / "water.molden")[0]
    frame.wavefunction.occupations[:] = 0
    with pytest.raises(ValueError, match="No occupied orbitals"):
        frame.format_transform(target, occupied_only=True)
    frame.wavefunction.occupations = None
    with pytest.raises(ValueError, match="occupations"):
        frame.format_transform(target)
    frame = AutoFileParser(DATA / "water.molden")[0]
    frame.wavefunction.basis.functions[2].cartesian_powers = (0, 0, 1)
    with pytest.raises(ValueError, match="angular components"):
        frame.format_transform(target)


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_unknown_spin_and_alpha_only_are_distinct(target):
    original = AutoFileParser(DATA / "water.wfn")[0]
    text = original.format_transform(target)
    assert "$MOSPIN" not in text
    result = AutoMemoryParser(text)[0]
    assert result.wavefunction.spin_assignment == "unknown"
    assert result.wavefunction.spins == ["unknown"] * 7
    assert result.energies is None
    open_shell = AutoMemoryParser("""[Molden Format]
[Atoms] AU
H 1 1 0 0 0
[GTO]
1 0
s 1 1
1 1
[MO]
Ene= -0.5
Spin= Alpha
Occup= 1
1 1
Ene= 0.25
Spin= Beta
Occup= 0
1 1
""")
    occupied = AutoMemoryParser(open_shell.format_transform(target, occupied_only=True))[0]
    assert occupied.wavefunction.spin_resolved
    assert occupied.wavefunction.spins == ["alpha"]
    assert occupied.multiplicity == 2


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_structure_only_reads_the_exported_state_without_orbital_data(target):
    frame = AutoFileParser(DATA / "ion.fchk")[0]
    text = frame.format_transform(target).split(
        "[GTO]" if target == "molden" else "CENTRE ASSIGNMENTS"
    )[0]
    parsed = AutoMemoryParser(text, only_extract_structure=True)
    assert (parsed.charge, parsed.multiplicity) == (1, 2)
    assert (parsed[0].charge, parsed[0].multiplicity) == (1, 2)
    assert parsed[0].wavefunction is None


@pytest.mark.parametrize("target", ["molden", "wfn"])
@pytest.mark.parametrize("change", ["extra", "short", "occupations", "center", "complex", "spin"])
def test_wavefunction_export_revalidates_edited_orbital_axes(tmp_path, target, change):
    frame = AutoFileParser(DATA / "ion.fchk")[0]
    wf = frame.wavefunction
    if change == "extra":
        wf.coefficients = np.column_stack([wf.coefficients, wf.coefficients[:, 0]])
    elif change == "short":
        wf.coefficients = wf.coefficients[:, :-1]
    elif change == "occupations":
        wf.occupations = wf.occupations[:-1]
    elif change == "center":
        wf.basis.functions[0].center_index = len(frame.atoms)
    elif change == "complex":
        wf.basis.contraction_coefficients = wf.basis.contraction_coefficients + 1j
    else:
        wf.occupations[0] = 2
    path = tmp_path / f"output.{target}"
    path.write_text("existing")
    assert not frame.check_export(target, occupied_only=True).ok
    with pytest.raises(ValueError):
        frame.format_transform(target, write_to_disk=True, file_path=path)
    assert path.read_text() == "existing"


def test_orbital_records_keep_column_numbers_and_partial_last_line_across_blocks():
    # Cross both a Molden column block (512) and a WFN record block (640).
    exponents = np.arange(1, 644)
    values = np.linspace(-1, 1, len(exponents))
    text = "[Molden Format]\n[Atoms] AU\nH 1 1 0 0 0\n[GTO]\n1 0\n"
    text += "".join(f"s 1 1\n{alpha} 1.0\n" for alpha in exponents)
    text += "[MO]\nEne= -0.5\nSpin= Alpha\nOccup= 1\n"
    text += "".join(f"{i} {value:.16e}\n" for i, value in enumerate(values, 1))
    frame = AutoMemoryParser(text)[0]
    molden = AutoMemoryParser(frame.format_transform("molden"))[0].wavefunction
    wfn = AutoMemoryParser(frame.format_transform("wfn"))[0].wavefunction
    np.testing.assert_array_equal(molden.coefficients[0], values)
    # WFN folds the normalized s primitive into the orbital coefficient.
    np.testing.assert_allclose(wfn.coefficients[0], values * (2 * exponents / np.pi) ** 0.75)


def test_empty_title_xtb_normalization_is_applied_once():
    source = AutoMemoryParser("""[Molden Format]
[Title]
[Atoms] AU
H 1 1 0 0 0
[GTO]
1 0
s 3 1
3.37022769753360 0.273591105889083
0.613891182214980 0.264605406538605
0.166142911484160 0.0824659475340823
[MO]
Ene= -0.5
Spin= Alpha
Occup= 1
1 1
""")
    basis = source[0].wavefunction.basis
    assert basis.normalization == "included_in_contraction_coefficients"
    wfn = AutoMemoryParser(source.format_transform("wfn"))[0]
    np.testing.assert_allclose(
        wfn.wavefunction.coefficients[0], basis.contraction_coefficients, atol=1e-9, rtol=0
    )
    molden = AutoMemoryParser(source.format_transform("molden"))[0]
    assert molden.wavefunction.basis.normalization == "normalized_primitives"
    assert molden.format_transform("wfn") == source.format_transform("wfn")


def test_wfn_rejects_overflow_and_nonunit_shell_scales():
    frame = AutoFileParser(DATA / "water.molden")[0]
    frame.coords[0, 0] = -1000 * atom_ureg.bohr
    with pytest.raises(ValueError, match="WFN F12.8"):
        frame.format_transform("wfn")
    frame.coords[0, 0] = 0 * atom_ureg.bohr
    frame.wavefunction.basis.functions[0].scale_factor = 0.5
    with pytest.raises(ValueError, match="scale factors"):
        frame.format_transform("wfn")
    copy = AutoMemoryParser(frame.format_transform("molden"))[0]
    assert copy.wavefunction.basis.functions[0].scale_factor == 0.5


def test_sidecar_exports_never_overwrite_companion_inputs(tmp_path):
    log = tmp_path / "job.log"
    log.write_bytes((DATA / "ion.log").read_bytes())
    sidecar = tmp_path / "job.wfn"
    original = (DATA / "ion.wfn").read_bytes()
    sidecar.write_bytes(original)
    source = AutoFileParser(log, sidecars=True)
    assert source[-1].sidecar_sources[0].path == str(sidecar)
    for model in (source, source[-1]):
        with pytest.raises(FileExistsError, match="overwrite input"):
            model.format_transform("wfn", write_to_disk=True)
    batch = AutoParser([log], sidecars=True, n_jobs=1)
    with pytest.raises(FileExistsError, match="overwrite input"):
        batch.format_transform("wfn", write_to_disk=True, n_jobs=1)
    result = CliRunner().invoke(
        app,
        [
            "-q",
            "parse",
            str(log),
            "--sidecars",
            "--n-jobs",
            "1",
            "format-transform",
            "--format",
            "wfn",
            "--output-dir",
            str(tmp_path),
        ],
    )
    assert result.exit_code != 0 and "overwrite input" in result.output
    assert sidecar.read_bytes() == original
    exported = source.format_transform("wfn", file_path=tmp_path / "copy", write_to_disk=True)
    assert (tmp_path / "copy.wfn").read_text(encoding="utf-8") == exported


@pytest.mark.parametrize("target", ["molden", "wfn"])
@pytest.mark.parametrize("name,orientation", [("1", "standard"), ("water_raman_hf_sto3g", "input")])
def test_export_uses_matching_checkpoint_centers(name, orientation, target):
    checkpoint = DATA.parent / "g16fchk" / f"{name}.fchk"
    log = DATA.parent / "g16log" / f"{name}.log"
    source = AutoFileParser(log, sidecars=checkpoint)[-1]
    original = source.coords.m_as("bohr").copy()
    assert source.wavefunction.orientation == orientation
    result = AutoMemoryParser(source.format_transform(target))[0]
    reference = AutoFileParser(checkpoint)[0]
    np.testing.assert_allclose(
        result.coords.m_as("bohr"), reference.coords.m_as("bohr"), atol=5.1e-9, rtol=0
    )
    np.testing.assert_array_equal(source.coords.m_as("bohr"), original)


def test_orca_scf_dimension_wins_over_integral_count():
    text = (DATA / "ion.out").read_text(encoding="utf-8")
    marker = "Number of basis functions                   ...      7"
    assert marker in text
    changed = text.replace(marker, marker[:-1] + "9")
    result = AutoMemoryParser(changed, parser_detection="orcaout")
    assert result[0].wavefunction.coefficients.shape == (14, 7)
    assert result.format_transform("wfn") == AutoFileParser(DATA / "ion.out").format_transform(
        "wfn"
    )


def test_orca_molden_high_angular_phases_and_primitive_norms():
    # The xy, xyz and xxyz factors below are for pure d, f and g in
    # orca_2mkl output for three uncontracted cc-pVQZ shells.
    source = AutoMemoryParser("""[Molden Format]
[Title]
Molden file created by orca_2mkl
[Atoms] AU
O 1 8 0 0 0
[GTO]
1 0
d 1 1
3.775 29.14571786
f 1 1
2.666 51.78278518
g 1 1
1.846 35.53093314
[5D7F]
[9G]
[MO]
Sym= A1
Ene= -1
Spin= Alpha
Occup= 2
1 0.1
10 0.2
11 0.3
12 0.4
17 0.5
18 0.6
21 0.7
""")
    wf = source[0].wavefunction
    assert wf.basis.spherical_phase == "orca"
    original = wf.coefficients.copy()
    result = AutoMemoryParser(source.format_transform("molden"))[0].wavefunction
    assert result.basis.spherical_phase == "standard"
    np.testing.assert_allclose(result.basis.contraction_coefficients, 1, atol=5e-10, rtol=0)
    expected = original.copy()
    expected[:, [10, 11, 17, 20]] *= -1
    np.testing.assert_array_equal(result.coefficients, expected)
    np.testing.assert_array_equal(wf.coefficients, original)
