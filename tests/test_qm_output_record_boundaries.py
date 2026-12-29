"""Keep evaluated geometries, energies and statuses together in multi-step output."""

from pathlib import Path

import numpy as np
import pytest

from molop import AutoMemoryParser
from molop.io.codec_exceptions import ParseError


DATA = Path(__file__).parent / "test_files"


def _text(path: str) -> str:
    return (DATA / path).read_text(encoding="utf-8")


@pytest.mark.parametrize("last", [False, True])
@pytest.mark.parametrize("units", ["", " (nm)"])
def test_qchem_final_geometry_cannot_disappear_and_reassign_the_last_energy(last, units):
    original = _text("qchem/dvb_gopt.out")
    before, marker, after = original.rpartition("Standard Nuclear Orientation (Angstroms)")
    assert marker
    text = before + "Standard Nuclear Orientation" + units + after
    with pytest.raises(ParseError, match="Orientation units"):
        AutoMemoryParser(text, parser_detection="qchemout", only_last_frame=last)


@pytest.mark.parametrize("header", ["Coordinates (nm)", "Coordinates [nm]", ""])
def test_qchem_unrecognized_units_in_a_scan_restart_do_not_merge_evaluations(header):
    before, report, restart = _text("qchem/pes_scan_single_variable.qout").partition("PES scan,")
    assert report
    text = before + report + restart.replace("Coordinates (Angstroms)", header, 1)
    with pytest.raises(ParseError, match="Coordinates units"):
        AutoMemoryParser(text, parser_detection="qchemout")


@pytest.mark.parametrize(
    "old,new",
    [
        ("1.5000 energy: -350.1003497984", "1.5000 energy: NaN"),
        ("Optimization Cycle", "Optimization\t Cycle"),
        (
            "Standard Nuclear Orientation (Angstroms)",
            "Standard   Nuclear\tOrientation ( Angstroms )",
        ),
    ],
)
def test_qchem_scan_restart_retains_all_evaluations(old, new):
    original = _text("qchem/pes_scan_single_variable.qout")
    assert old in original
    text = original.replace(old, new).replace("\n", "\r\n")
    job = AutoMemoryParser(text, release_file_content=False)
    assert len(job) == 3
    assert "".join(frame.frame_content for frame in job) == text
    for actual, expected in zip(job, AutoMemoryParser(original), strict=True):
        np.testing.assert_array_equal(actual.coords.m, expected.coords.m)
        assert actual.energies.total_energy == expected.energies.total_energy
        assert actual.status == expected.status


def test_psi4_geometry_whitespace_and_bohr_units_keep_the_second_run():
    original = _text("psi4/water_hf.out")
    other = original.replace(
        "Geometry (in Angstrom), charge = 0, multiplicity = 1:",
        "Geometry  (in\tBohrs ),  charge = 0,\tmultiplicity = 1:",
    )
    first, second = AutoMemoryParser(original + other)
    np.testing.assert_allclose(second.coords.m_as("bohr"), first.coords.m_as("angstrom"))
    assert first.status.normal_terminated and second.status.normal_terminated


def test_psi4_state_change_starts_a_new_segment_during_optimization():
    text = _text("psi4/water_optfreq.out")
    prelude, first, rest = text.split("Scratch directory:", 2)
    changed = rest.replace("charge = 0, multiplicity = 1:", "charge = 1, multiplicity = 2:", 1)
    job = AutoMemoryParser("Scratch directory:".join((prelude, first, changed)))
    assert [(frame.charge, frame.multiplicity) for frame in job] == [
        (0, 1),
        (1, 2),
        (0, 1),
        (0, 1),
        (0, 1),
        (0, 1),
    ]


@pytest.mark.parametrize(
    "old,new,occurrence",
    [
        ("Geometry (in Angstrom)", "Geometry (in nm)", 1),
        ("charge = 0, multiplicity = 1:", "charge = 0, multiplicity = 1.9:", 1),
        ("charge = 0, multiplicity = 1:", "charge = 0, multiplicity = 0:", 4),
    ],
)
def test_psi4_damaged_scf_header_cannot_fall_back_to_a_later_geometry(old, new, occurrence):
    parts = _text("psi4/water_optfreq.out").split(old, occurrence)
    assert len(parts) == occurrence + 1
    text = old.join(parts[:-1]) + new + parts[-1]
    with pytest.raises(ParseError, match="Psi4 geometry"):
        AutoMemoryParser(text, parser_detection="psi4out")


@pytest.mark.parametrize(
    "path,old,new,step",
    [
        ("psi4/water_optfreq.out", "-Total Gradient:", "-Total Gradient: [eV/angstrom]", 0),
        ("psi4/water_optfreq.out", "Atom            X                  Y", "Atom Y X", 0),
        ("pyscf/water_berny.out", "unit = Eh/Bohr", "unit = eV/angstrom", 1),
        ("pyscf/water_berny.out", "-0.0010904282\n", "-0.0010904282\n3 H 1 2 3\n", 1),
    ],
)
def test_damaged_gradient_drops_only_the_affected_force_table(path, old, new, step):
    original = _text(path)
    assert old in original
    job = AutoMemoryParser(original.replace(old, new, 1))
    assert job[step].forces is None
    assert job[step + 1].forces is not None
    for actual, expected in zip(job, AutoMemoryParser(original), strict=True):
        assert actual.energies.total_energy == expected.energies.total_energy
        np.testing.assert_array_equal(actual.coords.m, expected.coords.m)


@pytest.mark.parametrize(
    "path,total",
    [
        ("psi4/water_hf.out", "-74.9624234132291463"),
        ("pyscf/water.out", "-74.963319070091330"),
    ],
)
def test_total_with_an_incompatible_unit_cannot_overwrite_the_independent_scf(path, total):
    original = _text(path)
    assert total in original
    frame = AutoMemoryParser(original.replace(total, "-800 eV"))[0]
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(float(total), abs=1e-11)


def test_pyscf_quiet_footer_requires_a_recognized_unit():
    text = "converged SCF energy = -1D0 Eh\nconverged SCF energy = -2 eV\n"
    job = AutoMemoryParser(text, capture_source_evidence=True)
    assert [segment.frame_count for segment in job.source_segments] == [1, 0]
    assert job[0].energies.total_energy.m_as("hartree") == -1
    assert job.calculation.results is None


def test_pyscf_optimizer_spacing_preserves_each_evaluated_geometry():
    original = _text("pyscf/water_berny.out")
    changed = original.replace("New geometry", "New   geometry").replace(
        "Geometry optimization cycle", "Geometry optimization\tcycle"
    )
    for actual, expected in zip(AutoMemoryParser(changed), AutoMemoryParser(original), strict=True):
        assert actual.energies == expected.energies
        np.testing.assert_array_equal(actual.coords.m, expected.coords.m)


def test_pyscf_basis_count_cannot_use_an_integer_prefix():
    original = _text("pyscf/water.out")
    text = original.replace("number of NR cGTOs = 7", "number of NR cGTOs = 7oops")
    with pytest.raises(ParseError, match="PySCF nao"):
        AutoMemoryParser(text, parser_detection="pyscfout")


def test_pyscf_cisd_initial_guess_is_the_mp2_correction_not_a_second_total():
    cisd = AutoMemoryParser(_text("pyscf/water_cisd.out"), capture_source_evidence=True)[0]
    cc = AutoMemoryParser(_text("pyscf/water_cc.out"))[0]
    assert cisd.energies.mp2_energy is None
    assert cisd.energies.total_energy.m_as("hartree") == pytest.approx(-75.01243946501864)
    (guess,) = [item for item in cisd.energies.observations if item.method == "MP2"]
    assert guess.quantity_semantics == "correlation_correction"
    np.testing.assert_array_equal(cisd.coords.m, cc.coords.m)
    total = cisd.energies.reference_energy + guess.value
    assert total.m_as("hartree") == pytest.approx(cc.energies.mp2_energy.m_as("hartree"), abs=1e-11)


@pytest.mark.parametrize(
    "path,old,new",
    [
        ("water_casci", "CASCI E = -74.9708096848979", "CASCI E = -875 eV"),
        ("water_casscf", "CASSCF energy = -74.9852121484774", "CASSCF energy = -875 eV"),
        ("water_cc", "Init t2, MP2 energy = -74.9990445819268", "Init t2, MP2 energy = -875 eV"),
    ],
)
def test_pyscf_post_scf_energies_require_compatible_units(path, old, new):
    source = _text(f"pyscf/{path}.out")
    assert old in source
    frame = AutoMemoryParser(source.replace(old, new), capture_source_evidence=True)[0]
    assert frame.energies.reference_energy.m_as("hartree") == pytest.approx(-74.96331907009)
    assert all(item.value.m_as("hartree") != -875 for item in frame.energies.observations)
    if path == "water_cc":
        assert frame.energies.mp2_energy is None
    else:
        assert frame.energies.electronic_energy is None


@pytest.mark.parametrize("last", [False, True])
@pytest.mark.parametrize(
    "format_id,path,version,invalid",
    [
        ("xtbout", "xtbaux/optimized/stdout.out", "* xtb version 6.7.1", "* xtb version ***"),
        ("xtbout", "xtbout/xtb_5_8_1_legacy_contract.out", "5.8.1 (legacy-contract)", "*****"),
        ("gxtbout", "xtbaux/standalone/stdout.out", "Tue Aug 12 10:30:12 CEST 2025", ""),
    ],
)
def test_malformed_xtb_version_cannot_merge_consecutive_runs(
    format_id, path, version, invalid, last
):
    first = _text(path)
    assert version in first
    second = first.replace(version, invalid, 1)
    with pytest.raises(ParseError, match="version"):
        AutoMemoryParser(first + "\n" + second, parser_detection=format_id, only_last_frame=last)


@pytest.mark.parametrize(
    "format_id,path,second",
    [
        ("xtbout", "optimized", "x T B\n| TOTAL ENERGY -8.0 Eh |\n"),
        ("xtbout", "optimized", "* xtb version ???\n| TOTAL ENERGY -8.0 Eh |\n"),
        ("gxtbout", "standalone", "coord file: next.xyz\ncharge 1\nnopen 1\ntotal -5\n"),
        ("gxtbout", "standalone", "coord file: next.xyz\ncharge 1\n"),
        ("gxtbout", "standalone", "g-xTB version\ncharge 1\nnopen 1\ntotal -5\n"),
    ],
)
def test_xtb_run_markers_without_versions_are_not_part_of_the_previous_task(
    format_id, path, second
):
    first = _text(f"xtbaux/{path}/stdout.out")
    with pytest.raises(ParseError, match="version"):
        AutoMemoryParser(first + "\n" + second, parser_detection=format_id)
