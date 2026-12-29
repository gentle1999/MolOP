"""Record, axis and export boundaries for supported wavefunction and grid sources."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from molop import AutoBytesParser, AutoFileParser, AutoMemoryParser, AutoTextParser


FILES = Path(__file__).parent / "test_files"
WF = FILES / "wavefunction"
CHECKPOINTS = [
    ("g16fchk", WF / "ion.fchk"),
    ("psi4fchk", FILES / "psi4/water_hf.fchk"),
    ("qchemfchk", FILES / "qchem/water_hf_solvent_pcm_cpcm.fchk"),
]


@pytest.mark.parametrize("source,path", CHECKPOINTS)
def test_checkpoint_axes_survive_fortran_exponents_and_export(source, path, tmp_path):
    text = path.read_text(encoding="utf-8")
    for sign in ("+", "-"):
        text = text.replace(f"E{sign}", f"D{sign}").replace(f"e{sign}", f"d{sign}")
    raw = ("\ufeff" + text.replace("\n", "\r\n")).encode()
    copy = tmp_path / path.name
    copy.write_bytes(raw)
    disk = AutoFileParser(copy)
    assert disk.source_format == source
    expected = disk[0]
    for parsed in (AutoBytesParser(raw), AutoTextParser(text), AutoMemoryParser(raw)):
        assert parsed.source_format == source
        np.testing.assert_array_equal(parsed[0].coords.m, expected.coords.m)
        np.testing.assert_array_equal(
            parsed[0].wavefunction.coefficients, expected.wavefunction.coefficients
        )
    for target in ("molden", "wfn"):
        result = AutoMemoryParser(expected.format_transform(target))[0]
        assert result.atoms == expected.atoms
        np.testing.assert_allclose(result.coords.m, expected.coords.m, rtol=0, atol=1e-8)
        np.testing.assert_array_equal(
            result.wavefunction.occupations, expected.wavefunction.occupations
        )


@pytest.mark.parametrize("source,path", CHECKPOINTS)
def test_checkpoint_rejects_overlapping_or_duplicate_records(source, path):
    text = path.read_text(encoding="utf-8")
    count = next(line for line in text.splitlines() if line.startswith("Number of atoms"))
    for malformed in (
        text.replace(count, count + "\n 1 2 3"),
        text + f"\n{'Alpha Orbital Energies':<43}R N= 1\n 1D+0\n",
    ):
        with pytest.raises(ValueError, match="Unexpected data|Duplicate"):
            AutoTextParser(malformed, parser_detection=source)


@pytest.mark.parametrize("source,path", CHECKPOINTS)
def test_inconsistent_checkpoint_orbital_count_keeps_geometry_without_export(source, path):
    text = path.read_text(encoding="utf-8")
    count = next(s for s in text.splitlines() if s.startswith("Number of independent functions"))
    frame = AutoTextParser(text.replace(count, count[:-1] + "1"), parser_detection=source)[0]
    assert frame.atoms == [8, 1, 1] and frame.wavefunction.basis.n_functions == 7
    assert frame.molecular_orbitals is None and frame.wavefunction.n_orbitals == 0
    assert not frame.check_export("wfn").ok and not frame.check_export("molden").ok


@pytest.mark.parametrize("channel", ["Alpha", "Beta"])
def test_damaged_unrestricted_coefficients_cannot_export_the_other_spin_alone(channel):
    lines = (WF / "ion.fchk").read_text(encoding="utf-8").splitlines()
    i = next(i for i, s in enumerate(lines) if s.startswith(f"{channel} MO coefficients"))
    lines[i + 1] = " ******** " + lines[i + 1].split(maxsplit=1)[1]
    frame = AutoTextParser("\n".join(lines))[0]
    assert len(frame.molecular_orbitals) == 7
    assert frame.wavefunction.n_orbitals == 0
    assert not frame.check_export("molden").ok and not frame.check_export("wfn").ok


@pytest.mark.parametrize("source,path", CHECKPOINTS)
def test_contradictory_electron_counts_do_not_create_exportable_occupations(source, path):
    text = path.read_text(encoding="utf-8")
    alpha = next(s for s in text.splitlines() if s.startswith("Number of alpha electrons"))
    frame = AutoTextParser(text.replace(alpha, alpha[:-1] + "3"), parser_detection=source)[0]
    assert frame.atoms == [8, 1, 1] and frame.wavefunction.energies is not None
    assert frame.wavefunction.occupations is None and frame.molecular_orbitals is None
    assert not frame.check_export("molden").ok and not frame.check_export("wfn").ok


@pytest.mark.parametrize("source,path", CHECKPOINTS)
def test_missing_checkpoint_counts_preserve_other_channels_without_guessing(source, path):
    text = path.read_text(encoding="utf-8")
    original = AutoTextParser(text)[0]
    for label in ("Number of electrons", "Number of alpha electrons", "Number of beta electrons"):
        trimmed = "\n".join(line for line in text.splitlines() if not line.startswith(label))
        frame = AutoTextParser(trimmed, parser_detection=source)[0]
        np.testing.assert_array_equal(frame.coords.m, original.coords.m)
        np.testing.assert_array_equal(
            frame.wavefunction.energies.m, original.wavefunction.energies.m
        )
        if label == "Number of electrons":
            assert frame.wavefunction.electron_count == original.wavefunction.electron_count
            assert frame.check_export("molden").ok
            continue
        assert frame.wavefunction.occupations is None
        for spin in ("alpha", "beta"):
            key = f"{spin}_occupancies"
            values = getattr(frame.molecular_orbitals, key)
            expected = getattr(original.molecular_orbitals, key)
            assert values == ([None] * len(expected) if spin in label else expected)


def test_molden_trajectory_sections_keep_their_own_frames_and_last_frame():
    text = """[Molden Format]
[GEOMETRIES] XYZ
1
[frame 1]
H 0 0 0
[GEOCONV]
energy
-1
[GEOMETRIES] XYZ
1
[frame 2]
H 1 0 0
1
last
H 2 0 0
"""
    parsed = AutoMemoryParser(text.replace("\n", "\r\n"))
    assert [frame.coords.m[0, 0] for frame in parsed] == [0, 1, 2]
    assert AutoTextParser(text, only_last_frame=True)[0].coords.m[0, 0] == 2
    with pytest.raises(ValueError, match="Multiple"):
        AutoMemoryParser(text + text, parser_detection="molden")


@pytest.mark.parametrize("bad", ["1 junk", "1 0\n1 0", "1 0\ns 1 1\n1 1\n1 0"])
def test_molden_rejects_invalid_or_orphaned_gto_centers(bad):
    text = f"[Molden Format]\n[Atoms] AU\nH 1 1 0 0 0\n[GTO]\n{bad}\n"
    if "s 1" not in text:
        text += "s 1 1\n1 1\n"
    with pytest.raises(ValueError):
        AutoTextParser(text, parser_detection="molden")


@pytest.mark.parametrize(
    "extra",
    [
        "1.0D+0",
        "END DATA",
        "MO 8 OCC NO = 0 ORB. ENERGY = 1.0",
        "TOTAL ENERGY = -76.0",
        "$MOSPIN $END\n3 3 3 3 3 3 3\n3",
        "$MOSPIN $END\n3 3 3 3 3 3 3\n$MOSPIN $END\n3 3 3 3 3 3 3",
    ],
)
def test_wfn_extra_payload_cannot_overwrite_complete_records(extra):
    text = (WF / "water.wfn").read_text(encoding="utf-8")
    with pytest.raises(ValueError):
        AutoTextParser(text + extra + "\n", parser_detection="wfn")


def test_wfn_rejects_a_dummy_center_before_writing(tmp_path):
    frame = AutoFileParser(WF / "ion.fchk")[0]
    frame.atoms[0] = 0
    frame.wavefunction.nuclear_charges[0] = 0
    target = tmp_path / "dummy.wfn"
    assert not frame.check_export("wfn").ok
    with pytest.raises(ValueError, match="dummy"):
        frame.format_transform("wfn", write_to_disk=True, file_path=target)
    assert not target.exists()


@pytest.mark.parametrize(
    "field,value",
    [
        ("Densities", {"scfp": [0.2, 0.3]}),
        ("Densities", {"scfr": []}),
        ("MolecularOrbitals", False),
        ("S-Matrix", []),
    ],
)
def test_orca_json_rejects_broken_optional_matrices_instead_of_dropping_them(field, value):
    document = json.loads((WF / "ion.json").read_text(encoding="utf-8"))
    document["Molecule"][field] = value
    text = json.dumps(document)
    with pytest.raises(ValueError):
        AutoTextParser(text, parser_detection="orcajson")
    assert AutoTextParser(text, only_extract_structure=True)[0].atoms == [8, 1, 1]


def test_cube_all_loop_declarations_must_agree_and_are_rewritten_together():
    order = "OUTER LOOP: Z, MIDDLE LOOP: X, INNER LOOP: Y"
    data = "Electron density\n1 0 0 0\n2 1 0 0\n1 0 1 0\n2 0 0 1\n1 1 0 0 0\n1D0 2 3 4\n"
    text = f"{order}  {order}\n{data}"
    frame = AutoTextParser(text)[0]
    np.testing.assert_array_equal(frame.grid.values.ravel(), [1, 3, 2, 4])
    rendered = frame.format_transform("cube")
    assert rendered.count("OUTER LOOP: X") == 2
    assert AutoMemoryParser(rendered)[0].grid == frame.grid
    for bad in (
        "OUTER LOOP: X",
        order[:-1] + "W",
        order.replace("Z", "X").replace("MIDDLE LOOP: X", "MIDDLE LOOP: Z"),
    ):
        with pytest.raises(ValueError, match="loop order"):
            AutoTextParser(f"{order} {bad}\n{data}", parser_detection="cube")


@pytest.mark.parametrize("target", ["cube", "molden", "wfn"])
def test_export_cannot_discard_imaginary_coordinates_from_an_edited_frame(target):
    if target == "cube":
        frame = AutoTextParser(
            "Title\nDensity\n1 0 0 0\n1 1 0 0\n1 0 1 0\n1 0 0 1\n1 1 1 0 0\n1\n"
        )[0]
    else:
        frame = AutoFileParser(WF / "water.molden")[0]
    edited = frame.model_copy(update={"coords": frame.coords * (1 + 1j)})
    assert not edited.check_export(target).ok
    with pytest.raises(ValueError, match="coordinates"):
        edited.format_transform(target)
