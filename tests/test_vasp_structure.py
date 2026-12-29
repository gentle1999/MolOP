from __future__ import annotations

from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from molop import AutoBytesParser, AutoFileParser, AutoParser, AutoTextParser
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.codec_registry import default_registry


ROOT = Path(__file__).parent / "test_files" / "vasp_structure"
CELL = "1 0 0\n0 1 0\n0 0 1\n"
HEADER = "solid\n1\n" + CELL + "Si O\n1 2\n"
POSITIONS = "0 0 0\n0 .5 0\n.25 0 1"
CONFIG = "Direct configuration=  15\n"


def test_poscar_direct_positions_and_selective_dynamics():
    model = AutoFileParser(ROOT / "POSCAR", capture_source_evidence=True)
    assert model.source_format == model.detected_format_id == "poscar"
    assert model.comments.texts == ["Al oxide test"]
    assert len(model) == 1
    frame = model[0]
    assert frame.atoms == [13, 13, 8, 8, 8]
    assert frame.pbc == (True, True, True)
    assert frame.coordinate_mode == "direct"
    assert frame.coordinate_source == "observed"
    assert frame.selective_dynamics == [
        (True, False, True),
        (False, False, False),
        (True, True, True),
        (False, True, False),
        (True, False, False),
    ]
    np.testing.assert_allclose(frame.cell.m_as("angstrom"), [[2, 0, 0], [1, 2, 0], [0, 1, 3]])
    # Positions outside the primary cell retain their written image.
    np.testing.assert_allclose(
        frame.coords.m_as("angstrom"),
        [[0, 0, 0], [1.5, 1.5, 1.5], [0.5, 0.75, 2.25], [2.7, 0.9, -0.3], [0, 1, 3]],
    )
    xyz = AutoTextParser(frame.format_transform("xyz"))[0]
    assert xyz.atoms == frame.atoms
    np.testing.assert_allclose(xyz.coords.m, frame.coords.m)
    assert frame.topology_reconstruction_status is None


def test_contcar_cartesian_scaling_and_velocity_boundary():
    for model in (
        AutoFileParser(ROOT / "CONTCAR"),
        AutoBytesParser((ROOT / "CONTCAR").read_bytes(), only_extract_structure=True),
    ):
        assert model.source_format == "poscar" and len(model) == 1
        frame = model[0]
        assert frame.coordinate_mode == "cartesian" and frame.selective_dynamics is None
        assert frame.atoms == [11, 17]
        np.testing.assert_allclose(frame.cell.m_as("angstrom"), [[2, 0, 0], [1, 3, 0], [0, 1.5, 8]])
        np.testing.assert_allclose(frame.coords.m_as("angstrom"), [[0, 0, 0], [1, 2.25, 4]])


@pytest.mark.parametrize("mode", ["K", "cartesian", "Cartesian coordinates"])
def test_poscar_negative_scale_is_volume_and_flags_use_direct_axes(mode):
    source = (
        "restart\n-16\n1 0 0\n0 1 0\n0 0 2\nSi1\n1 ! number of ions\ns\n"
        f"{mode}\n.5 1D-1 -2 t F T Si\n"
        "Lattice velocities and vectors\n 1\n" + CELL * 2 + "\n 0.1 0.2 0.3\n"
    )
    frame = AutoTextParser(source, total_charge=-1, total_multiplicity=2)[0]
    assert frame.selective_dynamics == [(True, False, True)]
    assert frame.charge == -1 and frame.multiplicity == 2
    np.testing.assert_allclose(frame.cell.m_as("angstrom"), np.diag([2, 2, 4]))
    np.testing.assert_allclose(frame.coords.m_as("angstrom"), [[1, 0.2, -4]])


@pytest.mark.parametrize("title", ["Si O", "SiO2", "Si2O4"])
def test_poscar_legacy_counts_require_identifiable_elements(title):
    source = f"{title}\n1\n{CELL}1 2\nDirect\n{POSITIONS}"
    assert AutoTextParser(source)[0].atoms == [14, 8, 8]
    for invalid in ["bulk crystal", "SiO3"]:
        with pytest.raises(ParseError, match="species"):
            AutoTextParser(source.replace(title, invalid), parser_detection="poscar")


def test_poscar_legacy_atom_labels_preserve_species_order():
    source = f"\n1\n{CELL}1 2\nDirect\n0 0 0 Si\n0 .5 0 O\n.25 0 1 O"
    assert AutoTextParser(source)[0].atoms == [14, 8, 8]
    with pytest.raises(ParseError, match="Inconsistent"):
        AutoTextParser(source[:-1] + "H", parser_detection="poscar")


def test_poscar_mode_comment_does_not_turn_a_structure_into_a_trajectory():
    source = HEADER + "Direct ! initial configuration\n" + POSITIONS
    assert AutoTextParser(source).source_format == "poscar"


@pytest.mark.parametrize("comment", ["!", "#"])
@pytest.mark.parametrize("mode", ["Direct", "Direct configuration= 1"])
def test_vasp_trailing_comments_do_not_become_part_of_flags_or_numbers(comment, mode):
    source = HEADER + mode + "\n" + POSITIONS
    tagged = source.replace(
        POSITIONS, "\n".join(f"{row}{comment}site" for row in POSITIONS.splitlines())
    )
    model = AutoTextParser(tagged)
    np.testing.assert_array_equal(model[0].coords.m, AutoTextParser(source)[0].coords.m)
    flags = tagged.replace(mode, f"Selective dynamics\n{mode}").replace(comment, f" T F T{comment}")
    selected = AutoTextParser(flags)
    assert selected[0].selective_dynamics == [(True, False, True)] * 3
    restored = AutoTextParser(selected.format_transform(selected.source_format))
    assert restored[0].selective_dynamics == selected[0].selective_dynamics


@pytest.mark.parametrize(
    "name",
    [
        "Si.POSCAR",
        "step.CONTcar",
        "bulk.vasp",
        "POSCAR.relax",
        "CONTCAR.2",
        "POSCAR-ss",
        "CONTCAR-relax.2",
    ],
)
def test_poscar_filename_variants(tmp_path, name):
    path = tmp_path / name
    path.write_bytes((ROOT / "POSCAR").read_bytes())
    assert AutoFileParser(path).source_format == "poscar"


@pytest.mark.parametrize(
    "name",
    ["POSCAR-", "CONTCAR- ", "XDATCAR-", "OUTCAR-", "vasprun.xml-", "prePOSCAR-ss", "POSCAR2-ss"],
)
def test_vasp_tags_require_an_exact_basename_and_nonempty_suffix(name):
    formats = {codec.format_id for codec in default_registry.select_reader(name)}
    assert formats.isdisjoint({"poscar", "xdatcar", "vaspout", "vasprun"})


def test_tagged_poscar_name_still_checks_the_structure(tmp_path):
    source = tmp_path / "POSCAR-example.xyz"
    source.write_text("1\nconverted geometry\nHe 0 0 0\n")
    assert AutoFileParser(source).source_format == "xyz"


@pytest.mark.parametrize(
    "text",
    [
        "1\nwater\nO 1 2 3",
        HEADER.replace("solid\n1\n", "solid\n0\n") + "Direct\n" + POSITIONS,
        HEADER.replace("solid\n1\n", "solid\n1 -2 3\n") + "Direct\n" + POSITIONS,
        HEADER.replace("solid\n1\n", "solid\n1 2\n") + "Direct\n" + POSITIONS,
        HEADER.replace("1 0 0", "0 1 0") + "Direct\n" + POSITIONS,
        HEADER.replace("1 0 0", "NaN 0 0") + "Direct\n" + POSITIONS,
        HEADER.replace("Si O", "Si Xx") + "Direct\n" + POSITIONS,
        HEADER.replace("1 2", "1") + "Direct\n" + POSITIONS,
        HEADER.replace("1 2", "0 0") + "Direct\n" + POSITIONS,
        HEADER.replace("1 2", "1 -1") + "Direct\n" + POSITIONS,
        HEADER.replace("1 2", "1000000000 1") + "Direct\n" + POSITIONS,
        HEADER + "Direct\n" + POSITIONS + "\n1 2 3",
        HEADER + "Selective dynamics\nSelective dynamics\n" + "0 0 0 T T T\n" * 3,
        HEADER + "Direct\n" + POSITIONS + "\n\n1 2 3",
        HEADER + "Direct\n" + POSITIONS.replace(".25", "1e999"),
        HEADER + "Direct\n" + POSITIONS.replace(".25", "1.2.3"),
        HEADER + "Direct\n" + POSITIONS.replace(".25", "1e-"),
        HEADER + "S\nDirect\n" + POSITIONS,
        HEADER + "S\nDirect\n" + POSITIONS.replace("0 0 0", "0 0 0 T F X"),
        HEADER + CONFIG + POSITIONS,
    ],
)
def test_invalid_poscar_cannot_supply_partial_geometry(text):
    with pytest.raises(FormatMismatchError):
        AutoTextParser(text, parser_detection="poscar")


@pytest.mark.parametrize("name", ["XDATCAR", "XDATCAR-md-7"])
def test_xdatcar_fixed_cell_configurations_and_batch(tmp_path, name):
    path = tmp_path / name
    path.write_bytes((ROOT / "XDATCAR").read_bytes())
    for model in (AutoParser(path, n_jobs=1)[0], AutoTextParser(path.read_text())):
        assert model.source_format == "xdatcar"
        assert [frame.configuration_index for frame in model] == [3, 6, 9]
        for index, frame in enumerate(model):
            assert frame.atoms == [11, 17]
            np.testing.assert_allclose(frame.cell.m_as("angstrom"), np.eye(3) * 3)
            assert frame.coords.m[0, 0] == pytest.approx(0.3 * index)
        model[0].cell.magnitude[0, 0] = 99
        assert model[-1].cell.magnitude[0, 0] == 3
    assert AutoFileParser(path, only_last_frame=True)[0].configuration_index == 9


@pytest.mark.parametrize("newline", ["\n", "\r", "\r\n"])
def test_xdatcar_variable_cell_last_frame_and_source_offsets(newline):
    first = HEADER + CONFIG + POSITIONS + "\n"
    middle = first.replace("solid\n1\n", "晶胞\n2\n").replace("15", "25")
    last = CONFIG.replace("15", "35") + POSITIONS
    source = (first + middle + last).replace("\n", newline)
    raw = source.encode("utf-8-sig")
    full = AutoBytesParser(raw, capture_source_evidence=True, release_file_content=False)
    selected = AutoBytesParser(
        raw, only_last_frame=True, capture_source_evidence=True, release_file_content=False
    )
    assert [frame.configuration_index for frame in full] == [15, 25, 35]
    assert len(selected) == 1
    frame = selected[0]
    assert frame.file_frame_index == 2 and frame.segment_frame_index == 1
    assert selected.source_complete is False and full.source_complete is True
    assert frame.frame_content == last.replace("\n", newline)
    assert frame.source_span == full[-1].source_span
    assert frame.source_block_sha256 == sha256(raw[frame.source_span.start_byte :]).hexdigest()
    assert frame.comments.texts == ["晶胞"]
    np.testing.assert_allclose(frame.cell.m_as("angstrom"), np.eye(3) * 2)
    np.testing.assert_allclose(frame.coords.m_as("angstrom")[-1], [0.5, 0, 2])
    np.testing.assert_allclose(full[0].coords.m_as("angstrom")[-1], [0.25, 0, 1])


def test_xdatcar_preserves_signed_positions_in_touching_columns():
    source = HEADER + CONFIG + POSITIONS.replace("0 0 0", "0.54632176-10.96395053 0.49697418")
    frame = AutoTextParser(source)[0]
    np.testing.assert_allclose(frame.coords.m[0], [0.54632176, -10.96395053, 0.49697418])


@pytest.mark.parametrize("title", ["", "#restart", "100", "2nd lattice"])
def test_xdatcar_repeated_header_after_blank_separators(title):
    initial = HEADER + CONFIG + POSITIONS
    repeated = HEADER.replace("solid\n1", title + "\n2")
    source = initial + "\n\n\n" + repeated + "Direct configuration= 16 ! step\n" + POSITIONS
    full = AutoTextParser(source)
    assert [frame.configuration_index for frame in full] == [15, 16]
    np.testing.assert_allclose(full[-1].cell.m, np.eye(3) * 2)


@pytest.mark.parametrize(
    "tail",
    [
        CONFIG,
        CONFIG + "0 0 0\n0 0 1\n",
        CONFIG + "0 0 0\n0 0 1\n" + CONFIG + POSITIONS,
        CONFIG + POSITIONS.replace(".25", "******"),
        CONFIG.replace("15", "15x") + POSITIONS,
        "0 0 0",
    ],
)
def test_xdatcar_rejects_truncated_or_malformed_steps(tail):
    with pytest.raises(FormatMismatchError):
        AutoTextParser(
            HEADER + CONFIG + POSITIONS + "\n" + tail,
            parser_detection="xdatcar",
            only_last_frame=True,
        )
