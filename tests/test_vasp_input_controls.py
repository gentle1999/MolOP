"""VASP control files can be created without geometry or an electronic state."""

import numpy as np
import pytest

from molop.io.logic.vasp.input import incar_tags, render_incar, render_kpoints


def test_registered_control_writers_do_not_need_a_source_frame():
    from molop.io.codec_registry import Registry
    from molop.io.logic.vasp.input.models.VASPInputFile import register

    registry = Registry(autoload_defaults=False)
    register(registry)
    for write in (registry.write_frame, registry.write):
        assert write("incar", None, incar={"ALGO": "Normal"}) == "ALGO = Normal\n"
        assert write("kpoints", None, kpoints=(1, 2, 3), title="grid") == (
            "grid\n0\nGamma\n1 2 3\n0 0 0\n"
        )


def test_incar_mapping_preserves_the_given_controls_and_order_only():
    settings = {
        "system": "periodic chain",
        "lwave": False,
        "LCHARG": np.bool_(True),
        "ediff": 1e-9,
        "MAGMOM": ["2*1.0", -0.25, np.int64(2)],
        "lattice_constraints": np.array([True, False, True]),
        "plugins/structure": True,
    }
    text = render_incar(settings)
    assert text.splitlines() == [
        "SYSTEM = periodic chain",
        "LWAVE = .FALSE.",
        "LCHARG = .TRUE.",
        "EDIFF = 1e-09",
        "MAGMOM = 2*1.0 -0.25 2",
        "LATTICE_CONSTRAINTS = .TRUE. .FALSE. .TRUE.",
        "PLUGINS/STRUCTURE = .TRUE.",
    ]
    assert incar_tags(text) == frozenset(name.upper() for name in settings)
    assert not {"ENCUT", "ISPIN", "NELECT"}.intersection(incar_tags(text))


def test_incar_preserves_comments_continuations_namespaces_and_quoted_blocks():
    text = (
        "Electronic settings\r\n"
        "encut = 425 eV; kspacing = 2.5D-1  ! ENCUT = 300\r\n"
        "MAGMOM = 1.5 -1.5 \\\r\n"
        "         6*0      # NELECT = 1234\r\n"
        'WANNIER90_WIN = "\r\n'
        "  num_wann = 4; ISPIN = 2\r\n"
        '"\r\n'
        "PLUGINS {\r\n  STRUCTURE = T\r\n  NEIGHBOR_CUTOFF = 5\r\n}"
    )
    assert render_incar(text) == text
    assert incar_tags(text) == {
        "ENCUT",
        "KSPACING",
        "MAGMOM",
        "WANNIER90_WIN",
        "PLUGINS/STRUCTURE",
        "PLUGINS/NEIGHBOR_CUTOFF",
    }
    assert "KSPACING" not in incar_tags("ENCUT = 400 # KSPACING = 0.2")


@pytest.mark.parametrize(
    "invalid",
    [
        {},
        "",
        "# comment only",
        {"PREC": "Normal", "prec": "Accurate"},
        {"ISPIN\nNSW": 1},
        {"ALGO": "Fast\nISPIN=2"},
        {"ALGO": "Fast;ISPIN=2"},
        {"LREAL": None},
        {"ENCUT": np.inf},
        {"MAGMOM": [0, -np.inf]},
        {"MAGMOM": np.zeros((2, 2))},
        {"MAGMOM": []},
        {"MAGMOM": {0.1, 0.2}},
        {"KSPACING": -1.0},
        "KSPACING = 0",
        "KSPACING = T",
        "ENCUT = 400; encut = 450",
        "ENCUT = 400; ISMEAR 1",
        "PLUGINS/STRUCTURE=T\nplugins { structure = F }",
        "invalid key = 3",
        "ENCUT = ! 300",
        "ENCUT = 300 EDIFF = 1e-5",
        "MAGMOM = 3*NaN",
        "ENCUT = 1D999",
        "MAGMOM = 2*1.0 \\",
        "MAGMOM = 2*1.0 \\  \n 3*0",
        "MAGMOM = 2*1.0 \\\n! missing",
        'WANNIER90_WIN = "unclosed',
        "PLUGINS { STRUCTURE=T",
        "ISPIN=2 }",
    ],
)
def test_incar_invalid_user_settings_are_rejected(invalid):
    with pytest.raises((ValueError, TypeError)):
        render_incar(invalid)


def test_kpoints_gamma_mesh_shorthand_and_shifted_monkhorst_pack():
    text = render_kpoints((3, 5, 1), title="odd mesh")
    assert text == "odd mesh\n0\nGamma\n3 5 1\n0 0 0\n"
    grid = {
        "mesh": np.array([2, 4, 6]),
        "scheme": "monkhorst-pack",
        "shift": (0.5, -0.25, 0),
        "title": "shifted",
    }
    assert render_kpoints(grid) == "shifted\n0\nMonkhorst-Pack\n2 4 6\n0.5 -0.25 0\n"
    assert render_kpoints(grid, title="override").startswith("override\n")
    assert grid["title"] == "shifted"


def test_explicit_points_preserve_coordinates_relative_weights_and_order():
    points = [[1.25, -0.5, 0], [0, 0, 0], [0.125, 0.25, 0]]
    opts = {"points": points, "weights": [3, 1.5, 0]}
    text = render_kpoints(opts, title="path")
    assert text == "path\n3\nReciprocal\n1.25 -0.5 0 3\n0 0 0 1.5\n0.125 0.25 0 0\n"
    assert all(len(point) == 3 for point in points)
    combined = np.column_stack([points, opts["weights"]])
    cartesian = render_kpoints({"points": combined, "coordinate_mode": "Cartesian"}, title="path")
    assert cartesian == text.replace("Reciprocal", "Cartesian")
    assert render_kpoints(text) == text


@pytest.mark.parametrize(
    "raw",
    [
        "mesh\r\n0 ! automatic\r\nGamma\r\n5  5  1",
        "mesh\n0\nM\n6 6 4\n0 0.5 0",
        "\n0\nAuto\n10\n",
        "generalized\n0\nReciprocal\n0.25 0 0\n0 0.25 0\n0 0 0.25\n0 0 0\n",
        "path\n21\nLine-mode\nFractional\n0 0 0 Γ\n0.5 0 0 X\n\n0.5 0 0 X\n0 0 0 Γ",
        "list\n2\nCartesian\n0 0 0 1\n1.0D-1 0.5 0 0 ! zero weight\n",
        "list\n1\nDirect\n0.5 0 0 2",
        "tetrahedra\n4\nR\n0 0 0 1\n1 0 0 2\n0 1 0 1\n0 0 1 3\nTetrahedra\n1 0.25\n2 1 2 3 4",
    ],
)
def test_custom_kpoints_text_is_preserved_including_labels_and_line_endings(raw):
    assert render_kpoints(raw) == raw
    assert render_kpoints(raw, title="new") == "new" + raw[len(raw.splitlines()[0]) :]


@pytest.mark.parametrize(
    "invalid",
    [
        {},
        (1, 2),
        (1, 0, 1),
        (1, 2.5, 1),
        (1, np.bool_(True), 1),
        {"mesh": (1, 2, 3), "points": []},
        {"mesh": (1, 1, 1), "shift": [0, np.nan, 0]},
        {"mesh": (1, 1, 1), "scheme": "invalid"},
        {"mesh": (1, 1, 1), "title": "first\nsecond"},
        {"mesh": (1, 1, 1), "weights": [1]},
        {"mesh": (1, 1, 1), "shfit": [0, 0, 0]},
        {"points": []},
        {"points": [[0, 0, 0]]},
        {"points": [[0, 0, 0]], "weights": [1, 2]},
        {"points": [[0, 0, 0, 1]], "weights": [1]},
        {"points": [[0, 0, 0, 1]], "coordinate_mode": "mesh"},
        {"points": [[0, np.inf, 0, 1]]},
        {"points": [[0, 0, 0, 0]]},
        {"points": [[0, 0, 0, -1]]},
        "bad\n0\nGamma\n1 -2 1",
        "bad\n0\nGamma\n1 2 1\n0 0",
        "bad\n2\nReciprocal\n0 0 0 1",
        "bad\n1\nReciprocal\n0 0 0 NaN",
        "bad\n1\nReciprocal\n0 0 0 1\n0 0 1 1",
        "bad\n1\nReciprocal\n0 0 0 1\nTetrahedra\n1 0.1\n2 1 2 3 4",
        "bad\n20\nLine-mode\nReciprocal\n0 0 0 Γ",
    ],
)
def test_invalid_kpoint_settings_are_rejected(invalid):
    with pytest.raises((ValueError, TypeError)):
        render_kpoints(invalid)
