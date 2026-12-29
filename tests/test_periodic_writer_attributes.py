"""Periodic writers consume geometry and settings independently of the source class."""

from copy import deepcopy
from types import SimpleNamespace

import numpy as np
import pytest
from _helpers_export import File

from molop import AutoTextParser, PeriodicCell
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.codec_registry import write_frame
from molop.unit import atom_ureg


class Frame(FrameFormatTransformMixin, SimpleNamespace):
    @property
    def rdmol(self):
        raise AssertionError("A geometry export should never ask for a graph")


BOX = np.array([[5.0, 0, 0], [0.5, 6.0, 0], [0, -0.5, 7.0]])
COORDS = np.array([[0.1, -1.0, 0], [6.1, 1.0, 2.4]])
PARTIAL = (True, False, True)
DFT = {"method": "PBE", "basis_set": "DZVP-MOLOPT-SR-GTH", "potential": "GTH-PBE"}


def _losses(outcome):
    assert outcome.ok, outcome.failure
    return {field for w in outcome.warnings if w.code == "information_loss" for field in w.fields}


@pytest.mark.parametrize("target", ["cp2kinp", "poscar", "xdatcar"])
@pytest.mark.parametrize("units", ["list", "array", "quantity"])
def test_geometry_attributes_supply_ordered_sites_and_cell(target, units):
    sites = {
        "list": {"atom_symbols": ["Li", "H"], "coords": COORDS.tolist()},
        "array": {"atoms": np.array([3, 1]), "coords": COORDS.copy()},
        "quantity": {
            "atom_symbols": np.array(["Li", "H"]),
            "coords": (COORDS * atom_ureg.angstrom).to("bohr"),
        },
    }[units]
    cell = PeriodicCell(vectors=BOX)
    cell.vectors.ito("nm")
    options = {"structure_only": True} if target == "cp2kinp" else {}
    frame = Frame(cell=cell, **sites)
    check = frame.check_export(target, **options)
    assert not _losses(check)
    assert "default_periodicity" not in {w.code for w in check.warnings}
    rendered = frame.format_transform(target, return_report=True, **options)
    assert rendered.ok and rendered.warnings == check.warnings
    assert rendered.value == write_frame(target, SimpleNamespace(**vars(frame)), **options)
    restored = AutoTextParser(rendered.value)[0]
    assert restored.atoms == [3, 1] and restored.pbc == (True, True, True)
    np.testing.assert_allclose(restored.coords.m, COORDS, atol=1e-14)
    np.testing.assert_allclose(restored.cell.m, BOX)
    assert cell.vectors.units == atom_ureg.nm


@pytest.mark.parametrize("coords", [COORDS.tolist(), COORDS, COORDS * 0.1 * atom_ureg.nm])
def test_unboxed_cp2k_templates_keep_units_and_do_not_create_a_cell(coords):
    frame = Frame(atoms=np.array([3, 1]), coords=coords)
    assert frame.check_export("cp2kinp", **DFT).missing == ("cell",)
    result = frame.format_transform("cp2kinp", structure_only=True, return_report=True)
    assert result.ok and [w.code for w in result.warnings] == ["structure_only"]
    restored = AutoTextParser(result.value)[0]
    assert restored.cell is restored.pbc is None
    np.testing.assert_allclose(restored.coords.m, COORDS)


@pytest.mark.parametrize("cell", [None, BOX])
def test_missing_and_invalid_sites_are_distinct_in_templates(cell):
    options = {"structure_only": True, "cell": cell}
    host = Frame(coords=[[1, 2, 3]])
    assert host.check_export("cp2kinp", **options).missing == ("atoms",)
    host.atom_symbols = ["C"]
    for absent in (None, [], np.empty((0, 3)), np.empty((1, 0))):
        host.coords = absent
        assert host.check_export("cp2kinp", **options).missing == ("coords",)
    for invalid in (COORDS, [[1.0, np.inf, 0]], COORDS[:1] * atom_ureg.second):
        host.coords = invalid
        assert host.check_export("cp2kinp", **options).failure.code == "writer_error"


@pytest.mark.parametrize("nested", [True, False])
def test_periodicity_follows_the_cell_and_explicit_overrides(nested):
    frame = Frame(atom_symbols=["Li", "H"], coords=COORDS)
    if nested:
        frame.cell = PeriodicCell(vectors=BOX, pbc=PARTIAL)
    else:
        frame.cell, frame.pbc = BOX, np.array(PARTIAL)
    for target in ("poscar", "xdatcar"):
        assert _losses(frame.check_export(target)) == {"pbc"}
    for options in ({"structure_only": True}, DFT):
        result = frame.format_transform("cp2kinp", cell=BOX * 2, return_report=True, **options)
        assert _losses(result) == {"cell"}
        assert "default_periodicity" not in {w.code for w in result.warnings}
        restored = AutoTextParser(result.value)[0]
        assert restored.pbc == PARTIAL
        np.testing.assert_allclose(restored.cell.m, BOX * 2)
        np.testing.assert_allclose(restored.coords.m, COORDS)
        change = frame.format_transform(
            "cp2kinp",
            cell=PeriodicCell(vectors=BOX),
            pbc=(False,) * 3,
            return_report=True,
            **options,
        )
        assert _losses(change) == {"pbc"}
        assert AutoTextParser(change.value)[0].pbc == (False, False, False)


def test_unknown_cell_axes_are_never_inferred_from_a_matrix_override():
    source = Frame(
        atom_symbols=["Li", "H"], coords=COORDS, cell=PeriodicCell(vectors=BOX, pbc=None)
    )
    assert source.check_export("cp2kinp", cell=BOX, **DFT).missing == ("pbc",)
    template = source.format_transform("cp2kinp", structure_only=True, cell=BOX, return_report=True)
    assert _losses(template) == {"pbc"}
    assert "default_periodicity" in {w.code for w in template.warnings}
    assert "! Unknown cell periodicity." in template.value


@pytest.mark.parametrize("target", ["cp2kinp", "poscar", "xdatcar"])
def test_only_selected_frames_are_read_and_reported(target):
    cell = PeriodicCell(vectors=BOX)
    source = File(
        frames=[
            Frame(atoms=[3, 1], coords=COORDS, cell=cell, comments="first"),
            Frame(charge=-1, multiplicity=2, selective_dynamics=[(False,) * 3]),
            Frame(
                atom_symbols=["Li", "H"],
                coords=COORDS + 1,
                cell=cell,
                comments="last",
                coordinate_mode=None,
                frame_id=None,
            ),
        ]
    )
    options = {"structure_only": True} if target == "cp2kinp" else {}
    options.update(frame=[-1, 0], embed_in_one_file=target != "poscar")
    result = source.format_transform(target, return_report=True, **options)
    assert not _losses(result) and result.frame_indices == (2, 0)
    assert result.warnings == source.check_export(target, **options).warnings
    if target == "poscar":
        frames = [AutoTextParser(part)[0] for part in result.value]
    else:
        frames = list(AutoTextParser(result.value))
    if target == "xdatcar":
        assert [frame.configuration_index for frame in frames] == [3, 1]
    if target != "cp2kinp":
        assert [frame.comments.first_text(kind="title") for frame in frames] == ["last", "first"]
    np.testing.assert_allclose(frames[0].coords.m, COORDS + 1, atol=1e-14)
    np.testing.assert_allclose(frames[1].coords.m, COORDS, atol=1e-14)


def test_cp2k_explicit_unknown_state_requires_input_but_standalone_defaults_remain():
    frame = Frame(atom_symbols=["H"], coords=[[0, 0, 0]], cell=PeriodicCell(vectors=BOX))
    default = AutoTextParser(frame.format_transform("cp2kinp", **DFT))[0]
    assert (default.charge, default.multiplicity) == (0, 2)
    frame.charge = frame.multiplicity = None
    assert frame.check_export("cp2kinp", **DFT).missing == ("charge", "multiplicity")
    assert frame.check_export("cp2kinp", charge=1, **DFT).missing == ("multiplicity",)
    assert frame.check_export("cp2kinp", multiplicity=1, **DFT).missing == ("charge",)
    text = frame.format_transform("cp2kinp", structure_only=True)
    assert "CHARGE" not in text and "MULTIPLICITY" not in text
    text = frame.format_transform("cp2kinp", charge=1, multiplicity=1, **DFT)
    explicit = AutoTextParser(text)[0]
    assert (explicit.charge, explicit.multiplicity) == (1, 1)
    assert frame.charge is frame.multiplicity is None


def test_native_sections_supply_controls_without_a_duplicate_chemistry_model():
    original = AutoTextParser(
        "&GLOBAL\n PROJECT molecule\n RUN_TYPE GEO_OPT\n&END\n"
        "&FORCE_EVAL\n &DFT\n CHARGE -1\n MULTIP 2\n UKS TRUE\n"
        "&XC\n &XC_FUNCTIONAL PBE\n &END\n &END\n &END\n"
        "&SUBSYS\n &CELL\n ABC 5 6 7\n PERIODIC XZ\n MULTIPLE_UNIT_CELL 2 1 1\n &END\n"
        "&KIND lithium\n ELEMENT Li\n BASIS_SET DZVP\n &END\n"
        "&COORD\n lithium 1 2 3\n H 2 3 4\n &END\n &END\n &END\n"
    )[0]
    controls = deepcopy(original.cp2k_sections)
    frame = Frame(
        cp2k_sections=tuple(controls), atom_symbols=original.atom_symbols, coords=original.coords.m
    )
    assert frame.format_transform("cp2kinp") == original.format_transform("cp2kinp")
    template = frame.format_transform("cp2kinp", structure_only=True, return_report=True)
    assert _losses(template) == {"cp2k_sections", "run_type"}
    restored = AutoTextParser(template.value)[0]
    assert (restored.charge, restored.multiplicity, restored.pbc) == (-1, 2, PARTIAL)
    assert restored.kind_labels == original.kind_labels
    np.testing.assert_allclose(restored.cell.m, original.cell.m)
    frame.cell = original.cell.m
    frame.model_chemistry = None
    assert frame.format_transform("cp2kinp") == original.format_transform("cp2kinp")
    change = frame.format_transform(
        "cp2kinp", charge=0, multiplicity=1, run_type="ENERGY", return_report=True
    )
    assert _losses(change) == {"charge", "multiplicity", "run_type"}
    copy = AutoTextParser(change.value)[0]
    assert (copy.charge, copy.multiplicity, copy.run_type) == (0, 1, "ENERGY")
    assert copy.model_chemistry.functional == "PBE" and copy.kind_labels == ["lithium", "H"]
    assert controls == original.cp2k_sections
