"""Keep declared extended XYZ lattice vectors distinct from a guessed box."""

import numpy as np
import pytest
from rdkit import Chem

from molop import AutoFileParser, AutoTextParser, PeriodicCell
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_exceptions import FormatMismatchError, MissingExportData
from molop.io.logic.coords.parsers.XYZFileParser import XYZFileParserMemory


CELL = [[4.0, 0.0, 0.0], [-0.5, 5.0, 0.0], [0.75, 0.15, 6.0]]
LATTICE = 'Lattice="4 0 0 -0.5 5 0 0.75 0.15 6"'
XYZ = (
    f'2\n{LATTICE} Properties=species:S:1:forces:R:3:pos:R:3 pbc="T F T"\n'
    "Na 98 99 100 0.2 0.3 0.4\nCl 12 15 17 1.1 1.2 1.3\n"
)


def _losses(result):
    assert result.ok, result.failure
    return {name for w in result.warnings if w.code == "information_loss" for name in w.fields}


@pytest.mark.parametrize("has_atoms", [False, True])
def test_xyz_reports_only_the_missing_geometry_fields(tmp_path, has_atoms):
    molecule = Molecule.from_rdmol(Chem.MolFromSmiles("CCO")) if has_atoms else Molecule()
    assert molecule.coords.shape == (0, 3)
    dest = tmp_path / "geometry.xyz"
    dest.write_text("previous")
    options = {"file_path": dest, "write_to_disk": True}
    check = molecule.check_export("xyz", **options)
    assert check.failure.code == "missing_data"
    assert check.missing == (("coords",) if has_atoms else ("atoms", "coords"))
    assert check == molecule.format_transform("xyz", return_report=True, **options)
    with pytest.raises(MissingExportData) as caught:
        molecule.format_transform("xyz", **options)
    assert caught.value.fields == check.missing
    assert dest.read_text() == "previous"
    if has_atoms:
        assert molecule.format_transform("smi") == "CCO"
        assert molecule.rdmol.GetNumConformers() == 0


@pytest.mark.parametrize("target", ["xyz", "poscar", "xdatcar", "cp2kinp"])
@pytest.mark.parametrize("api", ["file", "frame"])
def test_declared_xyz_lattice_reaches_periodic_writers(tmp_path, target, api):
    path = tmp_path / "snapshot.xyz"
    path.write_text(XYZ)
    source = AutoFileParser(path)
    frame = source[0]
    assert frame.comment == XYZ.splitlines()[1]
    payload = frame.model_dump(round_trip=True)
    assert type(frame).model_validate(payload).periodic_cell == frame.periodic_cell
    assert frame.periodic_cell == PeriodicCell(vectors=CELL, pbc=(True, False, True))
    np.testing.assert_equal(frame.periodic_structure.coords.m, [[0.2, 0.3, 0.4], [1.1, 1.2, 1.3]])
    model = source if api == "file" else frame
    options = {"structure_only": True} if target == "cp2kinp" else {}
    check = model.check_export(target, **options)
    result = model.format_transform(target, return_report=True, **options)
    assert result.ok and check.warnings == result.warnings
    copy = AutoTextParser(result.value)[0]
    assert copy.atoms == frame.atoms
    np.testing.assert_allclose(copy.coords.m, frame.coords.m, rtol=0, atol=1e-12)
    np.testing.assert_equal(copy.cell.m, CELL)
    if target in {"poscar", "xdatcar"}:
        assert copy.pbc == (True, True, True) and _losses(result) == {"pbc"}
    else:
        assert copy.pbc == frame.pbc and _losses(result) == set()


def test_xyz_cell_and_axis_edits_update_only_the_declared_metadata():
    comment = 'note="old Lattice=ignored pbc=F"'
    source = AutoTextParser(XYZ.replace(LATTICE, comment + " " + LATTICE))
    frame = source[0]
    frame.periodic_cell = PeriodicCell(vectors=np.diag([5, 6, 7]), pbc=(False, True, True))
    frame.cell.m[0, 1] = -2.5
    result = source.format_transform("xyz", return_report=True)
    assert not _losses(result)
    assert comment in result.value and LATTICE not in result.value
    assert "Properties=species:S:1:pos:R:3" in result.value
    assert AutoTextParser(result.value)[0].periodic_cell == frame.periodic_cell
    assert LATTICE in frame.comment
    plain = frame.format_transform("xyz", comment="new title", return_report=True)
    assert _losses(plain) == {"cell", "pbc"} and not hasattr(AutoTextParser(plain.value)[0], "cell")
    changed = frame.format_transform("xyz", comment=LATTICE, return_report=True)
    assert _losses(changed) == {"cell", "pbc"}
    assert AutoTextParser(changed.value)[0].periodic_cell == PeriodicCell(vectors=CELL)
    frame.cell = None
    assert AutoTextParser(frame.format_transform("xyz"))[0].cell is None


def test_xyz_declarations_do_not_leak_to_other_frames_or_turn_prose_into_a_box():
    docs = [
        LATTICE,
        'note="past Lattice=bad pbc=T" nonpbc=T',
        "pbc=F",
        '"Lattice" = [[4,0,0],[-0.5,5,0],[0.75,0.15,6]] pbc=[true,false,true]',
        "'Lattice'='4 0 0 -5D-1 5 0 .75 .15 6' pbc='F T F'",
    ]
    file = AutoTextParser("".join(f"1\n{line}\nHe 0 0 0\n" for line in docs))
    assert file[0].periodic_cell == PeriodicCell(vectors=CELL)
    assert not hasattr(file[1], "cell") and not hasattr(file[1], "pbc")
    assert file[2].cell is None and file[2].pbc == (False,) * 3
    assert (
        file[1].check_export("poscar").missing
        == file[2].check_export("xdatcar").missing
        == ("cell",)
    )
    assert file[3].periodic_cell == PeriodicCell(vectors=CELL, pbc=(True, False, True))
    assert file[4].periodic_cell == PeriodicCell(vectors=CELL, pbc=(False, True, False))
    reread = AutoTextParser(file.format_transform("xyz", frame="all"))
    for before, after in zip(file, reread, strict=True):
        assert type(before) is type(after)
        assert getattr(before, "periodic_cell", None) == getattr(after, "periodic_cell", None)
        assert getattr(before, "pbc", None) == getattr(after, "pbc", None)


def test_mixed_xyz_disk_trajectory_selects_the_model_per_frame(tmp_path):
    path = tmp_path / "mixed.xyz"
    path.write_text("1\nplain\nO 0 0 0\n" + XYZ + "1\nplain\nH 0 0 0\n")
    job = AutoFileParser(path, capture_source_evidence=True)
    assert not hasattr(job[0], "periodic_cell")
    assert not hasattr(job[2], "periodic_bonds")
    assert job[1].periodic_structure.cell == PeriodicCell(vectors=CELL, pbc=(True, False, True))
    assert job.check_export("poscar", frame=1).ok
    assert job.check_export("poscar", frame=2).missing == ("cell",)
    assert not hasattr(AutoFileParser(path, only_last_frame=True)[0], "pbc")


@pytest.mark.parametrize("note", ["{old pbc=T Properties=bad}", "[old Lattice=bad pbc=T]"])
def test_bracketed_metadata_cannot_change_xyz_boundaries(note):
    frame = AutoTextParser(f'1\nnote={note} {LATTICE} pbc="1 0 1"\nHe 0 0 0\n')[0]
    assert frame.pbc == (True, False, True)
    frame.pbc = (False, True, False)
    out = frame.format_transform("xyz")
    assert f"note={note}" in out and AutoTextParser(out)[0].pbc == frame.pbc


def test_ase_slab_keeps_coordinates_without_inventing_a_third_lattice_vector():
    axes = 'Lattice="2 0 0 1 3 0 0 0 0" pbc="T T F"'
    with pytest.warns(RuntimeWarning, match="zero nonperiodic vector"):
        frame = XYZFileParserMemory().parse(f"1\n{axes}\nHe 0 0 0\n")[0]
    assert frame.periodic_cell is None and frame.pbc == (True, True, False)
    assert frame.check_export("poscar").missing == ("cell",)
    assert axes in frame.format_transform("xyz")
    result = frame.format_transform("cp2kinp", cell=CELL, structure_only=True)
    assert AutoTextParser(result)[0].periodic_cell == PeriodicCell(vectors=CELL, pbc=frame.pbc)
    frame.pbc = (False, True, False)
    changed = frame.format_transform("xyz", return_report=True)
    assert not _losses(changed)
    assert axes.split(" pbc=")[0] in changed.value and 'pbc="F T F"' in changed.value
    replaced = frame.format_transform("xyz", comment="slab", return_report=True)
    assert _losses(replaced) == {"cell", "pbc"}
    frame.pbc = (False, True, True)
    with pytest.raises(FormatMismatchError, match="zero XYZ Lattice vector"):
        frame.format_transform("xyz")


@pytest.mark.parametrize(
    "bad",
    [
        f"{LATTICE} {LATTICE}",
        'Lattice="2 0 0 1 0 0 0 0 1"',
        'Lattice="1 0 0 0 1 0 0 0 NaN"',
        'Lattice="1 0 0 0 1 0 0 0 1',
        'Lattice="1 0 0 0 1 0 0 0 1"trailing',
        'Lattice="1 0 0 0 1 0 0 0"',
        "Lattice=[[1,2],[3,4,5],[6,7,8,9]]",
        'pbc="T F"',
        'pbc="T Y T"',
        "pbc=T pbc=F",
    ],
)
def test_invalid_xyz_cell_cannot_be_silently_reused_on_export(bad):
    with pytest.raises(FormatMismatchError, match="Lattice|pbc"):
        XYZFileParserMemory().parse(f"1\n{bad}\nC 0 0 0\n")
    frame = AutoTextParser(XYZ)[0]
    with pytest.raises(FormatMismatchError, match="Lattice|pbc"):
        frame.format_transform("xyz", comment=bad)
