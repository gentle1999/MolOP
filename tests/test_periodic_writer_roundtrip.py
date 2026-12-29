"""Round trips through the public periodic readers and writers."""

from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoTextParser, PeriodicCell, PeriodicStructure
from molop.io import codec_registry
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"
READERS = {
    "cp2kinp": DATA / "cp2kinp/water.inp",
    "cp2kout": DATA / "cp2kout/water.out",
    "poscar": DATA / "vasp_structure/POSCAR",
    "xdatcar": DATA / "vasp_structure/XDATCAR",
    "vaspout": DATA / "vasp_output/OUTCAR",
    "vasprun": DATA / "vasp_output/vasprun.xml",
}
WRITERS = ("cp2kinp", "poscar", "xdatcar")
DFT = {"method": "PBE", "basis_set": "DZVP-MOLOPT-SR-GTH", "potential": "GTH-PBE"}
FULL = (True, True, True)


def _losses(report) -> set[str]:
    assert report.ok, report.failure
    return {
        name for item in report.warnings if item.code == "information_loss" for name in item.fields
    }


def _assert_geometry(original, copy):
    assert original.atoms == copy.atoms
    for a, b in ((original.cell.vectors, copy.cell.vectors), (original.coords, copy.coords)):
        np.testing.assert_allclose(a.m_as("angstrom"), b.m_as("angstrom"), rtol=0, atol=1e-10)
    # A writer must not silently wrap an ion outside the reference cell.
    np.testing.assert_allclose(
        original.fractional_coords, copy.fractional_coords, rtol=0, atol=1e-10
    )


@pytest.mark.parametrize("target", WRITERS)
@pytest.mark.parametrize("reader", READERS)
def test_periodic_last_frame_roundtrip_and_loss_report(reader, target):
    job = AutoFileParser(READERS[reader], capture_source_evidence=True)
    frame = job[-1]
    before = frame.periodic_structure
    options = {}
    if target == "cp2kinp" and reader != "cp2kinp":
        options.update(DFT)
        if before.pbc is None:
            options["pbc"] = FULL

    preview = job.check_export(target, **options)
    rendered = job.format_transform(target, return_report=True, **options)
    lost = _losses(preview)
    assert _losses(rendered) == _losses(frame.check_export(target, **options)) == lost
    assert preview.frame_indices == rendered.frame_indices == (len(job) - 1,)
    assert preview.value is None and preview.status == "ready"
    assert rendered.status == "rendered"
    assert "cell" not in lost
    if target != "cp2kinp":
        assert ("pbc" in lost) == (before.pbc is None)
    if reader in {"vaspout", "vasprun", "cp2kout"}:
        assert {"energies", "forces"} <= lost
    if reader == "cp2kinp" and target != "cp2kinp":
        assert "model_chemistry" in lost
    if reader == "poscar":
        assert ("selective_dynamics" in lost) == (target != "poscar")

    for text in dict.fromkeys((rendered.value, frame.format_transform(target, **options))):
        result = AutoTextParser(text)
        assert result.source_format == target and len(result) == 1
        restored = result[0]
        crystal = restored.periodic_structure
        _assert_geometry(before, crystal)
        assert crystal.pbc == FULL
        assert crystal.selective_dynamics == (
            before.selective_dynamics if target == "poscar" else None
        )
        if target == "cp2kinp":
            assert restored.model_chemistry.functional == DFT["method"]
            assert restored.model_chemistry.basis_set == DFT["basis_set"]
            assert restored.kind_labels == frame.atom_symbols
        if reader == target == "xdatcar":
            assert restored.configuration_index == frame.configuration_index == 9
        assert getattr(restored, "energies", None) is None
        assert getattr(restored, "forces", None) is None
        assert restored.bonds == [] and restored.topology_reconstruction_status is None

    assert frame.periodic_structure == before
    assert all(f.bonds == [] and f.topology_reconstruction_status is None for f in job)


@pytest.mark.parametrize("target", WRITERS)
def test_periodic_structure_disk_roundtrip_recovers_the_image_graph(tmp_path, target):
    # Repeated species are not adjacent. Two H-O edges have different image
    # indices, and the outer two sites are outside the reference cell.
    cutoff = 1.1 * atom_ureg.angstrom
    source = PeriodicStructure.from_fractional(
        cell=PeriodicCell(vectors=[[2, 0, 0], [0.5, 5, 0], [-0.2, 0.4, 6]]),
        atoms=["H", "O", "H"],
        fractional_coords=[[-0.15, 0.25, 0.3], [0.35, 0.25, 0.3], [1.1, 0.25, 0.3]],
        kind_labels=["H1", "Ow", "H2"],
        selective_dynamics=[(True, False, False), (False, True, False), (False, False, True)],
        site_properties={"tag": ["left", "middle", "right"]},
    ).with_inferred_bonds(cutoff=cutoff)
    assert len(source.periodic_bonds) == 4 and source.topology.dimensionality == 1
    original = source.model_dump_json(round_trip=True)
    options = DFT if target == "cp2kinp" else {}
    destination = tmp_path / "structure"
    preview = source.check_export(target, file_path=destination, **options)
    lost = _losses(preview)
    assert not list(tmp_path.iterdir())
    assert {"periodic_bonds", "site_properties"} <= lost
    assert ("kind_labels" in lost) == (target != "cp2kinp")
    assert ("selective_dynamics" in lost) == (target != "poscar")
    written = source.format_transform(
        target, file_path=destination, write_to_disk=True, return_report=True, **options
    )
    assert _losses(written) == lost and written.status == "written"
    assert written.output_paths == preview.output_paths
    (path,) = written.output_paths
    assert Path(path).read_text(encoding="utf-8") == written.value
    result = AutoFileParser(path)
    assert result.source_format == target
    frame = result[0]
    crystal = frame.periodic_structure
    _assert_geometry(source, crystal)
    assert crystal.pbc == source.pbc
    assert crystal.kind_labels == (source.kind_labels if target == "cp2kinp" else None)
    assert crystal.selective_dynamics == (source.selective_dynamics if target == "poscar" else None)
    assert crystal.periodic_bonds == () and not crystal.site_properties
    assert frame.infer_periodic_bonds(cutoff=cutoff) == source.periodic_bonds
    assert frame.periodic_topology == source.topology
    assert frame.bonds == [] and frame.topology_reconstruction_status is None
    assert source.model_dump_json(round_trip=True) == original


@pytest.mark.parametrize("target", WRITERS)
def test_cp2k_partial_periodicity_and_kind_identity_through_registry(target):
    template = READERS["cp2kinp"].read_text(encoding="utf-8")
    raw = (
        template.replace("ABC 7.0 8.0 9.0", "ABC 7.0 8.0 9.0\n      PERIODIC XZ")
        .replace("O 0.0 0.0 0.1", "Ow 0.0 0.0 0.1")
        .replace("&KIND O", "&KIND Ow\n      ELEMENT O")
    )
    job = AutoTextParser(raw)
    before = job[0].periodic_structure
    assert before.pbc == (True, False, True) and before.kind_labels == ("Ow", "H", "H")
    lost = _losses(job.check_export(target))
    text = codec_registry.write(target, job)
    copy = AutoTextParser(text)[0]
    _assert_geometry(before, copy.periodic_structure)
    if target == "cp2kinp":
        assert {"pbc", "kind_labels", "model_chemistry"}.isdisjoint(lost)
        assert copy.pbc == before.pbc and copy.kind_labels == job[0].kind_labels
        assert copy.project_name == "water" and copy.run_type == "ENERGY_FORCE"
        assert copy.model_chemistry == job[0].model_chemistry
        assert "CUTOFF 180" in text and "MAX_SCF 40" in text
    else:
        assert {"pbc", "kind_labels", "model_chemistry"} <= lost
        assert copy.pbc == FULL and copy.periodic_structure.kind_labels is None
        rebuilt = AutoTextParser(codec_registry.write_frame("cp2kinp", copy, **DFT))[0]
        _assert_geometry(before, rebuilt.periodic_structure)
        assert rebuilt.pbc == FULL and rebuilt.kind_labels == ["O", "H", "H"]


@pytest.mark.parametrize("target", WRITERS)
def test_explicit_output_cell_does_not_promote_the_molecular_source(tmp_path, target):
    frame = AutoTextParser("2\nhydrogen\nH 0 0 0\nH 0 0 0.74\n")[0]
    options = DFT if target == "cp2kinp" else {}
    failed = frame.check_export(target, file_path=tmp_path / "out", **options)
    assert not failed.ok and "cell" in failed.missing
    assert not list(tmp_path.iterdir())
    cell = PeriodicCell(vectors=np.diag([4, 5, 6]))
    copy = AutoTextParser(frame.format_transform(target, cell=cell, **options))[0]
    assert copy.atoms == frame.atoms and copy.pbc == FULL
    np.testing.assert_allclose(copy.cell.m, cell.vectors.m)
    np.testing.assert_allclose(copy.coords.m, frame.coords.m)
    assert frame.bonds == [] and frame.topology_reconstruction_status is None
    assert not hasattr(frame, "cell") and not hasattr(frame, "periodic_bonds")


@pytest.mark.parametrize("target", WRITERS)
def test_export_warns_about_both_graphs_without_touching_the_supplied_molecule(target):
    source = AutoFileParser(READERS["cp2kinp"])[0]
    fields = source.model_dump(round_trip=True)
    fields.update(
        bonds=[(0, 1, 1, 0), (0, 2, 1, 0)], formal_charges=[0] * 3, formal_num_radicals=[0] * 3
    )
    frame = type(source).model_validate(fields)
    assert frame.rdmol.GetNumBonds() == 2
    periodic = frame.infer_periodic_bonds(cutoff=1.1)
    assert frame.topology_reconstruction_status == "provided"
    graph_keys = {"bonds", "topology_v3000_molblock"}
    graph = frame.model_dump(round_trip=True, include=graph_keys)
    rendered = frame.format_transform(target, return_report=True)
    assert {"bonds", "periodic_bonds"} <= _losses(rendered)
    rebuilt = AutoTextParser(rendered.value)[0]
    assert rebuilt.bonds == [] and not rebuilt.periodic_bonds
    assert rebuilt.infer_periodic_bonds(cutoff=1.1) == periodic
    assert rebuilt.bonds == [] and rebuilt.topology_reconstruction_status is None
    assert frame.periodic_bonds == periodic
    assert frame.model_dump(round_trip=True, include=graph_keys) == graph
