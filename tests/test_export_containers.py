"""Native containers and duck-typed sources use the same writer plans."""

from pathlib import Path

import numpy as np
import pytest
from _helpers_export import watch_preparations

from molop import AutoFileParser, AutoMemoryParser
from molop.io import FileBundle, codec_registry
from molop.io.logic.cp2k.input.frame_models.CP2KInpFileFrame import CP2KInpFileFrameMemory
from molop.io.logic.cp2k.input.models.CP2KInpFile import CP2KInpFileDisk, CP2KInpFileMemory
from molop.io.logic.vasp.input.frame_models.INCARFileFrame import INCARFileFrameMemory
from molop.io.logic.vasp.input.frame_models.KPOINTSFileFrame import KPOINTSFileFrameMemory
from molop.io.logic.vasp.input.frame_models.VASPInputFileFrame import VASPInputFileFrameMemory
from molop.io.logic.vasp.input.models.INCARFile import INCARFileMemory
from molop.io.logic.vasp.input.models.KPOINTSFile import KPOINTSFileMemory
from molop.io.logic.vasp.input.models.VASPInputFile import VASPInputFileMemory
from molop.io.logic.vasp.structure.frame_models.VASPStructureFileFrame import POSCARFileFrameMemory
from molop.io.logic.vasp.structure.models.VASPStructureFile import (
    POSCARFileDisk,
    POSCARFileMemory,
    XDATCARFileDisk,
    XDATCARFileMemory,
)
from molop.io.logic.wavefunction.models.WavefunctionFile import (
    CubeFileDisk,
    CubeFileMemory,
    MoldenFileDisk,
    MoldenFileMemory,
    WFNFileDisk,
    WFNFileMemory,
)


DATA = Path(__file__).parent / "test_files"


def test_historical_writer_constructors_use_the_same_models_as_the_registry():
    from molop.io.logic.cp2k.input.models.CP2KInpFile import CP2KInputWriter
    from molop.io.logic.vasp.input.models.VASPInputFile import (
        INCARWriter,
        KPOINTSWriter,
        VASPInputWriter,
    )
    from molop.io.logic.vasp.structure.models.VASPStructureFile import POSCARWriter, XDATCARWriter

    for factory in (
        CP2KInputWriter,
        INCARWriter,
        KPOINTSWriter,
        VASPInputWriter,
        POSCARWriter,
        XDATCARWriter,
    ):
        adapter = factory()
        assert adapter == codec_registry.default_registry.resolve_writer(adapter.format_id)
        alias = factory(format_id="custom", priority=4)
        assert alias.format_id == "custom" and alias.priority == 4
        assert alias.file_cls is adapter.file_cls and alias.frame_cls is adapter.frame_cls


@pytest.mark.parametrize(
    "format_id,path,disk,memory",
    [
        ("cp2kinp", "cp2kinp/water.inp", CP2KInpFileDisk, CP2KInpFileMemory),
        ("cube", "pyscf/water_cube.cube", CubeFileDisk, CubeFileMemory),
        ("molden", "wavefunction/water.molden", MoldenFileDisk, MoldenFileMemory),
        ("poscar", "vasp_structure/POSCAR", POSCARFileDisk, POSCARFileMemory),
        ("wfn", "wavefunction/water.wfn", WFNFileDisk, WFNFileMemory),
        ("xdatcar", "vasp_structure/XDATCAR", XDATCARFileDisk, XDATCARFileMemory),
    ],
)
def test_native_reader_returns_the_registered_export_containers(format_id, path, disk, memory):
    source = DATA / path
    writer = codec_registry.default_registry.resolve_writer(format_id)
    assert writer.file_cls is disk and writer.frame_cls is disk._frame_type
    for file, model in (
        (AutoFileParser(source), disk),
        (AutoMemoryParser(source.read_bytes()), memory),
    ):
        assert type(file) is model
        assert all(type(frame) is model._frame_type for frame in file)
        # Record order, including the configuration number of a trajectory,
        # comes from the selected document.
        expected = file.format_transform(format_id, frame="all", return_report=True)
        assert expected.ok and expected.value == file._render(frame="all")
        for frame in file:
            assert frame._render() == frame.format_transform(format_id, return_report=True).value
        restored = AutoMemoryParser(expected.value, parser_detection=format_id)
        assert type(restored) is memory and len(restored) == len(file)
        for before, after in zip(file, restored, strict=True):
            assert before.atoms == after.atoms
            np.testing.assert_allclose(before.coords.m, after.coords.m, atol=1e-10)


@pytest.mark.parametrize(
    "target,frame_type,file_type,controls",
    [
        ("incar", INCARFileFrameMemory, INCARFileMemory, {"ISPIN": 2, "ENCUT": 410}),
        ("kpoints", KPOINTSFileFrameMemory, KPOINTSFileMemory, [4, 5, 6]),
    ],
)
def test_standalone_vasp_controls_need_no_geometry(target, frame_type, file_type, controls):
    empty = frame_type()
    assert empty.check_export(target).missing == (target,)
    settings = {target: controls}
    expected = empty.format_transform(target, **settings)
    frame = frame_type(**settings)
    file = file_type()
    file.append(frame)
    restored = frame_type.model_validate(frame.model_dump(round_trip=True))
    for source in (frame, file, restored):
        plan = source.check_export(target)
        assert plan.ok and not plan.warnings
        assert source.format_transform(plan) == expected == source._render()
    restored.charge = 1
    assert restored.check_export(target).warnings[0].fields == ("charge",)


@pytest.mark.parametrize("invalid", [True, 1.0, "1"])
def test_stored_sampling_and_keyword_sampling_share_validation(invalid):
    mesh = [invalid, 2, 3]
    frame = KPOINTSFileFrameMemory(kpoints=mesh)
    plan = frame.check_export("kpoints")
    assert not plan.ok and plan.failure == frame.check_export("kpoints", kpoints=mesh).failure
    frame.kpoints[0] = 1
    assert "1 2 3" in frame.format_transform(plan)


def test_calculation_without_geometry_still_reports_electronic_state():
    frame = VASPInputFileFrameMemory(incar={"NSW": 0})
    plan = frame.check_export("incar")
    assert not plan.warnings
    frame.model_chemistry.functional = "PBE"
    updated = frame.format_transform(plan, return_report=True)
    assert updated.warnings[0].fields == ("charge", "model_chemistry", "multiplicity")
    assert updated == frame.format_transform("incar", return_report=True)


def test_periodic_input_containers_can_exchange_cartesian_data():
    cp2k = CP2KInpFileFrameMemory(
        atoms=[14], coords=[[1, 0, 0]], cell=np.eye(3) * 4, pbc=(True,) * 3
    )
    vasp = POSCARFileFrameMemory(periodic_structure=cp2k.periodic_structure)
    assert vasp._render() == cp2k.format_transform("poscar")
    controls = {"method": "PBE", "basis_set": "DZVP", "potential": "GTH-PBE"}
    assert cp2k._render(**controls) == vasp.format_transform("cp2kinp", **controls)
    assert vasp._render().startswith("MolOP\n")
    empty_title = vasp._render(title="")
    assert AutoMemoryParser(empty_title, parser_detection="poscar")._render() == empty_title


@pytest.mark.parametrize("strict", [False, True])
def test_vasp_directory_reuses_its_component_containers_and_active_sampling(strict):
    frame = VASPInputFileFrameMemory(
        atoms=[14],
        coords=[[0, 0, 0]],
        cell=np.eye(3) * 4,
        pbc=(True,) * 3,
        selective_dynamics=[(True, False, True)],
        incar={"ENCUT": 375},
        kpoints=[2, 3, 4],
    )
    file = VASPInputFileMemory()
    file.append(frame)
    projected = frame.periodic_structure.format_transform(
        "vaspinp", incar=frame.incar, kpoints=frame.kpoints, return_report=True
    )
    components = {
        name: frame.format_transform(name.lower(), return_report=True).value
        for name in ("POSCAR", "INCAR", "KPOINTS")
    }
    for source in (frame, file):
        with pytest.warns(RuntimeWarning, match="Supply a local POTCAR"):
            bundle = source._render()
        assert isinstance(bundle, FileBundle) and dict(bundle) == components
        assert bundle == projected.value

    with watch_preparations() as checks:
        plan = file.check_export("vaspinp", strict=strict)
        assert plan.ok and plan.writer_modes == ("mesh",)
        assert [w.code for w in plan.warnings] == ["missing_potcar"]
        assert dict(file.format_transform(plan, return_report=True).value) == components
        frame.incar["KSPACING"] = 0.25
        spaced = file.format_transform(plan, return_report=True)
        assert spaced.writer_modes == ("spacing",) and "KPOINTS" not in spaced.value
        frame.kpoints[0] = 7
        assert file.format_transform(plan, return_report=True) == spaced
        assert checks.call_count == 2
        del frame.incar["KSPACING"]
        restored = file.format_transform(plan, return_report=True)
        assert restored.writer_modes == ("mesh",) and "7 3 4" in restored.value["KPOINTS"]
        assert checks.call_count == 3
