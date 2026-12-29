"""VASP controls register independently and through the historical package entry point."""

import pytest

from molop.io.codec_registry import Registry
from molop.io.codecs.catalog import load_builtin_codecs
from molop.io.logic.vasp.input.models import INCARFile, KPOINTSFile, VASPInputFile


@pytest.mark.parametrize(
    "module, target, disk, memory, settings, expected",
    [
        (
            INCARFile,
            "incar",
            INCARFile.INCARFileDisk,
            INCARFile.INCARFileMemory,
            {"incar": {"ENCUT": 410}},
            "ENCUT = 410\n",
        ),
        (
            KPOINTSFile,
            "kpoints",
            KPOINTSFile.KPOINTSFileDisk,
            KPOINTSFile.KPOINTSFileMemory,
            {"kpoints": {"mesh": [2, 3, 4], "title": "grid"}},
            "grid\n0\nGamma\n2 3 4\n0 0 0\n",
        ),
    ],
)
def test_standalone_control_registers_only_its_own_models(
    module, target, disk, memory, settings, expected
):
    registry = Registry(autoload_defaults=False)
    module.register(registry)
    assert registry.get_supported_writer_formats() == [target]
    assert not registry._readers_by_format
    factory = getattr(module, target.upper() + "Writer")
    assert factory is getattr(VASPInputFile, target.upper() + "Writer")
    assert factory() == registry.resolve_writer(target)
    assert factory.file_cls is disk
    assert registry.resolve_writer(target, domain="frame").frame_cls is disk._frame_type
    for file_cls in (disk, memory):
        frame = file_cls._frame_type(**settings)
        file = file_cls()
        file.append(frame)
        assert registry.write_frame(target, frame) == frame._render() == expected
        assert registry.write(target, file) == file._render() == factory().write(file) == expected


@pytest.mark.parametrize("catalog_first", [False, True])
def test_control_and_directory_registration_are_idempotent_in_either_order(catalog_first):
    registry = Registry(autoload_defaults=False)
    if catalog_first:
        load_builtin_codecs(registry)
    INCARFile.register(registry)
    VASPInputFile.register(registry)
    KPOINTSFile.register(registry)
    VASPInputFile.register(registry)
    load_builtin_codecs(registry)
    for target in ("incar", "kpoints", "vaspinp"):
        assert sorted(spec.domain for spec in registry._writers_by_format[target]) == [
            "file",
            "frame",
        ]


def test_legacy_directory_registration_uses_the_standalone_controls(tmp_path):
    registry = Registry(autoload_defaults=False)
    VASPInputFile.register(registry)
    assert registry.get_supported_writer_formats() == ["incar", "kpoints", "vaspinp"]
    assert registry.resolve_writer("vaspinp") == VASPInputFile.VASPInputWriter()
    potcar = tmp_path / "POTCAR"
    potcar.write_bytes(b"PAW_PBE Si synthetic\nEnd of Dataset\n")
    for file_cls in (VASPInputFile.VASPInputFileDisk, VASPInputFile.VASPInputFileMemory):
        frame = file_cls._frame_type(
            atoms=[14],
            coords=[[0, 0, 0]],
            cell=[[3, 0, 0], [0, 4, 0], [0, 0, 5]],
            pbc=(True, True, True),
            incar={"ENCUT": 410},
            kpoints=[2, 3, 4],
        )
        file = file_cls()
        file.append(frame)
        bundle = registry.write("vaspinp", file, potcar=potcar)
        assert bundle == registry.write_frame("vaspinp", frame, potcar=potcar)
        assert bundle == file._render(potcar=potcar) == frame._render(potcar=potcar)
        assert bundle["INCAR"] == registry.write_frame("incar", frame)
        assert bundle["KPOINTS"] == registry.write_frame("kpoints", frame)
        assert bundle["POTCAR"] == potcar.read_bytes()
