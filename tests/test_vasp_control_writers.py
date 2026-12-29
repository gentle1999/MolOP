"""Public VASP control exports use native settings without requiring a geometry."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from _helpers_export import File

from molop import AutoFileParser
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_registry import get_writer_requirements, write, write_frame
from molop.io.logic.vasp.input.models.VASPInputFile import resolve_incar, resolve_kpoints


DATA = Path(__file__).parent / "test_files" / "vasp_output"
CONTROLS = [
    ("incar", {"ismear": 0, "LREAL": False}, "ISMEAR = 0\nLREAL = .FALSE.\n"),
    ("kpoints", np.array([2, 3, 4]), "MolOP KPOINTS\n0\nGamma\n2 3 4\n0 0 0\n"),
]


class Frame(FrameFormatTransformMixin, SimpleNamespace):
    @property
    def rdmol(self):
        raise AssertionError("A control file does not require a graph")

    @property
    def coords(self):
        raise AssertionError("A control file does not require a geometry")


def test_incar_writer_accepts_native_settings_and_explicit_overrides():
    native = {"encut": 450, "MAGMOM": [2, -2], "LWAVE": True}
    frame = Frame(incar=native)
    text = "ENCUT = 450\nMAGMOM = 2 -2\nLWAVE = .TRUE.\n"
    assert resolve_incar(frame) == write_frame("incar", frame) == text
    explicit = "ENCUT = 510 ; LWAVE = F ! note\r\n"
    assert resolve_incar(frame, explicit) == explicit
    assert frame.format_transform("incar", incar=explicit) == explicit
    assert frame.format_transform("incar", incar=None) == text
    assert frame.incar == native


def test_kpoints_writer_accepts_mesh_points_and_title_overrides():
    frame = Frame(kpoints={"mesh": (2, 4, 2), "scheme": "mp", "shift": [0.5, 0, 0]})
    expected = "Grid\n0\nMonkhorst-Pack\n2 4 2\n0.5 0 0\n"
    assert resolve_kpoints(frame, title="Grid") == expected
    assert write_frame("kpoints", frame, title="Grid") == expected
    options = {"points": [[0, 0, 0], [0.5, 0, 0]], "weights": [1, 3], "title": "List"}
    explicit = "List\n2\nReciprocal\n0 0 0 1\n0.5 0 0 3\n"
    assert frame.format_transform("kpoints", kpoints=options) == explicit
    raw = explicit.replace("\n", "\r\n")
    assert resolve_kpoints(frame, raw) == raw
    assert frame.format_transform("kpoints", kpoints=raw, title="New") == raw.replace("List", "New")


@pytest.mark.parametrize("target,controls,text", CONTROLS)
def test_control_writer_requires_explicit_native_data(target, controls, text):
    (mode,) = get_writer_requirements(target)
    assert get_writer_requirements(target, domain="frame") == (mode,)
    assert mode.name == "settings"
    assert mode.required_fields == (("settings",) if target == "incar" else ("sampling",))
    assert mode.allowed_args == (("incar",) if target == "incar" else ("kpoints", "title"))
    options = {target: controls}
    assert mode.missing_fields({target: None}) == (target,)
    assert not mode.missing_fields(options)
    assert not mode.missing_fields({}, options)
    frame = Frame(**{target: None})
    for source in (frame, File(frames=[frame])):
        missing = source.check_export(target)
        assert missing.missing == (target,)
        assert missing.failure and f"{target}=" in missing.failure.hint
        with pytest.raises(MissingExportData):
            source.format_transform(target)
        check = source.check_export(target, **options)
        rendered = source.format_transform(target, return_report=True, **options)
        assert check.ok and rendered.ok and rendered.value == text
        assert check.writer_modes == rendered.writer_modes == ("settings",)
        assert not check.warnings and not rendered.warnings
    assert write_frame(target, SimpleNamespace(**options)) == text
    assert write(target, SimpleNamespace(frames=[SimpleNamespace()]), **options) == text


@pytest.mark.parametrize("target,controls,text", CONTROLS)
def test_control_writer_preserves_extensionless_paths_and_splits_frames(
    tmp_path, target, controls, text
):
    replacement = "NSW = 1\n" if target == "incar" else "G\n0\nGamma\n1 1 1\n0 0 0\n"
    first = Frame(**{target: controls})
    last = Frame(**{target: replacement})
    job = File(frames=[first, last])
    assert job.format_transform(target) == replacement
    destination = tmp_path / target.upper()
    check = first.check_export(target, file_path=destination)
    assert check.output_paths == (str(destination),) and not destination.exists()
    first.format_transform(target, file_path=destination, write_to_disk=True)
    assert destination.read_text() == text
    combined = job.check_export(target, frame="all")
    assert combined.failure and "embed_in_one_file=False" in combined.failure.message
    with pytest.raises(ValueError, match="embed_in_one_file=False"):
        job.format_transform(target, frame="all")
    options = {"frame": [1, 0], "embed_in_one_file": False, "file_path": destination}
    check = job.check_export(target, **options)
    paths = (str(destination) + ".001", str(destination) + ".000")
    assert check.ok and check.output_paths == paths
    assert not any(Path(path).exists() for path in paths)
    export = job.format_transform(target, write_to_disk=True, return_report=True, **options)
    assert export.ok and export.output_paths == paths
    assert export.value == [replacement, text] == [Path(path).read_text() for path in paths]
    assert destination.read_text() == text
    assert job.check_export(target, frame=[], embed_in_one_file=False).missing == ("frames",)
    with pytest.raises(ValueError, match="No frames"):
        job.format_transform(target, frame=[], embed_in_one_file=False)


@pytest.mark.parametrize("filename", ["OUTCAR", "vasprun.xml"])
def test_control_writers_do_not_reconstruct_settings_from_calculation_results(filename):
    job = AutoFileParser(DATA / filename)
    assert job[-1].model_chemistry.options
    for target, controls, text in CONTROLS:
        assert job[-1].check_export(target).missing == (target,)
        check = job.check_export(target, **{target: controls})
        rendered = job.format_transform(target, return_report=True, **{target: controls})
        assert check.ok and rendered.ok and rendered.value == text
        assert check.warnings == rendered.warnings
        losses = {name for w in check.warnings if w.code == "information_loss" for name in w.fields}
        assert {"atoms", "coords", "cell", "energies", "model_chemistry"} <= losses


@pytest.mark.parametrize("target,controls,text", CONTROLS)
def test_control_overrides_skip_unselected_properties_and_reject_non_native_options(
    target, controls, text
):
    class Unavailable(Frame):
        @property
        def incar(self):
            raise AssertionError("Do not load replaced or unrelated INCAR settings")

        @property
        def kpoints(self):
            raise AssertionError("Do not load replaced or unrelated KPOINTS settings")

    frame = Unavailable()
    options = {target: controls}
    assert frame.check_export(target, **options).ok
    assert frame.format_transform(target, **options) == text
    for key in (
        ("method", "title", "kpoints") if target == "incar" else ("basis_set", "mesh", "incar")
    ):
        with pytest.raises(TypeError, match=key):
            write_frame(target, frame, **options, **{key: "not a writer option"})
    invalid = {} if target == "incar" else [1, 0, 1]
    source = Frame(**{target: controls})
    failed = source.check_export(target, **{target: invalid})
    assert failed.failure and failed.failure.code == "writer_error"
    with pytest.raises(ValueError):
        source.format_transform(target, **{target: invalid})
    assert Frame(**{target: invalid}).format_transform(target, **options) == text


@pytest.mark.parametrize("target,controls,text", CONTROLS)
def test_missing_later_controls_do_not_leave_partial_documents(tmp_path, target, controls, text):
    job = File(frames=[Frame(**{target: controls}), Frame()])
    options = {
        "frame": "all",
        "embed_in_one_file": False,
        "file_path": tmp_path / target.upper(),
        "write_to_disk": True,
    }
    check = job.check_export(target, **options)
    assert check.missing == (target,)
    with pytest.raises(MissingExportData):
        job.format_transform(target, **options)
    assert not list(tmp_path.iterdir())
    ready = job.check_export(target, **options, **{target: controls})
    assert ready.ok and not list(tmp_path.iterdir())
    written = job.format_transform(target, return_report=True, **options, **{target: controls})
    assert written.ok and written.output_paths == ready.output_paths
    assert [Path(p).read_text() for p in written.output_paths] == [text, text]
