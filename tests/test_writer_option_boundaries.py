"""Preflight and conversion must agree before a path or a graph is touched."""

from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.config import molopconfig
from molop.io import codec_registry


WF = Path(__file__).parent / "test_files" / "wavefunction" / "ion.fchk"
TRAJECTORY = "1\nfirst\nHe 1 1 1\n1\nsecond\nHe 1 1 2\n"


@pytest.mark.parametrize("target", ["sdf", "smi", "cml"])
def test_unknown_argument_precedes_previous_graph_failures(target):
    job = AutoFileParser(
        Path(__file__).parent / "test_files/g16gjf/spec_integer_cartesian_coords.gjf"
    )
    assert job[-1].check_export(target).missing == ("graph",)
    for model in (job, job[-1]):
        check = model.check_export(target, engien="rdkit")
        assert check.failure.code == "writer_error" and not check.missing
        assert "engien" in check.failure.message
        assert check == model.format_transform(target, engien="rdkit", return_report=True)


def test_unknown_writer_argument_fails_before_graph_prewarm(tmp_path, monkeypatch):
    source = tmp_path / "two.xyz"
    source.write_text(TRAJECTORY, encoding="utf-8")
    batch = AutoParser(source, n_jobs=1)
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)

    def unexpected(*args, **kwargs):
        pytest.fail("An unrecognized argument triggered graph reconstruction")

    monkeypatch.setattr(type(batch), "_prewarm_topologies", unexpected)
    monkeypatch.setattr(type(batch[0]), "_prewarm_topologies", unexpected)
    for model in (batch, batch[0], batch[0][0]):
        check = model.check_export("sdf", engien="rdkit")
        assert not check.ok
        assert check == model.format_transform("sdf", engien="rdkit", return_report=True)
        with pytest.raises(TypeError, match="engien"):
            model.format_transform("sdf", engien="rdkit")


@pytest.mark.parametrize(
    "options",
    [
        {"write_to_disk": "False"},
        {"write_to_disk": 1},
        {"embed_in_one_file": "false"},
        {"embed_in_one_file": None},
        {"graph_policy": "strcit"},
        {"frame": [0, True]},
    ],
)
def test_bad_writer_options_do_not_touch_existing_files(tmp_path, options):
    path = tmp_path / "two.xyz"
    path.write_text(TRAJECTORY, encoding="utf-8")
    batch = AutoParser(path, n_jobs=1)
    directory = tmp_path / "out"
    directory.mkdir()
    output = directory / path.name
    output.write_bytes(b"original")
    targets = [(batch, {"output_dir": directory, "n_jobs": 1}), (batch[0], {"file_path": output})]
    if "frame" not in options and "embed_in_one_file" not in options:
        targets.append((batch[0][0], {"file_path": output}))
    for target, destination in targets:
        kwargs = {"write_to_disk": True, **destination, **options}
        check = target.check_export("xyz", **kwargs)
        assert not check.ok
        assert check == target.format_transform("xyz", return_report=True, **kwargs)
        with pytest.raises((TypeError, ValueError)):
            target.format_transform("xyz", **kwargs)
        assert output.read_bytes() == b"original"
        assert list(directory.iterdir()) == [output]


def test_validate_return_report_before_dispatch_and_allow_numpy_booleans(tmp_path):
    path = tmp_path / "two.xyz"
    path.write_text(TRAJECTORY, encoding="utf-8")
    batch = AutoParser(path, n_jobs=1)
    for source in (batch, batch[0], batch[0][0]):
        with pytest.raises(TypeError, match="return_report"):
            source.format_transform("xyz", return_report="False")
    value = batch[0].format_transform(
        "xyz",
        write_to_disk=np.bool_(False),
        embed_in_one_file=np.bool_(False),
        return_report=np.bool_(True),
        frame="all",
    )
    assert value.ok and len(value.value) == 2
    assert path.read_text(encoding="utf-8") == TRAJECTORY
    with pytest.raises(TypeError, match="embed_in_one_file"):
        codec_registry.write("xyz", batch[0], embed_in_one_file="false")


@pytest.mark.parametrize("target", ["molden", "wfn"])
def test_occupied_only_does_not_accidentally_drop_virtual_orbitals(target):
    source = AutoFileParser(WF)
    for model in (source, source[0]):
        check = model.check_export(target, occupied_only="false")
        assert not check.ok and "occupied_only" in check.failure.message
        assert model.format_transform(target, occupied_only="false", return_report=True) == check
        full = model.format_transform(target, occupied_only=np.bool_(False))
        reread = AutoMemoryParser(full, parser_detection=target)
        assert reread[-1].wavefunction.n_orbitals == source[-1].wavefunction.n_orbitals


@pytest.mark.parametrize(
    ("target", "option", "value"),
    [
        ("gjf", "add_gjf_connectivity", "False"),
        ("gjf", "coords_type", "auto "),
        ("gjf", "chk", 3.4),
        ("gjf", "old_chk", "   "),
        ("gjf", "chk", "a\u2028%mem=500GB"),
        ("gjf", "old_chk", "a\0b"),
        ("gjf", "title_card", "a\0b"),
        ("xyz", "comment", 0),
        ("xyz", "comment", "a\0b"),
        ("xyz", "comment", "a\x1cb"),
        ("xyz", "comment", "a\u2028b"),
    ],
)
def test_invalid_fields_do_not_reach_disk_or_trigger_reconstruction(
    tmp_path, target, option, value, monkeypatch
):
    source = AutoMemoryParser(TRAJECTORY)

    def unexpected(*args, **kwargs):
        pytest.fail("A rejected option should not trigger graph reconstruction")

    monkeypatch.setattr(type(source), "_prewarm_topologies", unexpected)
    args = {option: value, "file_path": tmp_path / "output", "write_to_disk": True}
    for model in (source, source[0]):
        check = model.check_export(target, **args)
        assert not check.ok
        assert check == model.format_transform(target, return_report=True, **args)
        assert not list(tmp_path.iterdir())


def test_split_checkpoint_names_follow_selected_paths_with_repeated_frame_ids(tmp_path):
    source = AutoMemoryParser(TRAJECTORY)
    source[1].frame_id = source[0].frame_id
    result = source.format_transform(
        "gjf",
        frame=[1, 0],
        embed_in_one_file=False,
        file_path=tmp_path / "case.run",
        chk=True,
        old_chk=True,
        write_to_disk=True,
        return_report=True,
    )
    assert result.ok and len(result.output_paths) == 2
    for index, path in zip((1, 0), result.output_paths, strict=True):
        assert Path(path).stem == f"case{index:03d}"
        lines = Path(path).read_text(encoding="utf-8").splitlines()
        assert f"%chk={Path(path).stem}.chk" in lines
        assert f"%oldchk={Path(path).stem}.chk" in lines


def test_explicit_xyz_comment_replacing_state_is_reported_without_changing_override():
    source = AutoMemoryParser("1\ncharge -1 multiplicity 2\nO 1 2 3\n")
    check = source.check_export("xyz", comment="new title")
    result = source.format_transform("xyz", comment="new title", return_report=True)
    assert result.value.splitlines()[1] == "comment new title"
    assert check.warnings == result.warnings
    assert set(check.warnings[0].fields) == {"charge", "multiplicity"}
    assert not source.check_export("xyz", comment="charge -1 multiplicity 2 new title").warnings
