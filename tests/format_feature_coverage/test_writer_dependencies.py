"""Exercise the live version of each writer declaration used by the matrix."""

import pickle
from dataclasses import replace
from typing import get_type_hints

import numpy as np
import pytest

from molop.io import codec_registry
from molop.io.codecs._export import revision
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs.writer_requirements import WriterMode

from .conversion_matrix import _File, profile_frame
from .writer_requirements import arguments, writer_matrix


MODES = list(writer_matrix()["modes"].values())


def test_mode_declarations_support_introspection_and_worker_round_trips():
    assert get_type_hints(WriterMode)["dependencies"]
    assert get_type_hints(WriterMode.dependency_paths)["source"] is StoredFields
    for target in {row["target"] for row in MODES}:
        modes = codec_registry.get_writer_requirements(target)
        assert pickle.loads(pickle.dumps(modes)) == modes, target


@pytest.fixture
def events(monkeypatch):
    calls = []
    prepare = codec_registry.prepare_writer

    def observe(*args, **kwargs):
        calls.append("check")
        work, fallback = prepare(*args, **kwargs)

        def render():
            calls.append("render")
            return work.render()

        return replace(work, render=render), fallback

    monkeypatch.setattr(codec_registry, "prepare_writer", observe)
    return calls


@pytest.mark.parametrize("row", MODES, ids=lambda r: f"{r['target']}-{r['mode']}")
@pytest.mark.parametrize("domain", ["file", "frame"])
@pytest.mark.parametrize("strict", [False, True])
def test_writer_plan_tracks_diagnostics_and_recovers_after_input_removal(
    row, domain, strict, events, monkeypatch
):
    frame = profile_frame(row["profile"])
    source = frame if domain == "frame" else _File(frames=[frame])
    target = row["target"]
    options = arguments(row)
    chunks = revision.iter_array_chunks
    ignored = np.zeros(100_000)
    frame.stress = ignored

    def bounded(values):
        assert not np.shares_memory(values, ignored)
        yield from chunks(values)

    monkeypatch.setattr(revision, "iter_array_chunks", bounded)
    check = source.check_export(target, strict=strict, **options)
    assert check.ok and check.writer_modes == (row["mode"],)
    declared = codec_registry.get_writer_requirements(target, domain=domain)
    assert check.writer_requirements == tuple(mode for mode in declared if mode.name == row["mode"])
    assert check._prepared.watch.cache.dependencies.modes == declared
    assert any("stress" in warning.fields for warning in check.warnings)
    assert "stress" not in check.writer_requirements[0].dependency_paths(
        StoredFields(frame), options
    )

    # New and removed attributes, replacement objects, and same-presence
    # diagnostic edits must not invalidate a preflight or a rendered result.
    frame.unused_metadata = {"matrix": ignored}
    frame.stress = np.ones(17)
    with_warning = source.format_transform(check, return_report=True)
    assert with_warning.ok and with_warning.warnings == check.warnings
    del frame.unused_metadata
    frame.unrelated_scalar = 2
    frame.stress = ignored
    assert source.format_transform(check, return_report=True) == with_warning
    assert events == ["check", "render"]

    # The bytes remain identical, but a stale warning must not survive.
    del frame.stress
    expected = source.format_transform(check, return_report=True)
    assert (
        expected.ok
        and expected.value == with_warning.value
        and expected.warnings != with_warning.warnings
    )
    assert expected == source.format_transform(target, return_report=True, **options)
    assert source.format_transform(check, return_report=True) == expected
    assert events == ["check", "render"] * 2

    # Reuse the refreshed plan for the required-field check. Control-only
    # writers need a new plan to switch from argument to frame settings.
    if row["profile"] == "empty":
        key = target
        setattr(frame, key, options.pop(key))
        check = source.check_export(target, strict=strict, **options)
        expected = source.format_transform(check, return_report=True)
        assert expected.ok and expected.writer_modes == (row["mode"],)
    else:
        key = "rdmol" if row["profile"] == "graph" else "coords"

    events.clear()
    saved = getattr(frame, key)
    delattr(frame, key)
    missing = source.format_transform(check, return_report=True)
    assert not missing.ok
    assert missing == source.format_transform(target, return_report=True, **options)
    assert source.format_transform(check, return_report=True) == missing
    assert events == ["check"]

    setattr(frame, key, saved)
    # Recovery renders once. The next request must hit the cache.
    for _ in range(2):
        assert source.format_transform(check, return_report=True) == expected
        assert events == ["check", "check", "render"]
