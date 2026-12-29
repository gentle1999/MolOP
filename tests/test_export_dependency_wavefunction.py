"""Only inputs used by the selected wavefunction writer should invalidate its plan."""

import pickle
from collections import UserList
from dataclasses import dataclass
from functools import wraps
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest
from _helpers_export import File, Frame
from pydantic import BaseModel, ConfigDict

from molop import AutoFileParser, AutoMemoryParser
from molop.io import codec_registry
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.base_models.DataClasses import Energies, ScalarGrid
from molop.io.codecs._export import revision
from molop.io.codecs._shared.writer_helpers import FileRendererWriter, FrameRendererWriter
from molop.io.logic.wavefunction import _diagnostics, _requirements
from molop.io.logic.wavefunction.frame_models import WavefunctionFileFrame
from molop.io.logic.wavefunction.models import WavefunctionFile
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"
LATTICE = {"origin": [0.5, 0.25, 0.1], "axes": np.eye(3), "shape": (2, 2, 2)}


def _grid(charges=(8, 1, 1)):
    return ScalarGrid(
        origin=[0, 0, 0], axes=np.eye(3), values=np.ones((2, 2, 2)), nuclear_charges=charges
    )


def _water():
    frame = AutoFileParser(DATA / "pyscf/water.molden")[0]
    return Frame(
        atoms=frame.atoms,
        coords=frame.coords,
        standard_coords=frame.coords.copy(),
        charge=0,
        multiplicity=1,
        wavefunction=frame.wavefunction,
        vibrations=AutoFileParser(DATA / "orca/H2O_hess_orca.hess")[0].vibrations,
        grid=_grid(),
    )


@pytest.mark.parametrize(
    ("target", "modes", "profile"),
    [
        ("cube", _requirements.CUBE_MODES, _diagnostics.CUBE_PROFILE),
        ("molden", _requirements.MOLDEN_MODES, _diagnostics.MOLDEN_PROFILE),
        ("wfn", _requirements.WFN_MODES, _diagnostics.WFN_PROFILE),
    ],
)
def test_file_and_frame_writers_share_declarations_and_prepare_once(target, modes, profile):
    registry = codec_registry.Registry(autoload_defaults=False)
    WavefunctionFile.register(registry)
    source = _water()
    results = []
    for domain, value, adapter in (
        ("frame", source, FrameRendererWriter),
        ("file", File(frames=[source]), FileRendererWriter),
    ):
        writer = registry.resolve_writer(target, domain=domain)
        assert type(writer) is adapter
        assert writer.writer_requirements is modes and writer.export_profile is profile
        with patch.object(writer, "prepare", wraps=writer.prepare) as prepare:
            results.append(writer.write(value))
            prepare.assert_called_once()
    assert results[0] == results[1]


@pytest.mark.parametrize(
    ("target", "prefix", "filename"),
    [
        ("cube", "Cube", "water_cube.cube"),
        ("molden", "Molden", "water.molden"),
        ("wfn", "WFN", "water.wfn"),
    ],
)
def test_native_containers_and_registry_render_the_same_records(target, prefix, filename):
    path = DATA / "pyscf" / filename
    disk = AutoFileParser(path)
    memory = AutoMemoryParser(path.read_text())
    writer = codec_registry.default_registry.resolve_writer(target, domain="file")
    assert writer.file_cls is type(disk)
    assert writer.frame_cls is type(disk[0])
    for storage, source in (("Disk", disk), ("Memory", memory)):
        assert type(source) is getattr(WavefunctionFile, f"{prefix}File{storage}")
        assert type(source[0]) is getattr(WavefunctionFileFrame, f"{prefix}FileFrame{storage}")
        assert isinstance(source, getattr(WavefunctionFile, f"WavefunctionFile{storage}"))
        assert isinstance(
            source[0], getattr(WavefunctionFileFrame, f"WavefunctionFileFrame{storage}")
        )
        options = {} if target == "cube" else {"occupied_only": True}
        text = source.format_transform(target, **options)
        assert source._render(**options) == source[0]._render(**options) == text
        assert source._render(frame=[0, 0], embed_in_one_file=False, **options) == [text, text]
        with pytest.raises(ValueError, match="Select one"):
            source._render(frame=[0, 0], **options)


@pytest.mark.parametrize("filename", ["water_cube.cube", "water.molden", "water.wfn"])
def test_native_export_metadata_stays_out_of_serialized_file_and_frame_fields(filename):
    source = AutoFileParser(DATA / "pyscf" / filename)
    file_type, frame_type = type(source), type(source[0])
    assert tuple(file_type.model_fields) == tuple(
        WavefunctionFile.WavefunctionFileDisk.model_fields
    )
    assert tuple(frame_type.model_fields) == tuple(
        WavefunctionFileFrame.WavefunctionFileFrameDisk.model_fields
    )
    # A file's ordered frames are held separately from its public metadata.
    restored = file_type.model_validate(source.model_dump(round_trip=True))
    restored.append(frame_type.model_validate(source[0].model_dump(round_trip=True)))
    assert restored._render() == source._render()


def test_native_molden_trajectory_and_normal_modes():
    source = _water()
    source.wavefunction = None
    modes = AutoMemoryParser(source.format_transform("molden", return_report=True).value)
    assert modes._render() == modes[0]._render()
    options = {"structure_only": True, "frame": [0, 0]}
    trajectory = modes._render(**options)
    assert trajectory == modes.format_transform("molden", return_report=True, **options).value
    parsed = AutoMemoryParser(trajectory)
    restored = pickle.loads(pickle.dumps(parsed))
    assert type(restored) is WavefunctionFile.MoldenFileMemory
    assert type(restored[0]) is WavefunctionFileFrame.MoldenFileFrameMemory
    assert restored[0].next is restored[1] and restored[1].prev is restored[0]
    assert restored._render(frame="all", structure_only=True) == trajectory


@pytest.mark.parametrize("field", ["electron_density", "spin_density", "orbital"])
def test_cube_native_render_can_replace_a_parsed_grid_with_a_sampled_field(field):
    cube = AutoMemoryParser((DATA / "pyscf" / "water_cube.cube").read_text())
    cube[0].wavefunction = _water().wavefunction
    original = cube[0].grid
    options = {"field": field, **LATTICE}
    if field == "orbital":
        options["orbitals"] = [1, 0]
    report = cube.format_transform("cube", return_report=True, **options)
    assert report.ok and cube._render(**options) == cube[0]._render(**options) == report.value
    assert cube[0].grid is original
    sampled = AutoMemoryParser(report.value)[0].grid
    assert sampled.kind == field
    if field == "orbital":
        assert sampled.channel_ids == (2, 1)


@pytest.mark.parametrize(
    ("target", "options", "message"),
    [
        ("cube", {"field": "orbital", "grid": _grid()}, "Choose either"),
        ("molden", {"structure_only": True, "occupied_only": True}, "cannot both be true"),
        ("wfn", {"occupied_only": "yes"}, "occupied_only"),
    ],
)
def test_options_are_validated_before_rejecting_multiple_records(target, options, message):
    file = File(frames=[_water(), _water()])
    check = file.check_export(target, frame="all", **options)
    assert not check.ok and message in check.failure.message
    assert check == file.format_transform(target, frame="all", return_report=True, **options)


def _watch(monkeypatch, target, *, domain="frame", skipped=()):
    """Measure real preparations and forbid even strict hashing of unrelated arrays."""
    cls = type(codec_registry.default_registry.resolve_writer(target, domain=domain))
    prepare = cls.prepare
    chunks = revision.iter_array_chunks
    calls = []

    @wraps(prepare)
    def count(*args, **kwargs):
        calls.append(target)
        return prepare(*args, **kwargs)

    def inspect(array):
        assert not any(np.shares_memory(array, unused) for unused in skipped)
        return chunks(array)

    monkeypatch.setattr(cls, "prepare", count)
    monkeypatch.setattr(revision, "iter_array_chunks", inspect)
    return calls


@pytest.mark.parametrize(
    ("target", "mode", "options"),
    [
        ("wfn", "orbitals", {}),
        ("molden", "orbitals", {"occupied_only": True}),
        ("molden", "geometry", {"structure_only": True}),
        ("molden", "modes", {}),
        ("cube", "grid", {}),
        ("cube", "orbital", {"field": "orbital", "orbitals": 0, **LATTICE}),
        ("cube", "density", {"field": "electron_density", **LATTICE}),
        ("cube", "spin", {"field": "spin_density", **LATTICE}),
    ],
)
def test_strict_reuse_reads_only_the_selected_representation(monkeypatch, target, mode, options):
    frame = _water()
    wf = frame.wavefunction
    unused = np.ones((512, 512))
    wf.basis = SimpleNamespace(**vars(wf.basis), scratch=unused)
    wf.overlap_matrix = unused
    frame.atom_symbols = ["O", "H", "H"]
    frame.hessian = unused
    skipped = [unused, frame.standard_coords.m]
    if mode == "modes":
        frame.wavefunction = None
    else:
        skipped.append(frame.vibrations.vibration_modes[0].m)
    if mode != "grid":
        skipped.append(frame.grid.values)
    if mode in {"geometry", "grid"}:
        skipped.extend((wf.coefficients, wf.nuclear_charges))
    if mode == "orbital":
        skipped.append(wf.occupations)
    if target == "cube":
        skipped.append(wf.energies.m)
    calls = _watch(monkeypatch, target, skipped=skipped)
    check = frame.check_export(target, strict=True, **options)
    assert check.ok and check.writer_modes == (mode,)
    original = frame.format_transform(check)

    frame.hessian = frame.standard_coords = unused
    frame.atom_symbols = ["Ne"]
    wf.overlap_matrix = wf.basis.scratch = np.zeros_like(unused)
    if mode != "grid":
        frame.grid = _grid()
    if mode != "modes":
        frame.vibrations.vibration_modes[0].m[0, 1] += 1
    if mode in {"geometry", "grid"}:
        wf.coefficients = unused
    if target == "cube":
        wf.energies = np.ones(7) * atom_ureg.hartree
        frame.charge += 1
    if mode == "orbital":
        wf.occupations = unused
    assert frame.format_transform(check) == original
    assert len(calls) == 1

    frame.coords.m[0, 0] += 0.01
    changed = frame.format_transform(check)
    assert changed != original and frame.format_transform(check) == changed
    assert len(calls) == 2
    assert changed == frame.format_transform(target, **options)


@pytest.mark.parametrize("target", ["wfn", "molden"])
def test_ambiguous_orientations_watch_both_tables_until_the_choice_is_known(monkeypatch, target):
    frame = _water()
    frame.wavefunction.orientation = "unknown"
    calls = _watch(monkeypatch, target)
    checked = frame.check_export(target)
    first = frame.format_transform(checked)
    frame.standard_coords.m[0, 0] += 1
    assert not frame.format_transform(checked, return_report=True).ok
    frame.wavefunction.orientation = "standard"
    second = frame.format_transform(checked)
    assert first != second and len(calls) == 3
    frame.coords = None
    assert frame.format_transform(checked) == second and len(calls) == 3


def test_molden_fallback_depends_on_the_presence_of_orbital_rows_not_their_values(monkeypatch):
    frame = _water()
    wf, frame.wavefunction = frame.wavefunction, None
    frame.molecular_orbitals = SimpleNamespace(coefficients=[None, None])
    unused = np.zeros(100_000)
    calls = _watch(monkeypatch, "molden", skipped=[unused])
    check = frame.check_export("molden", strict=True)
    modes = frame.format_transform(check)
    assert "[FREQ]" in modes
    frame.molecular_orbitals.coefficients[-1] = unused
    assert not frame.format_transform(check, return_report=True).ok
    frame.molecular_orbitals.coefficients[-1] = None
    assert frame.format_transform(check) == modes
    frame.wavefunction = SimpleNamespace(coefficients=wf.coefficients)
    assert not frame.format_transform(check, return_report=True).ok
    frame.wavefunction = wf
    assert "[MO]" in frame.format_transform(check)
    frame.wavefunction = None
    frame.vibrations.IR_intensities.m[-1] += 1
    assert frame.format_transform(check) != modes
    assert len(calls) == 6


@pytest.mark.parametrize("rows", [list, UserList])
def test_blocked_molden_fallback_ignores_vibration_data_and_loss_diagnostics(monkeypatch, rows):
    frame = _water()
    frame.wavefunction = None
    unused = np.zeros(100_000)
    frame.molecular_orbitals = SimpleNamespace(coefficients=rows([unused]))
    frame.vibrations.mode_indices = unused
    calls = _watch(monkeypatch, "molden", skipped=[unused, frame.vibrations.frequencies.m])
    check = frame.check_export("molden", strict=True)
    assert not check.ok and "wavefunction.basis" in check.failure.missing
    frame.vibrations.mode_indices = []
    frame.vibrations.reduced_masses = None
    assert not frame.format_transform(check, return_report=True).ok
    assert len(calls) == 1


@pytest.mark.parametrize("bad", [42, np.array(1)])
def test_molden_rechecks_malformed_orbital_rows_without_vibrations(monkeypatch, bad):
    frame = _water()
    frame.wavefunction = frame.vibrations = None
    unused = np.zeros(100_000)
    frame.molecular_orbitals = SimpleNamespace(coefficients=[unused])
    calls = _watch(monkeypatch, "molden", skipped=[unused])
    check = frame.check_export("molden", strict=True)
    original = frame.format_transform(check, return_report=True)
    assert original.failure.code == "missing_data"
    frame.molecular_orbitals.coefficients = unused
    assert frame.format_transform(check, return_report=True) == original
    assert len(calls) == 1

    frame.molecular_orbitals.coefficients = bad
    invalid = frame.format_transform(check, return_report=True)
    assert invalid.failure.code == "writer_error"
    assert invalid == frame.format_transform("molden", return_report=True)
    frame.molecular_orbitals.coefficients = None
    assert frame.format_transform(check, return_report=True) == original


def test_wfn_dynamic_expansion_is_not_read_during_cache_lookup(monkeypatch):
    source = _water()
    source.wavefunction.orientation = "standard"
    reads = []

    class Lazy(Frame):
        @property
        def wavefunction(self):
            reads.append("read")
            return source.wavefunction

    frame = Lazy(atoms=source.atoms, coords=source.coords, standard_coords=source.standard_coords)
    calls = _watch(monkeypatch, "wfn")
    check = frame.check_export("wfn")
    count = len(reads)
    original = frame.format_transform(check)
    assert frame.format_transform(check) == original
    assert len(reads) == count and len(calls) == 1
    frame.standard_coords.m[0, 1] += 1
    assert frame.format_transform(check) != original and len(calls) == 2


def test_malformed_labels_are_validated_by_the_writer_and_can_be_repaired():
    frame = _water()
    checked = frame.check_export("wfn")
    original = frame.format_transform(checked)
    labels = frame.wavefunction.symmetries
    frame.wavefunction.symmetries = [np.arange(2)]
    assert not frame.format_transform(checked, return_report=True).ok
    frame.wavefunction.symmetries = labels
    assert frame.format_transform(checked) == original


def test_sampling_rechecks_individual_basis_components_and_recovers():
    frame = _water()
    check = frame.check_export("cube", field="electron_density", **LATTICE)
    first = frame.format_transform(check)
    component = frame.wavefunction.basis.functions[0]
    component.scale_factor = 2.0
    invalid = frame.format_transform(check, return_report=True)
    assert not invalid.ok and "unit shell scale factors" in invalid.failure.message
    component.scale_factor = 1.0
    assert frame.format_transform(check) == first


def test_wfn_follows_the_effective_native_or_explicit_total_energy(monkeypatch):
    file = AutoFileParser(DATA / "pyscf/water.molden")
    unit = atom_ureg.hartree
    energies = Energies(mp2_energy=-2 * unit, reference_energy=-1 * unit)
    file[0].energies = energies
    calls = _watch(monkeypatch, "wfn", domain="file")
    check = file.check_export("wfn", strict=True)

    def expect(total, count):
        text = file.format_transform(check)
        assert f"TOTAL ENERGY =  {total:20.12f}" in text
        assert len(calls) == count

    expect(-2, 1)
    energies.reference_energy = -3 * unit
    expect(-2, 1)
    energies.ccsd_t_energy = -4 * unit
    expect(-4, 2)
    energies.electronic_energy = -5 * unit
    expect(-5, 3)
    energies.electronic_energy = energies.ccsd_t_energy = energies.mp2_energy = None
    expect(-3, 4)
    file[0].energies = SimpleNamespace(total_energy=-6 * unit)
    expect(-6, 5)
    file[0].energies.total_energy = -7 * unit
    expect(-7, 6)


def test_cube_replacement_uses_its_own_orientation_and_only_falls_back_for_charges(monkeypatch):
    frame = _water()
    replacement = _grid()
    replacement.orientation = "standard"
    calls = _watch(monkeypatch, "cube", skipped=[frame.grid.values, frame.coords.m])
    check = frame.check_export("cube", grid=replacement, strict=True)
    first = frame.format_transform(check)
    frame.grid = _grid()
    frame.coords = None
    frame.wavefunction.nuclear_charges[0] = 6
    assert frame.format_transform(check) == first and len(calls) == 1
    replacement.nuclear_charges = None
    second = frame.format_transform(check)
    assert AutoMemoryParser(second)[0].grid.nuclear_charges == (6, 1, 1)
    frame.wavefunction.nuclear_charges = None
    assert frame.format_transform(check) == first and len(calls) == 3
    frame.standard_coords.m[0, 1] += 1
    assert frame.format_transform(check) != first and len(calls) == 4


def test_explicit_same_grid_uses_source_comments_until_detached(monkeypatch):
    frame = AutoFileParser(DATA / "pyscf/water_cube.cube")[0]
    comment = frame.comments[0]
    scratch = np.zeros(100_000)
    comment.metadata["ignored"] = scratch
    calls = _watch(monkeypatch, "cube", skipped=[scratch])
    check = frame.check_export("cube", grid=frame.grid, strict=True)
    frame.format_transform(check)
    comment.metadata.clear()
    frame.format_transform(check)
    assert len(calls) == 1
    comment.text += " custom"
    assert "custom" in frame.format_transform(check).splitlines()[0]
    frame.grid = _grid()
    detached = frame.format_transform(check)
    assert "custom" not in detached
    comment.text = "replaced"
    assert frame.format_transform(check) == detached and len(calls) == 3


@pytest.mark.parametrize("container", [True, False])
def test_cube_follows_only_its_own_pair_of_comments(monkeypatch, container):
    source = AutoFileParser(DATA / "pyscf/water_cube.cube")[0]
    comments = source.comments
    title, description = comments
    foreign = comments.add("unrelated", source_format="other")
    comments.items[:] = [title, foreign, description]
    frame = Frame(
        atoms=source.atoms,
        coords=source.coords,
        grid=source.grid,
        comments=comments if container else comments.items,
    )
    calls = _watch(monkeypatch, "cube")
    check = frame.check_export("cube", strict=True)
    initial = frame.format_transform(check)
    foreign.text = "changed"
    assert frame.format_transform(check) == initial and len(calls) == 1
    title.text += " custom"
    assert "custom" in frame.format_transform(check).splitlines()[0] and len(calls) == 2
    foreign.source_format = "cube"
    fallback = frame.format_transform(check)
    assert "custom" not in fallback and len(calls) == 3
    title.text += " edited"
    assert frame.format_transform(check) == fallback and len(calls) == 3
    foreign.source_format = "other"
    assert "edited" in frame.format_transform(check).splitlines()[0] and len(calls) == 4


@pytest.mark.parametrize("serialized", [False, True])
def test_atom_free_cube_replacement_requires_original_empty_center_evidence(serialized):
    def stored(charges):
        grid = _grid(charges)
        return grid.model_dump() if serialized else grid

    frame = Frame(atoms=[], coords=np.empty((0, 3)), grid=stored(()))
    check = frame.check_export("cube", grid=_grid(()))
    initial = frame.format_transform(check)
    frame.grid = stored(None)
    assert not frame.format_transform(check, return_report=True).ok
    frame.grid = stored(())
    assert frame.format_transform(check) == initial


def test_spin_density_only_needs_multiplicity_for_an_implicit_closed_shell(monkeypatch):
    calls = _watch(monkeypatch, "cube")
    cation = AutoFileParser(DATA / "pyscf/water_cation.molden")[0]
    check = cation.check_export("cube", field="spin_density", **LATTICE)
    first = cation.format_transform(check)
    cation.multiplicity += 2
    assert cation.format_transform(check) == first and len(calls) == 1
    cation.wavefunction.spins[0] = "beta"
    assert cation.format_transform(check) != first and len(calls) == 2
    neutral = _water()
    check = neutral.check_export("cube", field="spin_density", **LATTICE)
    assert check.ok
    neutral.multiplicity = 3
    assert not neutral.format_transform(check, return_report=True).ok
    assert len(calls) == 4


@pytest.mark.parametrize(
    ("target", "options"),
    [
        ("molden", {}),
        ("wfn", {}),
        ("cube", {"field": "orbital", "orbitals": 0, **LATTICE}),
        ("cube", {"field": "electron_density", **LATTICE}),
        ("cube", {"field": "spin_density", **LATTICE}),
    ],
)
def test_missing_basis_defers_coefficient_tracking_until_repaired(monkeypatch, target, options):
    frame = _water()
    wf = frame.wavefunction
    charges, wf.nuclear_charges = wf.nuclear_charges, []
    basis, wf.basis = wf.basis, None
    skipped = [wf.coefficients, frame.coords.m]
    calls = _watch(monkeypatch, target, skipped=skipped)
    checked = frame.check_export(target, strict=True, **options)
    assert checked.missing == ("wavefunction.basis",)
    wf.coefficients[0, 0] += 0.04
    assert frame.format_transform(checked, return_report=True) == checked and len(calls) == 1

    wf.basis = basis
    no_charges = frame.format_transform(checked, return_report=True)
    assert no_charges.missing == ("wavefunction.nuclear_charges",) and len(calls) == 2
    skipped.clear()
    wf.nuclear_charges = charges
    first = frame.format_transform(checked)
    assert first and len(calls) == 3
    basis.functions[0].primitive_start = -1
    invalid = frame.format_transform(checked, return_report=True)
    assert not invalid.ok and "primitive_start" in invalid.failure.message
    assert "generator object" not in invalid.failure.message
    assert invalid == frame.check_export(target, **options)
    assert invalid == frame.format_transform(target, return_report=True, **options)
    basis.functions[0].primitive_start = 0
    assert frame.format_transform(checked) == first


@pytest.mark.parametrize(
    ("target", "options"),
    [
        ("molden", {"structure_only": True, "occupied_only": True}),
        ("wfn", {"occupied_only": "false"}),
        ("cube", {"spacing": 0.5}),
        ("cube", {"field": "orbital"}),
        ("cube", {"field": "spin_density", "orbitals": 0}),
        ("cube", {"field": "electron_density", "grid": _grid()}),
    ],
)
def test_rejected_options_never_need_large_frame_fields(monkeypatch, target, options):
    frame = _water()
    skipped = [frame.grid.values, frame.coords.m, frame.wavefunction.coefficients]
    if "grid" in options:
        skipped.append(options["grid"].values)
    calls = _watch(monkeypatch, target, skipped=skipped)
    checked = frame.check_export(target, strict=True, **options)
    assert not checked.ok
    for array in skipped:
        array.flat[0] += 1
    assert frame.format_transform(checked, return_report=True) == checked and len(calls) == 1


def test_wfn_serialized_basis_keeps_contraction_diagnostic(monkeypatch):
    frame = _water()
    original = frame.format_transform("wfn", return_report=True)
    assert "wavefunction.basis.contractions" in original.warnings[0].fields
    wf = frame.wavefunction
    wf.basis = wf.basis.model_dump()
    first = wf.basis["functions"][0]
    scratch = np.ones(100_000)
    first["scratch"] = scratch
    calls = _watch(monkeypatch, "wfn", skipped=[scratch])
    checked = frame.check_export("wfn", strict=True)
    assert frame.format_transform(checked, return_report=True) == original
    first["scratch"] = None
    assert frame.format_transform(checked, return_report=True) == original and len(calls) == 1
    first["primitive_count"] = 0
    assert not frame.format_transform(checked, return_report=True).ok and len(calls) == 2


def test_partial_molden_modes_watch_presence_until_both_columns_exist(monkeypatch):
    frame = _water()
    frame.wavefunction = None
    vib = frame.vibrations
    frequencies, vib.frequencies = vib.frequencies, None
    skipped = [mode.m for mode in vib.vibration_modes]
    calls = _watch(monkeypatch, "molden", skipped=skipped)
    checked = frame.check_export("molden", strict=True)
    assert checked.missing == ("vibrations.frequencies",)
    vib.vibration_modes[-1].m[0, 0] += 0.01
    assert frame.format_transform(checked, return_report=True) == checked and len(calls) == 1
    skipped.clear()
    valid = vib.vibration_modes
    vib.vibration_modes = 1
    assert frame.format_transform(checked, return_report=True).failure.code == "writer_error"
    vib.vibration_modes = valid
    vib.frequencies = frequencies
    current = frame.format_transform(checked, return_report=True)
    assert current.ok and current.writer_modes == ("modes",) and len(calls) == 3
    assert current == frame.format_transform("molden", return_report=True)


def test_molden_split_file_repairs_one_blocked_fallback_and_preserves_order(monkeypatch):
    from molop.io.logic.wavefunction import _molden_renderer

    modes, orbitals = _water(), _water()
    wf, modes.wavefunction = modes.wavefunction, None
    file = File(frames=[modes, orbitals])
    options = {"frame": [1, 0, 1], "embed_in_one_file": False}
    calls = []
    prepare = _molden_renderer.prepare_molden

    def measure(source, **kwargs):
        calls.append(id(source))
        return prepare(source, **kwargs)

    monkeypatch.setattr(_molden_renderer, "prepare_molden", measure)
    check = file.check_export("molden", strict=True, **options)
    first = file.format_transform(check)
    assert first[0] == first[2] and "[MO]" in first[0] and "[FREQ]" in first[1]
    modes.wavefunction = SimpleNamespace(coefficients=wf.coefficients)
    assert not file.format_transform(check, return_report=True).ok
    modes.wavefunction = wf
    updated = file.format_transform(check, return_report=True)
    assert updated.ok and updated.writer_modes == ("orbitals",)
    assert updated.value == [first[0]] * 3
    assert calls == [id(orbitals), id(modes), id(modes), id(modes)]
    assert updated == file.format_transform("molden", return_report=True, **options)


@pytest.mark.parametrize("geometry", [False, True])
def test_molden_diagnostics_for_recreated_lazy_rows(geometry):
    from molop.io.logic.wavefunction import _molden_renderer

    orbitals, modes = _water(), _water()
    modes.wavefunction = None
    rows = [orbitals, modes]

    class LazyFrames:
        def __len__(self):
            return len(rows)

        def __getitem__(self, index):
            return Frame(**vars(rows[index]))

    source = File(frames=LazyFrames())
    options = {"frame": [1, 0, 1], "structure_only": geometry, "embed_in_one_file": geometry}
    write = _molden_renderer._write_trajectory_record
    with patch.object(_molden_renderer, "_write_trajectory_record", wraps=write) as render:
        check = source.check_export("molden", **options)
        render.assert_not_called()
        report = source.format_transform(check, return_report=True)
        expected = "structure_only" if geometry else "vibrations_only"
        assert report.ok and [note.code for note in report.warnings].count(expected) == 1
        assert render.call_count == (2 if geometry else 0)
        assert report == source.format_transform("molden", return_report=True, **options)
        assert render.call_count == (4 if geometry else 0)


@pytest.mark.parametrize("slotted", [True, False])
def test_cube_explicit_same_grid_on_slots_and_pydantic_extras(monkeypatch, slotted):
    @dataclass(slots=True)
    class Slotted(FrameFormatTransformMixin):
        atoms: object
        coords: object
        grid: object
        comments: object

    class Extras(FrameFormatTransformMixin, BaseModel):
        model_config = ConfigDict(extra="allow")

    source = AutoFileParser(DATA / "pyscf/water_cube.cube")[0]
    cls = Slotted if slotted else Extras
    frame = cls(
        atoms=source.atoms, coords=source.coords, grid=source.grid, comments=source.comments
    )
    original = frame.format_transform("cube")
    calls = _watch(monkeypatch, "cube")
    checked = frame.check_export("cube", grid=frame.grid, strict=True)
    assert frame.format_transform(checked) == original
    source.comments[0].text += " retained"
    assert "retained" in frame.format_transform(checked).splitlines()[0]
    assert len(calls) == 2


@pytest.mark.parametrize("explicit", [True, False])
def test_cube_incomplete_grid_and_unrelated_attributes_are_not_scanned(monkeypatch, explicit):
    frame = _water()
    scratch = np.ones(100_000)
    grid = SimpleNamespace(**vars(_grid()), scratch=scratch)
    origin, grid.origin = grid.origin, None
    options = {"grid": grid} if explicit else {}
    if not explicit:
        frame.grid = grid
    skipped = [scratch, grid.values]
    calls = _watch(monkeypatch, "cube", skipped=skipped)
    check = frame.check_export("cube", strict=True, **options)
    assert check.missing == ("grid.origin",)
    grid.values[0, 0, 0] += 1
    assert frame.format_transform(check, return_report=True) == check and len(calls) == 1
    skipped.pop()
    grid.origin = origin
    first = frame.format_transform(check, return_report=True)
    grid.scratch = None
    assert frame.format_transform(check, return_report=True) == first and len(calls) == 2
    grid.values[-1, -1, -1] += 1
    updated = frame.format_transform(check, return_report=True)
    assert updated.ok and updated.value != first.value and len(calls) == 3
    assert updated == frame.format_transform("cube", return_report=True, **options)


def test_cube_mutable_orbital_selection_can_repair_a_blocked_request(monkeypatch):
    frame = _water()
    frame.wavefunction.orientation = "unknown"
    skipped = [frame.coords.m, frame.standard_coords.m, frame.wavefunction.coefficients]
    calls = _watch(monkeypatch, "cube", skipped=skipped)
    rows = []
    options = {"field": "orbital", "orbitals": rows, **LATTICE}
    checked = frame.check_export("cube", strict=True, **options)
    assert checked.missing == ("orbitals",)
    skipped.pop()
    rows.append(0)
    blocked = frame.format_transform(checked, return_report=True)
    assert blocked.missing == ("wavefunction.orientation",)
    frame.coords.m[0, 1] += 0.05
    assert frame.format_transform(checked, return_report=True) == blocked and len(calls) == 2
    skipped.clear()
    frame.wavefunction.orientation = "input"
    single = frame.format_transform(checked)
    rows.insert(0, 1)
    multiple = frame.format_transform(checked)
    assert single != multiple and len(calls) == 4
    assert multiple == frame.format_transform("cube", **options)


@pytest.mark.parametrize(
    ("name", "mode"),
    [("wavefunction", "orbitals"), ("vibrations", "modes"), ("wavefunction", "modes")],
)
def test_molden_mode_diagnostic_follows_the_prepared_record(monkeypatch, name, mode):
    source = _water()
    reads = []

    def read_record(self):
        reads.append(name)
        if name == "wavefunction" and mode == "modes":
            return None
        return getattr(source, name)

    class Lazy(Frame):
        pass

    monkeypatch.setattr(Lazy, name, property(read_record), raising=False)
    frame = Lazy(atoms=source.atoms, coords=source.coords)
    if name == "wavefunction":
        frame.vibrations = source.vibrations
    checked = frame.check_export("molden", strict=True)
    count = len(reads)
    report = frame.format_transform(checked, return_report=True)
    assert 0 < count == len(reads)
    assert report.writer_modes == (mode,)
    notes = {warning.code: warning.fields for warning in report.warnings}
    if mode == "orbitals":
        assert "[MO]" in report.value and "vibrations_only" not in notes
        assert "vibrations" in notes["information_loss"]
    else:
        assert "[FREQ]" in report.value and "vibrations_only" in notes
        if name == "wavefunction":
            assert "vibrations.source_program" in notes["information_loss"]
            frame.vibrations.source_program = None
            report = frame.format_transform(checked, return_report=True)
            assert all("vibrations.source_program" not in note.fields for note in report.warnings)
    assert report == frame.format_transform("molden", return_report=True)
