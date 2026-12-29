"""Exercise every built-in reader and writer through the public API."""

from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
import pytest
from _helpers_export import CML_ENGINES

from molop import AutoFileParser, AutoMemoryParser, FileBundle
from molop.io.codec_registry import get_writer_output_extension

from .conversion_matrix import (
    CONTROL_ARGUMENTS,
    DATA,
    EXAMPLES,
    FRAME_MATRIX,
    MATRIX,
    PROFILES,
    SOURCES,
    WRITER_ARGUMENTS,
    WRITER_SOURCES,
    matrix_csv,
    options_for,
    read_source,
)
from .support_matrix import BUILTIN_READER_FORMATS, BUILTIN_WRITER_FORMATS


def test_boundary_cases_cover_the_registry():
    assert set(SOURCES) == BUILTIN_READER_FORMATS
    assert set(WRITER_SOURCES) == BUILTIN_WRITER_FORMATS


def test_documented_conversions_match_the_public_writers():
    for path in (FRAME_MATRIX, MATRIX):
        assert path.read_text(encoding="utf-8") == matrix_csv(profiles=path == FRAME_MATRIX), (
            "Review changed conversions and regenerate with "
            "uv run python tests/format_feature_coverage/conversion_matrix.py"
        )


def test_data_profiles_are_not_reader_labels():
    import csv

    with FRAME_MATRIX.open(encoding="utf-8") as stream:
        records = list(csv.DictReader(stream))
    assert set(PROFILES).isdisjoint(SOURCES)
    assert len(records) == len(PROFILES) * len(WRITER_SOURCES) * 2
    for row in records:
        assert tuple(row["fields"].split()) == PROFILES[row["source"]][3]
        assert not row["sidecars"]
    table = {(row["source"], row["target"]): row["configured"] for row in records}
    for row in records:
        if row["source"] == "empty":
            assert not row["sample"] and not row["fields"]
            if row["target"] in CONTROL_ARGUMENTS:
                assert row["default_missing"] == row["target"]
                assert row["configured"] == "ok" and not row["losses"]
    assert table["geometry", "poscar"] == "missing_data"
    assert table["cell", "poscar"] == "ok"
    assert table["geometry", "vaspinp"] == "missing_data"
    assert table["cell", "vaspinp"] == "ok"
    assert table["state", "smi"] == "inferred"
    assert table["graph", "smi"] == "ok"
    assert table["network", "smi"] == "missing_data"
    assert table["coefficients", "wfn"] == "missing_data"
    assert table["wavefunction", "wfn"] == "ok"
    assert table["levels", "cube"] == "missing_data"
    assert table["coefficients", "cube"] == table["wavefunction", "cube"] == "sampled"
    assert table["grid", "cube"] == "ok"
    with MATRIX.open(encoding="utf-8") as stream:
        examples = list(csv.DictReader(stream))
    assert len(examples) == len(EXAMPLES) * len(WRITER_SOURCES) * 2
    for reader, target in [("xtbout", "xyz"), ("xyz", "poscar")]:
        results = {
            r["configured"] for r in examples if (r["reader"], r["target"]) == (reader, target)
        }
        assert results == {"ok", "missing_data"}


@pytest.mark.parametrize("format_id", SOURCES)
def test_bom_crlf_and_no_final_newline_keep_last_frame(tmp_path, format_id):
    source = DATA / SOURCES[format_id]
    text = "CCO ethanol" if format_id == "smi" else source.read_text(encoding="utf-8-sig")
    raw = text.rstrip("\n").replace("\n", "\r\n").encode("utf-8-sig")
    path = tmp_path / source.name
    path.write_bytes(raw)
    disk = AutoFileParser(path, capture_source_evidence=True)
    memory = AutoMemoryParser(raw, capture_source_evidence=True, only_last_frame=True)
    assert disk.source_format == memory.source_format == format_id
    assert len(memory) == 1
    assert disk.artifact_sha256 == memory.artifact_sha256 == sha256(raw).hexdigest()
    last, selected = disk[-1], memory[0]
    assert last.source_span == selected.source_span
    assert last.file_frame_index == selected.file_frame_index
    assert last.source_block_sha256 == selected.source_block_sha256
    assert (last.atoms, last.charge, last.multiplicity) == (
        selected.atoms,
        selected.charge,
        selected.multiplicity,
    )
    if last.coords is not None:
        np.testing.assert_allclose(last.coords.m_as("angstrom"), selected.coords.m_as("angstrom"))
    assert getattr(last, "energies", None) == getattr(selected, "energies", None)


@pytest.mark.parametrize("engine", CML_ENGINES)
def test_cml_water_preserves_positions_and_both_oh_bonds(engine):
    source = DATA / SOURCES["cml"]
    water = AutoFileParser(source)
    assert water.source_format == "cml"
    assert water[0].atoms == [8, 1, 1]
    assert (water[0].charge, water[0].multiplicity) == (0, 1)
    expected = AutoFileParser(DATA / "xtbaux/open/water.xyz")[0].coords.m_as("angstrom")
    np.testing.assert_allclose(water[0].coords.m_as("angstrom"), expected, rtol=0, atol=1e-10)
    rendered = water.format_transform("cml", engine=engine)
    # Verify the serialized edges independently of the two native graph snapshots.
    assert water[0].topology_reconstruction_status == "provided"
    assert water[0].bonds == [(0, 1, 1, 0), (0, 2, 1, 0)]
    for text in (source.read_bytes(), rendered):
        root = ElementTree.fromstring(text)
        atoms = root.findall(".//{*}atom")
        assert [a.attrib["elementType"] for a in atoms] == ["O", "H", "H"]
        atom_indices = {a.attrib["id"]: i for i, a in enumerate(atoms)}
        bonds = root.findall(".//{*}bond")
        assert len(bonds) == 2
        assert all(b.attrib["order"] in ("1", "S") for b in bonds)
        assert {
            tuple(sorted(atom_indices[ref] for ref in b.attrib["atomRefs2"].split())) for b in bonds
        } == {(0, 1), (0, 2)}
    restored = AutoMemoryParser(rendered)
    assert restored.source_format == "cml"
    assert restored[0].atoms == water[0].atoms
    assert restored[0].topology_reconstruction_status == "provided"
    assert restored[0].bonds == water[0].bonds
    assert (restored[0].charge, restored[0].multiplicity) == (0, 1)
    np.testing.assert_allclose(restored[0].coords.m_as("angstrom"), expected, rtol=0, atol=1.1e-5)


@pytest.mark.parametrize("target", WRITER_SOURCES)
def test_export_preflight_and_disk_agree_for_every_writer(tmp_path, target):
    source = AutoFileParser(DATA / SOURCES[WRITER_SOURCES[target]])
    stem = tmp_path / "计算 01"
    options = {"occupied_only": True} if target == "wfn" else WRITER_ARGUMENTS.get(target, {})
    check = source.check_export(target, file_path=stem, write_to_disk=True, **options)
    assert check.ok, check.failure
    assert not list(tmp_path.iterdir())
    written = source.format_transform(
        target, file_path=stem, write_to_disk=True, return_report=True, **options
    )
    assert written.ok, written.failure
    assert written.output_paths == check.output_paths
    path = _assert_disk_output(written)
    raw = path.read_bytes()
    if target in WRITER_ARGUMENTS:
        _assert_records(target, written.value, 1)
    else:
        if target == "cml":
            assert ElementTree.fromstring(raw).findall(".//{*}atom")
        parsed = AutoFileParser(path)
        assert parsed.source_format == ("g16log" if target == "fakeg" else target)
        if target != "smi":
            assert parsed[-1].atoms == source[-1].atoms

    # Failed selections must leave the completed export untouched.
    assert not source.check_export(target, frame=[], **options).ok
    with pytest.raises(ValueError):
        source.format_transform(target, file_path=stem, write_to_disk=True, frame=[], **options)
    assert path.read_bytes() == raw


def _assert_disk_output(result):
    if isinstance(result.value, FileBundle):
        paths = [Path(p) for p in result.output_paths]
        assert [path.name for path in paths] == list(result.value)
        for path in paths:
            data = result.value[path.name]
            assert path.read_bytes() == (data if isinstance(data, bytes) else data.encode())
        return paths[0].parent / "POSCAR"
    (output,) = result.output_paths
    path = Path(output)
    assert path.read_bytes() == result.value.encode("utf-8")
    return path


def _assert_records(target, text, count):
    if target == "vaspinp":
        assert set(text) == {"POSCAR", "INCAR", "KPOINTS"}
        for name, data in text.items():
            _assert_records(name.lower(), data, count)
    elif target == "incar":
        assert count == 1 and text.splitlines() == ["SYSTEM = Example", "NSW = 0"]
    elif target == "kpoints":
        title, size, mode, mesh, shift = text.splitlines()
        assert count == 1 and title and (size, mode, mesh) == ("0", "Gamma", "3 3 3")
        assert list(map(float, shift.split())) == [0.0, 0.0, 0.0]
    elif target == "cml":
        root = ElementTree.fromstring(text)
        molecules = [node for node in root.iter() if node.tag.split("}")[-1] == "molecule"]
        assert len(molecules) == count
        assert all(molecule.findall(".//{*}atom") for molecule in molecules)
        for last in (False, True):
            parsed = AutoMemoryParser(text, parser_detection="cml", only_last_frame=last)
            assert parsed.source_format == "cml" and len(parsed) == 1
            selected = molecules[-1 if last else 0]
            assert parsed[0].atom_symbols == [
                atom.attrib["elementType"] for atom in selected.findall(".//{*}atom")
            ]
    else:
        reader = "g16log" if target == "fakeg" else target
        parsed = AutoMemoryParser(text, parser_detection=reader)
        assert len(parsed) == count
        assert all(frame.atoms for frame in parsed)


@pytest.mark.parametrize("target", WRITER_SOURCES)
def test_repeated_selections_are_readable_or_require_split_output(target):
    source = AutoFileParser(DATA / SOURCES[WRITER_SOURCES[target]])
    # Positive and negative indices refer to the same first frame.
    frames = [0, -len(source)]
    options = WRITER_ARGUMENTS.get(target, {})
    blocks = source.format_transform(target, frame=frames, embed_in_one_file=False, **options)
    assert len(blocks) == 2
    for block in blocks:
        _assert_records(target, block, 1)
    check = source.check_export(target, frame=frames, **options)
    actual = source.format_transform(target, frame=frames, return_report=True, **options)
    if target in {"cube", "molden", "poscar", "wfn", *WRITER_ARGUMENTS}:
        assert not check.ok and check == actual
        assert "embed_in_one_file" in check.failure.message
    else:
        assert check.ok and actual.ok, actual.failure
        _assert_records(target, actual.value, 2)


def _assert_geometry(target, original, restored, warnings):
    assert restored.atoms == original.atoms
    coords = original.coords
    if target in {"molden", "wfn"}:
        payload = (
            original.vibrations
            if any(w.code == "vibrations_only" for w in warnings)
            else original.wavefunction
        )
        if payload.orientation == "standard":
            coords = original.standard_coords
    if target == "cube" and (original.grid or original.wavefunction).orientation == "standard":
        coords = original.standard_coords
    # V2000 coordinates have four decimal places. The other writers in
    # this matrix preserve at least five or convert from atomic units.
    np.testing.assert_allclose(
        restored.coords.m_as("angstrom"),
        coords.m_as("angstrom"),
        rtol=0,
        atol=5.1e-5 if target == "sdf" else 1.1e-5,
        err_msg=target,
    )
    if target not in {"cp2kinp", "poscar", "xdatcar"} or getattr(original, "cell", None) is None:
        return
    np.testing.assert_allclose(
        restored.cell.m_as("angstrom"), original.cell.m_as("angstrom"), rtol=0, atol=1e-8
    )
    if original.pbc is None:
        assert restored.pbc == (True, True, True)
        assert any(w.code == "information_loss" and "pbc" in w.fields for w in warnings)
        if target == "cp2kinp":
            assert any(w.code == "default_periodicity" for w in warnings)
    else:
        assert restored.pbc == original.pbc


@pytest.mark.parametrize("api", ["file", "frame"])
@pytest.mark.parametrize("source_id", SOURCES)
def test_each_reader_can_feed_every_writer_or_report_the_missing_fields(tmp_path, source_id, api):
    """A failed conversion must explain the gap without replacing an existing file."""
    source = read_source(source_id)
    index = -1
    original = source[index]
    model = source if api == "file" else original
    for target in WRITER_SOURCES:
        options = {"frame": index} if api == "file" else {}
        path = tmp_path / f"case-{target}.{get_writer_output_extension(target)}"
        guard = path
        if target == "vaspinp":
            path.mkdir()
            guard = path / "previous.txt"
        guard.write_bytes(b"previous")
        options.update(file_path=path, write_to_disk=True)
        check = model.check_export(target, **options)
        if settings := options_for(target, check, original):
            options.update(settings)
            check = model.check_export(target, **options)
        assert guard.read_bytes() == b"previous"
        result = model.format_transform(check, return_report=True, write_to_disk=True)
        if not result.ok:
            assert target != source_id, (target, result.failure)
            direct = model.format_transform(target, return_report=True, **options)
            assert not direct.ok and direct.missing == result.missing
            assert direct.failure.code == result.failure.code
            if check.ok:
                assert target in {"sdf", "smi", "cml"} and result.missing == ("graph",)
                assert "periodic" in result.failure.hint
            else:
                assert result == check
            assert guard.read_bytes() == b"previous"
            assert result.failure.code == "missing_data" and result.missing, target
            if target in {"xyz", "fakeg", "gjf", "orcainp", "psi4inp", "qcheminp"}:
                assert not original.atoms, (target, result.failure)
            continue
        assert check.ok and check.warnings == result.warnings
        assert result.output_paths == check.output_paths
        if isinstance(result.value, FileBundle):
            assert guard.read_bytes() == b"previous"
            assert _assert_disk_output(result) == path / "POSCAR"
            _assert_records(target, result.value, 1)
            _assert_geometry(
                "poscar", original, AutoFileParser(path / "POSCAR")[0], result.warnings
            )
            continue
        assert _assert_disk_output(result) == path
        if target in CONTROL_ARGUMENTS:
            _assert_records(target, result.value, 1)
            continue
        if target == "cml":
            atoms = ElementTree.fromstring(path.read_bytes()).findall(".//{*}atom")
            assert len(atoms) == len(original.atoms)
        parsed = AutoFileParser(path)
        assert parsed.source_format == ("g16log" if target == "fakeg" else target)
        assert len(parsed) == 1
        if target != "smi":
            _assert_geometry(target, original, parsed[0], result.warnings)
        elif source_id == "smi":
            assert parsed[0].to_canonical_SMILES() == original.to_canonical_SMILES()
        if target == "cml" and source_id == "smi":
            assert parsed[0].topology_reconstruction_status == "provided"
            assert parsed[0].formal_charges == original.formal_charges
            assert parsed[0].to_canonical_SMILES() == original.to_canonical_SMILES()
        if target not in {"smi", "cube", "poscar", "xdatcar"}:
            assert (parsed[0].charge, parsed[0].multiplicity) == (
                original.charge,
                original.multiplicity,
            )
