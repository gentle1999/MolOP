"""Every built-in destination consumes data independently of the original parser."""

from types import SimpleNamespace

import numpy as np
import pytest

from molop import FileBundle, PeriodicCell
from molop.io.base_models._format_transform import FormatTransformMixin, FrameFormatTransformMixin
from molop.io.codec_registry import get_writer_output_extension, write, write_frame
from molop.io.codec_types import ParseResult, StructureLevel

from .conversion_matrix import WRITER_ARGUMENTS, WRITER_SOURCES, read_source


class _Frame(FrameFormatTransformMixin, SimpleNamespace):
    @property
    def source_format(self):
        raise AssertionError("No reader ID is needed to render the supplied fields")

    def model_dump(self, **kwargs):
        raise AssertionError("A writer must only fetch the fields it uses")

    def _render(self, **kwargs):
        raise AssertionError("Only the output format defines the rendering")


class _File(FormatTransformMixin, SimpleNamespace):
    def model_dump(self, **kwargs):
        raise AssertionError("The file container only supplies a frame selection")


@pytest.mark.parametrize("target", WRITER_SOURCES)
def test_writer_uses_selected_frame_data_across_interfaces_and_parse_levels(target, tmp_path):
    # Use list coordinates and symbols only. No source model, private state,
    # computed fields, raw text, filename, extension or reader ID is needed.
    source = read_source(
        "wfn" if target in {"molden", "wfn"} else "cube" if target == "cube" else "xyz"
    )[0]
    attributes = {
        "atom_symbols": tuple(source.atom_symbols),
        "coords": source.coords.m_as("angstrom").tolist(),
        "charge": source.charge,
        "multiplicity": source.multiplicity,
    }
    options = {}
    options.update(WRITER_ARGUMENTS.get(target, {}))
    if target in {"gjf", "orcainp", "qcheminp", "psi4inp"}:
        options.update(method="HF", basis_set="sto-3g", task="sp")
    if target == "cp2kinp":
        options["structure_only"] = True
    if target in {"poscar", "xdatcar", "vaspinp"}:
        attributes["cell"] = PeriodicCell(vectors=10 * np.eye(3))
    if target in {"molden", "wfn"}:
        attributes["wavefunction"] = source.wavefunction
    if target == "cube":
        attributes["grid"] = source.grid
    if target in {"sdf", "smi", "cml"}:
        attributes["rdmol"] = source.rdmol

    expected = write_frame(target, SimpleNamespace(**attributes), **options)
    assert expected if isinstance(expected, FileBundle) else expected.strip()
    frame = _Frame(**attributes)
    for level in StructureLevel:
        parsed = ParseResult(frame, level, detected_format="unrelated")
        assert write_frame(target, parsed, **options) == expected
    file = _File(frames=[frame, object()], source_format="unrelated")
    assert write(target, file, frame=0, **options) == expected
    # Destinations can provide a default job title or checkpoint basename.
    path = tmp_path / f"result.{get_writer_output_extension(target)}"
    expected_disk = write_frame(target, SimpleNamespace(**attributes), file_path=path, **options)
    for obj, selection in ((file, {"frame": 0}), (frame, {})):
        params = {
            **selection,
            **options,
            "file_path": path,
            "write_to_disk": True,
        }
        check = obj.check_export(target, **params)
        assert check.ok, check.failure
        result = obj.format_transform(target, **params, return_report=True)
        assert result.ok and result.warnings == check.warnings
        assert result.output_paths == check.output_paths
        assert result.value == expected_disk
        if isinstance(expected_disk, FileBundle):
            assert {p.name: p.read_text() for p in path.iterdir()} == dict(expected_disk)
            options["overwrite"] = True
        else:
            assert path.read_text() == expected_disk
