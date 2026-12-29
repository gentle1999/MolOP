"""Historical coordinate imports use the same implementations as the models."""

import subprocess
import sys

from molop.io.codecs import cml_codec, sdf_codec, xyz_codec
from molop.io.logic.coords import _diagnostics, _requirements
from molop.io.logic.coords.frame_models import _sdf, _xyz
from molop.io.logic.coords.models import CMLFile


def test_legacy_coordinate_exports_refer_to_the_model_implementations():
    assert xyz_codec.graph_upgrade_xyz is _xyz.graph_upgrade_xyz
    assert xyz_codec.render_molecule_xyz is _xyz.render_molecule_xyz
    assert xyz_codec.render_internal_xyz is _xyz.render_internal_xyz

    for name in (
        "check_stored_sdf_fields",
        "embed_qm_properties",
        "prepare_qm_properties",
        "render_population_sdf",
        "render_sdf_graph",
        "write_population_sdf",
    ):
        assert getattr(sdf_codec, name) is getattr(_sdf, name)
    for name in ("QM_METADATA", "QM_PATHS", "QM_PROPERTIES", "graph_engine", "qm_dependencies"):
        assert getattr(sdf_codec, name) is getattr(_requirements, name)

    assert cml_codec.CMLWriter is CMLFile.CMLWriter
    assert cml_codec.CMLFrameWriter is CMLFile.CMLFrameWriter
    assert cml_codec.register is CMLFile.register
    assert cml_codec.cml_export_warning is _diagnostics.cml_export_warning


def test_legacy_coordinate_helpers_do_not_eagerly_load_the_catalog():
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys
from molop.io.base_models.Molecule import Molecule
from molop.io.base_models.data_classes.coordinates import InternalCoords

assert "molop.io.logic.coords" not in sys.modules
assert InternalCoords().to_XYZ_block() == "0\\n\\n"
from molop.io.codecs import sdf_codec, xyz_codec
assert "molop.io.logic.coords.models.CMLFile" not in sys.modules
assert "molop.io.logic.coords.frame_models.SDFFileFrame" not in sys.modules
assert "molop.io.logic.coords.frame_models.XYZFileFrame" not in sys.modules

from molop.io.codecs.cml_codec import CMLFrameWriter, CMLWriter
assert CMLWriter().format_id == CMLFrameWriter().format_id == "cml"
assert "molop.io.codecs.catalog" not in sys.modules
""",
        ],
        check=True,
    )
