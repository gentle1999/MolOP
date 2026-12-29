"""Ensure native molecular input rules travel with the renderer and geometry."""

import ast
import inspect
from types import SimpleNamespace

import numpy as np
import pytest
from pydantic import ValidationError

from molop.io.codec_exceptions import MissingExportData, ParseError
from molop.io.codec_types import StructureLevel
from molop.io.codecs import input_sources
from molop.io.codecs._shared.writer_helpers import FrameRendererWriter, clone_frame
from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameMemory
from molop.io.logic.gaussian.input.frame_models.GJFFileFrame import GJFFileFrameMemory
from molop.io.logic.orca.input.frame_models.ORCAInpFileFrame import ORCAInpFileFrameMemory
from molop.io.logic.psi4.input.frame_models.Psi4InpFileFrame import Psi4InpFileFrameMemory
from molop.io.logic.qchem.input.frame_models.QChemInpFileFrame import QChemInpFileFrameMemory
from molop.io.logic.qm._input_diagnostics import molecular_input_profile
from molop.io.logic.qm.input import validate_request_geometry
from molop.io.logic.qm.input_geometry import GeometrySyntax, InputGeometry
from molop.io.logic.qm.molecular_input import geometry_fields, read_geometry
from molop.io.logic.qm.render_geometry import render_geometry


@pytest.mark.parametrize(
    "model,expected",
    [
        (GJFFileFrameMemory, "#p PBE1PBE/Def2SVP Force"),
        (ORCAInpFileFrameMemory, "! PBE0 def2-SVP EnGrad"),
        (Psi4InpFileFrameMemory, "gradient('pbe0')"),
        (QChemInpFileFrameMemory, "JOBTYPE   FORCE"),
    ],
)
def test_molecular_rules_do_not_depend_on_the_registry_key(model, expected):
    # A writer registered under a new name still resolves the target's native
    # methods and rejects an unknown state on an ordinary Cartesian frame.
    writer = FrameRendererWriter("another-name", StructureLevel.COORDS, model, 0)
    frame = SimpleNamespace(atom_symbols=("He",), coords=[[0, 0, 0]])
    options = {"method": "PBE1PBE", "basis_set": "def2-SVP", "task": "gradient"}
    with pytest.raises(MissingExportData) as exc:
        writer.write(frame, **options)
    assert exc.value.fields == ("charge", "multiplicity")
    assert expected in writer.write(frame, charge=0, multiplicity=1, **options)
    assert not hasattr(frame, "charge")


def test_a_format_key_cannot_enable_an_unrelated_molecular_adapter():
    class AtomsOnly:
        atoms = [1]
        coords = [[1, 0, 0]]
        charge = 0
        multiplicity = 2

        @property
        def input_geometry(self):
            raise AssertionError("A coordinate renderer must not inspect molecular instructions")

    result = clone_frame(AtomsOnly(), XYZFileFrameMemory, target="gjf")
    assert result.atoms == [1] and result.multiplicity == 2


@pytest.mark.parametrize(
    "raw",
    [
        {"molecule_specifications": "0 1\nHe 0 0 0\nH-Bq 0 0 1"},
        {"geometry": {"point_charges": [{"q": 1.0, "x": 0.0, "y": 0.0, "z": 1.0}]}},
        {"input_geometry": {"dialect": "qcheminp", "read": "other.xyz"}},
        {"input_geometry": {"dialect": "psi4inp", "fragments": [{}, {}]}},
    ],
)
def test_independent_coordinate_writers_can_check_unparsed_native_records(raw):
    file = SimpleNamespace(frames=[SimpleNamespace(), SimpleNamespace(**raw)])
    validate_request_geometry(file, "cp2kinp", {}, frame=0)
    with pytest.raises(ValueError, match="special centers"):
        validate_request_geometry(file, "cp2kinp", {}, frame="all")
    validate_request_geometry(file, "gjf", {"molecule_specifications": "0 1\nHe 0 0 0"})


def test_ignored_native_centers_are_checked_by_the_destination_control():
    source = SimpleNamespace(geometry={"point_charges": [{"q": 1.0}]})
    validate_request_geometry(source, "gjf", {"route": "#p HF Geom=AllCheck"})
    with pytest.raises(ValueError, match="ORCA special centers"):
        validate_request_geometry(
            source, "gjf", {"route": "#p HF Geom=AllCheck", "route_section": "#p HF"}
        )


@pytest.mark.parametrize(
    "dialect,parameters,cosine",
    [
        ("qcheminp", "R = 1\ntda = 90", 0.0),
        ("psi4inp", "r = 1", -1 / 3),
    ],
)
def test_serialized_molecular_coordinates_keep_their_own_variable_rules(
    dialect, parameters, cosine
):
    raw = f"0 1\nO\nH 1 r\nH 1 r 2 TDA\n{parameters}"
    molecule = read_geometry(raw, dialect)
    restored = InputGeometry.model_validate_json(molecule.model_dump_json())
    fields = geometry_fields(restored, evidence=True)
    oxygen, left, right = fields["coords"].m_as("angstrom")
    assert np.dot(left - oxygen, right - oxygen) == pytest.approx(cosine, abs=1e-12)
    assert fields["coordinate_provenance"] == dialect + " Z-matrix"
    assert fields["input_geometry"].model_dump() == molecule.model_dump()


def test_unresolved_references_and_implicit_spins_are_dialect_specific():
    reference = read_geometry("READ", "qcheminp")
    fields = geometry_fields(reference, inherited=(-1, 2))
    assert (fields["charge"], fields["multiplicity"]) == (-1, 2)
    assert "coords" not in fields
    external = read_geometry("READ other.xyz", "qcheminp")
    assert "charge" not in geometry_fields(external, inherited=(-1, 2))
    body = "H 0 0 0\n--\nH 0 0 2"
    with pytest.raises(ParseError, match="fragment charge"):
        read_geometry(body, "qcheminp")
    assert geometry_fields(read_geometry(body, "psi4inp"))["multiplicity"] == 3


def test_geometry_algorithms_accept_an_independent_syntax(monkeypatch):
    class AdditionalSyntax(GeometrySyntax):
        format_id = "test-coordinate-syntax"

        def builtin_value(self, name):
            return 1.25 if name == "span" else None

        def trailing_directives(self, geometry):
            return ["keep axis"]

    dialect = AdditionalSyntax.format_id
    assert InputGeometry.model_json_schema()["properties"]["dialect"]["enum"] == [
        "qcheminp",
        "psi4inp",
    ]
    with pytest.raises(ValidationError):
        InputGeometry(dialect=dialect)
    monkeypatch.setattr(
        input_sources, "INPUT_SOURCES", (*input_sources.INPUT_SOURCES, AdditionalSyntax())
    )
    assert dialect in InputGeometry.model_json_schema()["properties"]["dialect"]["enum"]
    source = read_geometry("0 1\nHe 0 0 span", dialect)
    rendered = render_geometry(
        SimpleNamespace(**geometry_fields(source)),
        dialect,
        charge=None,
        multiplicity=None,
        coordinate_decimal_places=3,
    )
    assert rendered == "0 1\nHe 0.000 0.000 1.250\nkeep axis"


def test_input_source_composition_has_no_local_program_rules():
    """Composition can collect codec declarations without branching on their names."""
    module = ast.parse(inspect.getsource(input_sources))
    for statement in module.body:
        if isinstance(statement, ast.Expr) and isinstance(statement.value, ast.Constant):
            continue
        assert isinstance(statement, (ast.ImportFrom, ast.Assign, ast.AnnAssign))
        if isinstance(statement, ast.ImportFrom):
            if statement.module and ".logic." in statement.module:
                assert statement.module == "molop.io.logic.qm._writer_data"
                assert [item.name for item in statement.names] == ["InputSource"]
            continue
        for node in ast.walk(statement):
            assert not isinstance(node, (ast.IfExp, ast.Compare, ast.Lambda))
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                assert node.value in ("input._source", "SOURCE")
            if isinstance(node, ast.Call):
                assert isinstance(node.func, ast.Name)
                assert node.func.id in {"tuple", "MappingProxyType", "builtin_declarations"}
    assert {source.format_id for source in input_sources.INPUT_SOURCES} == {
        "gjf",
        "orcainp",
        "psi4inp",
        "qcheminp",
    }
    assert len({source.format_id for source in input_sources.INPUT_SOURCES}) == len(
        input_sources.INPUT_SOURCES
    )


def test_source_diagnostics_distinguish_an_empty_mapping_from_a_product_endpoint():
    profile = molecular_input_profile()
    source = SimpleNamespace(sections={}, product_coords=None)
    settings = {"method": "HF", "basis_set": "sto-3g"}
    assert not profile.warnings([source], settings)
    source.product_coords = np.empty((0, 3))
    assert profile.warnings([source], settings)[0].fields == ("product_coords",)
    source.sections = {"comment": "endpoint"}
    assert profile.warnings([source], settings)[0].fields == ("product_coords", "sections")
    assert not profile.warnings([source], {})
