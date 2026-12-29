"""Check orbital layouts and borrow source fields before generating records."""

from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser
from molop.io.base_models.DataClasses import ScalarGrid
from molop.io.logic.wavefunction import (
    _cube_renderer,
    _evaluate,
    _molden_renderer,
    _orbitals,
    _wfn_renderer,
)
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"
WATER = DATA / "pyscf/water.molden"


@pytest.mark.parametrize("source", [WATER, DATA / "pyscf/water.wfn"])
@pytest.mark.parametrize(
    "target,owner,operation",
    [("wfn", _wfn_renderer, "expand_primitives"), ("molden", _molden_renderer, "molden_shells")],
)
def test_orbital_preflight_borrows_unexpanded_rows(source, target, owner, operation):
    file = AutoFileParser(source)
    direct = file.format_transform(target, occupied_only=True, return_report=True)
    assert direct.ok
    with (
        patch.object(
            _orbitals, "validated_wavefunction", wraps=_orbitals.validated_wavefunction
        ) as validate,
        patch.object(owner, operation, wraps=getattr(owner, operation)) as transform,
    ):
        check = file.check_export(target, occupied_only=True)
        assert check.ok and check.value is None and check.writer_modes == ("orbitals",)
        validate.assert_called_once()
        transform.assert_not_called()

        result = file.format_transform(check, return_report=True)
        assert result.ok and result.value == direct.value
        assert result.warnings == check.warnings == direct.warnings
        wf = file[0].wavefunction
        basis, rows = transform.call_args.args
        assert np.shares_memory(basis.exponents, wf.basis.exponents.m)
        assert np.shares_memory(basis.weights, wf.basis.contraction_coefficients)
        assert np.shares_memory(rows, wf.coefficients)
        assert file.format_transform(check) == result.value
        validate.assert_called_once()
        transform.assert_called_once()
        wf.coefficients[:] = 0
        updated = file.format_transform(check)
        assert updated != result.value
        assert file.format_transform(check) == updated
        assert validate.call_count == transform.call_count == 2
    assert updated == file.format_transform(target, occupied_only=True)


@pytest.mark.parametrize("embed", [True, False])
def test_molden_preflight_defers_both_geometry_layouts(embed):
    file = AutoMemoryParser(
        "1\ncharge 0 multiplicity 2\nH 0 0 0\n1\ncharge -1 multiplicity 1\nH 1 0 0\n"
    )
    options = {"structure_only": True, "frame": [1, 0], "embed_in_one_file": embed}
    direct = file.format_transform("molden", **options)
    with patch.object(_molden_renderer, "_row", wraps=_molden_renderer._row) as row:
        check = file.check_export("molden", **options)
        assert check.ok and check.writer_modes == ("geometry",)
        row.assert_not_called()
        assert file.format_transform(check) == direct
        assert row.call_count == 2
        for call, i in zip(row.call_args_list, options["frame"], strict=True):
            assert np.shares_memory(call.args[0], file[i].coords.m)


def test_molden_preflight_keeps_vibration_and_intensity_rows():
    frame = AutoFileParser(DATA / "orca/H2O_hess_orca.hess")[-1]
    direct = frame.format_transform("molden", return_report=True)
    assert direct.ok and "[INT]" in direct.value
    with (
        patch.object(_molden_renderer, "_row", wraps=_molden_renderer._row) as row,
        patch.object(
            _molden_renderer, "_normal_modes", wraps=_molden_renderer._normal_modes
        ) as render,
    ):
        check = frame.check_export("molden")
        assert check.ok and check.writer_modes == ("modes",)
        row.assert_not_called()
        result = frame.format_transform(check, return_report=True)
        assert result.ok and result.value == direct.value
        assert result.warnings == check.warnings == direct.warnings
        modes = render.call_args.args[0]
        assert np.shares_memory(modes.frequencies, frame.vibrations.frequencies.m)
        assert np.shares_memory(modes.intensities[0], frame.vibrations.IR_intensities.m)
        for values, mode in zip(modes.displacements, frame.vibrations.vibration_modes, strict=True):
            assert np.shares_memory(values, mode.m)
        row.assert_called()


def test_cube_preflight_borrows_the_supplied_grid_without_formatting():
    source = AutoFileParser(WATER)[0]
    grid = {
        "origin": np.zeros(3),
        "axes": np.eye(3),
        "values": np.arange(16).reshape(2, 2, 2, 2),
        "kind": "orbital",
        "channel_ids": [7, 2],
    }
    with patch.object(_cube_renderer, "render_cube", wraps=_cube_renderer.render_cube) as render:
        direct = source.format_transform("cube", grid=grid)
        render.assert_called_once()
        assert np.shares_memory(render.call_args.args[0].values, grid["values"])
    with (
        patch.object(_cube_renderer, "_vector", wraps=_cube_renderer._vector) as vector,
        patch.object(_cube_renderer, "render_cube", wraps=_cube_renderer.render_cube) as render,
        patch.object(ScalarGrid, "model_validate", wraps=ScalarGrid.model_validate) as validate,
    ):
        check = source.check_export("cube", grid=grid)
        assert check.ok and check.writer_modes == ("grid",)
        vector.assert_not_called()
        validate.assert_called_once()
        assert source.format_transform(check) == direct
        payload = render.call_args.args[0]
        for key in ("values", "origin", "axes"):
            assert np.shares_memory(getattr(payload, key), grid[key])
        validate.assert_called_once()
        vector.assert_called()


@pytest.mark.parametrize(
    "target,options", [("wfn", {}), ("molden", {}), ("cube", {"field": "electron_density"})]
)
def test_preflight_rejects_duplicate_angular_components(target, options):
    frame = AutoFileParser(WATER)[0]
    functions = frame.wavefunction.basis.functions
    # Give the p shell two x columns while preserving all array dimensions.
    functions[3] = functions[2]
    check = frame.check_export(target, **options)
    assert not check.ok and "repeated Gaussian angular components" in check.failure.message


def test_preflight_rejects_wfn_rounding_and_molden_symmetry_before_transform():
    frame = AutoFileParser(WATER)[0]
    frame.coords[0, 0] = -99.999999996 * atom_ureg.bohr
    frame.wavefunction.symmetries[0] = "[MO]"
    with (
        patch.object(_wfn_renderer, "expand_primitives") as expand,
        patch.object(_molden_renderer, "molden_shells") as shells,
    ):
        assert "WFN F12.8" in frame.check_export("wfn").failure.message
        assert "symmetry label" in frame.check_export("molden").failure.message
        frame.coords[0, 0] = -99.999999994 * atom_ureg.bohr
        assert frame.check_export("wfn").ok
        expand.assert_not_called()
        shells.assert_not_called()


def test_cube_preflight_checks_allocation_but_defers_numerical_errors(tmp_path):
    frame = AutoFileParser(WATER)[0]
    options = {
        "field": "electron_density",
        "origin": np.zeros(3),
        "axes": np.eye(3),
        "shape": [1, 1, 2],
    }
    target = tmp_path / "field.cube"
    target.write_text("previous")
    with patch.object(_evaluate, "expand_primitives", wraps=_evaluate.expand_primitives) as expand:
        assert "max_values" in frame.check_export("cube", **options, max_values=1).failure.message
        with pytest.raises(ValueError, match="max_values"):
            frame.format_transform("cube", **options, max_values=1)
        failure = frame.format_transform("cube", **options, max_values=1, return_report=True)
        assert not failure.ok and "max_values" in failure.failure.message
        # Each axis endpoint is finite. Combining both negative steps on
        # the skew lattice puts the opposite corner outside float range.
        skew = frame.check_export(
            "cube",
            field="electron_density",
            origin=[-1e308, 0, 0],
            axes=[[-5e307, 0, 0], [-5e307, 5e307, 0], [0, 0, 5e307]],
            shape=[2, 2, 1],
        )
        assert "coordinates overflow" in skew.failure.message
        frame.wavefunction.coefficients[0, 0] = 1e230
        check = frame.check_export("cube", **options, file_path=target)
        assert check.ok and check.value is None
        expand.assert_not_called()
        result = frame.format_transform(check, write_to_disk=True, return_report=True)
        assert not result.ok and "Non-finite Gaussian field" in result.failure.message
        assert target.read_text() == "previous"
        expand.assert_called_once()


@pytest.mark.parametrize("single", [True, False])
def test_direct_cube_rejects_output_conflict_before_sampling(tmp_path, single):
    input_path = tmp_path / "water.molden"
    input_path.write_bytes(WATER.read_bytes())
    file = AutoFileParser(input_path)
    source = file[0] if single else file
    path = tmp_path / "density.cube"
    path.hardlink_to(input_path)
    options = {"field": "electron_density", "file_path": path, "write_to_disk": True}
    with (
        patch.object(_evaluate, "expand_primitives") as expand,
        patch.object(_cube_renderer, "render_cube") as render,
    ):
        check = source.check_export("cube", **options)
        direct = source.format_transform("cube", return_report=True, **options)
        assert check.failure == direct.failure and direct.failure.code == "output_conflict"
        with pytest.raises(FileExistsError):
            source.format_transform("cube", **options)
        assert path.read_bytes() == WATER.read_bytes()
        expand.assert_not_called()
        render.assert_not_called()


@pytest.mark.parametrize("target", ["molden", "wfn", "cube"])
def test_wavefunction_checks_leave_user_selected_units_and_unrelated_data_untouched(target):
    frame = AutoFileParser(WATER)[0]
    wf = frame.wavefunction
    exponents = wf.basis.exponents.to("angstrom**-2")
    wf.basis.exponents = exponents

    class DoNotCopy(np.ndarray):
        def __deepcopy__(self, memo):
            pytest.fail("The overlap matrix is not a writer input")

    wf.overlap_matrix = np.eye(wf.n_functions).view(DoNotCopy)
    options = {"field": "orbital", "orbitals": 0, "spacing": 2} if target == "cube" else {}
    check = frame.check_export(target, **options)
    assert check.ok and wf.basis.exponents is exponents
    assert frame.format_transform(check) == frame.format_transform(target, **options)
    assert wf.basis.exponents is exponents
