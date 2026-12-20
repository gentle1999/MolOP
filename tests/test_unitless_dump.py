from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from molop.io.base_models.Bases import BaseDataClassWithUnit, PropertyBundle
from molop.io.base_models.DataClasses import (
    NMR,
    BondOrderMatrix,
    EnergyObservation,
    MolecularOrbitals,
    ThermalInformations,
)
from molop.io.logic.gaussian.log.parsers.G16LogFileParser import G16LogFileParserMemory
from molop.unit import atom_ureg


def test_unitless_dump_with_unit_keys_uses_normalized_model_units() -> None:
    thermal = ThermalInformations(
        ZPVE=1 * atom_ureg.hartree / atom_ureg.particle,
        moments_of_inertia=np.array([1.0, 2.0, 3.0]) * atom_ureg.amu * atom_ureg.bohr**2,
    )

    assert thermal.to_unitless_dump_with_unit_keys(exclude_none=True) == {
        "ZPVE (kilocalorie/mole)": thermal.ZPVE.magnitude,
        "moments_of_inertia (bohr^2*unified_atomic_mass_unit)": [1.0, 2.0, 3.0],
    }


def test_unitless_dump_unit_labels_do_not_use_pint_display_strings(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    model = _QuantityList(values=[1.0 * atom_ureg.amu * atom_ureg.bohr**2])

    def _unexpected_unit_string(_: object) -> str:
        raise AssertionError("Pint display formatting must not define the public unit label")

    monkeypatch.setattr(type(atom_ureg.hartree), "__str__", _unexpected_unit_string)

    assert model.to_unitless_dump_with_unit_keys() == {
        "values (bohr^2*unified_atomic_mass_unit)": [1.0]
    }


def test_unitless_dump_with_unit_keys_recurses_into_models_and_mappings() -> None:
    bundle = PropertyBundle(
        scalar_properties={"energy": -1.0 * atom_ureg.hartree, "count": 2},
        metadata={
            "nested": ThermalInformations(S=3 * atom_ureg.calorie / atom_ureg.mol / atom_ureg.K)
        },
    )

    assert bundle.to_unitless_dump_with_unit_keys(exclude_none=True) == {
        "scalar_properties": {"energy (hartree)": -1.0, "count": 2},
        "vector_properties": {},
        "tensor_properties": {},
        "tables": {},
        "spectra": {},
        "series": {},
        "transitions": {},
        "metadata": {"nested": {"S (calorie/(kelvin*mole))": 3}},
    }


class _QuantityList(BaseDataClassWithUnit):
    values: list


def test_unitless_dump_with_unit_keys_annotates_homogeneous_quantity_lists() -> None:
    model = _QuantityList(
        values=[
            np.array([1.0, 2.0]) * atom_ureg.angstrom,
            np.array([3.0, 4.0]) * atom_ureg.angstrom,
        ]
    )

    assert model.to_unitless_dump_with_unit_keys() == {
        "values (angstrom)": [[1.0, 2.0], [3.0, 4.0]]
    }


def test_unitless_dump_with_unit_keys_handles_nested_observation_models() -> None:
    observation = EnergyObservation(
        method="CCSD(T)",
        quantity_semantics="total_energy",
        value=-10.5 * atom_ureg.hartree,
        source_label="E(CCSD(T))",
    )

    assert observation.to_unitless_dump_with_unit_keys() == {
        "method": "CCSD(T)",
        "quantity_semantics": "total_energy",
        "value (hartree)": -10.5,
        "source_label": "E(CCSD(T))",
    }


class _ArrayPayload(BaseDataClassWithUnit):
    quantity_array: Any
    plain_array: np.ndarray
    label_array: np.ndarray


def test_unitless_dump_with_unit_keys_defaults_to_json_safe_array_lists() -> None:
    model = _ArrayPayload(
        quantity_array=np.array([1.0, 2.0]) * atom_ureg.hartree,
        plain_array=np.array([[1, 2], [3, 4]], dtype=np.int64),
        label_array=np.array(["minimum", "ts"]),
    )

    payload = model.to_unitless_dump_with_unit_keys()

    assert payload == {
        "quantity_array (hartree)": [1.0, 2.0],
        "plain_array": [[1, 2], [3, 4]],
        "label_array": ["minimum", "ts"],
    }
    json.dumps(payload)


def test_unitless_dump_with_unit_keys_can_preserve_numeric_ndarray_copies() -> None:
    model = _ArrayPayload(
        quantity_array=np.array([1.0, 2.0]) * atom_ureg.hartree,
        plain_array=np.array([[1, 2], [3, 4]], dtype=np.int64),
        label_array=np.array(["minimum", "ts"]),
    )

    payload = model.to_unitless_dump_with_unit_keys(array_mode="ndarray")

    quantity_array = payload["quantity_array (hartree)"]
    plain_array = payload["plain_array"]
    assert isinstance(quantity_array, np.ndarray)
    assert isinstance(plain_array, np.ndarray)
    assert not np.shares_memory(quantity_array, model.quantity_array.magnitude)
    assert not np.shares_memory(plain_array, model.plain_array)
    assert payload["label_array"] == ["minimum", "ts"]


@pytest.mark.parametrize(
    "value",
    [float("nan"), float("inf"), np.array([1.0, np.nan])],
)
def test_json_array_mode_rejects_non_finite_values(value: Any) -> None:
    model = _NestedSelection(energy=value, ignored=0)

    with pytest.raises(ValueError, match="non-finite"):
        model.to_unitless_dump_with_unit_keys()


def test_masked_quantity_arrays_export_nulls_without_losing_units() -> None:
    for values, mask, expected in (
        ([1.0, np.nan], [False, True], [1.0, None]),
        ([np.nan], [True], [None]),
    ):
        quantity = atom_ureg.Quantity(np.ma.array(values, mask=mask), atom_ureg.hartree)
        model = _NestedSelection(energy=quantity, ignored=0)
        exported = model.to_unitless_dump_with_unit_keys()
        assert exported["energy (hartree)"] == expected
        json.dumps(exported, allow_nan=False)
        binary = model.to_unitless_dump_with_unit_keys(array_mode="ndarray")
        assert not np.shares_memory(binary["energy (hartree)"], quantity.magnitude)
    unmasked_infinity = atom_ureg.Quantity(
        np.ma.array([np.nan, np.inf], mask=[True, False]), atom_ureg.hartree
    )
    with pytest.raises(ValueError, match="non-finite"):
        _NestedSelection(energy=unmasked_infinity, ignored=0).to_unitless_dump_with_unit_keys()


def test_complex_arrays_require_the_binary_sidecar_mode() -> None:
    model = _ArrayPayload(
        quantity_array=np.array([1.0]),
        plain_array=np.array([1.0 + 2.0j]),
        label_array=np.array(["complex"]),
    )

    with pytest.raises(ValueError, match="complex arrays"):
        model.to_unitless_dump_with_unit_keys()
    assert np.array_equal(
        model.to_unitless_dump_with_unit_keys(array_mode="ndarray")["plain_array"],
        model.plain_array,
    )


def test_metadata_only_dump_does_not_trigger_reconstruction() -> None:
    fixture = Path(__file__).parent / "test_files" / "g16log" / "H2O.log"
    frame = G16LogFileParserMemory().parse(fixture.read_text(encoding="utf-8"))[0]
    assert frame.to_unitless_dump_with_unit_keys(include={"charge"}) == {"charge": 0}
    frame.to_unitless_dump_with_unit_keys(
        include={"coords": True, "bonds": True}, exclude={"bonds": True}
    )
    frame.to_unitless_dump_with_unit_keys(
        exclude=frame._TOPOLOGY_VIEW_FIELDS, exclude_computed_fields=True
    )
    assert frame.topology_reconstruction_status is None
    selected = frame.to_unitless_dump_with_unit_keys(
        include={"bonds", "topology_reconstruction_status"}, exclude={"bonds": {0}}
    )
    assert selected == {"bonds": [(0, 2, 1, 0)], "topology_reconstruction_status": "succeeded"}


def test_real_frame_dump_is_separate_complete_and_repeatable() -> None:
    fixture = Path(__file__).resolve().parent / "test_files" / "g16log" / "H2O.log"
    chem_file = G16LogFileParserMemory().parse(fixture.read_text(encoding="utf-8"))
    file_payload = chem_file.to_unitless_dump_with_unit_keys(exclude_none=True)
    frame = chem_file.frames[0]
    source_atoms = list(frame.atoms)
    source_coords = frame.coords.magnitude.copy()

    assert "frames" not in file_payload
    assert "_frames_" not in file_payload
    assert frame.bonds == []
    assert frame.formal_charges == []
    assert frame.formal_num_radicals == []

    first = frame.to_unitless_dump_with_unit_keys(exclude_none=True)
    second = frame.to_unitless_dump_with_unit_keys(exclude_none=True)

    assert first == second
    json.dumps(file_payload, allow_nan=False)
    json.dumps(first, allow_nan=False)
    assert first["atoms"] == source_atoms == [8, 1, 1]
    np.testing.assert_allclose(first["coords (angstrom)"], source_coords)
    assert first["bonds"] == [(0, 1, 1, 0), (0, 2, 1, 0)]
    assert first["formal_charges"] == [0, 0, 0]
    assert first["formal_num_radicals"] == [0, 0, 0]

    ndarray_payload = frame.to_unitless_dump_with_unit_keys(
        exclude_none=True,
        array_mode="ndarray",
    )
    exported_coords = ndarray_payload["coords (angstrom)"]
    assert isinstance(exported_coords, np.ndarray)
    assert not np.shares_memory(exported_coords, frame.coords.magnitude)


class _NestedSelection(BaseDataClassWithUnit):
    energy: object
    ignored: int


class _SelectionPayload(BaseDataClassWithUnit):
    kept: int
    omitted: None = None
    nested: _NestedSelection


def test_unitless_dump_with_unit_keys_preserves_model_dump_selection() -> None:
    model = _SelectionPayload(
        kept=1,
        nested=_NestedSelection(energy=-2.0 * atom_ureg.hartree, ignored=3),
    )

    payload = model.to_unitless_dump_with_unit_keys(
        include={"kept": True, "omitted": True, "nested": {"energy", "ignored"}},
        exclude={"nested": {"ignored"}},
        exclude_none=True,
    )

    assert payload == {"kept": 1, "nested": {"energy (hartree)": -2.0}}


def test_exclude_defaults_compares_arrays_without_losing_nested_selection():
    class Rows(BaseDataClassWithUnit):
        rows: list[ThermalInformations]

    source = Rows(
        rows=[
            ThermalInformations(),
            ThermalInformations(
                ZPVE=1 * atom_ureg.hartree / atom_ureg.particle,
                moments_of_inertia=np.arange(3) * atom_ureg.amu * atom_ureg.bohr**2,
            ),
        ]
    )
    selected = source.to_unitless_dump(
        exclude_defaults=True, round_trip=True, exclude={"rows": {1: {"ZPVE"}}}
    )
    assert selected == {"rows": [{}, {"moments_of_inertia": [0, 1, 2]}]}
    assert MolecularOrbitals().model_dump(exclude_defaults=True, round_trip=True) == {}


def test_exclude_defaults_handles_lazy_graph_and_empty_coordinate_defaults():
    fixture = Path(__file__).parent / "test_files" / "g16log" / "H2O.log"
    frame = G16LogFileParserMemory().parse(fixture.read_text(encoding="utf-8"))[0]
    assert frame.model_dump(include={"charge"}, exclude_defaults=True) == {}
    assert frame.topology_reconstruction_status is None
    dump = frame.model_dump(exclude_defaults=True)
    assert dump["bonds"] == [(0, 1, 1, 0), (0, 2, 1, 0)]
    assert dump["topology_reconstruction_status"] == "succeeded"
    np.testing.assert_array_equal(dump["coords"].m, frame.coords.m)
    assert "charge" not in dump


@pytest.mark.parametrize("exclude_defaults", [False, True])
def test_round_trip_preserves_numeric_sentinels_and_unitless_exports_use_null(exclude_defaults):
    models = [
        BondOrderMatrix(scheme="wiberg", values=np.array([[np.nan, 0.2], [0.2, np.nan]])),
        NMR(
            coupling_atom_indices=[0, 1],
            spin_spin_coupling_j=np.array([[np.nan, 1.0], [1.0, np.nan]]) * atom_ureg.Hz,
        ),
        MolecularOrbitals(
            alpha_energies=np.array([-1.0, np.nan, 0.1]) * atom_ureg.hartree,
            alpha_occupancies=[1.0, None, 0.0],
        ),
        ThermalInformations(rotational_constants=np.array([np.inf, 1, 1]) * atom_ureg.GHz),
    ]
    for model in models:
        dumped = model.model_dump(round_trip=True, exclude_defaults=exclude_defaults)
        restored = type(model).model_validate(dumped)
        assert restored == model
        for export in (restored.to_unitless_dump, restored.to_unitless_dump_with_unit_keys):
            payload = export(round_trip=True, exclude_defaults=exclude_defaults)
            assert "null" in json.dumps(payload, allow_nan=False)


def test_unitless_dump_with_unit_keys_rejects_unknown_array_mode() -> None:
    model = _QuantityList(values=[])

    with pytest.raises(ValueError, match="array_mode"):
        model.to_unitless_dump_with_unit_keys(array_mode="sidecar")  # type: ignore[arg-type]


def test_quantity_sequences_convert_to_one_unit_and_preserve_missing_values() -> None:
    values = [None, 0.5 * atom_ureg.nanometer, 2 * atom_ureg.angstrom]
    payload = _QuantityList(values=values).to_unitless_dump_with_unit_keys()
    assert payload["values (nanometer)"][0] is None
    assert payload["values (nanometer)"][1:] == pytest.approx([0.5, 0.2])
    assert values[-1].units == atom_ureg.angstrom
    assert _QuantityList(values=[None]).to_unitless_dump_with_unit_keys() == {"values": [None]}


@pytest.mark.parametrize("item", [1, 1 * atom_ureg.second])
def test_unit_keys_reject_ambiguous_sequences_and_collisions(item) -> None:
    with pytest.raises(ValueError, match="units"):
        _QuantityList(values=[item, 2 * atom_ureg.angstrom]).to_unitless_dump_with_unit_keys()
    bundle = PropertyBundle(metadata={"x": 1 * atom_ureg.angstrom, "x (angstrom)": 2})
    with pytest.raises(ValueError, match="Duplicate unit-annotated key"):
        bundle.to_unitless_dump_with_unit_keys()


@pytest.mark.parametrize(
    "source",
    [
        "g16log/test_ccsd.log",
        "orca/output_files/local/H2O_hess_orca.out",
        "xtbout/xtb_6_1_opt.out",
    ],
)
def test_summary_json_preserves_nested_energy_evidence(source):
    from molop import AutoFileParser, ParseOptions

    parsed = AutoFileParser(
        Path(__file__).parent / "test_files" / source,
        parse_options=ParseOptions(capture_source_evidence=True),
    )
    observations = parsed[-1].energies.observations
    assert observations
    expected = [obs.to_unitless_dump_with_unit_keys() for obs in observations]
    frame = parsed.to_summary_df(brief=False, flatten_columns=True)
    record = json.loads(frame.to_json(orient="records", double_precision=15))[0]
    cells = record["Energy.observations"]
    assert len(cells) == len(expected)
    for cell, item in zip(cells, expected, strict=True):
        assert cell.pop("value (hartree)") == pytest.approx(item.pop("value (hartree)"))
        assert cell == item
    # Selecting a nested field also limits what appears in the summary.
    subset = parsed[-1].energies.to_summary_dict(include={"observations": {0: {"method"}}})
    assert subset == {("Energy", "observations", ""): [{"method": observations[0].method}]}


@pytest.mark.parametrize("round_trip", [False, True])
def test_summary_applies_missing_value_serializers_without_modifying_sources(round_trip):
    matrix = np.array([[np.nan, 1.5], [1.5, np.nan]]) * atom_ureg.Hz
    nmr = NMR(spin_spin_coupling_j=matrix, spin_spin_coupling_j_components={"FC": matrix})
    thermal = ThermalInformations(rotational_constants=np.array([np.inf, 0.4, 0.4]) * atom_ureg.GHz)
    summary = nmr.to_summary_dict(round_trip=round_trip) | thermal.to_summary_dict(
        round_trip=round_trip
    )
    cells = {k[1]: v for k, v in summary.items()}
    json.dumps(cells, allow_nan=False)
    assert cells["spin_spin_coupling_j"] == [[None, 1.5], [1.5, None]]
    assert cells["spin_spin_coupling_j_components"] == {"FC (hertz)": cells["spin_spin_coupling_j"]}
    assert cells["rotational_constants"] == [None, 0.4, 0.4]
    assert np.isnan(nmr.spin_spin_coupling_j.magnitude[0, 0])
    assert np.isposinf(thermal.rotational_constants.magnitude[0])
