"""All payloads here are synthetic markers, never distributed pseudopotentials."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_registry import write_frame
from molop.io.logic.vasp.input.potcar import assemble_potcar


def _dataset(symbol, name=None):
    title = f"PAW_PBE {name or symbol} synthetic".encode("ascii")
    return (
        b" " + title + b"\n  VRHFIN =" + symbol.encode("ascii") + b": test\n"
        b" TITEL = " + title + b"\n\xff\x80\x00 dummy data  \n End of Dataset\n"
    )


def _file(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)
    return path


def test_potcar_orders_repeated_groups_as_printed_by_poscar_and_preserves_bytes(tmp_path):
    source = SimpleNamespace(
        atoms=[26, 26, 8, 26],
        coords=[[0, 0, i] for i in range(4)],
        cell=[[5, 0, 0], [0, 5, 0], [0, 0, 5]],
    )
    poscar = write_frame("poscar", source)
    species = poscar.splitlines()[5].split()
    assert species == ["Fe", "O", "Fe"]
    iron = _dataset("Fe", "Fe_pv").replace(b"\n", b"\r\n")
    oxygen = _dataset("O")
    fe_file = _file(tmp_path / "Fe_pv" / "POTCAR", iron)
    o_file = _file(tmp_path / "O" / "POTCAR", oxygen)
    expected = iron + oxygen + iron
    mapping = {"O": str(o_file), "Fe": fe_file}
    assert assemble_potcar(species, potcar=mapping) == expected
    assert (
        assemble_potcar(species, potential_dir=str(tmp_path), potentials={"Fe": "Fe_pv"})
        == expected
    )
    complete = _file(tmp_path / "POTCAR", expected)
    assert assemble_potcar(species, potcar=complete) == expected
    assert fe_file.read_bytes() == iron
    assert o_file.read_bytes() == oxygen


@pytest.mark.parametrize(
    "header",
    [
        b" US Ti",
        b"US\tTi",
        b"PAW Ti_sv synthetic",
        b"PAW_PBE Ti_sv synthetic\n PAW radial sets\n PAW \xff\x00 bytes",
        b" TITEL  = PAW_GGA Ti_pv synthetic",
        b"VRHFIN =Ti: dummy",
    ],
)
def test_potcar_recognizes_old_and_new_identifiers_without_requiring_a_date(tmp_path, header):
    data = b"\n" + header + b"\n \tEnd of Dataset "
    path = _file(tmp_path / "POTCAR", data)
    assert assemble_potcar(("Ti",), potcar=str(path)) == data


@pytest.mark.parametrize(
    ("symbol", "name"),
    [("H", "H.5"), ("H", "H1.25"), ("Ti", "Ti_sv_GW"), ("Ce", "Ce_3")],
)
def test_potcar_library_respects_explicit_variant_names(tmp_path, symbol, name):
    data = _dataset(symbol, name)
    _file(tmp_path / name / "POTCAR", data)
    assert assemble_potcar([symbol], potential_dir=tmp_path, potentials={symbol: name}) == data


def test_potcar_does_not_infer_variants_or_search_implicit_paths(tmp_path, monkeypatch):
    _file(tmp_path / "Fe_pv" / "POTCAR", _dataset("Fe", "Fe_pv"))
    monkeypatch.setenv("VASP_PP_PATH", str(tmp_path))
    monkeypatch.chdir(tmp_path)
    with pytest.raises(MissingExportData, match="potential_dir") as no_input:
        assemble_potcar(["Fe"])
    assert no_input.value.fields == ("potcar",)
    with pytest.raises(MissingExportData, match="potential_dir") as no_root:
        assemble_potcar(["Fe"], potentials={"Fe": "Fe_pv"})
    assert no_root.value.fields == ("potential_dir",)
    with pytest.raises(MissingExportData, match=r"Fe[\\/]POTCAR") as no_default:
        assemble_potcar(["Fe"], potential_dir=tmp_path)
    assert no_default.value.fields == ("potential_dir",)
    with pytest.raises(MissingExportData, match="O, N") as incomplete:
        assemble_potcar(["O", "Fe", "N", "N"], potcar={"Fe": tmp_path / "Fe_pv" / "POTCAR"})
    assert incomplete.value.fields == ("potcar",)
    with pytest.raises(MissingExportData, match="missing") as no_file:
        assemble_potcar(["Fe"], potcar=tmp_path / "missing")
    assert no_file.value.fields == ("potcar",)


@pytest.mark.parametrize(
    ("data", "reason"),
    [
        (_dataset("O") + _dataset("Fe"), "expected Fe"),
        (_dataset("F") + _dataset("O"), "expected Fe"),
        (_dataset("Fe"), "1 datasets"),
        (_dataset("Fe") + _dataset("O") + _dataset("Fe"), "Extra"),
        (_dataset("Fe") + _dataset("O") + b"junk", "End of Dataset"),
        (_dataset("Fe") + b"PAW_PBE O\n", "End of Dataset"),
        (_dataset("Fe").replace(b"End of Dataset", b"") + _dataset("O"), "repeated"),
        (b"US Fe\nUS O\nEnd of Dataset\n" + _dataset("O"), "repeated"),
        (_dataset("Fe").replace(b"=Fe:", b"=Al:") + _dataset("O"), "expected Fe"),
        (_dataset("Fe").replace(b" Fe ", b" Fe_pv ", 1) + _dataset("O"), "Conflicting"),
        (b"not a header\nEnd of Dataset\n" + _dataset("O"), "identification"),
        (b"", "0 datasets"),
    ],
)
def test_complete_potcar_rejects_missing_extra_conflicting_or_reordered_data(
    tmp_path, data, reason
):
    path = _file(tmp_path / "POTCAR", data)
    with pytest.raises(ValueError, match=reason) as failure:
        assemble_potcar(["Fe", "O"], potcar=path)
    assert not isinstance(failure.value, MissingExportData)


def test_per_species_files_must_each_supply_one_complete_dataset(tmp_path):
    fe = _file(tmp_path / "Fe", _dataset("Fe") + _dataset("O"))
    oxygen = _file(tmp_path / "O", _dataset("O").rstrip())
    mapping = {"O": oxygen, "Fe": fe}
    with pytest.raises(ValueError, match="Extra"):
        assemble_potcar(["Fe", "O"], potcar=mapping)
    fe.write_bytes(_dataset("Fe").rstrip())
    with pytest.raises(ValueError, match="newline"):
        assemble_potcar(["Fe", "O"], potcar=mapping)
    fe.write_bytes(_dataset("Fe"))
    assert assemble_potcar(["Fe", "O"], potcar=mapping) == fe.read_bytes() + oxygen.read_bytes()
    with pytest.raises(ValueError, match="expected Fe"):
        assemble_potcar(["Fe", "O"], potcar={"Fe": oxygen, "O": fe})


def test_potcar_library_checks_selected_variant_against_dataset(tmp_path):
    _file(tmp_path / "Fe_pv" / "POTCAR", _dataset("Fe", "Fe_sv"))
    with pytest.raises(ValueError, match="Fe_pv"):
        assemble_potcar(["Fe"], potential_dir=tmp_path, potentials={"Fe": "Fe_pv"})
    _file(tmp_path / "Fe" / "POTCAR", _dataset("Fe", "Fe_sv"))
    with pytest.raises(ValueError, match="Fe_sv"):
        assemble_potcar(["Fe"], potential_dir=tmp_path, potentials={"Fe": "Fe"})


@pytest.mark.parametrize(
    "name", ["F", "Ni_pv", "", "../Fe", "Fe/../Fe", "Fe_pv\\POTCAR", "/Fe", "Fe\x00", "Fe_pv\n"]
)
def test_potcar_selector_is_a_single_matching_library_component(tmp_path, name):
    with pytest.raises(ValueError) as failure:
        assemble_potcar(["Fe"], potential_dir=tmp_path, potentials={"Fe": name})
    assert not isinstance(failure.value, MissingExportData)


def test_potcar_requires_an_unambiguous_local_source_and_ordered_species(tmp_path):
    with pytest.raises(ValueError, match="either"):
        assemble_potcar(["Fe"], potcar=tmp_path, potential_dir=tmp_path)
    with pytest.raises(ValueError, match="either"):
        assemble_potcar(["Fe"], potcar={}, potentials={})
    with pytest.raises(ValueError, match="regular"):
        assemble_potcar(["Fe"], potcar=tmp_path)
    with pytest.raises(ValueError, match="directory"):
        assemble_potcar(["Fe"], potential_dir=_file(tmp_path / "single", _dataset("Fe")))
    with pytest.raises(TypeError, match="map"):
        assemble_potcar(["Fe"], potential_dir=tmp_path, potentials=["Fe"])
    with pytest.raises(TypeError, match="path"):
        assemble_potcar(["Fe"], potcar={"Fe": b"not a path"})
    with pytest.raises(MissingExportData, match="species"):
        assemble_potcar([], potcar={})
    for species in ("Fe", {"Fe"}, b"Fe"):
        with pytest.raises(TypeError, match="sequence"):
            assemble_potcar(species, potcar={})
    for symbol in ("Xx", "Fe_pv", "Fe ", "fe"):
        with pytest.raises(ValueError) as failure:
            assemble_potcar([symbol], potcar={})
        assert not isinstance(failure.value, MissingExportData)
