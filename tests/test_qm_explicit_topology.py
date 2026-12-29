"""Distinguish explicit QM connectivity from bond-order analyses and geometry inference."""

import json
import pickle
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

from molop import AutoFileParser, AutoMemoryParser
from molop.io.base_models.Molecule import Molecule
from molop.io.logic.gaussian._connectivity import GaussianConnectivity
from molop.structure.FormatConverter import rdmol_to_gjf_connectivity, rdmol_to_gjf_geom
from molop.unit import atom_ureg


_FILES = Path(__file__).parent / "test_files"
_WATER = _FILES / "g16fchk" / "water_raman_hf_sto3g.fchk"
# Neither missing nor extra bonds should be inferred from these distances.
_GEOMETRY = "O 0 0 0\nH 0 0 4\nH 0 0 4.1"
_TABLE = "1 2 1.0 3 1.0\n2\n3"


def _job(
    table=_TABLE,
    geometry=_GEOMETRY,
    *,
    route="# HF Geom=Connectivity",
    state="0 1",
):
    return f"{route}\n\ninput\n\n{state}\n{geometry}\n\n{table}\n\n"


def _frame(text, fmt="gjf", **kwargs):
    return AutoMemoryParser(text, parser_detection=fmt, **kwargs)[0]


def _losses(report):
    assert report.ok, report.failure
    return {field for note in report.warnings for field in note.fields}


def _forbid_inference(*args, **kwargs):
    pytest.fail("an explicit table was replaced by inferred connectivity")


@pytest.mark.parametrize("only_structure", [False, True])
@pytest.mark.parametrize("route", ["# HF Geom=Connectivity", "#P HF Geom=(NoTest,Connectivity)"])
def test_gaussian_native_table_is_preserved_once_and_available_to_sdf(
    monkeypatch, route, only_structure
):
    monkeypatch.setattr(Molecule, "_reconstruct_single_topology", _forbid_inference)
    f = _frame(_job(route=route), only_extract_structure=only_structure)
    assert f.topology_reconstruction_status == "provided"
    assert f.bonds == [(0, 1, 1, 0), (0, 2, 1, 0)]
    assert f.formal_charges == [0, 0, 0]
    assert f.formal_num_radicals == [0, 0, 0]
    assert f.gaussian_connectivity.bonds == ((0, 1, 1.0), (0, 2, 1.0))
    assert f.format_transform("smi") == "[H]O[H]"
    sdf = Chem.MolFromMolBlock(f.format_transform("sdf"), removeHs=False)
    assert sdf.GetNumAtoms() == 3
    assert {a.GetIdx() for a in sdf.GetAtomWithIdx(0).GetNeighbors()} == {1, 2}
    assert sdf.GetBondBetweenAtoms(1, 2) is None
    assert "bonds" in _losses(f.check_export("xyz"))
    restored = type(f).model_validate(f.model_dump(round_trip=True, exclude_defaults=True))
    assert restored.gaussian_connectivity == f.gaussian_connectivity
    assert restored.parsed_additional_sections == f.parsed_additional_sections
    for source in (f, restored):
        for append in (False, True):
            check = source.check_export("gjf", add_gjf_connectivity=append)
            assert not _losses(check).intersection({"bonds", "gaussian_connectivity"})
            text = source.format_transform(check)
            assert text == source.format_transform("gjf", add_gjf_connectivity=append)
            assert text.count(_TABLE) == text.lower().count("connectivity") == 1
            assert text.startswith(route + "\n")
            assert _frame(text).bonds == f.bonds


def test_gaussian_neighbor_can_be_given_once_on_either_endpoint():
    text = _job("1\n2,1,3.0D+00", "N 0 0 0\nN 0 0 3")
    f = _frame(text)
    assert f.bonds == [(0, 1, 3, 0)]
    assert f.format_transform("smi") == "N#N"
    assert "2,1,3.0D+00" in f.format_transform("gjf")


@pytest.mark.parametrize(
    "table, geometry, state",
    [
        ("1 2 1.5\n2", "C 0 0 0\nC 0 0 1.4", "0 1"),
        ("1 2 1.0\n2", "C 0 0 0\nC 0 0 1.5", "0 1"),
        ("1 2 0.1\n2", "H 0 0 0\nH 0 0 0.7", "0 1"),
        ("1 2 1.0\n2", "H 0 0 0\nH 0 0 0.7", "1 2"),
        ("1\n2", "H 0 0 0\nH 0 0 0.7", "0 3"),
    ],
)
def test_ambiguous_gaussian_orders_or_states_remain_distinct_from_a_graph(
    table, geometry, state, monkeypatch
):
    monkeypatch.setattr(Molecule, "_reconstruct_single_topology", _forbid_inference)
    f = _frame(_job(table, geometry, state=state))
    assert f.topology_reconstruction_status is None
    assert not f.bonds and not f.formal_charges and not f.formal_num_radicals
    assert (
        GaussianConnectivity.model_validate_json(f.gaussian_connectivity.model_dump_json())
        == f.gaussian_connectivity
    )
    assert "gaussian_connectivity" in _losses(f.check_export("xyz"))
    report = f.format_transform("gjf", add_gjf_connectivity=True, return_report=True)
    assert "gaussian_connectivity" not in _losses(report)
    assert report.value.count(table) == 1
    assert _frame(report.value).gaussian_connectivity == f.gaussian_connectivity


@pytest.mark.parametrize(
    "table",
    [
        "",
        "1 2 1",
        "1 2\n2",
        "1 2 nan\n2",
        "1 2 -1\n2",
        "1 1 1\n2",
        "1 3 1\n2",
        "1 2 1\n2 1 1",
        "1 2 1\n1",
        "1 2 1\n2\n\n1 2 1\n2",
    ],
)
def test_gaussian_invalid_explicit_table_is_rejected(table):
    with pytest.raises(ValueError, match="(?i)connectivity|bonds"):
        _frame(_job(table, "H 0 0 0\nH 0 0 1"))


def test_gaussian_replacement_removes_only_inherited_connectivity():
    suffix = "$nbo\nBNDIDX\n$end"
    f = _frame(_job(_TABLE + "\n\n" + suffix, route="# HF Geom=(NoTest,Connectivity)"))
    for options in ({"molecule_specifications": "0 1\nHe 0 0 0"}, {"route": "# HF"}):
        report = f.format_transform("gjf", return_report=True, **options)
        assert "bonds" in _losses(report)
        assert "connectivity" not in report.value.lower() and _TABLE not in report.value
        assert suffix.lower() in report.value.lower()
        if "molecule_specifications" in options:
            assert "notest" in report.value.lower() and _frame(report.value).atoms == [2]
    assert "connectivity" not in f.format_transform("gjf", additional_sections="").lower()
    assert f.format_transform("gjf").count(_TABLE) == 1


def test_gaussian_unmarked_user_section_does_not_enable_inference(monkeypatch):
    monkeypatch.setattr(Molecule, "_reconstruct_single_topology", _forbid_inference)
    f = _frame(_job(route="# HF Geom=NoTest"))
    assert f.gaussian_connectivity is None
    assert f.topology_reconstruction_status is None
    text = f.format_transform("gjf", add_gjf_connectivity=True)
    assert text.count(_TABLE) == 1 and text.lower().count("geom=") == 1
    assert _frame(text).topology_reconstruction_status == "provided"


@pytest.mark.parametrize("special", ["H-Bq", "X"])
def test_mixed_real_and_nonreal_centers_never_renumber_a_molecular_graph(special):
    f = _frame(_job("1\n2", f"H 0 0 0\n{special} 0 0 1", state="0 2"))
    assert f.atoms == [1] and f.topology_reconstruction_status is None
    assert f.gaussian_connectivity is None
    assert f.format_transform("gjf", add_gjf_connectivity=True).endswith("\n\n1\n2\n\n")


@pytest.mark.parametrize("only_structure", [False, True])
def test_fchk_neighbor_stride_and_orders_are_preserved_across_formats(only_structure, monkeypatch):
    monkeypatch.setattr(Molecule, "_reconstruct_single_topology", _forbid_inference)
    source = AutoFileParser(_WATER, only_extract_structure=only_structure)
    f = source[0]
    assert f.topology_reconstruction_status == "provided"
    assert f.gaussian_connectivity.bonds == ((0, 1, 1.0), (0, 2, 1.0))
    assert "bonds" in _losses(f.check_export("gjf"))
    for model in (source, f):
        check = model.check_export("gjf", add_gjf_connectivity=True)
        assert "bonds" not in _losses(check)
        out = model.format_transform(check)
        assert _TABLE in out and "geom=connectivity" in out.lower()
        assert _frame(out).bonds == f.bonds
    assert f.format_transform("smi") == "[H]O[H]"
    assert _frame(f.format_transform("sdf"), "sdf").bonds == f.bonds


@pytest.mark.parametrize(
    "path,fmt",
    [("psi4/water_hf.fchk", "psi4fchk"), ("qchem/water_hf_solvent_pcm_cpcm.fchk", "qchemfchk")],
)
def test_alternate_checkpoint_headers_use_the_same_explicit_gaussian_table(path, fmt, tmp_path):
    original = (_FILES / path).read_text()
    assert _frame(original, fmt).gaussian_connectivity is None
    water = _WATER.read_text()
    augmented = (
        original.rstrip() + "\n" + water[water.index("MxBond") : water.index("Virial Ratio")]
    )
    f = _frame(augmented, fmt, only_extract_structure=True)
    assert f.topology_reconstruction_status == "provided"
    assert f.gaussian_connectivity.bonds == ((0, 1, 1.0), (0, 2, 1.0))
    checkpoint = tmp_path / Path(path).name
    checkpoint.write_text(augmented)
    log = (_FILES / path).with_suffix(".out")
    assert AutoFileParser(log)[-1].gaussian_connectivity is None
    matched = AutoFileParser(log, sidecars=checkpoint)[-1]
    assert matched.gaussian_connectivity == f.gaussian_connectivity
    assert matched.topology_reconstruction_status == "provided"
    assert "gaussian_connectivity" in matched.sidecar_sources[0].provided_fields
    assert _frame(matched.format_transform("cml"), "cml").bonds == f.bonds


def test_fchk_only_a_monatomic_center_has_an_unambiguous_charge():
    f = AutoFileParser(_WATER.with_name("H_anion.fchk"), only_extract_structure=True)[0]
    assert f.topology_reconstruction_status == "provided"
    assert f.charge == -1 and f.formal_charges == [-1]
    assert f.rdmol.GetAtomWithIdx(0).GetNumImplicitHs() == 0


def test_fchk_nonring_fractional_bond_is_not_made_aromatic(monkeypatch):
    monkeypatch.setattr(Molecule, "_reconstruct_single_topology", _forbid_inference)
    f = AutoFileParser(_WATER.with_name("ethanol.fchk"), only_extract_structure=True)[0]
    assert (1, 2, 1.5) in f.gaussian_connectivity.bonds
    assert not f.bonds and f.topology_reconstruction_status is None
    dump = f.to_unitless_dump_with_unit_keys(include={"gaussian_connectivity"})
    assert (
        GaussianConnectivity.model_validate_json(
            json.dumps(dump["gaussian_connectivity"], allow_nan=False)
        )
        == f.gaussian_connectivity
    )
    assert pickle.loads(pickle.dumps(f)).gaussian_connectivity == f.gaussian_connectivity
    report = f.format_transform(
        "gjf", add_gjf_connectivity=True, method="HF", basis_set="STO-3G", return_report=True
    )
    assert "gaussian_connectivity" not in _losses(report)
    assert _frame(report.value).gaussian_connectivity == f.gaussian_connectivity


def test_unknown_fchk_orders_can_be_supplied_and_refresh_a_failed_preflight(monkeypatch):
    monkeypatch.setattr(Molecule, "_reconstruct_single_topology", _forbid_inference)
    text = _WATER.read_text()
    f = _frame(text[: text.index("RBond")] + text[text.index("Virial Ratio") :], "g16fchk")
    assert f.gaussian_connectivity.bonds == ((0, 1, None), (0, 2, None))
    assert f.topology_reconstruction_status is None
    original = f.gaussian_connectivity
    checked = f.check_export("gjf", add_gjf_connectivity=True, strict=True)
    assert not checked.ok and "gaussian_connectivity" in checked.failure.missing
    assert _TABLE in f.format_transform("gjf", add_gjf_connectivity=True, suffix=_TABLE)
    f.gaussian_connectivity = GaussianConnectivity(
        atoms=(8, 1, 1), bonds=((0, 1, 1.0), (0, 2, 1.0))
    )
    assert _TABLE in f.format_transform(checked)
    f.gaussian_connectivity = GaussianConnectivity(atoms=(8, 1, 1), bonds=((0, 2, 0.1),))
    result = f.format_transform(checked)
    assert result == f.format_transform("gjf", add_gjf_connectivity=True)
    assert "1 3 0.1" in result
    f.gaussian_connectivity = original
    assert f.format_transform(checked, return_report=True).failure == checked.failure


@pytest.mark.parametrize(
    "label,values",
    [
        ("NBond", [3, 1, 1]),
        ("IBond", [2, 2, 1, 0, 1, 0]),
        ("IBond", [2, 3, 1, 1, 1, 0]),
        ("IBond", [2, 3, 1, 0, 2, 0]),
        ("IBond", [2, 4, 1, 0, 1, 0]),
        ("RBond", [1.5, 1, 1, 0, 1, 0]),
        ("RBond", [-1, 1, -1, 0, 1, 0]),
    ],
)
def test_invalid_fchk_neighbor_tables_are_not_repaired_by_distance(label, values):
    lines = _WATER.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith(label)) + 1
    lines[start] = (
        "".join(f"{value:12d}" for value in values)
        if label != "RBond"
        else "".join(f"{value:16.8E}" for value in values[:5])
    )
    with pytest.raises(ValueError, match="(?i)bond|connectivity"):
        _frame("\n".join(lines) + "\n", "g16fchk", only_extract_structure=True)


@pytest.mark.parametrize(
    "source",
    [
        "orca/water_raman_hf_sto3g.hess",
        "orca/H2O_hess_orca.out",
        "wavefunction/ion.json",
        "g16log/test_mp2.log",
        "xtbout/6-6-1-hess.out",
        "xtbaux/standalone/stdout.out",
        "psi4/water_hf.out",
        "pyscf/water_raw.out",
        "qchem/water_ir.out",
        "cp2kinp/water.inp",
        "vasp_structure/POSCAR",
        "vasp_output/OUTCAR",
    ],
)
def test_qm_coordinates_populations_and_periodic_inputs_are_not_explicit_graphs(source):
    f = AutoFileParser(_FILES / source, sidecars=source.startswith("xtbaux"))[-1]
    assert f.topology_reconstruction_status is None and not f.bonds
    assert getattr(f, "gaussian_connectivity", None) is None
    if source.startswith(("xtb", "orca/H2O", "psi4/")):
        assert f.bond_orders is not None


def _with_positions(graph):
    conf = Chem.Conformer(graph.GetNumAtoms())
    for i in range(graph.GetNumAtoms()):
        conf.SetAtomPosition(i, (float(i), 0.0, 0.0))
    graph.AddConformer(conf)
    return graph


def test_dative_direction_and_nonexplicit_hydrogens_are_reported():
    mol = _with_positions(Chem.MolFromSmiles("[NH3]->[Cu+2]"))
    with pytest.warns(RuntimeWarning, match="direction"):
        assert "1 2 1.0" in rdmol_to_gjf_connectivity(mol)
    with pytest.warns(RuntimeWarning, match="hydrogen"):
        rdmol_to_gjf_geom(mol)
    frame = Molecule.from_rdmol(mol)
    options = {"add_gjf_connectivity": True, "method": "HF", "basis_set": "STO-3G"}
    checked = frame.check_export("gjf", **options)
    assert {"bond_direction", "formal_charges", "hydrogen_count"} <= _losses(checked)
    result = frame.format_transform(checked, return_report=True)
    assert _losses(result) == _losses(checked)
    assert "1 2 1.0" in result.value and "bonds" not in _losses(result)


def test_stereo_and_unknown_bond_types_are_not_silently_changed():
    mol = _with_positions(Chem.MolFromSmiles("F[C@H](Br)I"))
    with pytest.warns(RuntimeWarning, match="stereochemistry"):
        rdmol_to_gjf_connectivity(mol)
    report = Molecule.from_rdmol(mol).check_export("gjf", add_gjf_connectivity=True)
    assert {"stereochemistry", "hydrogen_count"} <= _losses(report)
    unsupported = _with_positions(Chem.MolFromSmiles("[Mo]$[Mo]"))
    with pytest.raises(ValueError, match="QUADRUPLE"):
        rdmol_to_gjf_connectivity(unsupported)
    outcome = Molecule.from_rdmol(unsupported).format_transform(
        "gjf", add_gjf_connectivity=True, return_report=True
    )
    assert not outcome.ok and "QUADRUPLE" in outcome.failure.message
    unsupported.GetConformer().SetAtomPosition(0, (np.nan, 0.0, 0.0))
    with pytest.raises(ValueError, match="finite"):
        rdmol_to_gjf_geom(unsupported)


def test_log_echo_without_table_does_not_request_stale_connectivity():
    f = AutoFileParser(_FILES / "g16log" / "test_mp2.log", only_extract_structure=True)[-1]
    f.keywords = "#p HF Geom=(NoTest,Connectivity)"
    text = f.format_transform("gjf")
    assert "notest" in text.lower() and "connectivity" not in text.lower()
    explicit = f.check_export("gjf", route="# HF Geom=Connectivity")
    assert not explicit.ok and "gaussian_connectivity" in explicit.failure.missing


@pytest.mark.parametrize(
    "mode",
    ["ModConnectivity", "ZMConnectivity", "GenConnectivity", "(Connectivity,ModConnectivity)"],
)
def test_alternate_gaussian_connectivity_modes_keep_their_own_syntax(mode):
    f = _frame(_job(route=f"# HF Geom={mode}"))
    assert f.gaussian_connectivity is None and f.topology_reconstruction_status is None
    assert _TABLE in f.format_transform("gjf")
    assert not f.check_export("gjf", add_gjf_connectivity=True).ok


def test_duplicate_geom_directives_receive_one_connectivity_option():
    f = _frame(_job(route="# HF Geom=NoTest Geom=Print"))
    text = f.format_transform("gjf", add_gjf_connectivity=True)
    assert text.lower().count("geom=") == text.lower().count("connectivity") == 1
    geometry = _frame(text).route_section.semantic_route.geom_options
    assert geometry.no_test and geometry.print and geometry.connectivity


@pytest.mark.parametrize("stem", ["H_anion", "H_ccsd_t"])
def test_single_hydrogen_state_survives_a_checkpoint_input_round_trip(stem):
    f = AutoFileParser(_WATER.with_name(stem + ".fchk"), only_extract_structure=True)[0]
    g = _frame(f.format_transform("gjf", add_gjf_connectivity=True))
    assert g.topology_reconstruction_status == "provided"
    assert g.formal_charges == f.formal_charges == [f.charge]
    assert g.formal_num_radicals == f.formal_num_radicals == [f.multiplicity - 1]


def test_gjf_changing_an_order_invalidates_checked_table_without_new_graph(monkeypatch):
    monkeypatch.setattr(Molecule, "_reconstruct_single_topology", _forbid_inference)
    f = _frame(_job("1 2 1.5\n2", "C 0 0 0\nC 1.4 0 0"))
    check = f.check_export("gjf", add_gjf_connectivity=True)
    assert "1 2 1.5" in f.format_transform(check)
    f.parsed_additional_sections[0].raw = "1 2 0.1\n2"
    result = f.format_transform(check)
    assert result == f.format_transform("gjf", add_gjf_connectivity=True)
    assert "1 2 0.1" in result
    f.parsed_additional_sections[0].raw = "1 3 2\n2"
    assert not f.format_transform(check, return_report=True).ok


def test_gjf_supplied_bond_tuples_report_direction_without_materializing():
    f = Molecule(
        atoms=[7, 29],
        charge=2,
        multiplicity=1,
        coords=np.array([[0, 0, 0], [0, 0, 1.9]]) * atom_ureg.angstrom,
        bonds=[(0, 1, int(Chem.BondType.DATIVE), 0)],
        formal_charges=[0, 2],
        formal_num_radicals=[0, 0],
    )
    assert f._rdmol is None
    assert {"formal_charges", "bond_direction"} <= _losses(
        f.check_export("gjf", add_gjf_connectivity=True)
    )
    assert f._rdmol is None


def test_explicit_checkpoint_sidecar_only_augments_its_matched_frame(monkeypatch):
    monkeypatch.setattr(Molecule, "_reconstruct_single_topology", _forbid_inference)
    source = _FILES / "g16log" / (_WATER.stem + ".log")
    frames = AutoFileParser(source, sidecars=_WATER)
    assert all(f.gaussian_connectivity is None and not f.bonds for f in frames.frames[:-1])
    f = frames[-1]
    assert f.topology_reconstruction_status == "provided"
    assert {"gaussian_connectivity", "bonds", "formal_charges", "formal_num_radicals"} <= set(
        f.sidecar_sources[0].provided_fields
    )
    assert _TABLE in f.format_transform("gjf", add_gjf_connectivity=True)
    assert f.format_transform("smi") == "[H]O[H]"
    np.testing.assert_allclose(f.rdmol.GetConformer().GetPositions(), f.coords.m_as("angstrom"))
    assert AutoFileParser(source, only_last_frame=True)[-1].gaussian_connectivity is None
    assert (
        AutoFileParser(source, sidecars=_WATER, only_extract_structure=True)[
            -1
        ].gaussian_connectivity
        is None
    )


@pytest.mark.parametrize("absent", ["Charge", "Multiplicity"])
def test_checkpoint_state_defaults_do_not_qualify_a_sidecar_table(tmp_path, absent):
    source = _FILES / "g16log" / (_WATER.stem + ".log")
    companion = tmp_path / "partial.fchk"
    companion.write_text(
        "".join(
            line
            for line in _WATER.read_text().splitlines(keepends=True)
            if not line.startswith(absent)
        )
    )
    standalone = AutoFileParser(companion)[0]
    assert standalone.gaussian_connectivity.state_observed is False
    assert not standalone.bonds
    f = AutoFileParser(source, sidecars=companion, only_last_frame=True)[0]
    assert f.gaussian_connectivity is None and f.topology_reconstruction_status is None
    assert "gaussian_connectivity" not in f.sidecar_sources[0].provided_fields


def test_checkpoint_topology_merge_requires_matches_and_never_replaces_an_existing_graph():
    from molop.io.logic.gaussian.log.frame_parsers._g16_sidecars import FCHK
    from molop.io.sidecars import SidecarTrace

    table = GaussianConnectivity(atoms=(8, 1, 1), bonds=((0, 1, 1.0), (0, 2, 1.0)))
    extra = {"gaussian_connectivity": table, "charge": 0, "multiplicity": 1}
    positions = np.arange(9).reshape((3, 3)) * atom_ureg.angstrom
    complete = {"atoms", "charge", "multiplicity", "standard_coords"}
    for missing in complete:
        fields = {"atoms": [8, 1, 1], "coords": positions}
        trace = SidecarTrace(checked=complete - {missing})
        FCHK.merge_structure(fields, extra, trace)
        assert "gaussian_connectivity" not in fields and not trace.provided
    fields = {"atoms": [8, 1, 1], "coords": positions, "bonds": [(1, 2, 1, 0)]}
    trace = SidecarTrace(checked=complete)
    FCHK.merge_structure(fields, extra, trace)
    assert fields["bonds"] == [(1, 2, 1, 0)] and not trace.provided
    del fields["bonds"]
    FCHK.merge_structure(fields, extra, trace)
    np.testing.assert_array_equal(
        fields["provided_topology"].GetConformer().GetPositions(), positions.m
    )


def test_ambiguous_checkpoint_table_stays_raw_after_sidecar_selection():
    f = AutoFileParser(
        _FILES / "g16log/1.log", sidecars=_FILES / "g16fchk/1.fchk", only_last_frame=True
    )[0]
    assert f.gaussian_connectivity.bonds == ((0, 1, 2.0),)
    assert "gaussian_connectivity" in f.sidecar_sources[0].provided_fields
    assert "bonds" not in f.sidecar_sources[0].provided_fields
    assert f.topology_reconstruction_status is None and not f.bonds
