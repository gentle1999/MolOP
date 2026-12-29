"""Compatibility of model convenience methods with their coordinate codecs."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from rdkit import Chem

from molop import AutoFileParser
from molop.io import codec_registry
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.io.base_models.data_classes.coordinates import InternalCoords
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_exceptions import ConversionError
from molop.structure.ts_export import export_ts_endpoints
from molop.unit import atom_ureg


_DATA = Path(__file__).parent / "test_files"


def test_internal_coordinates_keep_six_decimal_xyz_precision():
    coords = InternalCoords.from_cartesian_coords(
        ["H", "F"], np.array([[0, 0, 0], [0, 0.12345678, 0]]) * atom_ureg.nanometer
    )
    assert coords.to_XYZ_block() == (
        "2\n\nH 0.000000 0.000000 0.000000\nF 1.234568 0.000000 0.000000"
    )
    assert InternalCoords().to_XYZ_block() == "0\n\n"


def test_molecule_and_endpoint_xyz_keep_the_blank_comment_and_angstrom_units(tmp_path):
    molecule = Molecule(
        atoms=[2],
        coords=np.array([[0.125, 0.0, -0.2]]) * atom_ureg.nanometer,
    )
    block = molecule.to_XYZ()
    assert molecule.format_transform("xyz", blank_comment=True) == block
    assert molecule.check_export("xyz", blank_comment=True).ok
    assert not molecule.check_export("xyz", blank_comment=True, comment="custom").ok
    assert block.splitlines()[:2] == ["1", ""]
    assert block.splitlines()[2].split() == ["He", "1.2500000000", "0.0000000000", "-2.0000000000"]
    graph = Chem.MolFromXYZBlock(block)
    paths = export_ts_endpoints(tmp_path, graph, graph, prefix="sample")
    assert all(path.read_bytes() == block.encode() for path in paths)
    with pytest.raises(ValueError, match="coordinates for every atom"):
        Molecule.from_rdmol(Chem.MolFromSmiles("CC")).to_XYZ()
    np.asarray(molecule.coords.m)[0, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        molecule.to_XYZ()


def test_graph_upgrade_preserves_legacy_xyz_text_and_electronic_state(monkeypatch):
    raw = "1\r\nchlorine\r\nCl 0.0 0.0 0.0\r\n"
    anion = Chem.MolFromSmiles("[Cl-]")
    radical = Chem.MolFromSmiles("[Cl]")
    calls = []

    def reconstruct(text, charge, multiplicity, **kwargs):
        calls.append((text, charge, multiplicity))
        return anion if charge == -1 else radical

    monkeypatch.setattr(codec_registry, "xyz_to_rdmol", reconstruct)
    legacy = SimpleNamespace(to_XYZ_block=lambda: raw, charge=-1, multiplicity=1)
    assert codec_registry.upgrade_coords_to_graph(legacy) is anion
    assert codec_registry.upgrade_coords_to_graph(raw, total_charge=-1) is anion
    assert (
        codec_registry.upgrade_coords_to_graph(legacy, total_charge=0, total_radical_electrons=1)
        is radical
    )
    assert calls == [(raw, -1, 1), (raw, -1, 1), (raw, 0, 2)]
    legacy.rdmol = anion
    legacy.to_XYZ_block = lambda: pytest.fail("Provided graphs must not request coordinates")
    assert codec_registry.upgrade_coords_to_graph(legacy) is anion
    assert len(calls) == 3


def test_graph_upgrade_distinguishes_missing_and_nontext_xyz():
    with pytest.raises(ConversionError, match="No coordinate data"):
        codec_registry.upgrade_coords_to_graph(SimpleNamespace(to_XYZ_block=None))
    with pytest.raises(ConversionError, match="XYZ block must be a string"):
        codec_registry.upgrade_coords_to_graph(SimpleNamespace(to_XYZ_block=lambda: b""))


@pytest.mark.parametrize(
    "sample,options,kept,omitted",
    [
        (
            "g16log/test_nmr.log",
            (False, False, True),
            "atom.dprop.NMR_SHIELDING_ISOTROPIC_PPM_BY_GAUSSIAN",
            "atom.dprop.MULLIKEN_CHARGES_BY_GAUSSIAN",
        ),
        (
            "orca/output_files/local/H2O_hess_orca.out",
            (False, True, False),
            "bond.dprop.MAYER_BOND_ORDER_BY_ORCA",
            "atom.dprop.MULLIKEN_CHARGES_BY_ORCA",
        ),
    ],
)
def test_embedded_sdf_file_honors_selection_without_mutating_the_cached_graph(
    tmp_path, sample, options, kept, omitted
):
    frame = AutoFileParser(_DATA / sample, only_last_frame=True)[0]
    full = frame.to_population_embedded_SDF_block()
    assert kept in full and omitted in full
    assert (
        frame.format_transform(
            "sdf", embed_populations=True, embed_bond_orders=True, embed_nmr=True
        )
        == full
    )
    assert omitted not in frame.format_transform("sdf")
    selected = frame.to_population_embedded_SDF_block(*options)
    assert kept in selected and omitted not in selected
    flags = dict(zip(("embed_populations", "embed_bond_orders", "embed_nmr"), options, strict=True))
    assert frame.check_export("sdf", **flags).ok
    assert frame.format_transform("sdf", **flags) == selected
    assert codec_registry.write("sdf", SimpleNamespace(frames=[frame]), **flags) == selected
    output = tmp_path / "selected.sdf"
    frame.to_population_embedded_SDF_file(output, *options)
    assert output.read_bytes() == selected.encode()
    assert AutoFileParser(output)[0].atoms == frame.atoms
    assert not frame.rdmol.HasProp(kept) and not frame.rdmol.HasProp(omitted)
    assert frame.to_population_embedded_SDF_block() == full


def test_graph_writers_keep_explicit_hydrogens_and_allow_absent_qm_results():
    molecule = Molecule.from_rdmol(Chem.AddHs(Chem.MolFromSmiles("CO")))
    explicit = molecule.to_SMILES()
    assert "[H]" in explicit and "[H]" not in molecule.to_canonical_SMILES()
    assert molecule.format_transform("smi") == explicit
    assert molecule.format_transform("smi", keep_hydrogens=False) == molecule.to_canonical_SMILES()
    assert molecule.format_transform("smi", keep_hydrogens=True) == explicit
    assert molecule.format_transform(
        "sdf", embed_populations=True, embed_bond_orders=True, embed_nmr=True
    ) == molecule.format_transform("sdf")
    assert not molecule.check_export("sdf", engine="openbabel", embed_nmr=True).ok
    for target, name in (("smi", "keep_hydrogens"), ("sdf", "embed_nmr")):
        assert not molecule.check_export(target, **{name: "false"}).ok


@pytest.mark.parametrize("name", ["OUTCAR", "vasprun.xml"])
def test_periodic_sdf_preserves_the_empty_legacy_block_and_protects_the_file(tmp_path, name):
    frame = AutoFileParser(_DATA / "periodic_polymers/pan" / name, only_last_frame=True)[0]
    assert frame.to_population_embedded_SDF_block() == ""
    plan = frame.check_export("sdf", embed_populations=True)
    assert plan.ok
    report = frame.format_transform(plan, return_report=True)
    assert report.missing == ("graph",)
    assert "Periodic contacts" in report.failure.message
    path = tmp_path / "previous.sdf"
    path.write_text("previous")
    with pytest.raises(ValueError, match="without a molecular graph"):
        frame.to_population_embedded_SDF_file(path)
    assert path.read_text() == "previous"


def test_sdf_reads_only_requested_qm_results_and_checks_atom_order():
    original = AutoFileParser(_DATA / "g16log/test_nmr.log", only_last_frame=True)[0]

    class Frame(FrameFormatTransformMixin):
        @property
        def charge_spin_populations(self):
            raise AssertionError("Population data was not requested")

        @property
        def bond_orders(self):
            raise AssertionError("Bond order data was not requested")

    frame = Frame()
    frame.rdmol = original.rdmol
    frame.qm_software = original.qm_software
    frame.nmr = original.nmr
    assert "SHIELDING" not in codec_registry.write_frame("sdf", frame)
    assert frame.check_export("sdf", embed_nmr=True).missing == (
        "source_to_topology_atom_permutation",
    )
    with pytest.raises(ValueError, match="atom order"):
        codec_registry.write_frame("sdf", frame, embed_nmr=True)
    frame.source_to_topology_atom_permutation = original.source_to_topology_atom_permutation
    block = codec_registry.write_frame("sdf", frame, embed_nmr=True)
    assert "NMR_SHIELDING_ISOTROPIC_PPM_BY_GAUSSIAN" in block
    frame.source_to_topology_atom_permutation = list(
        reversed(original.source_to_topology_atom_permutation)
    )
    with pytest.raises(ValueError, match="atom order"):
        codec_registry.write_frame("sdf", frame, embed_nmr=True)


@pytest.mark.parametrize(
    ("field", "flag", "value", "message"),
    [
        (
            "charge_spin_populations",
            "embed_populations",
            SimpleNamespace(population_items=lambda: [("q", SimpleNamespace(values=[0]))]),
            "Population",
        ),
        (
            "bond_orders",
            "embed_bond_orders",
            SimpleNamespace(bond_order_items=lambda: [("b", SimpleNamespace(values=np.eye(3)))]),
            "matrix",
        ),
        (
            "nmr",
            "embed_nmr",
            SimpleNamespace(shielding_tensors=[SimpleNamespace(atom_index=3)]),
            "atom index",
        ),
        (
            "nmr",
            "embed_nmr",
            SimpleNamespace(shielding_tensors=[SimpleNamespace(atom_index=0, atom_symbol="N")]),
            "atom symbol",
        ),
    ],
)
def test_sdf_rejects_misaligned_external_properties(field, flag, value, message):
    frame = SimpleNamespace(
        rdmol=Chem.MolFromSmiles("CC"), source_to_topology_atom_permutation=[0, 1], **{field: value}
    )
    assert codec_registry.write_frame("sdf", frame)
    with pytest.raises(ValueError, match=message):
        codec_registry.write_frame("sdf", frame, **{flag: True})
