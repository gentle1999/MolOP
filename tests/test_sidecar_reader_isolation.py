"""Format identity records provenance. A reader chooses the interpretation of its data."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from molop import AutoFileParser
from molop.io.base_models.DataClasses import MolecularOrbitals, Vibrations, Wavefunction
from molop.io.base_models.FrameParser import FrameParseContext
from molop.io.codec_exceptions import ParseError
from molop.io.logic.gaussian.log.frame_parsers._g16_sidecars import FCHK, GAUSSIAN_SIDECARS
from molop.io.logic.orca.log.frame_parsers._orca_sidecars import ORCA_SIDECARS
from molop.io.logic.qchem.output.frame_parsers.QChemFileFrameParser import QChemFileFrameParserDisk
from molop.io.logic.qm._merge import merge_qm_properties
from molop.io.logic.qm.sidecars import QMSidecars
from molop.io.logic.wavefunction.parsers._basis import BasisBuilder
from molop.io.logic.wavefunction.parsers._tables import attach_wavefunction
from molop.io.logic.wavefunction.parsers.WavefunctionFileParser import (
    CUBE,
    MOLDEN,
    WFN,
    CubeFileParserMemory,
)
from molop.io.sidecars import SidecarTrace
from molop.unit import atom_ureg


FILES = Path(__file__).parent / "test_files"


@pytest.mark.parametrize(
    "stem,kind",
    [("psi4/water_hf", "psi4fchk"), ("qchem/water_hf_solvent_pcm_cpcm", "qchemfchk")],
)
def test_standalone_checkpoints_do_not_use_the_log_handler(stem, kind):
    source = FILES / stem
    log = AutoFileParser(source.with_suffix(".out"), sidecars=True)
    assert [s.kind for s in log[-1].sidecar_sources] == [kind]
    checkpoint = source.with_suffix(".fchk")
    result = AutoFileParser(checkpoint, sidecars=True)
    assert result.source_format == kind
    assert not result[-1].sidecar_sources
    with pytest.raises(ParseError, match="does not support explicit sidecars"):
        AutoFileParser(checkpoint, sidecars="extra.molden")


def test_compound_molden_suffix_priority_and_independent_cube_group(tmp_path):
    log = tmp_path / "input.out"
    handler = QMSidecars(((MOLDEN, WFN), (CUBE,)))
    cube = log.with_suffix(".CUB")
    cube.write_text("found")
    for suffix in (".wfn", ".molden.inp", ".molden", ".molden.input"):
        candidate = log.with_suffix(suffix)
        candidate.write_text("found")
        wavefunction, grid = handler.discover(log)
        assert wavefunction == candidate
        assert grid.samefile(cube)


def test_wavefunction_frame_uses_the_decoder_selected_by_the_file_reader():
    block = (FILES / "pyscf/water_cube.cube").read_text()
    parser = CubeFileParserMemory()._frame_parser(capture_source_evidence=True)
    fields = parser._parse_frame(block, context=FrameParseContext({"source_format": "wfn"}))
    assert fields["grid"].values.size > 0
    assert fields["coordinate_provenance"].startswith("wfn ")


def _hydrogen():
    return {"atoms": [1], "coords": np.zeros((1, 3)) * atom_ureg.angstrom}


def test_gaussian_input_axes_and_rotated_gradients_are_selected_by_the_log():
    unit = atom_ureg.hartree / atom_ureg.bohr
    main = _hydrogen()
    main.update(standard_coords=main["coords"], forces=np.array([[0.1, 0.0, 0.0]]) * unit)
    other = {**_hydrogen(), "forces": np.array([[0.0, 0.1, 0.0]]) * unit}
    with pytest.raises(ValueError, match="inconsistent forces"):
        merge_qm_properties(
            main,
            other,
            {"source_format": "g16log"},
            SidecarTrace(),
            log=QMSidecars(()),
            reader=FCHK,
        )
    trace = SidecarTrace()
    merge_qm_properties(main, other, {}, trace, log=GAUSSIAN_SIDECARS, reader=FCHK)
    assert {"forces", "standard_coords"} <= trace.checked

    for log, orientation in [(GAUSSIAN_SIDECARS, "input"), (QMSidecars(()), "source")]:
        fields = _hydrogen()
        merge_qm_properties(
            fields,
            other,
            {"source_format": "g16log"},
            SidecarTrace(),
            log=log,
            reader=FCHK,
        )
        assert fields["forces_orientation"] == orientation


def test_rounded_orbital_levels_and_spin_are_checked_by_log_policy():
    def levels(value):
        return MolecularOrbitals(
            alpha_energies=np.array([value]) * atom_ureg.hartree, alpha_occupancies=[1.0]
        )

    main = {**_hydrogen(), "molecular_orbitals": levels(-0.123)}
    other = {**_hydrogen(), "molecular_orbitals": levels(-0.12345)}
    with pytest.raises(ValueError, match="orbital energies"):
        merge_qm_properties(
            main,
            other,
            {"source_format": "qchemout"},
            SidecarTrace(),
            log=QMSidecars(()),
            reader=MOLDEN,
        )
    log = QChemFileFrameParserDisk.sidecar_handler
    assert isinstance(log, QMSidecars)
    trace = SidecarTrace()
    merge_qm_properties(main, other, {}, trace, log=log, reader=MOLDEN)
    assert "molecular_orbitals.alpha_energies" in trace.checked
    metadata = {"model_chemistry": SimpleNamespace(spin_treatment="RHF")}
    other["model_chemistry"] = SimpleNamespace(spin_treatment="UHF")
    with pytest.raises(ValueError, match="spin_treatment"):
        merge_qm_properties(main, other, metadata, SidecarTrace(), log=log, reader=MOLDEN)


def _wavefunction(source):
    builder = BasisBuilder()
    builder.add(0, "s", [[1.0, 1.0]])
    return Wavefunction(
        source_format=source,
        basis=builder.build(),
        nuclear_charges=np.array([1.0]),
        coefficients=np.array([[1.0]]),
        source_indices=[1],
    )


@pytest.mark.parametrize("share", [True, False])
def test_native_ao_supplement_requires_explicit_opt_in(share):
    printed = _wavefunction("g16log")
    checkpoint = _wavefunction("g16fchk")
    checkpoint.overlap_matrix = np.eye(1)
    main = {**_hydrogen(), "wavefunction": printed}
    other = {**_hydrogen(), "wavefunction": checkpoint}
    trace = SidecarTrace()
    merge_qm_properties(
        main, other, {}, trace, log=QMSidecars(()), reader=replace(FCHK, share_ao_data=share)
    )
    assert (main["wavefunction"].overlap_matrix is not None) == share
    assert ("wavefunction.overlap_matrix" in trace.provided) == share


@pytest.mark.parametrize("index_base,position", [(0, 1), (1, 0)])
def test_printed_orbital_indices_follow_the_declared_table_origin(index_base, position):
    levels = {"alpha_energies": [-0.9, -0.3]}
    attach_wavefunction(
        {"molecular_orbitals": levels}, _wavefunction("custom"), index_base=index_base
    )
    assert levels["coefficients"][1 - position] is None
    np.testing.assert_equal(levels["coefficients"][position], [1.0])


def test_hessian_mode_precision_and_validation_follow_the_companion_reader():
    def modes(value, index):
        return Vibrations(
            frequencies=np.array([value]) / atom_ureg.cm,
            source_mode_indices=[index],
        )

    main = {**_hydrogen(), "vibrations": modes(201, 1)}
    other = {**_hydrogen(), "vibrations": modes(201.001, 1)}
    # A custom companion with the same suffix or name has no claim to higher precision.
    ordinary = replace(MOLDEN, kind="orcahess")
    merge_qm_properties(main, other, {}, SidecarTrace(), log=ORCA_SIDECARS, reader=ordinary)
    assert main["vibrations"].frequencies.m[0] == 201
    native = replace(ORCA_SIDECARS.groups[0][0], kind="renamed")
    merge_qm_properties(main, other, {}, SidecarTrace(), log=ORCA_SIDECARS, reader=native)
    assert main["vibrations"].frequencies.m[0] == pytest.approx(201.001)
    # Compare the common frequency table before the program's individual mode labels.
    for value, error in [(202, "frequencies"), (201, "mode indices")]:
        other["vibrations"] = modes(value, 2)
        with pytest.raises(ValueError, match=error):
            merge_qm_properties(main, other, {}, SidecarTrace(), log=ORCA_SIDECARS, reader=native)
