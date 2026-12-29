"""Numeric groups shared between standalone files and ORCA/xTB companions."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from molop import AutoBytesParser, AutoFileParser, AutoMemoryParser, AutoTextParser
from molop.io.logic.xtb.output.parsers.XTBAuxiliaryFileParser import XTBAuxiliaryFileParserDisk


FILES = Path(__file__).parent / "test_files"
ENGRAD = FILES / "xtbaux/open/water.engrad"
HESSIAN = FILES / "orca/H2O_hess_orca.hess"


def test_engrad_spaced_headers_and_fortran_exponents_match_disk_and_memory(tmp_path):
    text = ENGRAD.read_text(encoding="utf-8").removeprefix("#\n")
    text = text.replace("Number of atoms", " Number  of\tatoms")
    text = text.replace("gradient in Eh/bohr", " gradient in Eh / Bohr")
    text = text.replace("0.026115530470", "2.6115530470d-02")
    raw = ("\ufeff" + text.replace("\n", "\r\n")).encode()
    path = tmp_path / "job.engrad"
    path.write_bytes(raw)
    expected = AutoFileParser(ENGRAD)[0]
    for result in (AutoFileParser(path), AutoMemoryParser(raw), AutoTextParser(text)):
        assert result.source_format == "engrad"
        np.testing.assert_array_equal(result[0].coords.m, expected.coords.m)
        np.testing.assert_array_equal(result[0].forces.m, expected.forces.m)
        assert result[0].energies.total_energy == expected.energies.total_energy


@pytest.mark.parametrize("structure_only", [True, False])
def test_engrad_reordered_sections_with_the_same_row_count_are_invalid(structure_only):
    text = ENGRAD.read_text(encoding="utf-8")
    energy = text.index("# The current total")
    gradient = text.index("# The current gradient")
    atoms = text.index("# The atomic")
    swapped = text[:energy] + text[gradient:atoms] + text[energy:gradient] + text[atoms:]
    with pytest.raises(ValueError, match="misplaced"):
        AutoTextParser(swapped, parser_detection="engrad", only_extract_structure=structure_only)


@pytest.mark.parametrize(
    "old,new",
    [
        ("total energy in Eh", "total energy in eV"),
        ("gradient in Eh/bohr", "gradient in Eh/Angstrom"),
        ("coordinates in Bohr", "coordinates in Angstrom"),
        ("1.8141371", "１.8141371"),
    ],
)
def test_engrad_does_not_silently_reinterpret_units_or_numeric_fields(old, new):
    text = ENGRAD.read_text(encoding="utf-8")
    with pytest.raises(ValueError):
        AutoTextParser(text.replace(old, new), parser_detection="engrad")


def test_orca_hessian_end_terminates_one_file_and_integer_labels_are_decimal():
    text = HESSIAN.read_text(encoding="utf-8")
    raw = (text.replace("E-", "d-") + "# done\n").encode()
    parsed = AutoBytesParser(raw)
    assert parsed.source_format == "orcahess"
    np.testing.assert_array_equal(parsed[0].hessian.m, AutoFileParser(HESSIAN)[0].hessian.m)
    for bad in (
        text + text,
        text + "0 0 0\n",
        text.replace("$end", "$orca_hessian_file\n$end"),
        text.replace("$hessian\n9", "$hessian\n0_9"),
        text.replace("$atoms\n3", "$atoms\n0_3"),
    ):
        with pytest.raises(ValueError):
            AutoTextParser(bad, parser_detection="orcahess")


@pytest.mark.parametrize("suffix", ["", "0 0 0 H\n", "$coord\n0 0 0 H\n$end\n"])
def test_xtb_coord_ends_after_exactly_one_geometry(suffix, tmp_path):
    body = "$coord angs\n1D0 0 0 O f\n0 0 0 He\n"
    bad = body + "$end\n" + suffix if suffix else body
    for name in ("coord", "lmocent.coord"):
        path = tmp_path / name
        path.write_text(bad, encoding="utf-8")
        with pytest.raises(ValueError):
            AutoFileParser(path)
    with pytest.raises(ValueError):
        AutoTextParser(bad, parser_detection="xtbaux")


def test_xtb_coord_units_and_frozen_flags_do_not_absorb_extra_coordinates():
    text = "$coord angs\n1D0 0 0 O f\n0 0 0 He\n$end\n# done\n"
    parsed = AutoTextParser(text)[0]
    assert parsed.atoms == [8, 2] and parsed.coords.m_as("angstrom")[0, 0] == 1
    with pytest.raises(ValueError, match="extra fields"):
        AutoTextParser(text.replace("O f", "O 1"), parser_detection="xtbaux")


@pytest.mark.parametrize("bad", ["broken", "1D+", "NaN", "1_0", "1e999"])
def test_xtb_energy_validates_auxiliary_columns_even_on_earlier_steps(bad):
    body = "$energy\n1 -1.0D+0 1d2\n2 -2.0 3 4\n$end\n"
    assert AutoMemoryParser(body)[0].energies.total_energy.m_as("hartree") == -2
    with pytest.raises(ValueError):
        AutoMemoryParser(body.replace("1d2", bad), parser_detection="xtbaux")


@pytest.mark.parametrize(
    "invalid",
    [
        {"number of electrons": "2"},
        {"number of molecular orbitals": -1},
        {"number of unpaired electrons": False},
        {"bond orders": [["1", "2", 0.8]]},
        {"method": "PTB", "total energy": False, "partial charges": [0.1]},
        {"total energy": 10**400},
    ],
)
def test_xtb_json_does_not_coerce_malformed_numbers_or_ptb_placeholders(invalid):
    text = json.dumps({"xtb version": "6.7.1", "total energy": -1, **invalid})
    with pytest.raises(ValueError):
        AutoTextParser(text, parser_detection="xtbaux")


def test_xtb_json_version_key_split_across_probe_windows(tmp_path):
    size = XTBAuxiliaryFileParserDisk.probe_bytes
    text = '{"prefix": 0,'.ljust(size - 5)
    text += '"XTB version":"6.7.1", "total energy": -2.5, "tail": 1' + " " * size + "}"
    path = tmp_path / "run.json"
    path.write_text(text, encoding="utf-8")
    assert XTBAuxiliaryFileParserDisk.probe_file_format(path)
    for result in (AutoFileParser(path), AutoMemoryParser(text), AutoBytesParser(text.encode())):
        assert result.source_format == "xtbaux"
        assert result[0].energies.total_energy.m_as("hartree") == -2.5


@pytest.mark.parametrize(
    "text",
    [
        "$coord\n0 ２ 0 H\n$end\n",
        "$vibrational spectrum\n1 a １.0 2.0\n$end\n",
        "$grad\ncycle = １ SCF energy = 1D0 |dE/dxyz| = 0\n2.0 0 0 H\n0 0 0\n$end\n",
        "$grad\ncycle = 1 SCF energy = 1D0 |dE/dxyz| = 0\n２.0 0 0 H\n0 0 0\n$end\n",
    ],
)
def test_xtb_numeric_groups_reject_non_ascii_digits(text):
    with pytest.raises(ValueError):
        AutoTextParser(text, parser_detection="xtbaux")
