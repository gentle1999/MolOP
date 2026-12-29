"""Cross-format dispatch and numerical record boundaries."""

from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser, ParseOptions
from molop.io.base_models.DataClasses import Energies
from molop.io.codec_exceptions import ParseError
from molop.unit import atom_ureg


DATA = Path(__file__).parent / "test_files"


@pytest.mark.parametrize("encoding", ["utf-8-sig", "utf-16"])
@pytest.mark.parametrize(
    "source,fmt",
    [("psi4/water_hf.fchk", "psi4fchk"), ("xtbaux/optimized/xtbopt.xyz", "xtbaux")],
)
def test_disk_probes_match_decoded_sources(tmp_path, source, fmt, encoding):
    path = tmp_path / Path(source).name
    raw = (DATA / source).read_text().replace("\n", "\r\n").encode(encoding)
    path.write_bytes(raw)
    options = ParseOptions(
        source_encoding="utf-8" if encoding == "utf-8-sig" else encoding,
        capture_source_evidence=True,
    )
    loaded = AutoMemoryParser(raw, parse_options=options)
    disk = AutoFileParser(path, parse_options=options)
    batch = AutoParser(path, parse_options=options, n_jobs=1)
    assert disk.source_format == loaded.source_format == batch[0].source_format == fmt
    assert disk.artifact_sha256 == loaded.artifact_sha256 == batch[0].artifact_sha256
    assert disk[0].atoms == loaded[0].atoms
    np.testing.assert_array_equal(disk[0].coords.m, loaded[0].coords.m)


@pytest.mark.parametrize(
    "source,number",
    [
        ("pyscf/water.out", "0.929422000000"),
        ("psi4/water_hf.out", "-0.065470200874"),
        ("qchem/water_mp2.out", "0.1191593746"),
    ],
)
def test_bad_numeric_fields_are_not_python_digit_separators(source, number):
    text = (DATA / source).read_text()
    assert number in text
    with pytest.raises(ParseError, match="coordinate"):
        AutoMemoryParser(text.replace(number, number[:-1] + "_" + number[-1]))


def test_qchem_overflow_is_not_an_energy_observation():
    text = (DATA / "qchem/water_mp2.out").read_text().replace("-74.9643287618", "-1D+500")
    energies = AutoMemoryParser(text, capture_source_evidence=True)[0].energies
    assert energies.reference_energy is None
    assert energies.total_energy.m_as("hartree") == pytest.approx(-75.00228214)
    assert all(np.isfinite(o.value.magnitude) for o in energies.observations)


def test_fakeg_nonfinite_energy_never_replaces_the_destination(tmp_path):
    file = AutoMemoryParser("1\nHe\nHe 0 0 0\n", parser_detection="xyz")
    # Use a calculation frame, which supports editing the energy before export.
    file = AutoMemoryParser(file.format_transform("fakeg"))
    file[0].energies = Energies(reference_energy=np.inf * atom_ureg.hartree)
    path = tmp_path / "job.fakeg"
    path.write_text("keep")
    assert not file.check_export("fakeg").ok
    with pytest.raises(ValueError, match="finite"):
        file.format_transform("fakeg", file_path=path, write_to_disk=True)
    assert path.read_text() == "keep"


def test_disk_probe_reports_invalid_encoding_type():
    with pytest.raises(TypeError, match="source_encoding"):
        AutoFileParser(DATA / "psi4/water_hf.fchk", source_encoding=None)
