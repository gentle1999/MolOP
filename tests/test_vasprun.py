"""VASP XML ionic steps and their correspondence to the source text."""

from hashlib import sha256

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser, AutoParser
from molop.io.codec_exceptions import FormatMismatchError, ParseError


_HEADER = """<?xml version="1.0" encoding="ISO-8859-1"?>
<modeling>
 <generator><i name="program">vasp </i><i name="version">6.3.0</i></generator>
 <incar><i name="IBRION">2</i><i name="NSW">20</i></incar>
 <parameters><separator name="electronic"><i name="ENCUT">400.0</i></separator></parameters>
 <atominfo>
   <atoms>2</atoms>
   <array name="atoms"><set><rc><c>Si </c><c>1</c></rc><rc><c>O</c><c>2</c></rc></set></array>
 </atominfo>
 <structure name="initialpos"/>
"""
_STEP = """<calculation>
  <scstep><energy><i name="e_0_energy">-88.8</i></energy></scstep>
  <structure>
   <crystal><varray name="basis"><v>2 0 0</v><v>1 3 0</v><v>0 0 5</v></varray></crystal>
   <varray name="positions"><v>0 0 0</v><v>0.5 0.25 -0.1</v></varray>
  </structure>
  <varray name="forces"><v>1D-1 -2 0</v><v>-.1 2 0</v></varray>
  <varray name="stress"><v>1 2 0</v><v>2 3 0</v><v>0 0 4</v></varray>
  <energy>
   <i name="e_fr_energy">-12.2</i>
   <i name="e_wo_entrp">-12.0</i>
   <i name="e_0_energy">-12.1</i>
  </energy>
  <dos><i name="efermi">5.8321</i></dos>
  <scstep><energy><i name="e_0_energy">-99.9</i></energy></scstep>
 </calculation>"""
_END = "\n<structure name='finalpos'/>\n</modeling>"
_SOURCE = _HEADER + _STEP + _END


@pytest.mark.parametrize("name", ["vasprun.xml", "vasprun.xml-relax"])
def test_ionic_step_includes_only_its_own_energy_and_forces(tmp_path, name):
    path = tmp_path / name
    path.write_text(_SOURCE)
    for job in (
        AutoFileParser(path, capture_source_evidence=True),
        AutoMemoryParser(_SOURCE.encode(), capture_source_evidence=True),
    ):
        assert job.source_format == "vasprun"
        assert job.qm_software == "VASP" and job.qm_software_version == "6.3.0"
        assert job.model_chemistry.options == {"IBRION": 2, "NSW": 20, "ENCUT": 400.0}
        assert job.task_requests[0].task_type == "opt"
        frame = job.calculation.results
        assert frame.atoms == [14, 8]
        assert frame.pbc == (True, True, True)
        np.testing.assert_allclose(frame.coords.m_as("angstrom"), [[0, 0, 0], [1.25, 0.75, -0.5]])
        np.testing.assert_allclose(frame.cell.m_as("angstrom"), [[2, 0, 0], [1, 3, 0], [0, 0, 5]])
        np.testing.assert_allclose(frame.forces.m_as("eV/angstrom"), [[0.1, -2, 0], [-0.1, 2, 0]])
        np.testing.assert_allclose(frame.stress.m_as("kbar"), [[1, 2, 0], [2, 3, 0], [0, 0, 4]])
        assert frame.fermi_energy.m_as("eV") == pytest.approx(5.8321)
        assert frame.energy_sigma_zero.m_as("eV") == pytest.approx(-12.1)
        assert frame.free_energy.m_as("eV") == pytest.approx(-12.2)
        assert frame.energy_without_entropy.m_as("eV") == pytest.approx(-12.0)
        assert frame.energies.total_energy.m_as("eV") == pytest.approx(-12.1)
        assert len(frame.energies.observations) == 3
        assert frame.status is None
        assert "cell" in frame.check_export("xyz").warnings[0].fields
    assert AutoParser(path, n_jobs=1)[0].detected_format_id == "vasprun"


@pytest.mark.parametrize("end", ["\r\n", "\r", "\n"])
def test_variable_cells_and_exact_step_offsets(end):
    first = (_HEADER + _STEP + "\n<!-- 氧离子 <calculation> --> ").replace("\n", end)
    second = (_STEP.replace("2 0 0", "4 0 0").replace("-12.1", "-13.1") + _END).replace("\n", end)
    raw = (first + second).encode("utf-8-sig")
    job = AutoMemoryParser(raw, capture_source_evidence=True, release_file_content=False)
    assert len(job) == 2
    assert job[0].frame_content == first
    assert job[1].frame_content == second
    assert job[0].cell.m[0, 0] == 2
    assert job[0].coords.m[1, 0] == 1.25
    last = AutoMemoryParser(raw, only_last_frame=True, capture_source_evidence=True)
    assert len(last) == 1 and last[0].file_frame_index == 1
    for frame in (job[-1], last[0]):
        assert frame.coords.m[1, 0] == 2.25
        assert frame.energies.total_energy.m_as("eV") == pytest.approx(-13.1)
        assert frame.source_span.start_byte == len(first.encode("utf-8-sig"))
        assert frame.source_block_sha256 == sha256(second.encode()).hexdigest()


@pytest.mark.parametrize(
    "before,after",
    [
        ("<atoms>2", "<atoms>3"),
        ("<atoms>2", "<atoms>2</atoms><atoms>3"),
        ("<atoms>2", "<types>1</types><atoms>2"),
        ("</atoms>", "</atoms></atominfo><atominfo>"),
        ("</rc><rc>", '</rc></set></array><array name="atoms"><set><rc>'),
        ("</set></array>", "</set><set/></array>"),
        ("</atominfo>", '<array name="atomtypes"><set/></array></atominfo>'),
        ("<c>2</c>", "<c>0</c>"),
        ("<c>2</c>", "<c>1</c>"),
        ("<c>1</c>", "<c>1_0</c>"),
        ("</crystal>", "</crystal></structure><structure>"),
        ('<i name="e_wo_entrp">', '</energy><energy><i name="e_wo_entrp">'),
        ("0.25", "0<extra/>.25"),
        ('name="NSW">20', 'name="NSW">2*'),
        ('name="ENCUT">400.0', 'name="ENCUT">4*00.0'),
        ("<c>Si ", "<c>Xx "),
        ("<v>0 0 5</v>", ""),
        ("<v>0 0 5</v>", "<v>0 0 0</v>"),
        ("0.5 0.25 -0.1", "0.5 0.25"),
        ("0.25", "NaN"),
        ("-12.1", "-2D+999"),
        ("-12.2", "1_2"),
        ("<v>-.1 2 0</v>", ""),
        ("</modeling>", ""),
        ("<modeling>", "<!DOCTYPE modeling><modeling>"),
    ],
)
def test_invalid_xml_and_incomplete_tables_are_rejected(before, after):
    with pytest.raises(ParseError):
        AutoMemoryParser(_SOURCE.replace(before, after), parser_detection="vasprun")


@pytest.mark.parametrize(
    ("source", "replacement", "geometry"),
    [
        ('name="basis"', 'name="basis" unit="Bohr"', True),
        ('name="positions"', 'name="positions" units="Å"', True),
        ("<v>2 0 0", '<v unit="nm">2 0 0', True),
        ('name="forces"', 'name="forces" unit="Ha/Bohr"', False),
        ("<v>1D-1", '<v units="eV/nm">1D-1', False),
        ('name="stress"', 'name="stress" unit="GPa"', False),
        ('name="efermi"', 'name="efermi" unit="Hartree"', False),
        ('name="e_fr_energy"', 'name="e_fr_energy" unit="kJ/mol"', False),
        ("<energy>", '<energy unit="Ry">', False),
    ],
)
def test_vasprun_rejects_conflicting_units_only_for_read_fields(source, replacement, geometry):
    text = _SOURCE.replace(source, replacement)
    with pytest.raises(ParseError, match="unit"):
        AutoMemoryParser(text, parser_detection="vasprun")
    if geometry:
        with pytest.raises(ParseError, match="unit"):
            AutoMemoryParser(text, parser_detection="vasprun", only_extract_structure=True)
    else:
        frame = AutoMemoryParser(text, parser_detection="vasprun", only_extract_structure=True)[0]
        assert frame.atoms == [14, 8] and frame.energies is frame.forces is None


def test_vasprun_native_units_and_pressure_correction():
    source = (
        _SOURCE.replace('name="basis"', 'name="basis" unit="Angstroms"')
        .replace('name="positions"', 'name="positions" units="fractional"')
        .replace('name="forces"', 'name="forces" unit="eV/Å"')
        .replace('name="stress"', 'name="stress" unit="kB"')
        .replace('name="efermi"', 'name="efermi" units="EV"')
        .replace("<energy>", '<energy unit="eV">')
        .replace("</incar>", '<i name="PSTRESS" unit="kbar">2</i></incar>')
    )
    frame = AutoMemoryParser(source)[0]
    np.testing.assert_allclose(frame.coords.m_as("angstrom")[1], [1.25, 0.75, -0.5])
    assert frame.forces.m_as("eV/angstrom")[0, 0] == 0.1
    assert frame.stress.m_as("kbar")[0, 0] == 1
    assert frame.fermi_energy.m_as("eV") == 5.8321
    assert frame.free_energy.m_as("eV") == pytest.approx(-12.2 - 60 / 1602.176634)
    with pytest.raises(ParseError, match="unit"):
        AutoMemoryParser(source.replace('unit="kbar"', 'unit="GPa"'), parser_detection="vasprun")


def test_structure_only_and_missing_ionic_values():
    frame = AutoMemoryParser(_SOURCE.replace("1D-1", "***"), only_extract_structure=True)[0]
    assert frame.atoms == [14, 8]
    assert frame.energies is frame.forces is frame.stress is frame.fermi_energy is None
    text = _SOURCE
    for label, expected in [("e_0_energy", -12.0), ("e_wo_entrp", -12.2), ("e_fr_energy", None)]:
        text = text.replace('name="' + label + '"', 'name="unused"')
        frame = AutoMemoryParser(text)[0]
        if expected is None:
            assert frame.energies is None
        else:
            assert frame.energies.total_energy.m_as("eV") == pytest.approx(expected)
    assert (
        AutoMemoryParser(
            _SOURCE.replace('name="IBRION"', 'name="ISIF"').replace(
                'name="ISIF">2', 'name="ISIF">1'
            )
        )[0].stress
        is None
    )
    with pytest.raises(FormatMismatchError):
        AutoMemoryParser("<other/>", parser_detection="vasprun")


def test_pstress_and_legacy_xml_energies_keep_raw_observations():
    # The ionic free energy includes both PV and a dispersion correction.
    # The absolute SCF energies must not replace that ionic value.
    source = (
        _SOURCE.replace("<incar>", '<incar><i name="PSTRESS">2.5</i>')
        .replace(
            '<i name="e_0_energy">-88.8</i>',
            '<i name="e_fr_energy">-12</i><i name="e_0_energy">-11.9</i>'
            '<i name="e_wo_entrp">-11.8</i>',
        )
        .replace("-12.1", "-0.2")
        .replace(
            '<i name="e_0_energy">-99.9</i>',
            '<i name="e_fr_energy">-3</i><i name="e_0_energy">-2</i>',
        )
    )
    frame = AutoMemoryParser(source, capture_source_evidence=True)[0]
    pv = 2.5 * 30.0 * 1e-22 / 1.602176634e-19
    assert frame.free_energy.m_as("eV") == pytest.approx(-12.2 - pv)
    assert frame.energy_sigma_zero.m_as("eV") == pytest.approx(-12.1 - pv)
    assert frame.energies.total_energy.m_as("eV") == pytest.approx(-12.1 - pv)
    assert frame.energy_without_entropy.m_as("eV") == pytest.approx(-12.0 - pv)
    raw = [entry.value.m_as("eV") for entry in frame.energies.observations]
    assert raw == pytest.approx([-0.2, -12.0, -12.2])


def test_vasprun_atom_types_supply_masses_and_ionic_charge():
    types = """<array name="atomtypes"><set>
      <rc><c>1</c><c>Si</c><c>28.085</c><c>4.0</c></rc>
      <rc><c>1</c><c>O</c><c>15.999</c><c>6.0</c></rc>
    </set></array>"""
    source = _SOURCE.replace("</atominfo>", types + "</atominfo>").replace(
        "<incar>", '<incar><i name="NELECT">9</i>'
    )
    source = source.replace("<atoms>2</atoms>", "<atoms>2</atoms><types>2</types>")
    job = AutoMemoryParser(source)
    assert job.charge == job[0].charge == 1
    np.testing.assert_allclose(job[0].atomic_masses.m_as("amu"), [28.085, 15.999])
    assert AutoMemoryParser(source, total_charge=-1)[0].charge == -1
    partial = AutoMemoryParser(source.replace("<c>6.0</c>", ""))[0]
    assert partial.charge == 0
    assert partial.atomic_masses is not None
    fractional = AutoMemoryParser(source.replace(">9</i>", ">9.5</i>"))[0]
    assert fractional.model_chemistry.options["cell_charge"] == pytest.approx(0.5)
    for bad in (
        source.replace("<types>2</types>", "<types>3</types>"),
        source.replace("<c>Si</c>", "<c>O</c>"),
        source.replace("<c>1</c><c>O", "<c>2</c><c>O"),
        source.replace("28.085", "-1"),
        source.replace("15.999", "1e999"),
        source.replace('name="NSW">20', 'name="NSW">+-1'),
    ):
        with pytest.raises(ParseError):
            AutoMemoryParser(bad, parser_detection="vasprun")


def test_general_xml_still_accepts_molecular_cml_but_never_reinterprets_bad_vasp(tmp_path):
    source = tmp_path / "molecule.xml"
    source.write_text(
        '<molecule xmlns="http://www.xml-cml.org/schema"><atomArray>'
        '<atom id="a1" elementType="C" x3="1" y3="0" z3="0"/>'
        '<atom id="a2" elementType="N" x3="0" y3="0" z3="0"/>'
        "</atomArray></molecule>"
    )
    assert AutoFileParser(source)[0].atoms == [6, 7]
    with pytest.raises(FormatMismatchError):
        AutoFileParser(source, parser_detection="vasprun")
    source.write_text(_SOURCE)
    assert AutoFileParser(source).source_format == "vasprun"
    source.write_text(_SOURCE.replace("</modeling>", ""))
    with pytest.raises(ParseError, match="vasprun.xml"):
        AutoFileParser(source)
