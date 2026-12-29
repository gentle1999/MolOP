"""Parse static Psithon programs as data, including molecule and option scope."""

from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser
from molop.io.codec_exceptions import ParseError


DATA = Path(__file__).parent / "test_files" / "psi4inp"
WATER = DATA / "water.dat"
ACTIVE = DATA / "active.inp"
TD = DATA / "td.psi4"


@pytest.mark.parametrize("path", [WATER, ACTIVE, TD])
def test_psi4_input_roundtrip(path):
    disk = AutoFileParser(path)
    text = disk.format_transform("psi4inp", frame="all")
    for job in (
        disk,
        AutoMemoryParser(text),
        AutoMemoryParser(path.read_bytes().replace(b"\n", b"\r\n")),
    ):
        assert job.source_format == "psi4inp" and job.qm_software == "Psi4"
        assert len(job) == len(disk)
        for before, after in zip(disk, job, strict=True):
            assert after.atoms == before.atoms
            assert (after.charge, after.multiplicity) == (before.charge, before.multiplicity)
            np.testing.assert_allclose(after.coords.m, before.coords.m, atol=1e-9)
            assert after.psi4_options == before.psi4_options
            assert after.task_requests == before.task_requests
            assert after.drivers == before.drivers
            assert after.model_chemistry.method == before.model_chemistry.method
            assert after.basis_set == before.basis_set
    assert disk.format_transform("psi4inp") == disk[-1].format_transform("psi4inp")
    assert disk.format_transform("psi4inp", frame="all", embed_in_one_file=False) == [
        f.format_transform("psi4inp") for f in disk
    ]


def test_psi4_opt_freq_and_new_input():
    job = AutoFileParser(WATER)
    assert len(job) == 1
    request = job.calculation.input
    assert request.model_chemistry.functional == "B3LYP"
    assert [t.task_type for t in request.task_requests] == ["opt", "freq"]
    assert job[0].resource_request.memory.m_as("MB") == pytest.approx(500)
    native = job.format_transform("psi4inp")
    assert native.count("molecule water {") == 1 and "frequency('b3lyp')" in native
    rendered = job.format_transform(
        "psi4inp",
        method="HF",
        basis_set="sto-3g",
        memory="1.5 GB",
        nprocs=2,
        options={"scf__e_convergence": 1e-9},
    )
    assert "optimize" not in rendered and "scf_type" not in rendered
    assert "set scf e_convergence 1e-09" in rendered
    frame = AutoMemoryParser(rendered)[0]
    assert frame.task_requests[0].task_type == "sp"
    assert frame.resource_request.memory.m_as("GB") == pytest.approx(1.5)
    assert frame.resource_request.num_cpu == 2
    assert native == job.format_transform("psi4inp")


def test_psi4_named_molecules_driver_results_and_scope():
    job = AutoFileParser(ACTIVE, capture_source_evidence=True)
    atom, molecule, last = job
    assert [f.molecule_name for f in job] == ["atom", "hydrogen", "hydrogen"]
    assert (atom.atoms, atom.charge, atom.multiplicity) == ([1], 0, 2)
    assert atom.model_chemistry.spin_treatment == "U"
    assert "scf__e_convergence" not in atom.psi4_options
    assert molecule.psi4_options["scf__e_convergence"] == 1e-9
    assert (
        molecule.resource_request.memory.m_as("MiB") == 512
        and molecule.resource_request.num_cpu == 1
    )
    assert molecule.coordinate_source == "inherited"
    assert molecule.input_geometry.directives == ["symmetry c1"]
    np.testing.assert_allclose(molecule.coords.m_as("bohr")[:, 2], [-0.7, 0.7])
    (driver,) = molecule.drivers
    assert driver.targets == ("e", "w") and driver.keywords == {"return_wfn": True}
    assert driver.analyses[0].arguments == ["DIPOLE"]
    assert (last.model_chemistry.method, last.basis_set) == ("MP2", "cc-pvdz")
    assert not last.check_export("psi4inp", options={"basis": "sto-3g"}).ok
    rendered = job.format_transform("psi4inp", frame="all")
    assert "R = 0.7" in rendered and "oeprop(w, 'DIPOLE')" in rendered
    assert rendered.count("molecule hydrogen {") == 1 and "activate(hydrogen)" in rendered
    tail = AutoFileParser(ACTIVE, only_last_frame=True)
    assert len(tail) == 1 and tail[-1].drivers == last.drivers
    assert "molecule hydrogen {" in tail.format_transform("psi4inp")
    geometry = AutoFileParser(ACTIVE, only_extract_structure=True)[1]
    assert geometry.atoms == molecule.atoms and not geometry.task_requests
    np.testing.assert_allclose(geometry.coords.m, molecule.coords.m)


@pytest.mark.parametrize("name", ["", "hydrogen"])
def test_psi4_optimization_keeps_live_geometry_across_requests(name):
    text = f"""molecule {name} {{
0 1
H 0 0 0
H 0 0 1.05
}}
set basis sto-3g
optimize('hf')
set basis cc-pvdz
energy('mp2')
"""
    job = AutoMemoryParser(text)
    assert len(job) == 2 and [f.basis_set for f in job] == ["sto-3g", "cc-pvdz"]
    full = job.format_transform("psi4inp", frame="all")
    assert full.count("molecule ") == 1
    assert full.index("optimize(") < full.index("activate(") < full.index("energy(")
    assert AutoMemoryParser(full)[1].model_chemistry.method == "MP2"
    job[1].coords.m[1, 2] = 1.20
    edited = job.format_transform("psi4inp", frame="all")
    assert edited.count("molecule ") == 2
    assert AutoMemoryParser(edited)[1].coords.m[1, 2] == pytest.approx(1.20)
    declared = AutoMemoryParser(text + text)
    assert declared.format_transform("psi4inp", frame="all").count("molecule ") == 2


def test_psi4_excitation_zmatrix_and_structure_edits():
    frame = AutoFileParser(TD, capture_source_evidence=True)[0]
    assert frame.coordinate_source == "derived"
    assert "H 1 r 2 a" in frame.format_transform("psi4inp")
    (excitation,) = frame.excited_state_requests
    assert (excitation.family, excitation.nroots, excitation.reference_method) == (
        "TDDFT",
        3,
        "B3LYP",
    )
    assert excitation.options["tdscf_tda"] is True
    frame.coords.m[2, 1] = 1.10
    modified = frame.format_transform(
        "psi4inp", options={"tdscf_states": [3, 1], "tdscf_tda": False}
    )
    assert "H 1 r 2 a" not in modified
    copied = AutoMemoryParser(modified)[0]
    assert copied.excited_state_requests[0].nroots == 4
    assert not copied.psi4_options["tdscf_tda"]
    np.testing.assert_allclose(copied.coords.m, frame.coords.m, atol=1e-9)
    assert frame.psi4_options["tdscf_states"] == 3


def test_psi4_psiapi_literals_module_options_and_irc():
    text = '''import psi4
psi4.set_memory('1 GiB')
water = psi4.geometry("""
0 1
O 0 0 0
H 1 0 0
H 0 1 0
no_reorient
no_com
""")
psi4.set_options({"basis": "cc-pvdz", "reference": "rhf"})
psi4.set_module_options("OPTKING", {"OPT_TYPE": "IRC", "IRC_DIRECTION": "BACKWARD"})
psi4.optimize(
    "hf", molecule=water, dertype=1,
)
psi4.core.clean_options()
psi4.properties('ccsd/sto-3g', properties=['dipole','quadrupole'])
'''
    job = AutoMemoryParser(text)
    first, second = job
    assert first.input_geometry.directives == ["no_reorient", "no_com"]
    (request,) = first.task_requests
    assert request.task_type == "irc"
    assert request.options == {"dertype": 1, "irc_direction": -1}
    assert second.psi4_options == {} and second.basis_set == "sto-3g"
    assert second.task_requests[0].properties == ["dipole", "quadrupole"]
    copied = AutoMemoryParser(job.format_transform("psi4inp", frame="all"))
    assert copied[0].psi4_options == first.psi4_options
    assert copied[1].drivers == second.drivers


def test_psi4_fragments_spin_and_ghost_centers():
    def molecule(header):
        return f"molecule dimer {{\n{header}0 2\nH 0 0 0\n--\n0 2\nH 0 0 3\n@He 0 0 5\n}}\nset basis cc-pvdz\nenergy('hf')"

    for header, mult in (("", 3), ("0 1\n--\n", 1)):
        frame = AutoMemoryParser(molecule(header))[0]
        assert frame.atoms == [1, 1] and frame.multiplicity == mult
        assert len(frame.input_geometry.fragments) == 2
        text = frame.format_transform("psi4inp")
        assert "@He 0 0 5" in text
        assert AutoMemoryParser(text)[0].multiplicity == mult
        frame.multiplicity = 4 - mult
        edited = frame.format_transform("psi4inp")
        assert AutoMemoryParser(edited)[0].multiplicity == 4 - mult
        assert not frame.check_export("qcheminp", method="HF", basis_set="sto-3g").ok
    single = AutoMemoryParser("molecule atom { H 0 0 0 }")
    assert single[0].multiplicity == 2 and not single[0].drivers
    call = single.format_transform("psi4inp", method="hf", basis_set="sto-3g")
    assert "set reference uhf" in call


def test_psi4_mixed_geometry_and_mixed_basis():
    source = """molecule mol {
C1 0 0 0
C2 1 0 0
C3 1 1 0
H C3 1.1 C2 104.5 C1 120
symmetry c1
}
basis {
  assign cc-pvdz
  assign C cc-pvtz
}
set pcm true
pcm = {
  Medium {
    SolverType = IEFPCM
    Solvent = Water
  }
}
energy("hf")
"""
    frame = AutoMemoryParser(source)[0]
    assert frame.solvent.solvent == "Water" and frame.model_chemistry.solvation_model == "IEFPCM"
    assert frame.basis_set == "cc-pvdz"
    assert frame.model_chemistry.basis_sets[1].element_symbols == ["C"]
    assert np.linalg.norm(frame.coords.m[3] - frame.coords.m[2]) == pytest.approx(1.1)
    text = frame.format_transform("psi4inp")
    copy = AutoMemoryParser(text)[0]
    assert copy.psi4_blocks == frame.psi4_blocks
    np.testing.assert_allclose(copy.coords.m, frame.coords.m)


@pytest.mark.parametrize(
    "statement",
    [
        "import os",
        "energy(variable)",
        "if True:\n    energy('hf')",
        "energy('hf',molecule=missing)",
        "energy('hf', **kw)",
        "energy('hf', ref_wfn=run_me())",
        "set basis $value",
        "x = 1+2",
        "w = unknown('hf')",
        "oeprop(w,'DIPOLE')",
        "set {\n   reference rhf\n",
        "energy('hf'])",
    ],
)
def test_psi4_rejects_nonstatic_programs(statement):
    with pytest.raises(ParseError):
        AutoMemoryParser("molecule { He 0 0 0 }\n" + statement)


def test_psi4_never_executes_input(tmp_path):
    marker = tmp_path / "marker"
    text = f"molecule {{He 0 0 0}}\nenergy('hf')\nopen({str(marker)!r},'w').write('unsafe')"
    with pytest.raises(ParseError):
        AutoMemoryParser(text)
    assert not marker.exists()


@pytest.mark.parametrize(
    "kwargs",
    [
        {"options": {"basis": "sto-3g"}},
        {"options": {"SCF_TYPE": "df", "scf_type": "pk"}},
        {"options": {"scf_type": "df\nprint(0)"}},
        {"options": {"bad key": "1"}},
        {"options": {"value": np.inf}},
        {"options": []},
        {"memory": "2"},
        {"nprocs": False},
        {"nprocs": 0},
        {"coordinate_decimal_places": -1},
        {"coordinate_decimal_places": 30},
        {"method": "UHF", "options": {"reference": "rhf"}},
    ],
)
def test_psi4_writer_validation(kwargs):
    frame = AutoFileParser(WATER)[0]
    request = {"method": "HF", "basis_set": "cc-pvdz", **kwargs}
    report = frame.check_export("psi4inp", **request)
    assert not report.ok and report.failure.code == "writer_error"


def test_psi4_literal_angular_constants_and_multiline_constraints():
    source = """# Geometry also tested with Gaussian 16:
molecule radical {
  1 2
  N
  X 1 R
  H 1 R 2 TDA
  H 1 R 2 TDA 3 120
  H 1 R 2 TDA 4 120
  R = 1.09
}
set optking {
  frozen_distance = ("
    1 2
    1 3
  ")
}
set basis sto-3g
set reference uhf
optimize('scf')
clean()
"""
    job = AutoMemoryParser(source)
    assert job.source_format == "psi4inp"
    frame = job[0]
    assert frame.atoms == [7, 1, 1, 1]
    first, second, third, _ = frame.coords.m
    assert (second - first) @ (third - first) == pytest.approx(-(1.09**2) / 3, abs=1e-7)
    assert frame.psi4_options["optking__frozen_distance"] == "1 2 1 3"
    text = frame.format_transform("psi4inp")
    assert "TDA" in text and "R = 1.09" in text and "clean()" in text
    assert AutoMemoryParser(text)[0].psi4_options == frame.psi4_options
    with pytest.raises(ParseError, match="Unresolved"):
        AutoMemoryParser(source.replace("R = 1.09", "r = 1.09"))


def test_psi4_literal_basis_and_memory_call():
    text = """molecule { He 0 0 0 }
psi4.core.set_memory_bytes(2000000)
basis small {
    assign minimal
    [minimal]
    spherical
    ****
    He 0
    S 1 1.00
      0.5D+00 1.0
    ****
}
energy("scf")
set basis cc-pvdz
energy("scf")
"""
    job = AutoMemoryParser(text)
    assert job[0].resource_request.memory.m_as("byte") == 2000000
    assert [f.basis_set for f in job] == ["minimal", "cc-pvdz"]
    canonical = job.format_transform("psi4inp", frame="all")
    assert "psi4.core.set_memory_bytes(2000000)" in canonical
    assert "0.5D+00" in canonical
    restored = AutoMemoryParser(canonical)
    assert restored[0].psi4_blocks == job[0].psi4_blocks
    assert restored[1].basis_set == "cc-pvdz"
    job[0].psi4_blocks["basis small"] = "assign sto-3g\n}\ncommand()"
    assert not job[0].check_export("psi4inp").ok


@pytest.mark.parametrize(
    "method,option,family",
    [
        ("td-b3lyp", "tdscf_states", "TDDFT"),
        ("td-hf", "tdscf_states", "TDHF"),
        ("eom-ccsd", "roots_per_irrep", "EOM-CCSD"),
    ],
)
def test_psi4_new_excited_state_input(method, option, family):
    original = AutoFileParser(WATER)[0]
    text = original.format_transform(
        "psi4inp",
        method=method,
        basis_set="sto-3g",
        options={option: [1, 0, 1, 1] if option == "roots_per_irrep" else 3},
    )
    requested = AutoMemoryParser(text)[0].excited_state_requests[0]
    assert requested.family == family and requested.nroots == 3


def test_psi4_df_mp2_uses_algorithm_option():
    frame = AutoFileParser(WATER)[0]
    request = {"method": "df-mp2", "basis_set": "sto-3g"}
    text = frame.format_transform("psi4inp", **request)
    assert "set mp2_type df" in text and "energy('mp2')" in text
    assert not frame.check_export("psi4inp", **request, options={"mp2_type": "conv"}).ok


def test_psi4_literal_options_and_tab_separated_symmetry_roundtrip():
    options = {
        "label": "true",
        "file_prefix": "00012",
        "properties": ["DIPOLE", "A-B", "1", "True"],
        "flags": [True, False, [1, 2]],
    }
    text = (
        "molecule { He 0 0 0\nsymmetry\tc1\n}\n"
        f"psi4.set_options({options!r})\nenergy('hf/sto-3g')\n"
    )
    frame = AutoMemoryParser(text)[0]
    restored = AutoMemoryParser(frame.format_transform("psi4inp"))[0]
    assert restored.input_geometry.directives == ["symmetry c1"]
    assert restored.psi4_options == frame.psi4_options == options


@pytest.mark.parametrize(
    "record",
    ["set e_convergence 1e999", "psi4.set_options({'grid': [1, -1e999]})"],
)
def test_psi4_nonfinite_literals_are_not_valid_input(record):
    with pytest.raises(ParseError, match="Non-finite"):
        AutoMemoryParser(f"molecule {{ He 0 0 0 }}\n{record}\nenergy('hf')")


def test_psi4_named_basis_override_requires_new_request():
    frame = AutoMemoryParser("molecule { He 0 0 0 }\nbasis small { assign sto-3g }\nenergy('hf')")[
        0
    ]
    assert not frame.check_export("psi4inp", options={"basis": "cc-pVDZ"}).ok


@pytest.mark.parametrize(
    "statement",
    ["set basis =", "set scf basis=", "set { basis = }", "set basis == sto-3g", "energy('  ')"],
)
def test_psi4_incomplete_settings_and_empty_method(statement):
    with pytest.raises(ParseError):
        AutoMemoryParser("molecule { He 0 0 0 }\n" + statement, parser_detection="psi4inp")


@pytest.mark.parametrize("name", ["", "atom"])
def test_psi4_geometry_only_redeclarations_preserve_all_positions_and_selection_order(name):
    source = (
        f"molecule {name} {{ He 0 0 0 }}\nmolecule {name} {{ Ne +1.5D-1 0 0 }}\nset basis cc-pvdz\n"
    )
    job = AutoMemoryParser(source)
    assert [f.atoms for f in job] == [[2], [10]]
    assert AutoMemoryParser(source, only_last_frame=True)[0].atoms == [10]
    restored = AutoMemoryParser(job.format_transform("psi4inp", frame=[1, 1, 0]))
    assert [f.atoms for f in restored] == [[10], [10], [2]]
    assert [f.coords.m[0, 0] for f in restored] == pytest.approx([0.15, 0.15, 0])
    assert all(f.basis_set == "cc-pvdz" for f in restored)


def test_psi4_pcm_compact_blocks_preserve_nesting_and_cannot_escape_the_outer_block():
    text = (
        "molecule { He 0 0 0 }\nset pcm true\n"
        "pcm = { Medium {\tSolverType = IEFPCM\n Solvent = Water } }\nenergy('hf')"
    )
    frame = AutoMemoryParser(text)[0]
    restored = AutoMemoryParser(frame.format_transform("psi4inp"))[0]
    assert restored.psi4_blocks == frame.psi4_blocks
    assert restored.solvent.solvent == "Water"
    assert restored.model_chemistry.solvation_model == "IEFPCM"
    frame.psi4_blocks["pcm"] = "} Medium {"
    with pytest.raises(ValueError, match="PCM"):
        frame.format_transform("psi4inp")
