"""Prepared molecular exports follow the fields selected by the writer."""

from collections import UserDict
from types import SimpleNamespace
from unittest.mock import patch

import pytest
from _helpers_export import watch_preparations
from pydantic import BaseModel, ConfigDict
from rdkit import Chem

from molop import AutoMemoryParser
from molop.io import codec_registry
from molop.io.base_models._format_transform import FrameFormatTransformMixin
from molop.unit import atom_ureg


_INPUTS = ("gjf", "orcainp", "qcheminp", "psi4inp")
_REQUEST = {"method": "HF", "basis_set": "sto-3g"}


class _Frame(SimpleNamespace, FrameFormatTransformMixin):
    def __init__(self, **data):
        super().__init__(
            **dict(
                {"atoms": [2], "coords": [[1.0, 0.0, 0.0]], "charge": 0, "multiplicity": 1},
                **data,
            )
        )


def test_input_keyword_helpers_retain_each_formats_native_vocabulary():
    from molop.io.logic.gaussian.input import _source as gaussian
    from molop.io.logic.orca.input import _source as orca

    options = {"method": "HF", "basis_set": "STO-3G", "task": "gradient"}
    assert gaussian.input_keywords(**options) == "#p HF/STO-3G Force"
    assert orca.input_keywords(**options) == "HF STO-3G EnGrad"


def test_native_input_helpers_preserve_frame_and_file_calling_conventions():
    from molop.io.logic.orca.input._orca_inp_renderer import prepare_orca
    from molop.io.logic.psi4.input.renderer import prepare_psi4, prepare_psi4_file
    from molop.io.logic.qchem.input.renderer import prepare_qchem

    orca = AutoMemoryParser("! HF STO-3G\n* xyz 0 1\nHe 1 0 0\n*\n", parser_detection="orcainp")[0]
    assert prepare_orca(orca, nprocs=3).render() == orca._render(nprocs=3)

    qchem = AutoMemoryParser(
        "$molecule\n0 1\nHe 1 0 0\n$end\n$rem\nmethod HF\nbasis STO-3G\n$end\n",
        parser_detection="qcheminp",
    )[0]
    rem = {"scf_convergence": 8}
    assert prepare_qchem(frame=qchem, rem=rem).render() == qchem._render(rem=rem)

    psi4 = AutoMemoryParser(
        "molecule he {\n0 1\nHe 1 0 0\n}\nset basis sto-3g\nenergy('hf')\n",
        parser_detection="psi4inp",
    )
    assert prepare_psi4(psi4[0])(None) == psi4[0]._render()
    plan = prepare_psi4_file(
        psi4.file_frame_separator, [0, 0], psi4.__getitem__, embed_in_one_file=True
    )
    assert plan.render() == psi4._render(frame=[0, 0])


@pytest.fixture
def prepares():
    with watch_preparations() as calls:
        yield calls


def test_program_selector_can_read_pydantic_extras(prepares):
    class ExtraFrame(FrameFormatTransformMixin, BaseModel):
        model_config = ConfigDict(extra="allow")

    frame = ExtraFrame(**vars(_Frame(qm_software="ORCA", keywords="HF STO-3G")))
    check = frame.check_export("orcainp", strict=True)
    assert "HF STO-3G" in frame.format_transform(check)
    frame.keywords = "B3LYP STO-3G"
    assert "B3LYP STO-3G" in frame.format_transform(check)
    assert prepares.call_count == 2


def test_nested_resource_mapping_follows_thread_count(prepares):
    job = AutoMemoryParser(
        "molecule he {\n0 1\nHe 1 0 0\n}\nset basis sto-3g\nenergy('hf')\n",
        parser_detection="psi4inp",
    )
    frame = _Frame(drivers=job[0].drivers, resource_request=UserDict(num_cpu=1))
    check = frame.check_export("psi4inp")
    assert "set_num_threads(1)" in frame.format_transform(check)
    frame.resource_request.update(num_cpu=4)
    assert "set_num_threads(4)" in frame.format_transform(check)
    assert prepares.call_count == 2


@pytest.mark.parametrize("entry", ["direct", "checked", "model"])
@pytest.mark.parametrize("embed", [False, True])
def test_psi4_duplicate_job_reuses_sections_but_replays_declarations(entry, embed):
    from molop.io.logic.psi4.input import renderer

    source = AutoMemoryParser(
        "molecule he {\n0 1\nHe 1 0 0\n}\nset basis sto-3g\noptimize('hf')\n",
        parser_detection="psi4inp",
    )
    options = {"frame": [0, -1], "embed_in_one_file": embed}
    with (
        patch.object(renderer, "prepare_geometry", wraps=renderer.prepare_geometry) as prepare,
        patch.object(renderer, "render_sections", wraps=renderer.render_sections) as render,
        patch.object(
            renderer.Psi4Sections, "render", autospec=True, side_effect=renderer.Psi4Sections.render
        ) as emit,
    ):
        if entry == "checked":
            plan = source.check_export("psi4inp", **options)
            assert plan.ok and prepare.call_count == 1 and not render.called
            result = source.format_transform(plan)
        elif entry == "model":
            result = source._render(**options)
        else:
            result = source.format_transform("psi4inp", **options)
        assert prepare.call_count == render.call_count == 1
        assert emit.call_count == (2 if embed else 1)

    if embed:
        first, second = result.split(source.file_frame_separator)
        assert first.startswith("molecule he {") and second.startswith("activate(he)")
        assert result.count("optimize('hf')") == 2
    else:
        assert len(result) == 2 and result[0] == result[1]
        assert result[0].startswith("molecule he {") and "activate(" not in result[0]


def test_psi4_repeated_job_restores_its_declaration_after_an_intervening_edit():
    from molop.io.logic.psi4.input import renderer

    source = AutoMemoryParser(
        "molecule h2 {\n0 1\nH 0 0 0\nH 0 0 1.05\n}\n"
        "set basis sto-3g\noptimize('hf')\nset basis cc-pvdz\nenergy('mp2')\n",
        parser_detection="psi4inp",
    )
    with patch.object(renderer, "render_sections", wraps=renderer.render_sections) as render:
        plan = source.check_export("psi4inp", frame=[0, 1, 0])
        assert source.format_transform(plan).count("activate(h2)") == 2
        assert render.call_count == 2
        source[1].coords.m[1, 2] = 1.25
        updated = source.format_transform(plan)
        assert render.call_count == 3
    assert "activate(" not in updated and updated.count("molecule h2 {") == 3
    assert updated.count("1.050000") == 2 and updated.count("1.250000") == 1


@pytest.mark.parametrize("target", _INPUTS)
@pytest.mark.parametrize("state", ["charge", "multiplicity"])
def test_new_job_follows_only_unreplaced_fields(prepares, target, state):
    frame = _Frame(
        atom_symbols=["He"],
        keywords="original job",
        keyword_lines=[{"text": "HF"}],
        rem={"method": "hf"},
        psi4_options={"basis": "sto-3g"},
        route_section="# HF",
        sections={"comment": "source"},
    )
    options = {**_REQUEST, state: getattr(frame, state)}
    check = frame.check_export(target, **options)
    original = frame.format_transform(check)
    setattr(frame, state, 9)
    frame.atom_symbols[0] = "H"
    frame.keywords = "changed job"
    frame.keyword_lines.clear()
    frame.rem.clear()
    frame.psi4_options["basis"] = "another"
    frame.route_section = "# B3LYP"
    frame.sections["comment"] = "changed"
    assert frame.format_transform(check) == original
    assert prepares.call_count == 1
    if state == "charge":
        frame.multiplicity = 3
    else:
        frame.charge = -2
    changed = frame.format_transform(check)
    assert prepares.call_count == 2
    assert changed == frame.format_transform(target, **options) != original


def test_gjf_legacy_aliases_and_complete_replacement(prepares):
    frame = _Frame(route_section="#p HF", title_card="old", additional_sections="old")
    options = {
        "options": {"mem": "2GB"},
        "route": "#p HF/sto-3g",
        "suffix": "Extra",
        "title_card": "frame",
        "molecule_specifications": "0 1\nHe 0 1 2\n",
    }
    check = frame.check_export("gjf", strict=True, **options)
    original = frame.format_transform(check)
    frame.route_section = "#p PBE"
    frame.title_card = "another"
    frame.additional_sections = "hidden"
    frame.molecule_specifications = "invalid"
    frame.link0_commands = {"mem": "1GB"}
    frame.coords[0][1] += 1
    frame.multiplicity = 3
    frame.geometry = {"items": [{"is_ghost": True}]}
    assert frame.format_transform(check) == original and prepares.call_count == 1
    options["options"]["mem"] = "4GB"
    assert "%mem=4GB" in frame.format_transform(check)
    assert prepares.call_count == 2


def test_gjf_raw_molecule_still_reads_source_units():
    frame = _Frame(molecule_specifications="0 1\nHe 1 0 0", route_section="# HF Units=Bohr")
    check = frame.check_export("gjf", **_REQUEST)
    assert "0.529177" in frame.format_transform(check)
    frame.route_section = "# HF"
    assert "1.000000" in frame.format_transform(check)


def test_gjf_template_can_gain_a_complete_route():
    frame = _Frame(qm_software="Gaussian", keywords="")
    check = frame.check_export("gjf")
    assert check.writer_modes == ("template",)
    frame.keywords = "#p HF/sto-3g"
    result = frame.format_transform(check, return_report=True)
    assert result.writer_modes == ("job",) and frame.keywords in result.value


@pytest.mark.parametrize("connected", [False, True])
def test_gjf_optional_graph_uses_only_requested_connectivity(prepares, connected):
    source = _Frame(atoms=[6, 6], coords=[[0, 0, 0], [0, 0, 1.4]], rdmol=Chem.MolFromSmiles("CC"))
    options = dict(**_REQUEST, add_gjf_connectivity=connected)
    check = source.check_export("gjf", strict=True, **options)
    first = source.format_transform(check)
    source.rdmol.GetBondWithIdx(0).SetBondType(Chem.BondType.DOUBLE)
    result = source.format_transform(check)
    assert prepares.call_count == (2 if connected else 1)
    assert (result != first) == connected
    assert result == source.format_transform("gjf", **options)


def test_invalid_gaussian_route_remains_a_reusable_diagnostic():
    frame = _Frame()
    options = {"route": {"route": 3}}
    check = frame.check_export("gjf", **options)
    assert not check.ok
    assert frame.format_transform(check, return_report=True).failure == check.failure


@pytest.mark.parametrize("target", ["gjf", "qcheminp", "psi4inp"])
def test_cross_program_special_center_causes_failure_then_recovers(target):
    frame = AutoMemoryParser("! HF STO-3G\n* xyz 0 1\nHe 1 0 0\n*\n", parser_detection="orcainp")[0]
    check = frame.check_export(target, **_REQUEST)
    original = frame.format_transform(check)
    frame.geometry.items[0].is_ghost = True
    failed = frame.format_transform(check, return_report=True)
    assert not failed.ok and "special centers" in failed.failure.message
    frame.geometry.items[0].is_ghost = False
    assert frame.format_transform(check) == original


def test_orca_structured_keywords_can_fall_back_to_labelled_free_text(prepares):
    frame = _Frame(qm_software="ORCA", keyword_lines=[{"text": "HF STO-3G"}], keywords="BLYP")
    check = frame.check_export("orcainp")
    assert "HF STO-3G" in frame.format_transform(check)
    frame.keywords = "B3LYP"
    assert "HF STO-3G" in frame.format_transform(check)
    assert prepares.call_count == 1
    frame.keyword_lines.clear()
    assert "B3LYP" in frame.format_transform(check)
    frame.qm_software = "unrelated"
    assert not frame.format_transform(check, return_report=True).ok


def test_qchem_native_overrides_merge_with_saved_settings():
    frame = _Frame(rem={"method": "HF", "basis": "sto-3g"}, sections={"comment": "saved"})
    options = {"rem": {"scf_convergence": 8}, "sections": {"pcm": "Theory CPCM"}}
    check = frame.check_export("qcheminp", **options)
    first = frame.format_transform(check)
    frame.rem["method"] = "B3LYP"
    frame.sections["comment"] = "edited"
    updated = frame.format_transform(check)
    assert updated == frame.format_transform("qcheminp", **options) != first
    assert "edited" in updated and "B3LYP" in updated


@pytest.mark.parametrize("override", [False, True])
def test_psi4_only_reads_selected_resource_settings(prepares, override):
    frame = AutoMemoryParser(
        'molecule he {\n0 1\nHe 1 0 0\n}\nset basis sto-3g\nset_num_threads(2)\nenergy("hf")\n',
        parser_detection="psi4inp",
    )[0]
    options = {"nprocs": 4, "memory": "2 GB"} if override else {}
    check = frame.check_export("psi4inp", **options)
    original = frame.format_transform(check)
    frame.resource_request.raw = "unrelated"
    assert frame.format_transform(check) == original and prepares.call_count == 1
    frame.resource_request.num_cpu = 3
    frame.memory_spec = "3 GB"
    result = frame.format_transform(check)
    assert prepares.call_count == (1 if override else 2)
    assert (result == original) == override
    assert result == frame.format_transform("psi4inp", **options)


def test_fakeg_only_follows_emitted_metadata_and_reference_energy(prepares):
    frame = _Frame(
        energies={"reference_energy": -2.0 * atom_ureg.hartree},
        total_spin={"spin_square": 2.0, "spin_quantum_number": 1.0},
        cpu_time=4 * atom_ureg.second,
        cpu_time_source="estimated",
        cpu_time_num_processes=2,
        options="%mem=1GB",
    )
    check = frame.check_export("fakeg")
    first = frame.format_transform(check)
    frame.link0_commands = {"mem": "3GB"}
    frame.functional = "irrelevant"
    assert frame.format_transform(check) == first and prepares.call_count == 1
    frame.total_spin["spin_quantum_number"] = 2.0
    spin = frame.format_transform(check)
    assert spin != first and prepares.call_count == 2
    frame.cpu_time_num_processes = 4
    assert "processes=4" in frame.format_transform(check)
    frame.energies["reference_energy"] *= 2
    assert frame.format_transform(check) == frame.format_transform("fakeg") != spin


@pytest.mark.parametrize(
    ("source", "text", "target"),
    [
        ("orcainp", "! HF STO-3G\n* xyz 0 1\nHe 1 0 0\n*\n", "gjf"),
        ("gjf", "#p HF/sto-3g\n\natom\n\n0 1\nHe 1 0 0\n\n", "orcainp"),
        ("qcheminp", "$molecule\n0 1\nHe 1 0 0\n$end\n$rem\nmethod HF\nbasis 3-21G\n$end\n", "gjf"),
    ],
)
def test_cross_program_guard_tracks_center_annotations_but_not_unused_rows(
    prepares, source, text, target
):
    frame = AutoMemoryParser(text, parser_detection=source)[0]
    check = frame.check_export(target, strict=True, **_REQUEST)
    original = frame.format_transform(check)
    if source == "orcainp":
        atom = frame.geometry.items[0]
        atom.x = 3.0
    elif source == "gjf":
        atom = frame.molecule_specifications.molecule_fragments[0].atom_specifications[0]
        atom.coords_part = "3 0 0"
    else:
        atom = frame.input_geometry.fragments[0].centers[0]
        atom.coordinates = ("3", "0", "0")
    assert frame.format_transform(check) == original and prepares.call_count == 1
    if source == "gjf":
        atom.element_label = "Bq"
    else:
        atom.is_ghost = True
    assert not frame.format_transform(check, return_report=True).ok
    assert prepares.call_count == 2


def test_fakeg_detects_energy_loss_by_presence_without_watching_the_discarded_value(prepares):
    from molop.io.base_models.DataClasses import Energies

    frame = _Frame(
        energies=Energies(
            reference_energy=-2.0 * atom_ureg.hartree,
            mp2_energy=-2.1 * atom_ureg.hartree,
        ),
    )
    check = frame.check_export("fakeg")
    original = frame.format_transform(check, return_report=True)
    assert "energies.mp2_energy" in original.warnings[0].fields
    frame.energies.mp2_energy = -2.2 * atom_ureg.hartree
    assert frame.format_transform(check, return_report=True) == original
    assert prepares.call_count == 1
    frame.energies.mp2_energy = None
    updated = frame.format_transform(check, return_report=True)
    assert not updated.warnings and updated.value == original.value
    assert prepares.call_count == 2


@pytest.mark.parametrize(
    ("target", "text"),
    [
        ("orcainp", "! HF STO-3G\n* xyz 0 1\nHe 1 0 0\n*\n"),
        ("gjf", "#p HF/sto-3g\n\natom\n\n0 1\nHe 1 0 0\n\n"),
        ("qcheminp", "$molecule\n0 1\nHe 1 0 0\n$end\n$rem\nmethod HF\nbasis 3-21G\n$end\n"),
        ("psi4inp", 'molecule he {\n0 1\nHe 1 0 0\n}\nset basis sto-3g\nenergy("hf")\n'),
    ],
)
def test_explicit_pair_supersedes_the_native_state_only(prepares, target, text):
    frame = AutoMemoryParser(text, parser_detection=target)[0]
    options = {"charge": 0, "multiplicity": 1}
    check = frame.check_export(target, **options)
    first = frame.format_transform(check)
    if target == "gjf":
        frame.molecule_specifications.total_charge = 1
    elif target == "orcainp":
        frame.geometry.charge = 1
    else:
        frame.input_geometry.state = (1, 2)
    assert frame.format_transform(check) == first and prepares.call_count == 1
    frame.coords.m[0, 0] += 1
    changed = frame.format_transform(check)
    assert changed == frame.format_transform(target, **options) != first


def test_orca_missing_dialect_can_be_supplied_after_a_failed_check(prepares):
    frame = _Frame(keywords="BLYP STO-3G")
    check = frame.check_export("orcainp")
    assert not check.ok
    frame.keywords = "HF STO-3G"
    assert not frame.format_transform(check, return_report=True).ok
    assert prepares.call_count == 1
    frame.qm_software = "ORCA"
    assert "HF STO-3G" in frame.format_transform(check)
    assert prepares.call_count == 2


def _fresh(frame, target, **options):
    return frame.format_transform(frame.check_export(target, **options), return_report=True)


@pytest.mark.parametrize(
    ("target", "native"),
    [
        ("gjf", {"route_section": "# HF", "title_card": "title", "link0_commands": {"mem": "1GB"}}),
        (
            "orcainp",
            {
                "keyword_lines": [{"text": "HF STO-3G"}],
                "comment_lines": [{"text": "title"}],
                "blocks": [{"name": "maxcore", "raw_text": "%maxcore 1024"}],
            },
        ),
        ("fakeg", {"title_card": "title", "options": "%mem=1GB"}),
    ],
)
def test_shadowed_text_is_neither_projected_nor_validated(prepares, target, native):
    frame = _Frame(**native)
    check = frame.check_export(target)
    original = frame.format_transform(check, return_report=True)
    assert original.ok and "title" in original.value
    frame.resources_raw = frame.comments = object()
    if target != "fakeg":
        frame.keywords = frame.qm_software = object()
    assert frame.format_transform(check, return_report=True) == original
    assert prepares.call_count == 1
    assert _fresh(frame, target) == original


def test_gaussian_title_cleanup_uses_an_independent_section_and_falls_back_to_one_comment(prepares):
    frame = AutoMemoryParser("# HF\n\ntitle\n\n0 1\nHe 1 0 0\n\n", parser_detection="gjf")[0]
    frame.route_section.route = "PBE0/3-21G"
    frame.title_card.title_card = "edited-title!"
    frame.comments.add("other")
    checked = frame.check_export("gjf")
    assert "# PBE0/3-21G\n\nedited title" in frame.format_transform(checked)
    assert frame.route_section.route == "PBE0/3-21G"
    assert frame.title_card.title_card == "edited-title!"
    frame.title_card.title_card = "# ----"
    assert "\ntitle\n" in frame.format_transform(checked)
    assert frame.title_card.title_card == "# ----"
    frame.comments[1].text = "ignored"
    assert "\ntitle\n" in frame.format_transform(checked)
    assert prepares.call_count == 2
    frame.comments[0].text = "new title"
    assert "\nnew title\n" in frame.format_transform(checked)
    assert prepares.call_count == 3


def test_fakeg_reads_lazy_link0_only_on_projection_and_preserves_source_comments(prepares):
    from molop.io.base_models.DataClasses import CommentContainer
    from molop.io.logic.gaussian.input.GaussianLink0 import GaussianLink0Commands

    reads = []

    class Source(_Frame):
        @property
        def title_card(self):
            return "title"

        @property
        def link0_commands(self):
            reads.append(1)
            return GaussianLink0Commands()

    frame = Source(comments=CommentContainer(), resources_raw="%mem=1GB")
    frame.comments.add("original")
    checked = frame.check_export("fakeg", strict=True)
    assert "%mem=1GB" in frame.format_transform(checked)
    assert len(reads) == 1
    frame.resources_raw = "%mem=3GB"
    updated = frame.format_transform(checked, return_report=True)
    assert "%mem=3GB" in updated.value and len(reads) == 2
    assert prepares.call_count == 2
    assert updated == _fresh(frame, "fakeg")
    assert [comment.text for comment in frame.comments] == ["original"]


def test_fakeg_observed_timing_and_unreported_spin_are_not_inputs(prepares):
    from molop.io.base_models.DataClasses import TotalSpin

    frame = _Frame(
        total_spin=TotalSpin(spin_quantum_number=1),
        cpu_time=3 * atom_ureg.second,
        cpu_time_source="observed",
        cpu_time_num_processes=2,
    )
    check = frame.check_export("fakeg")
    before = frame.format_transform(check)
    frame.cpu_time_num_processes = 4
    frame.total_spin.spin_quantum_number = 2
    assert frame.format_transform(check) == before and prepares.call_count == 1
    frame.cpu_time_source = "estimated"
    frame.total_spin.spin_square = 6
    updated = frame.format_transform(check, return_report=True)
    assert "processes=4" in updated.value and "S = 2.000000" in updated.value
    assert updated == _fresh(frame, "fakeg")


def test_discarded_energy_and_model_settings_have_the_same_warnings_in_mappings(prepares):
    from molop.io.base_models.DataClasses import Energies, QMModelChemistry

    energies = {"reference_energy": -2 * atom_ureg.hartree, "mp2_energy": -2.1 * atom_ureg.hartree}
    model = {"dispersion_correction": "D3"}
    raw = _Frame(energies=energies, model_chemistry=model)
    typed = _Frame(energies=Energies(**energies), model_chemistry=QMModelChemistry(**model))
    log = raw.check_export("fakeg")
    assert log.warnings == typed.check_export("fakeg").warnings
    assert "energies.mp2_energy" in log.warnings[0].fields
    energies.pop("mp2_energy")
    assert not raw.format_transform(log, return_report=True).warnings

    job = raw.check_export("gjf", **_REQUEST)
    assert job.warnings == typed.check_export("gjf", **_REQUEST).warnings
    assert "model_chemistry.dispersion_correction" in job.warnings[0].fields
    previous = prepares.call_count
    model["dispersion_correction"] = "D4"
    assert raw.format_transform(job, return_report=True).warnings == job.warnings
    assert prepares.call_count == previous
    model.clear()
    assert raw.format_transform(job, return_report=True) == _fresh(raw, "gjf", **_REQUEST)


def test_qchem_product_belongs_to_inline_fsm_only(prepares):
    frame = _Frame(rem={"method": "HF", "basis": "sto-3g", "JOB_TYPE": "sp"})
    checked = frame.check_export("qcheminp")
    original = frame.format_transform(checked)
    frame.product_coords = [[1, 2, 3]] * atom_ureg.angstrom
    assert frame.format_transform(checked) == original and prepares.call_count == 1
    frame.rem["JOB_TYPE"] = "FSM"
    assert "2.0000000000" in frame.format_transform(checked)
    frame.product_coords = None
    failed = frame.format_transform(checked, return_report=True)
    assert failed.missing == ("product_coords",) and prepares.call_count == 3
    assert failed == _fresh(frame, "qcheminp")
    override = frame.check_export("qcheminp", rem={"jobtype": "SP"})
    frame.product_coords = object()
    assert frame.format_transform(override, return_report=True) == _fresh(
        frame, "qcheminp", rem={"jobtype": "SP"}
    )


def test_psi4_uses_only_the_native_thread_count_and_reuses_no_molecule_in_new_jobs(prepares):
    frame = _Frame(
        drivers=[{"name": "energy", "method": "hf"}],
        resource_request={"num_cpu": 2, "raw": "ignored"},
        molecule_start=2,
    )
    native = frame.check_export("psi4inp")
    portable = frame.check_export("psi4inp", **_REQUEST)
    frame.resource_request["raw"] = object()
    assert "set_num_threads(2)" in frame.format_transform(native)
    frame.molecule_start = 1
    assert frame.format_transform(portable) and prepares.call_count == 2
    assert frame.format_transform(native, return_report=True) == _fresh(frame, "psi4inp")
    frame.resource_request["num_cpu"] = 6
    assert "set_num_threads(6)" in frame.format_transform(native)


@pytest.mark.parametrize(
    ("source", "target", "text"),
    [
        (
            "psi4inp",
            "qcheminp",
            'molecule he {\n0 1\nHe 1 0 0\n}\nset basis sto-3g\nenergy("hf")\n',
        ),
        (
            "qcheminp",
            "psi4inp",
            "$molecule\n0 1\nHe 1 0 0\n$end\n$rem\nmethod HF\nbasis sto-3g\n$end\n",
        ),
    ],
)
def test_other_dialect_only_supplies_special_center_checks_when_coordinates_are_complete(
    prepares, source, target, text
):
    frame = AutoMemoryParser(text, parser_detection=source)[0]
    checked = frame.check_export(target, **_REQUEST)
    before = frame.format_transform(checked, return_report=True)
    assert before.ok
    frame.input_geometry.unit = "bohr"
    center = frame.input_geometry.fragments[0].centers[0]
    center.coordinates = ("2", "1", "0")
    assert (
        frame.format_transform(checked, return_report=True) == before and prepares.call_count == 1
    )
    assert _fresh(frame, target, **_REQUEST) == before
    center.is_ghost = True
    failed = frame.format_transform(checked, return_report=True)
    assert not failed.ok and failed == _fresh(frame, target, **_REQUEST)
    center.is_ghost = False
    assert frame.format_transform(checked, return_report=True) == before

    override = {"charge": 0, "multiplicity": 1}
    native = frame.check_export(source, **override)
    frame.input_geometry.state = (1,)
    malformed = frame.format_transform(native, return_report=True)
    assert not malformed.ok and malformed == _fresh(frame, source, **override)
    frame.input_geometry.state = (0, 1)
    assert frame.format_transform(native, return_report=True).ok


@pytest.mark.parametrize("partial", [{"coords": None}, {"atoms": []}])
def test_orca_external_geometry_keeps_its_path_and_state_with_partial_sites(partial):
    native = AutoMemoryParser("! HF STO-3G\n* xyzfile 1 2 ion.xyz\n", parser_detection="orcainp")[0]
    frame = _Frame(geometry=native.geometry, keyword_lines=native.keyword_lines, **partial)
    checked = frame.check_export("orcainp")
    expected = codec_registry.write_frame("orcainp", frame)
    assert "* xyzfile 1 2 ion.xyz" in expected
    assert frame.format_transform(checked) == expected
    frame.geometry.external_path = "bad\npath"
    failed = frame.format_transform(checked, return_report=True)
    assert not failed.ok and failed == _fresh(frame, "orcainp")
    frame.geometry.external_path = "replacement.xyz"
    assert "* xyzfile 1 2 replacement.xyz" in frame.format_transform(checked)


def test_orca_saved_block_uses_raw_text_until_cleared_and_yields_to_explicit_resources(prepares):
    frame = AutoMemoryParser(
        "! HF STO-3G\n%maxcore 1000\n* xyz 0 1\nHe 1 0 0\n*\n", parser_detection="orcainp"
    )[0]
    native = frame.check_export("orcainp")
    supplied = frame.check_export("orcainp", maxcore=3000)
    block = frame.blocks[0]
    block.lines[0].text = "2000"
    assert "%maxcore 1000" in frame.format_transform(native)
    assert prepares.call_count == 2
    block.raw_text = ""
    assert "%maxcore 2000" in frame.format_transform(native)
    assert "%maxcore 3000" in frame.format_transform(supplied)
    assert prepares.call_count == 3
    block.name = "base"
    updated = frame.format_transform(supplied, return_report=True)
    assert prepares.call_count == 4
    assert updated == _fresh(frame, "orcainp", maxcore=3000)


def test_gjf_dynamic_molecule_block_keeps_original_unit_selector_without_loading_on_reuse(prepares):
    reads = []

    class MoleculeBlock:
        def __get__(self, obj, owner=None):
            reads.append(1)
            return "0 1\nHe 1 0 0"

    class Source(_Frame):
        molecule_specifications = MoleculeBlock()

    frame = Source(route_section="# HF Units=Bohr")
    check = frame.check_export("gjf", **_REQUEST)
    assert "0.529177" in frame.format_transform(check)
    assert len(reads) == prepares.call_count == 1
    frame.route_section = "# HF"
    assert "1.000000" in frame.format_transform(check)
    assert len(reads) == prepares.call_count == 2


def test_lazy_orca_program_keeps_the_keyword_fallback_without_loading_on_reuse(prepares):
    reads = []

    class Source(_Frame):
        @property
        def qm_software(self):
            reads.append(1)
            return "ORCA"

    frame = Source(keywords="HF STO-3G")
    check = frame.check_export("orcainp")
    assert "HF STO-3G" in frame.format_transform(check)
    assert len(reads) == prepares.call_count == 1
    frame.keywords = "B3LYP 3-21G"
    assert "B3LYP 3-21G" in frame.format_transform(check)
    assert len(reads) == prepares.call_count == 2


def test_qchem_dynamic_rem_still_uses_and_tracks_product_coordinates(prepares):
    reads = []

    class Source(_Frame):
        def __getattr__(self, name):
            if name == "rem":
                reads.append(1)
                return {"jobtype": "fsm", "method": "HF", "basis": "sto-3g"}
            raise AttributeError(name)

    frame = Source(product_coords=[[1, 2, 3]] * atom_ureg.angstrom)
    check = frame.check_export("qcheminp")
    assert "2.0000000000" in frame.format_transform(check)
    assert len(reads) == prepares.call_count == 1
    frame.product_coords = [[1, 4, 3]] * atom_ureg.angstrom
    updated = frame.format_transform(check, return_report=True)
    assert "4.0000000000" in updated.value
    assert len(reads) == prepares.call_count == 2
    assert updated == _fresh(frame, "qcheminp")


@pytest.mark.parametrize(("chk", "uses_title"), [(True, True), ("explicit.chk", False)])
def test_explicit_allcheck_uses_title_only_for_an_automatic_checkpoint(prepares, chk, uses_title):
    class Source(_Frame):
        @property
        def molecule_specifications(self):
            raise AssertionError("AllCheck should not load the original molecular block")

    frame = Source(title_card="first")
    options = {"route": "# HF Geom=AllCheck", "chk": chk}
    checked = frame.check_export("gjf", **options)
    before = frame.format_transform(checked)
    assert before.startswith("%chk=first.chk" if uses_title else "%chk=explicit.chk")
    frame.coords[0][0] = 3
    frame.charge = 1
    frame.multiplicity = 2
    frame.title_card = "second"
    updated = frame.format_transform(checked, return_report=True)
    assert prepares.call_count == 1 + uses_title
    assert ("second.chk" in updated.value) is uses_title
    assert updated == _fresh(frame, "gjf", **options)
    frame.input_geometry = {"dialect": "qcheminp", "read": ""}
    failed = frame.format_transform(checked, return_report=True)
    assert not failed.ok and failed == _fresh(frame, "gjf", **options)
