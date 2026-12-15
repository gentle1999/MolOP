from pathlib import Path

import pytest

from molop.io.base_models.ParseContainers import ModelParseResult, TextParseContext
from molop.io.logic.gaussian.log.locators import locate_g16_sections
from molop.io.logic.gaussian.log.parsers._g16_log_file_extractors import (
    extract_g16_termination_status,
)
from molop.io.logic.gaussian.log.parsers.G16LogFileParser import (
    G16LogFileParserMemory,
    G16LogFileParserMixin,
)
from molop.unit import atom_ureg


CCSD_FIXTURE = Path(__file__).resolve().parent / "test_files" / "g16log" / "1.log"
DFT_FIXTURE = Path(__file__).resolve().parent / "test_files" / "g16log" / "H2O.log"
GEN_INHERITANCE_FIXTURE = (
    Path(__file__).resolve().parent / "test_files" / "g16log" / "dsgdb9nsd_000696-4.log"
)
MINIMUM_FREQ_FIXTURE = (
    Path(__file__).resolve().parent / "test_files" / "g16log" / "3-m-Py_anion_Opt.log"
)
TS_FREQ_FIXTURE = Path(__file__).resolve().parent / "test_files" / "g16log" / "5-TS2-Opt.log"


def test_g16log_file_parser_uses_shared_parse_lifecycle() -> None:
    assert "_parse" not in G16LogFileParserMixin.__dict__


def test_g16log_artifact_metadata_does_not_run_segment_parser(monkeypatch) -> None:
    def fail_segment_parse(*_args, **_kwargs):
        raise AssertionError("artifact metadata must not parse segment metadata")

    monkeypatch.setattr(
        G16LogFileParserMixin,
        "_parse_segment_metadata_result",
        fail_segment_parse,
    )

    metadata = G16LogFileParserMemory()._parse_artifact_metadata(
        DFT_FIXTURE.read_text(encoding="utf-8")
    )

    assert metadata == {
        "qm_software": "Gaussian",
        "qm_software_version": "ES64L-G16RevA.03",
    }


def test_g16log_shared_lifecycle_preserves_gen_basis_inheritance() -> None:
    text = GEN_INHERITANCE_FIXTURE.read_text(encoding="utf-8")
    parsed = G16LogFileParserMemory().parse(text)
    last = G16LogFileParserMemory(only_last_frame=True).parse(text)

    assert parsed[-2].basis_set == "6-311+G(d,p)"
    for frame in (parsed[-1], last[-1], last):
        assert frame.basis_set == frame.model_chemistry.basis_set == parsed[-2].basis_set


@pytest.mark.parametrize("change", ["independent", "external"])
def test_g16log_does_not_guess_basis_from_unrelated_jobs(change: str) -> None:
    text = GEN_INHERITANCE_FIXTURE.read_text(encoding="utf-8")
    if change == "independent":
        text = text.replace("/chkbas", "/gen")
    else:
        text = text.replace("%oldchk=dsgdb9nsd_000696-4.chk", "%oldchk=other.chk")
    parsed = G16LogFileParserMemory().parse(text)
    assert parsed[-1].basis_set.lower() == parsed[-1].model_chemistry.basis_set.lower() == "gen"


@pytest.mark.parametrize("only_last_frame", [False, True])
@pytest.mark.parametrize("only_extract_structure", [False, True])
def test_g16log_link0_resources_reach_file_and_frequency_frames(
    only_last_frame: bool, only_extract_structure: bool
) -> None:
    source = (
        DFT_FIXTURE.read_text(encoding="utf-8")
        .replace("%nprocshared=17", "%nproc=32")
        .replace("17 processors", "32 processors")
        .replace("%mem=24GB", "%mem=96GB")
    )
    parsed = G16LogFileParserMemory(
        only_last_frame=only_last_frame, only_extract_structure=only_extract_structure
    ).parse(source)

    assert parsed[-1].task_requests[0].task_type == "freq"
    for model in (parsed, *parsed.frames):
        assert model.options == "%nproc=32\n%mem=96GB\n%chk=H2O.chk"
        assert model.resources_raw == model.resource_request.raw == model.options
        assert model.request_num_cpu == model.resource_request.num_cpu == 32
        assert model.request_memory == model.resource_request.memory
        assert model.request_memory.units == atom_ureg.gibibyte
        assert model.request_memory.magnitude == 96
        assert model.request_memory.m_as("MiB") == 98304
        assert model.resource_request.memory_per_process is None
        dumped = model.to_unitless_dump_with_unit_keys(
            include={"resource_request", "request_memory"}
        )
        assert dumped["resource_request"]["memory (gibibyte)"] == 96
        assert dumped["request_memory (gibibyte)"] == 96


@pytest.mark.parametrize(
    ("directives", "num_cpu", "memory_mib"),
    [
        ("%NProcShared=8", 8, None),
        ("%mem=14000mb", None, 14000),
        ("%mem=131072", None, 1),
        ("%nprocs=28\n%Mem=2GW", 28, 16384),
        ("%cpu=0-3,6", 5, None),
        ("%nproc=bad\n%mem=256MB", None, 256),
        ("%nproc=4\n%mem=unknownGB", 4, None),
        ("%chk=only.chk", None, None),
    ],
)
def test_g16log_only_reports_explicit_link0_requests(
    directives: str, num_cpu: int | None, memory_mib: int | None
) -> None:
    source = (
        f" Gaussian 16:\n *****\n {directives}\n -----\n # sp hf/sto-3g\n -----\n"
        " Use %mem=120MW to provide the minimum amount of memory required to complete this step.\n"
    )
    parsed = G16LogFileParserMemory().parse(source)

    assert parsed.options == directives
    assert parsed.request_num_cpu == parsed.resource_request.num_cpu == num_cpu
    assert parsed.request_memory == parsed.resource_request.memory
    if memory_mib is None:
        assert parsed.request_memory is None
    else:
        assert parsed.request_memory.m_as("MiB") == pytest.approx(memory_mib)
        assert 0 <= parsed.request_memory.magnitude < 1024


def _split_raw_gaussian_blocks(file_content: str) -> tuple[str, list[str]]:
    split_token = "Input orientation:"
    if split_token not in file_content:
        split_token = "Standard orientation:"
    parts = file_content.split(split_token)
    header = parts[0]
    frames = [f"{split_token}{fragment}" for fragment in parts[1:]]
    return header, frames


def test_g16log_link1_sections_propagate_section_metadata_to_later_frames() -> None:
    ccsd_header, ccsd_frames = _split_raw_gaussian_blocks(CCSD_FIXTURE.read_text(encoding="utf-8"))
    dft_header, dft_frames = _split_raw_gaussian_blocks(DFT_FIXTURE.read_text(encoding="utf-8"))

    combined = "\n".join(
        [
            ccsd_header + ccsd_frames[0],
            "Link1:  Proceeding to internal job step number  2.\n"
            + dft_header
            + dft_frames[0]
            + dft_frames[1],
        ]
    )

    parsed = G16LogFileParserMemory().parse(combined)

    assert len(parsed) == 3

    assert "ccsd/aug-cc-pvtz" in parsed[0].keywords.lower()
    assert parsed[0].title_card.strip() == "Title Card Required"
    assert parsed[0].resource_request.num_cpu == 32
    assert parsed[0].resource_request.memory.m_as("GiB") == pytest.approx(60)
    assert parsed.options == parsed[-1].options == parsed.resources_raw
    assert parsed.options != parsed[0].options

    for frame in parsed[1:]:
        assert frame.resource_request.num_cpu == 17
        assert frame.resource_request.memory.m_as("GiB") == pytest.approx(24)
        assert "b3lyp/6-31g(d)" in frame.keywords.lower()
        assert "ccsd/aug-cc-pvtz" not in frame.keywords.lower()
        assert frame.title_card.strip() == "opt and freq in PhCl/MeOH=20/1"


def test_g16log_frame_resources_are_independently_editable() -> None:
    parsed = G16LogFileParserMemory().parse(DFT_FIXTURE.read_text(encoding="utf-8"))
    parsed[0].resource_request.num_cpu = 3
    parsed[0].project_common_qm_fields()
    assert parsed[0].request_num_cpu == 3
    assert parsed[1].resource_request.num_cpu == parsed[1].request_num_cpu == 17

    parsed[-1].resource_request.num_cpu = 4
    assert parsed.resource_request.num_cpu == parsed.request_num_cpu == 17


def test_g16log_link1_segments_export_distinct_protocol_evidence() -> None:
    ccsd_header, ccsd_frames = _split_raw_gaussian_blocks(CCSD_FIXTURE.read_text(encoding="utf-8"))
    dft_header, dft_frames = _split_raw_gaussian_blocks(DFT_FIXTURE.read_text(encoding="utf-8"))
    combined = "\n".join(
        [
            ccsd_header + ccsd_frames[0],
            "Link1:  Proceeding to internal job step number  2.\n"
            + dft_header
            + dft_frames[0]
            + dft_frames[1],
        ]
    )

    parsed = G16LogFileParserMemory(capture_source_evidence=True).parse(combined)

    assert [frame.file_frame_index for frame in parsed.frames] == [0, 1, 2]
    first, second = [segment for segment in parsed.source_segments if segment.protocol is not None]
    assert first.protocol is not None
    assert first.protocol["method_family"] == "CCSD"
    assert second.protocol is not None
    assert second.protocol["method_family"] == "DFT"
    assert [request["task_type"] for request in second.task_requests] == ["opt", "freq"]


def test_g16log_segment_metadata_result_is_canonical_model_data() -> None:
    parser = G16LogFileParserMemory()
    result = parser._parse_segment_metadata_result(DFT_FIXTURE.read_text(encoding="utf-8"))
    metadata = result.model_data()

    assert isinstance(result, ModelParseResult)
    assert "_file_content" not in parser.__dict__
    assert metadata["qm_software"] == "Gaussian"
    assert "component_tree" not in metadata
    assert "_component_tree" not in metadata
    assert "frame_content" not in metadata
    assert "file_content" not in metadata
    assert "b3lyp/6-31g(d)" in metadata["keywords"].lower()
    assert metadata["title_card"].strip() == "opt and freq in PhCl/MeOH=20/1"
    assert metadata["charge"] == 0
    assert metadata["multiplicity"] == 1

    mutated = result.model_data()
    mutated["qm_software"] = "Mutated"
    assert result.model_data()["qm_software"] == "Gaussian"

    file_model = parser._chem_file.model_validate(metadata)
    assert file_model.qm_software == "Gaussian"
    assert file_model.method == "DFT"


@pytest.mark.parametrize("fixture", [MINIMUM_FREQ_FIXTURE, TS_FREQ_FIXTURE])
def test_g16log_generated_freq_link1_scans_full_segment_for_scf_status(
    fixture: Path,
) -> None:
    source = fixture.read_text(encoding="utf-8")
    parsed = G16LogFileParserMemory(capture_source_evidence=True).parse(source)
    segment = next(segment for segment in parsed.source_segments if segment.task_types == ["freq"])
    segment_content = locate_g16_sections(source)[segment.segment_index].text(source)

    assert "Geom=AllCheck" in segment_content
    assert "SCF Done" in segment_content
    status = (
        G16LogFileParserMemory()
        ._parse_segment_metadata_result(segment_content)
        .model_data()["status"]
    )
    assert status.scf_converged is True
    assert segment.parse_presence["scf_status"] == "parsed"
    assert segment.scf_status is True


def test_g16log_generated_freq_section_inherits_previous_calculation_configuration() -> None:
    parsed = G16LogFileParserMemory(capture_source_evidence=True).parse(
        DFT_FIXTURE.read_text(encoding="utf-8")
    )

    previous_frame = parsed[0]
    frequency_frame = parsed[-1]
    assert [task.task_type for task in frequency_frame.task_requests] == ["freq"]
    assert frequency_frame.keywords != previous_frame.keywords
    assert frequency_frame.functional == "B3LYP-GD3BJ"
    assert frequency_frame.model_chemistry.functional == "B3LYP-GD3BJ"
    assert frequency_frame.model_chemistry.dispersion_correction == "GD3BJ"
    assert frequency_frame.model_chemistry.solvation_model == "smd"
    assert frequency_frame.model_chemistry.solvent == "generic"
    assert frequency_frame.solvent == previous_frame.solvent

    frequency_protocol = parsed.source_segments[-1].protocol
    assert frequency_protocol is not None
    assert frequency_protocol["functional"] == "B3LYP-GD3BJ"
    assert frequency_protocol["dispersion_correction"] == "GD3BJ"
    assert frequency_protocol["solvation_model"] == "smd"


def test_g16log_generated_freq_section_inherits_configuration_when_only_last_frame_is_selected() -> (
    None
):
    parsed = G16LogFileParserMemory(
        capture_source_evidence=True,
        only_last_frame=True,
    ).parse(DFT_FIXTURE.read_text(encoding="utf-8"))

    assert len(parsed) == 1
    assert parsed[0].task_requests[0].task_type == "freq"
    assert parsed[0].model_chemistry.dispersion_correction == "GD3BJ"
    assert parsed[0].functional == "B3LYP-GD3BJ"
    assert parsed[0].model_chemistry.functional == "B3LYP-GD3BJ"


def test_g16log_entering_link1_sections_propagate_section_metadata_to_later_frames() -> None:
    ccsd_header, ccsd_frames = _split_raw_gaussian_blocks(CCSD_FIXTURE.read_text(encoding="utf-8"))
    dft_header, dft_frames = _split_raw_gaussian_blocks(DFT_FIXTURE.read_text(encoding="utf-8"))

    combined = "\n".join(
        [
            ccsd_header + ccsd_frames[0],
            dft_header + dft_frames[0] + dft_frames[1],
        ]
    )

    parsed = G16LogFileParserMemory().parse(combined)

    assert len(parsed) == 3
    assert "ccsd/aug-cc-pvtz" in parsed[0].keywords.lower()

    for frame in parsed[1:]:
        assert "b3lyp/6-31g(d)" in frame.keywords.lower()
        assert "ccsd/aug-cc-pvtz" not in frame.keywords.lower()
        assert frame.title_card.strip() == "opt and freq in PhCl/MeOH=20/1"


def test_gaussian_normal_termination_does_not_fabricate_scf_convergence() -> None:
    status = extract_g16_termination_status(
        TextParseContext(" Normal termination of Gaussian 16 at Mon Jan  1 00:00:00 2024.\n")
    )

    assert status is not None
    assert status.normal_terminated is True
    assert status.scf_converged is None


def test_gaussian_external_energy_is_successful_electronic_calculation_evidence() -> None:
    status = extract_g16_termination_status(
        TextParseContext(
            " External calculation of energy and first derivatives.\n"
            ' Running external command "calculator input.json R"\n'
            '         output file      "/tmp/Gau-1.EOu"\n'
            " Energy=    -858.897871     NIter=   0.\n"
            " Normal termination of Gaussian 16 at Mon Jan  1 00:00:00 2024.\n"
        )
    )

    assert status is not None
    assert status.normal_terminated is True
    assert status.scf_converged is True


def test_gaussian_isolated_energy_line_does_not_fabricate_scf_convergence() -> None:
    status = extract_g16_termination_status(
        TextParseContext(
            " Energy=    -858.897871     NIter=   0.\n"
            " Normal termination of Gaussian 16 at Mon Jan  1 00:00:00 2024.\n"
        )
    )

    assert status is not None
    assert status.normal_terminated is True
    assert status.scf_converged is None


def test_gaussian_external_archive_energy_is_success_evidence() -> None:
    status = extract_g16_termination_status(
        TextParseContext(
            " 1\\1\\GINC-HOST\\FOpt\\RExternal='calculator input.json'\\ZDO\\Molecule\\User"
            "\\01-Jan-2024\\0\\\\# opt external('calculator input.json')\\\\Title\\\\0,1"
            "\\H,0.,0.,0.\\\\Version=ES64L-G16RevA.03\\HF=-1.23456789\\RMSD=0.000e+00\\@\n"
        )
    )

    assert status is not None
    assert status.normal_terminated is None
    assert status.scf_converged is True


def test_gaussian_non_external_archive_energy_does_not_fabricate_scf_convergence() -> None:
    status = extract_g16_termination_status(
        TextParseContext(
            " 1\\1\\GINC-HOST\\FOpt\\RB3LYP\\6-31G(d)\\Molecule\\User\\01-Jan-2024\\0"
            "\\\\# opt b3lyp/6-31g(d)\\\\Title\\\\0,1\\H,0.,0.,0.\\\\Version="
            "ES64L-G16RevA.03\\HF=-1.23456789\\RMSD=0.000e+00\\@\n"
        )
    )

    assert status is None


def test_gaussian_explicit_scf_failure_is_preserved_independently_of_termination() -> None:
    status = extract_g16_termination_status(
        TextParseContext(
            " Convergence failure -- run terminated.\n"
            " Error termination via Lnk1e in /tmp/l502.exe at Mon Jan  1 00:00:00 2024.\n"
        )
    )

    assert status is not None
    assert status.normal_terminated is False
    assert status.scf_converged is False


def test_gaussian_later_scf_failure_overrides_external_energy_success() -> None:
    status = extract_g16_termination_status(
        TextParseContext(
            " External calculation of energy, first and second derivatives.\n"
            ' Running external command "calculator input.json R"\n'
            " Energy=    -858.897871     NIter=   0.\n"
            " SCF failed to converge\n"
            " Error termination via Lnk1e in /tmp/l502.exe at Mon Jan  1 00:00:00 2024.\n"
        )
    )

    assert status is not None
    assert status.normal_terminated is False
    assert status.scf_converged is False


@pytest.mark.parametrize("only_last_frame", [True, False])
@pytest.mark.parametrize("has_frame", [False, True])
def test_incomplete_last_job_cannot_inherit_termination(only_last_frame, has_frame):
    raw = DFT_FIXTURE.read_text(encoding="utf-8")
    marker = "SCF Done:" if has_frame else "Input orientation:"
    truncated = raw[: raw.rindex(marker)]
    parsed = G16LogFileParserMemory(only_last_frame=only_last_frame).parse(truncated)
    assert parsed.status.normal_terminated is None
    assert parsed.status.scf_converged is None
    assert parsed.is_error is None
    failed = G16LogFileParserMemory(only_last_frame=only_last_frame).parse(
        truncated + "\n Error termination via Lnk1e in l103.exe at Wed Jul  8 01:37:34 2026.\n"
    )
    assert failed.status.normal_terminated is False
    assert failed.is_error is True


@pytest.mark.parametrize(
    ("name", "only_structure", "expected_error", "frame_error"),
    [
        ("119907.log", False, True, False),
        ("1.log", False, False, None),
        ("H2O.log", True, None, None),
    ],
)
def test_filter_and_grouping_respect_file_termination(
    name, only_structure, expected_error, frame_error
):
    from molop import AutoParser
    from molop.cli.state_machine import _group_key

    batch = AutoParser(
        DFT_FIXTURE.with_name(name),
        n_jobs=1,
        only_last_frame=True,
        only_extract_structure=only_structure,
    )
    assert batch[0].is_error is expected_error
    assert batch[0][-1].is_error is frame_error
    assert bool(batch.filter_state("error", n_jobs=1)) is (expected_error is True)
    assert bool(batch.filter_state("normal", n_jobs=1)) is (expected_error is False)
    assert (
        _group_key(batch[0], "state")
        == {True: "error", False: "normal", None: "unknown"}[expected_error]
    )


@pytest.mark.parametrize("only_structure", [False, True])
def test_gaussian_log_missing_banner_recovers_charge_and_route_from_same_section(only_structure):
    from molop import AutoFileParser
    from molop.io.codec_types import ParseOptions
    from molop.io.logic.gaussian.log.parsers.G16LogFileParser import G16LogFileParserDisk

    fixture = next((DFT_FIXTURE.parent.parent / "mix_format").glob("RE_BOX-Anion*.log"))
    assert G16LogFileParserDisk.probe_file_format(fixture)
    model = AutoFileParser(
        fixture, parse_options=ParseOptions(only_extract_structure=only_structure)
    )
    assert len(model) == 132
    assert all(len(frame.atoms) == 77 for frame in model.frames)
    assert {(frame.charge, frame.multiplicity) for frame in model.frames} == {(-1, 1)}
    assert model[0].keywords.strip().lower().startswith("# opt=")
    assert "allcheck" in model[-1].keywords.lower()
    assert model[0].request_memory is None
    assert model[0].request_num_cpu is None
    assert model[0].title_card.strip() == "Title Card Required"


def test_headerless_gaussian_probe_rejects_isolated_orientation_or_scf_text():
    from molop.io.codec_exceptions import FormatMismatchError
    from molop.io.logic.gaussian.log.parsers._g16_log_file_extractors import (
        ensure_g16_output_content,
    )

    for sample in ("Standard orientation:\nCoordinates (Angstroms)\n", "SCF Done: E(RHF) = -1.0\n"):
        with pytest.raises(FormatMismatchError):
            ensure_g16_output_content(sample)


@pytest.mark.parametrize("banner", ["", " ******\n"])
def test_g16_link0_uses_complete_directives_before_route_only(banner):
    model = G16LogFileParserMemory().parse(
        " Gaussian 16:\n"
        + banner
        + " %mem = 96 GB ! request\n %cpu=0-5, 9\n %chk=run 15.chk\n %nosave\n"
        " ------\n #p hf/sto-3g\n ------\n %mem=1MB\n"
    )
    assert model.options == "%mem=96 GB\n%cpu=0-5, 9\n%chk=run 15.chk\n%nosave"
    assert model.request_memory.m_as("MiB") == 98304
    assert model.request_num_cpu == 7


def test_nested_frame_metadata_cannot_mutate_neighbors_or_file_summary() -> None:
    parsed = G16LogFileParserMemory(capture_source_evidence=True).parse(
        DFT_FIXTURE.read_text(encoding="utf-8")
    )
    first, second = parsed[:2]
    original = second.atomic_masses.magnitude.copy()
    first.atomic_masses.magnitude[0] += 5
    assert second.atomic_masses.magnitude.tolist() == original.tolist()
    assert first.solvent is not second.solvent
    original_route = second.semantic_route.raw_route
    first.semantic_route.raw_route = "edited"
    assert second.semantic_route.raw_route == original_route

    last = parsed[-1]
    last_method = last.model_chemistry.method
    parsed.model_chemistry.method = "edited"
    assert last.model_chemistry.method == last_method
    parsed.task_requests[0].enabled = False
    assert last.task_requests[0].enabled
    assert parsed.source_segments[-1].task_requests[0]["enabled"]
    assert parsed.geometry_optimization_status is not last.geometry_optimization_status


@pytest.mark.parametrize("include_termination", [True, False])
def test_gaussian_scf_retry_and_last_complete_termination_win(include_termination):
    content = (
        " SCF Done:  E(RHF) = -1.1 A.U.\n"
        " SCF has not converged\n"
        " Error termination via Lnk1e in /tmp/l502.exe at Mon Jan  1 00:00:00 2024.\n"
        " SCF Done:  E(RHF) = -1.2 A.U.\n"
        " Normal termination of Gaussian 16 at Mon Jan  1 00:10:00 2024.\n"
        " Error termination via Lnk1e at Mon Jan\n"
    )
    status = extract_g16_termination_status(
        TextParseContext(content), include_termination=include_termination
    )
    assert status is not None and status.scf_converged is True
    assert status.normal_terminated is (True if include_termination else None)
    status = extract_g16_termination_status(TextParseContext(content + " SCF failed to converge\n"))
    assert status is not None and status.scf_converged is False
