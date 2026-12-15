from pathlib import Path

import pytest

from molop import AutoParser
from molop.io.logic.orca.input.parsers.ORCAInpFileParser import ORCAInpFileParserMemory
from molop.io.logic.orca.log.parsers.ORCALogFileParser import ORCALogFileParserMemory
from molop.unit import atom_ureg


FIXTURE = (
    Path(__file__).resolve().parent
    / "test_files"
    / "orca"
    / "output_files"
    / "local"
    / "H2_sp_orca.out"
)


def test_representative_orca_output_is_in_regular_regression() -> None:
    batch = AutoParser(FIXTURE, parser_detection="auto", n_jobs=1, only_last_frame=True)

    assert len(batch) == 1
    assert batch[0].detected_format_id == "orcaout"
    assert batch[0].qm_software == "ORCA"
    assert batch[0].status.normal_terminated is True
    assert batch[0].resource_request.num_cpu == batch[0].request_num_cpu == 1
    assert batch[0].resource_request.memory is None


@pytest.mark.parametrize(
    "path",
    [
        FIXTURE.parent / "tmp_orca.out",
        FIXTURE.parents[1] / "cclib" / "basicORCA6.0" / "water_mp2.out",
    ],
)
def test_orca_echoed_resources_survive_only_in_orca_input(path: Path) -> None:
    frame = ORCALogFileParserMemory().parse(path.read_text(encoding="utf-8"))[-1]
    rendered = frame.format_transform("orcainp")
    reparsed = ORCAInpFileParserMemory().parse(rendered)[-1]
    assert reparsed.request_num_cpu == frame.request_num_cpu
    assert reparsed.request_memory == frame.request_memory
    assert reparsed.resource_request.memory_per_process == frame.resource_request.memory_per_process
    assert "%scf" not in rendered.lower()

    gjf = frame.format_transform("gjf", route_section="#p hf/sto-3g")
    assert gjf.lstrip().startswith("#p hf/sto-3g")


def test_orca_serial_maxcore_is_the_total_memory() -> None:
    parsed = AutoParser(FIXTURE.parent / "h2_grad_orca.out", n_jobs=1)[0]

    for model in (parsed, *parsed.frames):
        request = model.resource_request
        assert request.num_cpu == model.request_num_cpu == 1
        assert request.memory == request.memory_per_process == model.request_memory
        assert request.memory.m_as("MB") == 4000


def test_orca_missing_input_echo_does_not_imply_serial_execution() -> None:
    source = FIXTURE.read_text(encoding="utf-8").replace("INPUT FILE", "OMITTED")
    parsed = ORCALogFileParserMemory().parse(source)

    for model in (parsed, parsed[-1]):
        assert model.resource_request.num_cpu is model.request_num_cpu is None
        assert model.resource_request.memory is model.request_memory is None


def test_orca_echoed_pal_keyword_is_independent_of_runtime_mpi_count() -> None:
    source = (FIXTURE.parent / "tmp_orca.out").read_text(encoding="utf-8")
    parsed = ORCALogFileParserMemory().parse(source.replace("! PAL8", "! PAL4"))

    for model in (parsed, parsed[-1]):
        assert model.resource_request.num_cpu == model.request_num_cpu == 4
        assert model.resource_request.memory == model.request_memory
        assert model.resource_request.memory_per_process.m_as("MB") == 4000
        assert model.request_memory.m_as("MB") == 16000
        assert model.request_memory.units == atom_ureg.gibibyte
        assert model.request_memory.magnitude == pytest.approx(16_000_000_000 / 2**30)
        assert model.cpu_time_num_processes == 8


def test_orca_runtime_count_does_not_override_serial_input() -> None:
    source = (FIXTURE.parent / "tmp_orca.out").read_text(encoding="utf-8")
    parsed = ORCALogFileParserMemory().parse(source.replace("! PAL8", "!"))

    for model in (parsed, parsed[-1]):
        assert model.cpu_time_num_processes == 8
        assert model.resource_request.num_cpu == model.request_num_cpu == 1
        assert model.resource_request.memory_per_process.m_as("MB") == 4000
        assert model.resource_request.memory == model.request_memory
        assert model.request_memory.m_as("MB") == 4000
