from pathlib import Path

import numpy as np
import pytest

from molop.io import AutoParser, AutoTextParser


_G16GJF_FIXTURE_DIR = Path(__file__).resolve().parent / "test_files" / "g16gjf"
_G16GJF_FIXTURES = sorted(_G16GJF_FIXTURE_DIR.glob("*.gjf"))
_VALID_G16GJF_FIXTURES = [fixture for fixture in _G16GJF_FIXTURES if "_invalid" not in fixture.stem]


def test_g16gjf_valid_fixture_inventory_is_not_empty() -> None:
    assert _VALID_G16GJF_FIXTURES


@pytest.mark.parametrize("fixture_path", _VALID_G16GJF_FIXTURES, ids=lambda p: p.name)
def test_g16gjf_all_fixtures_are_parseable_and_renderable(fixture_path: Path) -> None:
    batch = AutoParser(str(fixture_path))
    assert len(batch) > 0, f"No file model parsed for fixture: {fixture_path.name}"

    file_model = batch[0]
    assert len(file_model) > 0, f"No frames parsed for fixture: {fixture_path.name}"

    rendered = file_model.format_transform("gjf", frame="all")
    assert isinstance(rendered, str), (
        f"Expected single GJF block string for fixture: {fixture_path.name}"
    )
    assert rendered.strip(), f"Empty rendered GJF block for fixture: {fixture_path.name}"
    reparsed = AutoTextParser(rendered)
    assert reparsed.format_transform("gjf", frame="all") == rendered
    for before, after in zip(file_model, reparsed, strict=True):
        assert before.atoms == after.atoms
        assert before.charge == after.charge
        assert before.multiplicity == after.multiplicity
        assert before.link0_commands == after.link0_commands
        assert before.route_section == after.route_section
        assert before.title_card == after.title_card
        assert before.task_requests == after.task_requests
        restored = type(before).model_validate(
            before.model_dump(round_trip=True, exclude_defaults=True)
        )
        assert restored.basis_set == before.basis_set
        assert restored.model_chemistry == before.model_chemistry
        assert restored.parsed_additional_sections == before.parsed_additional_sections
        np.testing.assert_allclose(
            before.coords.m_as("angstrom"), after.coords.m_as("angstrom"), rtol=0, atol=1e-10
        )
