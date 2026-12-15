from molop.io.base_models.ParseContainers import ModelParseResult, TextParseContext
from molop.io.base_models.SearchPattern import MolOPPattern


class _SplitOncePattern:
    def __init__(self, marker: str) -> None:
        self.marker = marker

    def split_content(self, content: str) -> tuple[str, str]:
        head, separator, tail = content.partition(self.marker)
        if separator:
            return head, tail
        return "", content


def test_text_parse_context_advances_local_content_only() -> None:
    context = TextParseContext("header--body")

    focus = context.split(_SplitOncePattern("--"))

    assert focus == "header"
    assert context.content == "body"


def test_text_parse_context_advances_by_position_and_retains_end_marker() -> None:
    text = "first BEGIN a END and BEGIN b END tail"
    context = TextParseContext(content=text)
    section = MolOPPattern(
        start_pattern="BEGIN", start_regex=False, end_pattern="END", end_regex=False
    )

    assert context.split(section) == "BEGIN a END"
    assert context.source is text
    assert context.content == "END and BEGIN b END tail"
    assert context.split(section) == "BEGIN b END"
    assert context.split(section) == ""
    assert context.source is text
    assert context.content == "END tail"

    context.content = "BEGIN c END"
    assert context.cursor == 0
    assert context.split(section) == "BEGIN c END"


def test_model_parse_result_returns_copy_and_merges_payload_fields() -> None:
    result = ModelParseResult({"software": "Gaussian", "empty": ""})

    result.set_missing_from({"software": "ORCA", "empty": "filled", "charge": 0})
    result.merge_payload_field(
        "energies",
        {"reference_energy": -1.0, "unused": None},
    )
    result.merge_payload_field(
        "energies",
        {"reference_energy": -2.0, "mp2_energy": -2.1},
    )

    data = result.model_data()
    data["software"] = "mutated"

    assert result.model_data()["software"] == "Gaussian"
    assert result.model_data()["empty"] == "filled"
    assert result.model_data()["charge"] == 0
    assert result.model_data()["energies"] == {
        "reference_energy": -1.0,
        "mp2_energy": -2.1,
    }


def test_model_parse_result_can_overwrite_payload_fields() -> None:
    result = ModelParseResult({"energies": {"reference_energy": -1.0}})

    result.merge_payload_field("energies", {"reference_energy": -2.0}, overwrite=True)

    assert result.model_data()["energies"] == {"reference_energy": -2.0}
