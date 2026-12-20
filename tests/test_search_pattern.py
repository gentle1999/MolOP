import pytest

from molop.io.base_models.SearchPattern import MolOPPattern, find_iter_no_regex


def test_molop_pattern_find_matches_preserves_named_groups() -> None:
    pattern = MolOPPattern(
        content_pattern=r"STATE\s+(?P<root>\d+):\s+(?P<ev>[-+]?\d+\.\d+)\s+eV",
        content_repeat=0,
    )

    matches = pattern.find_matches("STATE 1: 2.50 eV\nSTATE 2: 3.75 eV\n")

    assert pattern.group_names == ("root", "ev")
    assert pattern.has_named_group("ev") is True
    assert pattern.has_named_group("missing") is False
    assert [matched.group("root") for matched in matches] == ["1", "2"]
    assert matches[1].group("ev") == "3.75"
    assert matches[0].groupdict() == {"root": "1", "ev": "2.50"}
    assert pattern.get_named_group(matches[0], "ev") == "2.50"
    assert pattern.require_named_group(matches[1], "ev") == "3.75"
    assert pattern.named_group_dict(matches[0]) == {"root": "1", "ev": "2.50"}
    assert pattern.get_group(matches[0], "root") == "1"
    assert pattern.require_group(matches[0], "root") == "1"
    assert pattern.group_dict(matches[0]) == {"root": "1", "ev": "2.50"}
    assert pattern.find_named_group_values(
        "STATE 1: 2.50 eV\nSTATE 2: 3.75 eV\n",
        "ev",
    ) == [
        "2.50",
        "3.75",
    ]
    assert pattern.find_first_named_group_value(
        "STATE 1: 2.50 eV\nSTATE 2: 3.75 eV\n",
        "ev",
    ) == ("2.50")
    assert pattern.find_named_group_dicts("STATE 1: 2.50 eV\n")[0] == {
        "root": "1",
        "ev": "2.50",
    }
    assert pattern.find_group_values("STATE 1: 2.50 eV\nSTATE 2: 3.75 eV\n", "ev") == [
        "2.50",
        "3.75",
    ]
    assert pattern.find_first_group_value("STATE 1: 2.50 eV\nSTATE 2: 3.75 eV\n", "ev") == ("2.50")
    assert pattern.find_groupdicts("STATE 1: 2.50 eV\n")[0] == {"root": "1", "ev": "2.50"}
    assert pattern.find_group_dicts("STATE 1: 2.50 eV\n")[0] == {
        "root": "1",
        "ev": "2.50",
    }

    searched = pattern.search("prefix STATE 3: 4.10 eV")
    assert searched is not None
    assert searched.group("root") == "3"

    line_matched = pattern.match("STATE 4: 5.20 eV")
    assert line_matched is not None
    assert line_matched.group("ev") == "5.20"


def test_molop_pattern_named_group_helpers_use_regex_error_strategy() -> None:
    pattern = MolOPPattern(
        content_pattern=r"STATE[ \t]+(?P<root>\d+)(?:[ \t]+(?P<label>\w+))?",
        content_repeat=0,
    )

    assert pattern.find_named_group_values("STATE 1\nSTATE 2 excited\n", "label") == ["excited"]
    first_match = pattern.find_matches("STATE 1\n")[0]
    assert pattern.get_named_group(first_match, "label") is None
    with pytest.raises(ValueError, match="group did not match"):
        pattern.require_named_group(first_match, "label")
    with pytest.raises(IndexError, match="no such group"):
        pattern.find_named_group_values("STATE 1\n", "missing")
    with pytest.raises(IndexError, match="no such group"):
        pattern.find_first_named_group_value("unmatched text", "missing")


def test_molop_pattern_without_content_pattern_has_no_named_groups() -> None:
    pattern = MolOPPattern(start_pattern="BEGIN", end_pattern="END")

    assert pattern.group_names == ()
    assert pattern.find_matches("BEGIN\nvalue\nEND") == []
    with pytest.raises(IndexError, match="no such group"):
        pattern.find_named_group_values("BEGIN\nvalue\nEND", "value")


def test_molop_pattern_escapes_literal_text_for_dynamic_patterns() -> None:
    label = "Energy change (2.0)"
    pattern = MolOPPattern(
        content_pattern=rf"{MolOPPattern.escape_literal(label)}:\s+(?P<value>\d+)",
    )

    matched = pattern.search("Energy change (2.0): 5")

    assert matched is not None
    assert matched.group("value") == "5"


def test_molop_pattern_cursor_api_lives_on_base_pattern() -> None:
    pattern = MolOPPattern(
        start_pattern=r"^BEGIN$",
        end_pattern=r"^END$",
        content_pattern=r"value=(?P<value>\d+)",
        content_repeat=0,
    )
    content = "skip\nBEGIN\nvalue=1\nEND\nnoise\nBEGIN\nvalue=2\nEND\n"

    first_matches = pattern.find_content_matches(content)
    assert first_matches is not None
    assert [matched.group("value") for matched in first_matches] == ["1"]

    legacy_matches = pattern.get_matches("value=3\nvalue=4\n")
    assert legacy_matches is not None
    assert [matched.group("value") for matched in legacy_matches] == ["3", "4"]

    located_matches = pattern.match_content(content)
    assert located_matches is not None
    assert [matched.group("value") for matched in located_matches] == ["1"]

    first_block, cursor = pattern.split_content_from(content)
    assert "value=1" in first_block
    second_matches = pattern.find_content_matches(content, cursor + len("END"))
    assert second_matches is not None
    assert [matched.group("value") for matched in second_matches] == ["2"]


def test_molop_pattern_negative_repeat_preserves_regex_match_direction() -> None:
    pattern = MolOPPattern(
        content_pattern=r"(?r)^value=(?P<value>\d+)$",
        content_repeat=-2,
    )

    matches = pattern.find_matches("value=1\nvalue=2\nvalue=3\n")

    assert [matched.group("value") for matched in matches] == ["3", "2"]


@pytest.mark.parametrize("repeat", [1, -1])
def test_match_limit_stops_consumption_at_the_requested_count(repeat):
    class Pattern:
        def finditer(self, content):
            yield content
            raise AssertionError("consumed the next match after reaching the limit")

    pattern = MolOPPattern(content_repeat=repeat)
    pattern._content_pattern_compiled = Pattern()
    assert pattern.find_matches("first") == ["first"]


def test_empty_literal_search_cannot_loop_forever():
    with pytest.raises(ValueError, match="must not be empty"):
        next(find_iter_no_regex("", "sample"))


@pytest.mark.parametrize(
    ("options", "expected"),
    [
        ({"start_pattern": "A"}, (0, 1, 1, 11)),
        ({"start_pattern": r"(?=A)", "start_offset": 1}, (4, 4, 4, 11)),
        ({"start_pattern": "(?r)A", "start_offset": 1}, (4, 5, 5, 11)),
        ({"end_pattern": r"(?=B)", "end_offset": 1}, (0, 0, 6, 6)),
        ({"end_pattern": "(?r)B", "end_offset": 1}, (0, 0, 6, 7)),
        (
            {
                "start_pattern": "A",
                "start_regex": False,
                "end_pattern": "A",
                "end_regex": False,
                "end_offset": 1,
            },
            (0, 1, 4, 5),
        ),
        ({"start_pattern": "A B", "end_pattern": "A"}, (0, 3, 4, 5)),
        ({"start_pattern": r"(?=A)", "start_offset": 3}, None),
    ],
)
def test_pattern_cursor_agrees_with_whole_text_for_all_search_directions(options, expected):
    text = "A B A B A B"
    pattern = MolOPPattern(**options)
    assert pattern.locate_content(text) == expected
    assert pattern.locate_content_from(text) == expected
    body, tail = pattern.split_content(text)
    cursor_body, cursor = pattern.split_content_from(text)
    assert body == cursor_body and tail == text[cursor:]
    shifted = pattern.locate_content_from("AAA" + text, 3)
    assert shifted == (tuple(i + 3 for i in expected) if expected else None)


def test_pattern_update_recompiles_or_clears_the_correct_expressions():
    import regex

    pattern = MolOPPattern(start_pattern=r"B.", end_pattern="end", content_pattern="(?P<old>B.)")
    text = "Byes B. end"
    assert pattern.locate_content(text) == (0, 2, 8, 11)
    pattern.start_regex = False
    assert pattern.locate_content(text) == (5, 7, 8, 11)
    pattern.end_pattern = None
    assert pattern.end_pattern_compiled is None
    assert pattern.locate_content(text) == (5, 7, 7, 11)
    pattern.content_pattern = "(?P<new>end)"
    assert pattern.group_names == ("new",)
    with pytest.raises(regex.error):
        pattern.content_pattern = "["
    assert pattern.content_pattern == "(?P<new>end)"
    assert pattern.search(text).group("new") == "end"
    copy = pattern.model_copy(update={"content_pattern": "yes"})
    assert copy.search(text).group() == "yes" and pattern.search(text).group() == "end"
    pattern.content_pattern = None
    assert pattern.search(text) is None


def test_cursor_with_no_delimiters_uses_bounded_source_offsets():
    pattern = MolOPPattern()
    assert pattern.locate_content_from("ABC", -1) == (2, 2, 2, 3)
    assert pattern.locate_content_from("ABC", 4) is None
    with pytest.raises(TypeError, match="start_pos"):
        pattern.locate_content_from("ABC", True)
