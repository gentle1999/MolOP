from __future__ import annotations

import ast
import re
from pathlib import Path

from molop.io.base_models import Bases, data_classes
from molop.io.codec_registry import Registry

from .support_matrix import (
    BUILTIN_READER_FORMATS,
    BUILTIN_WRITER_FORMATS,
    FORMAT_FEATURE_COVERAGE,
    FORMAT_GROUPS,
    FORMAT_SUPPORT,
    SPECIAL_CODEC_IDS,
    SupportLevel,
)


VALID_SUPPORT_LEVELS: set[SupportLevel] = {
    "supported",
    "partial",
    "fixture-covered",
    "intentionally-unsupported",
}
INTERNAL_IMPLEMENTATION_TERMS = (
    "component",
    "component tree",
    "component-tree",
    "g16l",
    "payload",
    "segmentation",
)


def _test_functions_by_file() -> dict[str, set[str]]:
    tests_root = Path(__file__).resolve().parents[1]
    result: dict[str, set[str]] = {}
    for path in tests_root.glob("test_*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        result[path.name] = {
            node.name
            for node in ast.walk(tree)
            if isinstance(node, ast.FunctionDef) and node.name.startswith("test_")
        }
    return result


def test_format_feature_coverage_matches_builtin_codec_registry() -> None:
    registry = Registry()
    registry.ensure_default_codecs_registered()

    assert set(registry._readers_by_format) == set(BUILTIN_READER_FORMATS)
    assert set(registry._writers_by_format) == set(BUILTIN_WRITER_FORMATS)
    assert set(FORMAT_FEATURE_COVERAGE) == set(
        BUILTIN_READER_FORMATS | BUILTIN_WRITER_FORMATS | SPECIAL_CODEC_IDS
    )
    for name, info in FORMAT_SUPPORT.items():
        assert info.read == (name in BUILTIN_READER_FORMATS | SPECIAL_CODEC_IDS), name
        assert info.write == (name in BUILTIN_WRITER_FORMATS), name
        if name in BUILTIN_READER_FORMATS:
            registered = {
                ext for spec in registry._readers_by_format[name] for ext in spec.extensions
            }
            assert {ext for ext in info.extensions if ext.startswith(".")} == registered, name


def test_format_support_is_grouped_by_format_type_without_duplicates() -> None:
    grouped_format_ids = [format_id for formats in FORMAT_GROUPS.values() for format_id in formats]

    assert set(grouped_format_ids) == set(FORMAT_SUPPORT)
    assert len(grouped_format_ids) == len(set(grouped_format_ids))
    for group, format_ids in FORMAT_GROUPS.items():
        assert format_ids, f"{group} must include at least one format."
        for format_id in format_ids:
            assert FORMAT_SUPPORT[format_id].group == group


def test_every_format_feature_declares_scope_limits_level_and_test_support() -> None:
    functions_by_file = _test_functions_by_file()

    for format_id, report in FORMAT_SUPPORT.items():
        assert report.features, f"{format_id} must list at least one covered feature."
        feature_areas = [feature.area for feature in report.features]
        assert len(feature_areas) == len(set(feature_areas)), (
            f"{format_id} has duplicate feature areas."
        )
        for feature in report.features:
            assert feature.support in VALID_SUPPORT_LEVELS, (
                f"{format_id}: invalid support level {feature.support!r}."
            )
            assert feature.scope.strip(), f"{format_id}: {feature.area!r} has no scope."
            assert feature.limitations.strip(), f"{format_id}: {feature.area!r} has no limits."
            assert feature.tests, f"{format_id}: {feature.area!r} has no test support."
            for node_id in feature.tests:
                path, sep, test_name = node_id.partition("::")
                assert sep, f"{format_id}: invalid test node id {node_id!r}."
                assert path.startswith("tests/"), f"{format_id}: test node must live under tests/."
                test_file = Path(path).name
                assert test_file in functions_by_file, f"{format_id}: missing test file {path!r}."
                assert test_name in functions_by_file[test_file], (
                    f"{format_id}: missing test function {node_id!r}."
                )


def test_qm_output_feature_rows_describe_user_visible_properties() -> None:
    for format_id in (
        "g16log",
        "g16fchk",
        "orcaout",
        "qchemout",
        "qchemfchk",
        "psi4out",
        "pyscfout",
        "psi4fchk",
        "xtbout",
        "fakeg",
    ):
        for feature in FORMAT_SUPPORT[format_id].features:
            text = f"{feature.area} {feature.scope} {feature.limitations}".lower()
            for term in INTERNAL_IMPLEMENTATION_TERMS:
                assert term not in text, (
                    f"{format_id}: {feature.area!r} describes parser internals instead of "
                    f"user-visible log properties: {term!r}."
                )


def test_format_support_docs_have_overview_and_per_format_pages() -> None:
    repo_root = Path(__file__).resolve().parents[2]
    for locale in ("en", "zh"):
        overview = repo_root / "docs" / locale / "reference" / "format_support.md"
        assert overview.exists(), f"Missing {locale} format support overview."
        overview_text = overview.read_text(encoding="utf-8")
        assert "<!-- format-support-overview -->" in overview_text
        labels = ("No", "Yes") if locale == "en" else ("否", "是")
        rows = {}
        for line in overview_text.splitlines():
            cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
            if len(cells) == 5 and (link := re.search(r"\(formats/([\w-]+)\.md\)", cells[4])):
                name = link[1]
                assert name not in rows, (overview, name)
                rows[name] = cells
        assert rows.keys() == FORMAT_SUPPORT.keys(), overview

        for format_id, report in FORMAT_SUPPORT.items():
            label, extensions, read, write, _ = rows[format_id]
            assert (read, write) == (labels[report.read], labels[report.write]), (
                overview,
                format_id,
            )
            if format_id not in SPECIAL_CODEC_IDS:
                assert label == f"`{format_id}`", overview
                suffixes = set(re.findall(r"`(\.[^`]+)`", extensions))
                assert suffixes == {s for s in report.extensions if s.startswith(".")}, (
                    overview,
                    format_id,
                )
            page = repo_root / "docs" / locale / "reference" / "formats" / f"{format_id}.md"
            assert page.exists(), f"Missing {locale} format page for {format_id}."
            text = page.read_text(encoding="utf-8")
            assert f"<!-- format-support:{format_id} -->" in text
            for feature in report.features:
                assert f"<!-- feature-area:{feature.area} -->" in text, (
                    f"{locale} {format_id} page does not document {feature.area!r}."
                )


def test_conversion_details_cover_every_reader_and_writer_in_both_languages() -> None:
    docs = Path(__file__).resolve().parents[2] / "docs"
    for locale in ("en", "zh"):
        page = docs / locale / "reference" / "conversion_matrix.md"
        text = page.read_text(encoding="utf-8")
        assert "template: conversion-matrix.html" in text
        assert text.count("<!-- conversion-matrix -->") == 1
        for prefix, formats, count in (
            ("from", BUILTIN_READER_FORMATS, 2),
            ("to", BUILTIN_WRITER_FORMATS, 3),
        ):
            links = re.findall(rf"{{ #{prefix}-([\w-]+) }}", text)
            assert sorted(links) == sorted(formats)
            for fmt in formats:
                anchor = f"(formats/{fmt}.md){{ #{prefix}-{fmt} }}"
                row = next(line for line in text.splitlines() if anchor in line)
                cells = [s.strip() for s in row.strip("|").split("|")]
                assert len(cells) == count and all(cells), (page, fmt)


def test_conversion_details_allow_backdrop_and_explicit_dismissal() -> None:
    template = Path(__file__).resolve().parents[2] / "docs" / "overrides" / "conversion-matrix.html"
    text = template.read_text(encoding="utf-8")
    dialog = re.search(r"<dialog\b([^>]*)>(.*?)</dialog>", text, re.S)
    assert dialog is not None
    assert 'closedby="any"' in dialog[1]
    assert '<form method="dialog">' in dialog[2]


def _without_doc_comments(text: str) -> str:
    return re.sub(r"<!--.*?-->", "", text, flags=re.DOTALL)


def test_format_metadata_does_not_count_as_visible_text() -> None:
    markers = "<!-- feature-area:Reader --><!-- parsing-basis:\nReader -->"
    assert not _without_doc_comments(markers).strip()
    assert _without_doc_comments(f"{markers}读取<!-- note -->") == "读取"


def test_every_format_capability_has_traceable_bilingual_parsing_basis() -> None:
    """Every capability needs a user-facing source and interpretation, in both locales."""
    repo_root = Path(__file__).resolve().parents[2]
    for locale in ("en", "zh"):
        for format_id, report in FORMAT_SUPPORT.items():
            page = repo_root / "docs" / locale / "reference" / "formats" / f"{format_id}.md"
            text = page.read_text(encoding="utf-8")
            start = "<!-- parsing-basis:start -->"
            end = "<!-- parsing-basis:end -->"
            assert text.count(start) == text.count(end) == 1, page
            section = text.split(start, 1)[1].split(end, 1)[0]
            assert "../data_model.md" in section, page
            inline_source = re.search(r"\]\((?:https://|g16log\.md)", section)
            reference_sources = re.findall(r"\]\[([\w-]+)\]", section)
            assert inline_source or reference_sources, page
            for reference in reference_sources:
                assert re.search(rf"^\[{re.escape(reference)}\]: https://", text, re.M), (
                    page,
                    reference,
                )
            rows: dict[str, list[str]] = {}
            for line in section.splitlines():
                marker = re.search(r"<!-- parsing-basis:(?P<area>.*?) -->", line)
                if marker is None:
                    continue
                area = marker.group("area")
                assert area not in rows, (page, area)
                cells = [cell.strip() for cell in re.split(r"(?<!\\)\|", line)[1:-1]]
                assert len(cells) == 3 and all(cells), (page, area)
                assert _without_doc_comments(cells[0]).strip(), (page, area)
                rows[area] = cells
            assert set(rows) == {feature.area for feature in report.features}, page


def test_property_references_are_user_documentation() -> None:
    repo_root = Path(__file__).resolve().parents[2]
    forbidden = ("tests/", "src/molop/", "::test_", "fixture", "regression", "回归", "本次", "实算")
    for locale in ("en", "zh"):
        reference = repo_root / "docs" / locale / "reference"
        pages = [reference / "data_model.md"]
        pages.extend(reference.glob("formats/*.md"))
        for page in pages:
            text = _without_doc_comments(page.read_text(encoding="utf-8"))
            for token in forbidden:
                assert token not in text.lower(), (page, token)


def test_data_model_reference_covers_public_data_containers() -> None:
    repo_root = Path(__file__).resolve().parents[2]
    container_names = set(data_classes.__all__)
    container_names.update(
        name
        for name, value in vars(Bases).items()
        if isinstance(value, type) and value.__module__ == Bases.__name__
    )
    for locale in ("en", "zh"):
        page = repo_root / "docs" / locale / "reference" / "data_model.md"
        text = page.read_text(encoding="utf-8")
        for name in container_names:
            assert f"`{name}`" in text, (page, name)
