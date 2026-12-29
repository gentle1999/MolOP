from __future__ import annotations

import csv
import json
import os
import re
import subprocess
import sys
import warnings
from html import unescape
from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as package_version
from pathlib import Path
from urllib.parse import unquote

from mkdocs import plugins
from mkdocs.structure.files import File
from mkdocs.utils import get_relative_url
from mkdocs_jupyter.plugin import NotebookFile
from nbformat.warnings import MissingIDFieldWarning


warnings.filterwarnings("ignore", category=MissingIDFieldWarning)

NOTEBOOK_OUTPUT_RE = re.compile(
    r"^(?P<indent>[ \t]*)<!--\s*notebook-output:\s*"
    r"(?P<notebook>[^#\s]+)#(?P<cell_id>[A-Za-z0-9_.-]+)\s*-->[ \t]*$",
    re.MULTILINE,
)
PANDAS_STYLE_RE = re.compile(r"<style scoped>.*?</style>", re.DOTALL)
STABLE_TAG_RE = re.compile(r"^v?(\d+\.\d+\.\d+)$")


def _git_output(repo_root: Path, *args: str) -> str:
    try:
        return subprocess.run(
            ("git", *args),
            cwd=repo_root,
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def _stable_release_version(repo_root: Path) -> str:
    override = os.environ.get("MOLOP_DOCS_RELEASE_VERSION", "").strip()
    if override:
        return override.removeprefix("v")

    tags = _git_output(repo_root, "tag", "--merged", "HEAD", "--sort=-version:refname")
    for tag in tags.splitlines():
        match = STABLE_TAG_RE.fullmatch(tag.strip())
        if match is not None:
            return match.group(1)
    return "unreleased"


def _source_version(repo_root: Path, *, source_ref: str = "", exact_tag: str = "") -> str:
    override = os.environ.get("MOLOP_DOCS_SOURCE_VERSION", "").strip()
    if override:
        return override

    stable_ref = source_ref or exact_tag
    match = STABLE_TAG_RE.fullmatch(stable_ref)
    if match is not None:
        return match.group(1)

    try:
        from hatch_vcs.version_source import VCSVersionSource

        return str(VCSVersionSource(str(repo_root), {}).get_version_data()["version"])
    except Exception:
        try:
            return package_version("molop")
        except PackageNotFoundError:
            return "unknown"


def _docs_version_info() -> dict[str, str]:
    repo_root = Path(__file__).resolve().parents[1]
    commit = (
        os.environ.get("MOLOP_DOCS_COMMIT", "").strip()
        or os.environ.get("GITHUB_SHA", "").strip()
        or _git_output(repo_root, "rev-parse", "HEAD")
        or "unknown"
    )
    short_commit = commit[:12]
    exact_tag = _git_output(repo_root, "describe", "--tags", "--exact-match")
    ref = (
        os.environ.get("MOLOP_DOCS_REF", "").strip()
        or os.environ.get("GITHUB_REF_NAME", "").strip()
        or _git_output(repo_root, "branch", "--show-current")
        or exact_tag
        or "detached"
    )
    exact_release = STABLE_TAG_RE.fullmatch(exact_tag)
    release_version = _stable_release_version(repo_root)
    mike_version = os.environ.get("MIKE_DOCS_VERSION", "").strip()
    dirty = bool(_git_output(repo_root, "status", "--porcelain"))
    if mike_version:
        inferred_channel = (
            "release" if STABLE_TAG_RE.fullmatch(mike_version) is not None else "development"
        )
    else:
        inferred_channel = (
            "release"
            if exact_release is not None and exact_release.group(1) == release_version and not dirty
            else "development"
        )
    channel = os.environ.get("MOLOP_DOCS_CHANNEL", inferred_channel).strip().lower()
    if channel not in {"development", "release"}:
        raise ValueError("MOLOP_DOCS_CHANNEL must be 'development' or 'release'")

    return {
        "channel": channel,
        "source_version": _source_version(repo_root, source_ref=ref, exact_tag=exact_tag),
        "release_version": release_version,
        "ref": ref,
        "commit": short_commit,
        "mike_version": mike_version or "local",
    }


@plugins.event_priority(100)
def on_config(config):
    # mkdocstrings reads the locale before i18n updates the theme for this pass.
    i18n = config.plugins.get("i18n")
    api = config.plugins.get("mkdocstrings")
    if i18n and api:
        api.config.locale = i18n.current_language or i18n.default_language
    extra = config.get("extra")
    if extra is None:
        extra = {}
        config["extra"] = extra
    extra["docs_version"] = _docs_version_info()
    if "writer_matrix" not in extra:
        # A fresh interpreter also sees edits to already imported writers on
        # live reload. Share this build's result between the two locales.
        root = Path(__file__).resolve().parents[1]
        env = os.environ.copy()
        env["PYTHONPATH"] = os.pathsep.join([str(root / "src"), env.get("PYTHONPATH", "")])
        extra["writer_matrix"] = json.loads(
            subprocess.check_output(
                [
                    sys.executable,
                    "-B",
                    "tests/format_feature_coverage/writer_requirements.py",
                    "--json",
                ],
                cwd=root,
                env=env,
            )
        )
    return config


def _notebook_cell_html(notebook_path: Path, cell_id: str) -> str:
    notebook = json.loads(notebook_path.read_text(encoding="utf-8"))
    cells = [cell for cell in notebook.get("cells", []) if cell.get("id") == cell_id]
    if len(cells) != 1:
        raise RuntimeError(
            f"Expected one notebook cell {cell_id!r} in {notebook_path}, found {len(cells)}"
        )

    fragments: list[str] = []
    for output in cells[0].get("outputs", []):
        html = output.get("data", {}).get("text/html")
        if isinstance(html, list):
            fragments.append("".join(html))
        elif isinstance(html, str):
            fragments.append(html)
    if not fragments:
        raise RuntimeError(
            f"Notebook cell {cell_id!r} in {notebook_path} has no saved text/html output. "
            "Execute the documentation notebooks before building MkDocs."
        )
    return PANDAS_STYLE_RE.sub("", "\n".join(fragments)).strip()


def _writer_requirements(markdown, catalog, en):
    """The static table and the sample dialogs use the same modes as the main grid."""
    rows: dict[str, list[str]] = {}
    expanded = set()
    separator = ", " if en else "、"
    for mode in catalog["modes"].values():
        fields = []
        for key, (zh_label, en_label, _) in catalog["columns"].items():
            if not mode[key].startswith("required"):
                continue
            label = en_label if en else zh_label
            if key in mode["overrides"]:
                label += "⁺"
            source = mode["sources"][key]
            path = (mode["target"], key, source)
            if source and path not in expanded:
                label += f" `{source}`"
                expanded.add(path)
            fields.append(label)
        name = mode["label_en" if en else "label_zh"]
        summary = f"**{name}** · {separator.join(fields)}"
        if mode["required_args"]:
            arguments = ", ".join(mode["required_args"].split())
            summary += (" · Pass " if en else " · 必传 ") + f"`{arguments}`"
        rows.setdefault(mode["target"], []).append(summary)
    for target, summaries in rows.items():
        marker = f"<!-- writer:{target} -->"
        if markdown.count(marker) != 1 or f"#to-{target} " not in markdown:
            raise ValueError(f"Missing or repeated writer notes for {target}")
        markdown = markdown.replace(marker, "<br>".join(summaries))
    return markdown


def on_page_markdown(markdown, page, config, files):
    del files
    if page.meta.get("template") == "conversion-matrix.html":
        markdown = _writer_requirements(
            markdown, config.extra["writer_matrix"], page.url.startswith("en/")
        )
    if not NOTEBOOK_OUTPUT_RE.search(markdown):
        return markdown

    page_path = Path(page.file.abs_src_path)
    locale_root = next(
        (parent for parent in page_path.parents if parent.name in {"zh", "en"}),
        None,
    )
    if locale_root is None:
        raise RuntimeError(f"Cannot resolve documentation locale for {page_path}")

    def replace_output(match: re.Match[str]) -> str:
        notebook_path = (locale_root / match.group("notebook")).resolve()
        try:
            notebook_path.relative_to(locale_root.resolve())
        except ValueError as exc:
            raise RuntimeError(
                f"Notebook output path leaves the locale documentation root: {notebook_path}"
            ) from exc
        if not notebook_path.is_file():
            raise RuntimeError(f"Notebook output source does not exist: {notebook_path}")

        output = _notebook_cell_html(notebook_path, match.group("cell_id"))
        wrapped = f'<div class="molop-notebook-output" markdown="0">\n{output}\n</div>'
        indent = match.group("indent")
        return "\n".join(f"{indent}{line}" if line else indent for line in wrapped.splitlines())

    return NOTEBOOK_OUTPUT_RE.sub(replace_output, markdown)


def _conversion_route(row: dict[str, str]) -> str:
    """Only the selected frame and writer options determine the main result."""
    status = row["configured"]
    if status == "ok" and row["default"] != "ok":
        return "settings"
    if status == "missing_data" and row["structure_only"] == "geometry":
        return "geometry"
    return status


def _conversion_rows(path: Path, metadata: tuple[str, ...]):
    items, pairs = {}, {}
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            key, target, api = row.pop("source"), row.pop("target"), row.pop("api")
            sample = {name: row.pop(name) for name in ("sample", "frame", *metadata)}
            pair = pairs.setdefault(key, {}).setdefault(target, {})
            if items.setdefault(key, sample) != sample or api in pair:
                raise ValueError(f"Conflicting conversion examples for {key} → {target}")
            row["route"] = _conversion_route(row)
            pair[api] = {k: v for k, v in row.items() if v}

    for key, row in pairs.items():
        for target, pair in row.items():
            if set(pair) != {"file", "frame"}:
                raise ValueError(f"Missing conversion interface for {key} → {target}")
            if pair["file"] == pair["frame"]:
                del pair["file"]  # Keep identical results once in the HTML.
    return items, pairs


def on_page_content(html, page, config, files):
    # Notebook links are relative to docs/<locale>/examples/ in the checkout.
    # The rendered locale and directory URLs can add or remove a path segment.
    if page.file.src_uri.endswith(".ipynb"):
        assets = get_relative_url("assets/", page.url)
        html = html.replace('href="../../assets/', f'href="{assets}')
    # Each mkdocstrings render starts its own PyMdown code block counter.
    # Keep the first block's links intact and disambiguate later occurrences.
    if 'class="doc doc-object' not in html:
        return html
    seen: dict[str, int] = {}

    def unique_lines(match: re.Match[str]) -> str:
        block = match.group()
        identifier = re.search(r'id="__span-(\d+)-', block)
        if identifier is None:
            return block
        number = identifier[1]
        occurrence = seen.get(number, 0)
        seen[number] = occurrence + 1
        if not occurrence:
            return block
        return re.sub(
            rf'((?:id|href|name)="#?__(?:span|codelineno)-){number}-',
            rf"\g<1>{number}-{occurrence}-",
            block,
        )

    html = re.sub(r"<pre\b[^>]*>.*?</pre>", unique_lines, html, flags=re.DOTALL)
    anchors = re.findall(r' id="(__(?:span|codelineno)-[^"]+)"', html)
    if len(anchors) != len(set(anchors)):
        raise RuntimeError(f"Duplicate source line links on {page.url}")
    return html


def on_page_context(context, page, config, nav):
    if page.meta.get("template") != "conversion-matrix.html":
        return context
    assets = Path(config.docs_dir) / "assets"
    profiles, matrix = _conversion_rows(
        assets / "frame-conversion-matrix.csv", ("label_zh", "label_en", "fields", "mo_fields")
    )
    samples, examples = _conversion_rows(
        assets / "conversion-matrix.csv", ("reader", "parse_options", "atom_count")
    )
    targets = list(next(iter(matrix.values())))
    for key, row in (*matrix.items(), *examples.items()):
        if list(row) != targets:
            raise ValueError(f"Inconsistent writer columns for {key}")
    readers: dict[str, list[str]] = {}
    for key, sample in samples.items():
        readers.setdefault(sample["reader"], []).append(key)
    catalog = config.extra["writer_matrix"]
    modes = catalog["modes"]
    for key, row in modes.items():
        if row["profile"] not in profiles:
            raise ValueError(f"Invalid writer example for {key}")
    if {row["target"] for row in modes.values()} != set(targets):
        raise ValueError("Missing requirements for a registered writer")
    context.update(
        writer_modes=modes,
        writer_columns={
            key: [en if page.url.startswith("en/") else zh, paths]
            for key, (zh, en, paths) in catalog["columns"].items()
        },
        matrix=matrix,
        profiles=profiles,
        matrix_targets=targets,
        examples=examples,
        samples=samples,
        readers=readers,
    )
    return context


@plugins.event_priority(-200)
def on_files(files, config):
    # Serve the CSV from the same in-memory declarations as the page, even
    # while a contributor is editing a writer and its committed snapshot lags.
    uri = "assets/writer-requirements.csv"
    content = config.extra["writer_matrix"]["csv"]
    if existing := files.get_file_from_path(uri):
        existing.content_string = content
    else:
        files.append(File.generated(config, uri, content=content))
    for file in list(files):
        normalized_src_uri = getattr(file, "norm_src_uri", file.src_uri)
        if normalized_src_uri.startswith("examples/") and normalized_src_uri.endswith(".ipynb"):
            files.remove(file)
            notebook_file = NotebookFile(
                file,
                use_directory_urls=config.use_directory_urls,
                site_dir=config.site_dir,
            )
            # i18n already removed the default-language source prefix from the
            # destination. Keep that mapping instead of deriving it from src_uri.
            notebook_file.dest_uri = file.dest_uri
            notebook_file.abs_dest_path = file.abs_dest_path
            notebook_file.url = file.url
            files.append(notebook_file)
    return files


@plugins.event_priority(-200)
def on_post_build(config):
    i18n = config.plugins.get("i18n")
    locale_prefixes = ("",)
    if i18n is not None:
        locale_prefixes = tuple(
            "" if locale == i18n.default_language else f"{locale}/"
            for locale in i18n.build_languages
        )

    notebook_names = {path.stem for path in Path(config.docs_dir).glob("*/examples/*.ipynb")}
    for locale_prefix in locale_prefixes:
        version_page = (
            Path(config.site_dir)
            / locale_prefix
            / "developer"
            / "release"
            / "versioning"
            / "index.html"
        )
        if 'class="molop-snapshot-info"' not in version_page.read_text(encoding="utf-8"):
            raise RuntimeError(f"Documentation version details are missing: {version_page}")

        examples_dir = Path(config.site_dir) / locale_prefix / "examples"
        for notebook_name in sorted(notebook_names):
            output_path = examples_dir / notebook_name / "index.html"
            if not output_path.is_file():
                raise RuntimeError(f"Notebook page was not built: {output_path}")
            output = output_path.read_text(encoding="utf-8")
            if not output.lstrip().lower().startswith("<!doctype html"):
                raise RuntimeError(f"Notebook page is not rendered HTML: {output_path}")
            if 'class="jp-Notebook"' not in output or 'class="jp-Cell' not in output:
                raise RuntimeError(f"Notebook cells are missing from page: {output_path}")
            # Jupyter and the theme can slugify inline code in headings differently.
            links = {unquote(unescape(key)) for key in re.findall(r' href="#([^"]+)"', output)}
            ids = {unescape(key) for key in re.findall(r' id="([^"]+)"', output)}
            if missing := links - ids:
                raise RuntimeError(f"Broken notebook links in {output_path}: {sorted(missing)}")

        batch_page = Path(config.site_dir) / locale_prefix / "guides" / "batch" / "index.html"
        batch_output = batch_page.read_text(encoding="utf-8")
        if (
            'class="dataframe"' not in batch_output
            or "DiskStorage.FilePath" not in batch_output
            or "Energy.total_energy.hartree" not in batch_output
        ):
            raise RuntimeError(
                f"Complete notebook summary table is missing from page: {batch_page}"
            )
