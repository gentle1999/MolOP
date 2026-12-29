from __future__ import annotations

import json
import re
import runpy
import shlex
import shutil
from collections import Counter
from pathlib import Path
from textwrap import dedent
from zipfile import ZipFile

import click
import pandas as pd
import pytest
from click.testing import CliRunner
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds

from molop import AutoFileParser, AutoMemoryParser, AutoParser, molopconfig
from molop.cli.app import app
from molop.config import moloplogger


EXAMPLE_DIR = Path("docs/assets/examples")
ORCA_EXAMPLE = EXAMPLE_DIR / "water_mp2.out"
METAL_COMPLEX_EXAMPLE = EXAMPLE_DIR / "mn_complex_sp.log"
USER_DOC_GLOBS = (
    "index.md",
    "getting_started/*.md",
    "guides/*.md",
    "tutorials/*.md",
    "reference/*.md",
    "reference/api/*.md",
    "reference/behavior/*.md",
    "reference/formats/*.md",
)
PAIRED_USER_PAGES = (
    "index.md",
    "getting_started/concepts.md",
    "getting_started/installation.md",
    "getting_started/quickstart.md",
    "getting_started/python-api.md",
    "getting_started/cli.md",
    "guides/parsing.md",
    "guides/results.md",
    "guides/batch.md",
    "guides/filtering.md",
    "guides/conversion.md",
    "guides/structure-recovery.md",
    "guides/substituent-replacement.md",
    "guides/cli-recipes.md",
    "guides/troubleshooting.md",
    "tutorials/index.md",
    "tutorials/qm-summary.md",
    "tutorials/energy-csv.md",
    "tutorials/select-results.md",
    "tutorials/transition-states.md",
    "tutorials/export-inputs.md",
    "reference/cli.md",
    "reference/behavior/serialization.md",
    "reference/format_support.md",
    "reference/model_fields.md",
    "reference/periodic.md",
    "developer/contracts/api.md",
)
NOTEBOOK_NAMES = (
    "01-gaussian-parse-and-inspect.ipynb",
    "02-batch-summary-filter-select.ipynb",
    "03-transform-and-export.ipynb",
    "04-transition-state-endpoints.ipynb",
    "05-substituent-replacement.ipynb",
)
OUTPUT_SECTION_RE = re.compile(
    r"^#{1,6}\s+(?:expected output|sample output|output|outputs|输出|预期输出|示例输出|运行结果)\s*:?[：:]?\s*$",
    re.IGNORECASE,
)
NAKED_OUTPUT_FENCE_RE = re.compile(
    r"^(?:expected output|sample output|output|outputs|输出|预期输出|示例输出|运行结果)\s*[:：]?\s*\n\s*```",
    re.IGNORECASE | re.MULTILINE,
)
PYPI_RELATIVE_LINK_RE = re.compile(r"\]\((?!https?://|mailto:|#)[^)]+\)")
OUTPUT_FENCE_LANGUAGES = {"text", "console", "csv", "tree"}
EXECUTABLE_FENCE_RE = re.compile(r"^\s*```(python|bash|console)\s*$")
OUTPUT_PRODUCING_CODE_RE = re.compile(
    r"(?:\bprint\s*\(|\bdisplay\s*\(|\.to_csv\s*\(|"
    r"\bformat_transform\s*\(|^\s*molop(?:\s|$))",
    re.MULTILINE,
)


def _markdown_lines_without_fenced_content(text: str) -> list[str | None]:
    """Keep headings visible while ignoring illustrative Markdown snippets."""
    result: list[str | None] = []
    in_fence = False
    for line in text.splitlines():
        if line.lstrip().startswith("```") or line.lstrip().startswith("````"):
            in_fence = not in_fence
            result.append(None)
        else:
            result.append(None if in_fence else line)
    return result


def _executable_markdown_blocks(text: str) -> list[tuple[int, int, str]]:
    lines = text.splitlines()
    blocks: list[tuple[int, int, str]] = []
    index = 0
    while index < len(lines):
        match = EXECUTABLE_FENCE_RE.match(lines[index])
        if not match:
            index += 1
            continue

        start = index
        index += 1
        content: list[str] = []
        while index < len(lines) and not lines[index].lstrip().startswith("```"):
            content.append(lines[index])
            index += 1
        blocks.append((start, index, "\n".join(content)))
        index += 1
    return blocks


def test_qm_downloads_match_source_files() -> None:
    for folder, names in (
        ("pyscf", ("water.out", "water.molden", "water.wfn", "water_opt_freq.out")),
        ("psi4", ("water_optfreq.out", "water_cp_dft.out", "water_cp_dft.fchk")),
    ):
        for name in names:
            assert (EXAMPLE_DIR / folder / name).read_bytes() == (
                Path("tests/test_files") / folder / name
            ).read_bytes()

    primitive = AutoFileParser(EXAMPLE_DIR / "pyscf/water.out", sidecars="water.wfn")
    assert primitive[0].wavefunction.coefficients.shape == (7, 21)


@pytest.mark.parametrize(
    "program,name,expected", [("qchem", "water.in", 2), ("psi4", "water.dat", 1)]
)
def test_qm_input_reference_downloads(program: str, name: str, expected: int) -> None:
    source = EXAMPLE_DIR / program / name
    format_id = program + "inp"
    assert source.read_bytes() == (Path("tests/test_files") / format_id / name).read_bytes()
    job = AutoFileParser(source)
    assert job.source_format == format_id and len(job) == expected
    assert [task.task_type for frame in job for task in frame.task_requests] == ["opt", "freq"]
    native = (
        {"rem": {"scf_convergence": 9}} if program == "qchem" else {"options": {"scf_type": "pk"}}
    )
    replay = AutoMemoryParser(job.format_transform(format_id, frame="all", **native))
    if program == "qchem":
        assert replay[1].input_geometry.read == "" and all(
            f.rem["scf_convergence"] == "9" for f in replay
        )
    else:
        assert replay[0].psi4_options["scf_type"] == "pk"
    new = job[0].format_transform(
        format_id, method="HF", basis_set="cc-pVDZ", task="gradient", **native
    )
    assert AutoMemoryParser(new)[0].task_requests[0].task_type == "gradient"


def test_orca_reference_example_exposes_structure_energy_and_summary() -> None:
    batch = AutoParser(ORCA_EXAMPLE, n_jobs=1)
    parsed_file = batch[0]
    frame = parsed_file[-1]

    assert parsed_file.detected_format_id == "orcaout"
    assert len(frame.atoms) == 3
    assert frame.coords.shape == (3, 3)
    assert frame.energies is not None
    assert frame.energies.total_energy is not None
    assert frame.energies.total_energy.m_as("hartree") == pytest.approx(-74.999374598107)
    assert frame.energies.total_energy.m_as("eV") == pytest.approx(-2040.8369503966658)

    summary = batch.to_summary_df(brief=False, flatten_columns=True)
    assert len(summary) == 1
    assert summary.shape == (1, 23)
    assert summary.loc[0, "Status.IsNormal"]
    assert summary.loc[0, "Energy.total_energy.hartree"] == pytest.approx(-74.999374598107)


def test_homepage_leads_with_program_independent_processing() -> None:
    expected_content = {
        "zh": (
            "MolOP 是面向计算化学文件的 Python 库和命令行工具",
            "统一整理为 `batch -> file -> frame` 对象模型",
            "## 数据流概览",
        ),
        "en": (
            "MolOP is a Python library and command-line tool for computational chemistry files",
            "maps them into a common `batch -> file -> frame` object model",
            "## Data-flow overview",
        ),
    }
    for locale, expected in expected_content.items():
        text = (Path("docs") / locale / "index.md").read_text(encoding="utf-8")
        normalized_text = " ".join(text.split())
        first_h2 = next(line for line in text.splitlines() if line.startswith("## "))
        assert first_h2 == expected[2]
        assert all(" ".join(fragment.split()) in normalized_text for fragment in expected)
        assert "Gaussian 16" not in text
        assert "mn_complex_graph_reconstruction.svg" not in text

    readmes = {
        Path("README.zh.md"): ("## 统一读取不同量化软件文件", "## 从坐标恢复分子图"),
        Path("README.md"): (
            "## Read different quantum-chemistry files through one model",
            "## Recover molecular graphs from coordinates",
        ),
    }
    for path, (core_heading, graph_heading) in readmes.items():
        text = path.read_text(encoding="utf-8")
        assert core_heading in text
        assert graph_heading not in text


def test_homepage_mermaid_maps_inputs_to_one_batch_and_downstream_tasks() -> None:
    localized_labels = {
        "zh": ("不同来源与文件格式", "统一的下游处理"),
        "en": ("Different sources and file formats", "Common downstream processing"),
    }

    for locale, labels in localized_labels.items():
        text = (Path("docs") / locale / "index.md").read_text(encoding="utf-8")
        assert text.count("```mermaid") == 1
        assert "flowchart TB" in text
        assert "MolOP AutoParser" in text
        assert "FileBatchModelDisk" in text
        assert "future --> parser" in text
        assert "parser --> batch" in text
        assert all(
            f"batch --> {task}" in text for task in ("results", "summary", "export", "workflow")
        )
        assert all(label in text for label in labels)

    mkdocs_config = Path("mkdocs.yml").read_text(encoding="utf-8")
    assert "- name: mermaid" in mkdocs_config
    assert "https://cdn.jsdelivr.net/npm/mermaid@11/dist/mermaid.min.js" in mkdocs_config


def test_user_installation_uses_the_pypi_package() -> None:
    installation_pages = (
        Path("README.md"),
        Path("README.zh.md"),
        Path("docs/en/getting_started/installation.md"),
        Path("docs/zh/getting_started/installation.md"),
    )
    all_user_docs = [Path("README.md"), Path("README.zh.md"), *Path("docs").rglob("*.md")]

    for page in installation_pages:
        assert "pip install molop" in page.read_text(encoding="utf-8")

    forbidden_release_text = (
        'python -m pip install "git+https://github.com/gentle1999/MolOP.git"',
        "MolOP is not currently published on PyPI",
        "MolOP 当前尚未发布到 PyPI",
    )
    for page in all_user_docs:
        text = page.read_text(encoding="utf-8")
        assert not any(fragment in text for fragment in forbidden_release_text), page


def test_readmes_expose_synchronized_verifiable_status_badges() -> None:
    badge_sources = (
        "img.shields.io/pypi/v/molop.svg",
        "img.shields.io/pypi/pyversions/molop.svg",
        "img.shields.io/badge/typing-typed-blue.svg",
        "img.shields.io/pypi/status/molop.svg",
        "img.shields.io/pypi/wheel/molop.svg",
        "img.shields.io/pypi/dm/molop.svg",
        "actions/workflows/ci.yaml/badge.svg?branch=main",
        "actions/workflows/docs-deploy.yml/badge.svg?branch=main",
        "img.shields.io/github/license/gentle1999/MolOP.svg",
        "img.shields.io/github/last-commit/gentle1999/MolOP.svg",
        "img.shields.io/github/issues/gentle1999/MolOP.svg",
        "img.shields.io/github/stars/gentle1999/MolOP.svg",
        "img.shields.io/github/forks/gentle1999/MolOP.svg",
    )

    badge_blocks: list[list[str]] = []
    for readme in (Path("README.md"), Path("README.zh.md")):
        text = readme.read_text(encoding="utf-8")
        assert all(source in text for source in badge_sources)
        assert "codecov" not in text.lower()
        lines = text.splitlines()
        badge_blocks.append([line for line in lines if line.startswith("[![")])

    assert badge_blocks[0] == badge_blocks[1]


def test_readme_links_are_portable_to_pypi() -> None:
    site = "https://gentle1999.github.io/MolOP/"
    for readme, locale in ((Path("README.md"), "en"), (Path("README.zh.md"), "zh")):
        text = readme.read_text(encoding="utf-8")
        assert PYPI_RELATIVE_LINK_RE.search(text) is None, readme
        prefix = "en/" if locale == "en" else ""
        links = set(re.findall(r"\]\(" + re.escape(site) + r"([^)]+)\)", text))
        assert f"latest/{prefix}" in links
        download = "main/assets/examples/quickstart.zip"
        assert download in links
        assert (Path("docs") / download.removeprefix("main/")).is_file()
        # Unversioned links go through a 404 redirect to the last stable release.
        # New pages must resolve in the same build as the source README.
        for link in links - {download, f"latest/{prefix}"}:
            assert link.startswith(f"main/{prefix}"), (readme, link)
            slug = link.removeprefix(f"main/{prefix}").split("#", 1)[0]
            page = Path("docs") / locale / slug
            assert any(
                p.is_file()
                for p in (page.with_suffix(".md"), page.with_suffix(".ipynb"), page / "index.md")
            ), link


def test_documented_python_batch_operations_are_runnable() -> None:
    batch = AutoParser([ORCA_EXAMPLE], n_jobs=1)

    assert len(batch.filter_state("normal")) == 1
    assert len(batch.filter_by_codec_id("orcaout")) == 1
    rendered = batch.format_transform("xyz", write_to_disk=False)
    xyz = rendered[str(ORCA_EXAMPLE.resolve())]
    assert xyz.splitlines() == [
        "3",
        "comment charge 0 multiplicity 1",
        "O               1.7849140000      1.2624220000      0.5119850000",
        "H               2.6482370000      1.0729290000      0.1316310000",
        "H               1.1831680000      1.2568160000     -0.2388350000",
    ]

    frame = batch[0][-1]
    assert frame.rdmol is not None
    assert frame.rdmol.GetNumAtoms() == 3
    assert frame.rdmol.GetNumBonds() == 2
    assert frame.smiles in {"[H]O[H]", "[H][O][H]"}
    assert frame.topology_reconstruction_status == "succeeded"

    cml = frame.format_transform("cml")
    assert "<cml" in cml

    gjf = frame.format_transform(
        "gjf",
        link0_commands={"nprocshared": "16", "mem": "32GB"},
        route_section="#p wb97xd/def2tzvp opt freq",
        title_card="optimization and frequency",
        coords_type="cartesian",
        chk=True,
    )
    assert gjf.startswith("%nprocshared=16\n%mem=32GB\n%chk=")
    assert "#p wb97xd/def2tzvp opt freq" in gjf

    orca_input = frame.format_transform(
        "orcainp",
        keywords=("wB97M-V def2-TZVPP RIJCOSX def2/J TightSCF DefGrid3 NoAutoStart SP"),
        nprocs=16,
        maxcore=4000,
        blocks={"scf": {"MaxIter": 300, "STABPerform": True}},
    )
    assert orca_input.startswith("! wB97M-V def2-TZVPP")
    assert "%pal\n  nprocs 16\nend" in orca_input
    assert "%maxcore 4000" in orca_input


def test_documented_batch_grid_image_is_runnable() -> None:
    batch = AutoParser([ORCA_EXAMPLE], n_jobs=1)

    grid = batch.draw_grid_image(maxMols=16, n_jobs=1)

    assert isinstance(grid, str)
    assert "<svg" in grid[:200]


def test_depth_grid_accepts_per_image_styles_without_changing_defaults():
    from rdkit_dof import dofconfig

    defaults = (dofconfig.render_mode, dofconfig.hydrogen_mode)
    batch = AutoParser([ORCA_EXAMPLE], n_jobs=1)
    image = batch.draw_grid_image(
        molsPerRow=1,
        subImgSize=(240, 160),
        useSVG=False,
        render_mode="publication",
        hydrogen_mode="compact",
        n_jobs=1,
    )
    assert image.size == (240, 160)
    assert image.convert("L").getextrema()[0] < 255
    assert (dofconfig.render_mode, dofconfig.hydrogen_mode) == defaults


def test_batch_grid_image_uses_dof_drawer_by_default(monkeypatch: pytest.MonkeyPatch) -> None:
    import rdkit_dof

    calls: list[dict[str, object]] = []

    def fake_dof_drawer(molecules, **kwargs):
        calls.append({"molecules": molecules, **kwargs})
        return "<svg data-drawer='rdkit-dof'></svg>"

    monkeypatch.setattr(rdkit_dof, "MolsToGridDofImage", fake_dof_drawer)
    batch = AutoParser([ORCA_EXAMPLE], n_jobs=1)

    grid = batch.draw_grid_image(maxMols=16, n_jobs=1)

    assert grid == "<svg data-drawer='rdkit-dof'></svg>"
    assert calls and calls[0]["use_svg"] is True
    assert calls[0]["return_image"] is False


def test_metal_complex_reconstruction_exposes_molgr_advantage(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(molopconfig, "graph_reconstruction_backend", "cpp")
    monkeypatch.setattr(molopconfig, "make_dative_bonds", True)

    frame = AutoParser(METAL_COMPLEX_EXAMPLE, n_jobs=1)[0][-1]
    raw_xyz = Chem.MolFromXYZBlock(frame.to_XYZ())
    assert raw_xyz is not None
    assert raw_xyz.GetNumAtoms() == 32
    assert raw_xyz.GetNumBonds() == 0

    distance_connectivity = Chem.Mol(raw_xyz)
    rdDetermineBonds.DetermineConnectivity(distance_connectivity)
    distance_mn = next(
        atom for atom in distance_connectivity.GetAtoms() if atom.GetSymbol() == "Mn"
    )
    distance_mn_bonds = list(distance_mn.GetBonds())
    assert distance_connectivity.GetNumBonds() == 36
    assert len(distance_mn_bonds) == 8
    assert all(bond.GetBondType() == Chem.BondType.SINGLE for bond in distance_mn_bonds)

    with pytest.raises(
        ValueError,
        match=r"atomic number 25 has no valences defined|determineBondOrdering\(\) does not work with element Mn",
    ):
        determine_bonds = Chem.Mol(raw_xyz)
        rdDetermineBonds.DetermineBonds(determine_bonds, charge=frame.charge)

    reconstructed = frame.rdmol
    assert reconstructed is not None
    assert frame.formula == "C12H15MnO3P+"
    assert reconstructed.GetNumAtoms() == 32
    assert reconstructed.GetNumBonds() == 36
    assert frame.topology_reconstruction_backend == "cpp"
    assert frame.topology_reconstruction_status == "succeeded"

    reconstructed_mn = next(atom for atom in reconstructed.GetAtoms() if atom.GetSymbol() == "Mn")
    reconstructed_mn_bonds = list(reconstructed_mn.GetBonds())
    assert reconstructed_mn.GetFormalCharge() == 1
    assert reconstructed_mn.GetDegree() == 8
    assert len(reconstructed_mn_bonds) == 8
    assert all(bond.GetBondType() == Chem.BondType.DATIVE for bond in reconstructed_mn_bonds)


def test_documented_figures_keep_hydrogens_and_ts_bond_changes() -> None:
    sources = (EXAMPLE_DIR / "SOURCE.txt").read_text(encoding="utf-8")
    assert "scripts/generate_doc_images.py" in sources
    metal = AutoFileParser(METAL_COMPLEX_EXAMPLE, only_last_frame=True)[0]
    ts = AutoFileParser(EXAMPLE_DIR / "ts_endpoint_additional_sampling.log", only_last_frame=True)[
        0
    ]
    for filename, frame, panels in [
        ("mn_complex_graph_reconstruction.svg", metal, 3),
        ("ts_imaginary_mode.svg", ts, 7),
        ("ts_endpoints_difference.svg", ts, 3),
        ("ts_endpoints_additional_sampling.svg", ts, 4),
    ]:
        svg = (EXAMPLE_DIR / filename).read_text(encoding="utf-8")
        assert filename in sources
        # RDKit draws one H label per panel, keyed by the original atom index.
        labels = Counter(map(int, re.findall(r"class='atom-(\d+)'", svg)))
        for idx, element in enumerate(frame.atoms):
            if element == 1:
                assert labels[idx] == panels, (filename, idx)
        for locale in ("en", "zh"):
            page = (
                "guides/structure-recovery.md"
                if frame is metal
                else "tutorials/transition-states.md"
            )
            assert filename in (Path("docs") / locale / page).read_text(encoding="utf-8")

    difference = ts.to_diff_rdmol()
    pairs = sorted(
        tuple(sorted((bond.GetBeginAtomIdx() + 1, bond.GetEndAtomIdx() + 1)))
        for bond in difference.GetBonds()
        if bond.GetBondType() == Chem.BondType.ZERO
    )
    svg = (EXAMPLE_DIR / "ts_endpoints_difference.svg").read_text(encoding="utf-8")
    dotted = re.findall(r"bond-\d+ atom-(\d+) atom-(\d+)'[^>]*stroke-dasharray:", svg)
    assert sorted(tuple(sorted((int(i) + 1, int(j) + 1))) for i, j in dotted) == pairs
    for locale in ("en", "zh"):
        page = Path("docs") / locale / "tutorials/transition-states.md"
        assert str(pairs) in page.read_text(encoding="utf-8")


def test_periodic_figures_and_downloads_match_the_reconstructed_graphs():
    generate = runpy.run_path("scripts/generate_periodic_examples.py")["generate"]
    sources = (EXAMPLE_DIR / "SOURCE.txt").read_text(encoding="utf-8")
    for name, content in generate():
        assert (EXAMPLE_DIR / name).read_text(encoding="utf-8") == content
        assert name in sources
        for locale in ("zh", "en"):
            page = Path("docs") / locale / "reference/periodic.md"
            assert f"../../assets/examples/{name}" in page.read_text(encoding="utf-8")

    model = AutoFileParser(EXAMPLE_DIR / "biphenyl-network.xyz")[0]
    result = model.reconstruct_periodic_bonds()
    assert result.converged
    graph = result.require_success()
    assert len(graph.atoms) == 82 and len(graph.periodic_bonds) == 92
    # White circles show the cell's hydrogens and four on each neighboring ring.
    network = (EXAMPLE_DIR / "biphenyl-network.svg").read_text(encoding="utf-8")
    assert network.count('fill="white" stroke=') == graph.atoms.count(1) + 6 * 4
    assert [graph.topology.coordination(i) for i in (0, 1)] == [4, 4]
    assert sum(b.bond_order == 1.5 for b in graph.periodic_bonds) == 48
    assert [(b.image_shift, b.bond_order) for b in graph.periodic_bonds if any(b.image_shift)] == [
        ((-1, 0, 0), 1),
        ((0, -1, 0), 1),
        ((0, 0, -1), 1),
    ]


@pytest.mark.parametrize("locale", ("zh", "en"))
@pytest.mark.parametrize(
    "notebook_name",
    ("01-gaussian-parse-and-inspect.ipynb", "02-batch-summary-filter-select.ipynb"),
)
def test_notebooks_show_the_complete_summary_table(locale: str, notebook_name: str) -> None:
    notebook = json.loads(
        (Path("docs") / locale / "examples" / notebook_name).read_text(encoding="utf-8")
    )
    sources = ["".join(cell["source"]) for cell in notebook["cells"] if cell["cell_type"] == "code"]
    html_outputs = [
        "".join(output["data"]["text/html"])
        for cell in notebook["cells"]
        for output in cell.get("outputs", [])
        if "text/html" in output.get("data", {})
    ]

    summary_sources = [source for source in sources if "summary = batch.to_summary_df" in source]
    assert summary_sources
    assert any("display(summary)" in source for source in summary_sources)
    assert all("summary[[" not in source for source in summary_sources)
    assert any(
        "<table" in html
        and "<th>DiskStorage.FilePath</th>" in html
        and "<th>Energy.total_energy.hartree</th>" in html
        for html in html_outputs
    )
    if notebook_name.startswith("02-"):
        with ZipFile(EXAMPLE_DIR / "quickstart.zip") as archive:
            jobs = [Path(name).name for name in archive.namelist() if name.startswith("jobs/")]
        assert len(jobs) == 8
        assert any(
            html.count("<td>") == len(jobs) * 70
            and all(f"<td>{name}</td>" in html for name in jobs)
            for html in html_outputs
        )


def test_summary_entry_points_do_not_replace_the_complete_table_with_a_column_slice() -> None:
    pages = (
        Path("README.md"),
        Path("README.zh.md"),
        Path("docs/en/getting_started/quickstart.md"),
        Path("docs/zh/getting_started/quickstart.md"),
        Path("docs/en/reference/api/filebatchmodeldisk.md"),
        Path("docs/zh/reference/api/filebatchmodeldisk.md"),
    )

    for page in pages:
        text = page.read_text(encoding="utf-8")
        assert "summary[[" not in text
        assert "02-batch-summary-filter-select" in text


def test_documentation_example_provenance_and_license_are_present() -> None:
    source_note = (EXAMPLE_DIR / "SOURCE.txt").read_text(encoding="utf-8")
    license_text = (EXAMPLE_DIR / "LICENSE.cclib").read_text(encoding="utf-8")

    assert "cclib" in source_note
    assert "water_mp2.out" in source_note
    assert "mn_complex_sp.log" in source_note
    assert "MnCO3C6H6PMe3-mod2-sp-smd-DSDPBEP86d3.log" in source_note
    assert "BSD 3-Clause License" in license_text


@pytest.mark.parametrize("locale", ("zh", "en"))
@pytest.mark.parametrize("notebook_name", NOTEBOOK_NAMES)
def test_notebook_is_ready_to_render(locale: str, notebook_name: str) -> None:
    notebook = json.loads(
        (Path("docs") / locale / "examples" / notebook_name).read_text(encoding="utf-8")
    )

    assert notebook["metadata"]["kernelspec"] == {
        "display_name": "molop",
        "language": "python",
        "name": "python3",
    }
    assert notebook["metadata"]["language_info"]["name"] == "python"

    code_cells = [cell for cell in notebook["cells"] if cell["cell_type"] == "code"]

    assert code_cells
    for cell in code_cells:
        assert isinstance(cell["execution_count"], int)
        assert cell["outputs"]
        assert not any(output["output_type"] == "error" for output in cell["outputs"])


def test_all_markdown_pages_have_bilingual_counterparts() -> None:
    def markdown_files(root: Path) -> set[Path]:
        return {path.relative_to(root) for path in root.rglob("*.md") if path.is_file()}

    english = markdown_files(Path("docs/en"))
    chinese = markdown_files(Path("docs/zh"))

    assert english == chinese
    assert set(map(Path, PAIRED_USER_PAGES)) <= english


def test_bilingual_markdown_pages_keep_the_same_structural_depth() -> None:
    for english_path in Path("docs/en").rglob("*.md"):
        relative_path = english_path.relative_to(Path("docs/en"))
        chinese_path = Path("docs/zh") / relative_path
        english_text = english_path.read_text(encoding="utf-8")
        chinese_text = chinese_path.read_text(encoding="utf-8")

        english_heading_levels = [
            len(match.group(1))
            for match in re.finditer(r"^(#{1,6})\s+", english_text, re.MULTILINE)
        ]
        chinese_heading_levels = [
            len(match.group(1))
            for match in re.finditer(r"^(#{1,6})\s+", chinese_text, re.MULTILINE)
        ]

        assert english_heading_levels == chinese_heading_levels, relative_path
        assert english_text.count("```") == chinese_text.count("```"), relative_path
        assert english_text.count("??? ") == chinese_text.count("??? "), relative_path


def test_user_workflow_pages_include_folded_or_notebook_rendered_results() -> None:
    for locale in ("zh", "en"):
        locale_root = Path("docs") / locale
        pages = [path for pattern in USER_DOC_GLOBS for path in locale_root.glob(pattern)]
        for page in pages:
            text = page.read_text(encoding="utf-8")
            lines = text.splitlines()
            for start, end, content in _executable_markdown_blocks(text):
                if not OUTPUT_PRODUCING_CODE_RE.search(content):
                    continue
                assert any(
                    line.strip().startswith(("??? example", "<!-- notebook-output:"))
                    for line in lines[end + 1 : end + 21]
                ), f"Executable output is neither folded nor notebook-rendered: {page}:{start + 1}"


def test_user_documentation_avoids_patronizing_language() -> None:
    disallowed_terms = (
        "小白",
        "傻瓜式",
        "无脑",
        "闭眼照做",
        "零基础也能",
        "idiot-proof",
        "beginner-proof",
        "even a beginner",
        "just copy and paste",
        "simply copy and paste",
    )

    for page in [Path("README.md"), Path("README.zh.md"), *Path("docs").rglob("*.md")]:
        text = page.read_text(encoding="utf-8").lower()
        assert not any(term.lower() in text for term in disallowed_terms), page


def test_api_contracts_stay_task_oriented() -> None:
    expected_sections = {
        "en": (
            "## At a glance",
            "## `AutoParser`",
            "## Frame selector",
            "## `format_transform`",
            "## `to_summary_df`",
            "## `parallel_execute`",
            "## CLI and serialization",
            "## Errors and boundaries",
        ),
        "zh": (
            "## 快速索引",
            "## `AutoParser`",
            "## Frame 选择",
            "## `format_transform`",
            "## `to_summary_df`",
            "## `parallel_execute`",
            "## CLI 与序列化",
            "## 错误与边界",
        ),
    }
    parser_implementation_terms = (
        "_quick_check_file_format",
        "_locate_segments",
        "LocatedSourceSegment",
        "SourceSpan",
    )

    for locale, sections in expected_sections.items():
        text = (Path("docs") / locale / "developer/contracts/api.md").read_text(encoding="utf-8")
        positions = [text.index(section) for section in sections]
        assert positions == sorted(positions)
        assert not any(term in text for term in parser_implementation_terms)


def test_markdown_output_sections_are_collapsed() -> None:
    for path in [Path("README.md"), Path("README.zh.md"), *Path("docs").rglob("*.md")]:
        text = path.read_text(encoding="utf-8")
        visible_lines = _markdown_lines_without_fenced_content(text)
        for index, line in enumerate(visible_lines):
            if line is None or not OUTPUT_SECTION_RE.fullmatch(line.strip()):
                continue

            section_level = len(line) - len(line.lstrip("#"))
            section_lines: list[str] = []
            for candidate in visible_lines[index + 1 :]:
                if candidate is not None and re.match(r"^#{1,6}\s+", candidate):
                    candidate_level = len(candidate) - len(candidate.lstrip("#"))
                    if candidate_level <= section_level:
                        break
                if candidate is not None:
                    section_lines.append(candidate)

            assert any(
                re.match(r"^\?\?\?\s+example\b", candidate) for candidate in section_lines
            ), f"Output section is not collapsed: {path}:{index + 1}"


def test_markdown_has_no_naked_output_fences() -> None:
    for path in [Path("README.md"), Path("README.zh.md"), *Path("docs").rglob("*.md")]:
        text = path.read_text(encoding="utf-8")
        assert NAKED_OUTPUT_FENCE_RE.search(text) is None, path


def test_readme_output_fences_are_inside_details() -> None:
    for path in (Path("README.md"), Path("README.zh.md")):
        details_depth = 0
        for line_number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if "<details>" in line:
                details_depth += 1
            fence_match = re.match(r"^\s*```([A-Za-z0-9_-]*)\s*$", line)
            if fence_match and fence_match.group(1).lower() in OUTPUT_FENCE_LANGUAGES:
                assert details_depth > 0, f"README output is not collapsed: {path}:{line_number}"
            if "</details>" in line:
                details_depth -= 1

        assert details_depth == 0


def test_notebooks_render_saved_outputs_after_ci_execution() -> None:
    mkdocs_config = Path("mkdocs.yml").read_text(encoding="utf-8")
    assert "- mkdocs-jupyter:" in mkdocs_config
    assert "execute: false" in mkdocs_config

    for workflow in (Path(".github/workflows/docs-deploy.yml"),):
        workflow_text = workflow.read_text(encoding="utf-8")
        assert "nbconvert" in workflow_text
        assert "--execute" in workflow_text
        assert "--inplace" in workflow_text


def test_documentation_exposes_source_and_release_versions() -> None:
    mkdocs_config = Path("mkdocs.yml").read_text(encoding="utf-8")
    assert "custom_dir: docs/overrides" in mkdocs_config
    assert "exclude_docs: |\n  /overrides/" in mkdocs_config
    assert "- 文档版本: developer/release/versioning.md" in mkdocs_config
    assert "provider: mike" in mkdocs_config

    assert not Path("docs/overrides/main.html").exists()
    template = Path("docs/overrides/docs-version.html").read_text(encoding="utf-8")
    assert '<p class="molop-snapshot-info">' in template
    assert "{% block announce %}" not in template
    assert "source_version" in template
    assert "release_version" in template

    hook = Path("scripts/mkdocs_hooks.py").read_text(encoding="utf-8")
    for variable in (
        "MOLOP_DOCS_SOURCE_VERSION",
        "MOLOP_DOCS_RELEASE_VERSION",
        "MOLOP_DOCS_COMMIT",
        "MOLOP_DOCS_REF",
        "MOLOP_DOCS_CHANNEL",
    ):
        assert variable in hook
    assert "MIKE_DOCS_VERSION" in hook

    for locale in ("zh", "en"):
        version_page = Path("docs") / locale / "developer/release/versioning.md"
        assert version_page.is_file()
        assert "commit" in version_page.read_text(encoding="utf-8").lower()

    for workflow in (Path(".github/workflows/docs-deploy.yml"),):
        workflow_text = workflow.read_text(encoding="utf-8")
        assert "fetch-depth: 0" in workflow_text

    deploy_workflow = Path(".github/workflows/docs-deploy.yml").read_text(encoding="utf-8")
    assert 'tags:\n      - "v*"' in deploy_workflow
    assert "mike deploy" in deploy_workflow
    assert "main dev" in deploy_workflow
    assert '"${DOCS_VERSION}" latest' in deploy_workflow
    assert "mike set-default --push latest" in deploy_workflow
    assert "ref: ${{ inputs.source_ref || github.sha }}" in deploy_workflow
    assert 'echo "MOLOP_DOCS_COMMIT=$commit" >> "$GITHUB_ENV"' in deploy_workflow
    assert "MOLOP_DOCS_COMMIT: ${{ steps.docs-source.outputs.commit }}" in deploy_workflow
    assert "git archive gh-pages" in deploy_workflow
    assert "git archive origin/gh-pages" not in deploy_workflow
    assert "update_latest" in deploy_workflow
    assert "--with mike==2.2.0" in deploy_workflow
    assert "git show origin/main:.github/pages-root-404.html" in deploy_workflow
    assert deploy_workflow.index("name: Resolve documentation version") < deploy_workflow.index(
        "name: Build docs"
    )
    assert "MOLOP_DOCS_SOURCE_VERSION: ${{ steps.docs-version.outputs.source_version }}" in (
        deploy_workflow
    )
    assert "MOLOP_DOCS_CHANNEL: ${{ steps.docs-version.outputs.channel }}" in deploy_workflow

    root_404 = Path(".github/pages-root-404.html").read_text(encoding="utf-8")
    assert "latest/" in root_404
    assert "window.location.replace" in root_404


def test_batch_guides_embed_the_complete_notebook_table() -> None:
    directive = (
        "<!-- notebook-output: examples/02-batch-summary-filter-select.ipynb#batch-summary -->"
    )

    for locale in ("zh", "en"):
        guide = (Path("docs") / locale / "guides" / "batch.md").read_text(encoding="utf-8")
        assert directive in guide

    hook = Path("scripts/mkdocs_hooks.py").read_text(encoding="utf-8")
    assert "_notebook_cell_html" in hook
    assert "Complete notebook summary table is missing" in hook


def test_user_main_path_does_not_depend_on_source_checkout() -> None:
    forbidden = ("uv run molop", "tests/test_files", "pyproject.toml", "TQDM_DISABLE")

    for locale in ("zh", "en"):
        locale_root = Path("docs") / locale
        pages = [path for pattern in USER_DOC_GLOBS for path in locale_root.glob(pattern)]
        for page in pages:
            text = page.read_text(encoding="utf-8")
            assert not any(token in text for token in forbidden), page


@pytest.mark.parametrize(
    "relative_path",
    (
        "getting_started/quickstart.md",
        "getting_started/python-api.md",
        "guides/parsing.md",
        "guides/results.md",
        "guides/batch.md",
        "guides/filtering.md",
        "guides/conversion.md",
        "guides/structure-recovery.md",
        "guides/substituent-replacement.md",
        "guides/cli-recipes.md",
        "tutorials/transition-states.md",
    ),
)
def test_core_examples_include_output_demonstrations(relative_path: str) -> None:
    for locale, output_markers in (("zh", ("输出", "结果")), ("en", ("output", "result"))):
        text = (Path("docs") / locale / relative_path).read_text(encoding="utf-8")
        assert "```" in text
        searchable_text = text if locale == "zh" else text.lower()
        assert any(marker in searchable_text for marker in output_markers)


def _doc_blocks(page: str, language: str) -> list[str]:
    source = (Path("docs/en") / page).read_text(encoding="utf-8")
    return re.findall(rf"^```{language}\n(.*?)^```$", source, re.MULTILINE | re.DOTALL)


def _unpack_examples(root: Path, filename: str, manifest: str) -> None:
    """Run the examples against the download and reject stale or unexpected members."""
    files = runpy.run_path("scripts/generate_doc_examples.py")[manifest]()
    with ZipFile(EXAMPLE_DIR / filename) as archive:
        assert sorted(archive.namelist()) == sorted(files)
        for name, source in files.items():
            data = source.read_bytes() if isinstance(source, Path) else source
            assert archive.read(name) == data.replace(b"\r\n", b"\n"), name
        archive.extractall(root)


@pytest.fixture(scope="module")
def reference_inputs(tmp_path_factory: pytest.TempPathFactory) -> Path:
    root = tmp_path_factory.mktemp("reference-inputs")
    _unpack_examples(root, "format-examples.zip", "reference_files")
    return root


@pytest.fixture(scope="module")
def workflow_inputs(tmp_path_factory: pytest.TempPathFactory) -> Path:
    root = tmp_path_factory.mktemp("workflow-inputs")
    _unpack_examples(root, "quickstart.zip", "quickstart_files")
    return root


def _check_quickstart_outputs(batch, restored) -> None:
    assert len(pd.read_csv("summary.csv")) == sum(len(job) for job in batch)
    originals = {Path(job.filename).stem: job for job in batch}
    assert {Path(job.filename).stem for job in restored} == originals.keys()
    for job in restored:
        source = originals[Path(job.filename).stem]
        selected = source if job.detected_format_id == "xyz" else [source[-1]]
        # V2000 coordinates are printed to four decimal places in angstrom.
        tolerance = 5e-5 if job.detected_format_id == "sdf" else 1e-8
        for before, after in zip(selected, job, strict=True):
            assert before.atoms == after.atoms
            assert after.coords.m_as("angstrom") == pytest.approx(
                before.coords.m_as("angstrom"), abs=tolerance
            )
            if job.detected_format_id == "poscar":
                assert after.cell.m_as("angstrom") == pytest.approx(before.cell.m_as("angstrom"))
    for path in Path("inputs").glob("*.inp"):
        frame = AutoFileParser(path)[0]
        assert frame.keywords == "B3LYP def2-SVP SP"
        assert frame.coords.m_as("angstrom") == pytest.approx(
            originals[path.stem][-1].coords.m_as("angstrom"), abs=1e-8
        )


def _examples_with_output(page: Path, language: str = "python") -> list[tuple[str, str]]:
    source = page.read_text(encoding="utf-8")
    examples = re.findall(
        rf"^```{language}\n(.*?)^```$(.*?)(?=^```(?:python|bash)\n|\Z)",
        source,
        re.MULTILINE | re.DOTALL,
    )
    result = []
    for code, following in examples:
        output = re.search(r"^( *)```text\n(.*?)^\1```$", following, re.MULTILINE | re.DOTALL)
        result.append((code, dedent(output[2]) if output else ""))
    return result


def test_readme_mixed_format_workflow(
    workflow_inputs: Path, tmp_path: Path, capsys, monkeypatch: pytest.MonkeyPatch
) -> None:
    readme = Path("README.md")
    examples = _examples_with_output(readme)
    assert examples and examples == _examples_with_output(Path("README.zh.md"))
    commands = _examples_with_output(readme, "bash")
    assert commands == _examples_with_output(Path("README.zh.md"), "bash")
    command, output = next((code, text) for code, text in commands if "filter-state" in code)

    shutil.copytree(workflow_inputs / "jobs", tmp_path / "jobs")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(molopconfig, "show_progress_bar", False)
    context = {}
    for code, expected in examples:
        exec(code, context)
        assert capsys.readouterr().out.splitlines() == expected.splitlines()
    assert len(pd.read_csv("summary.csv")) == 32
    assert len(context["ts_frames"]) == 1
    assert Path("trajectory.gif").is_file()
    for key in ("pre_path", "post_path"):
        assert Path(context[key]).is_file()
    _run_doc_cli(command)
    assert len(AutoFileParser(output.strip())) == len(context["trajectory"]) == 13


@pytest.mark.parametrize(
    "topic",
    [
        "index",
        "getting_started/quickstart",
        "getting_started/python-api",
        "getting_started/concepts",
        "guides/parsing",
        "guides/results",
        "guides/filtering",
        "guides/batch",
        "guides/structure-recovery",
        "guides/substituent-replacement",
        "guides/conversion",
        "guides/troubleshooting",
        "tutorials/qm-summary",
        "reference/api/autoparser",
        "reference/api/filebatchmodeldisk",
        "reference/api/index",
        "reference/api/progressbar",
        "reference/behavior/transforms",
        "reference/conversion_matrix",
        "reference/model_fields",
        "reference/periodic",
        *sorted(
            f"reference/formats/{page.stem}"
            for page in Path("docs/en/reference/formats").glob("*.md")
            if page.stem != "vasp-input"  # Legacy index page.
        ),
    ],
)
def test_examples_match_their_displayed_results(
    topic: str,
    reference_inputs: Path,
    workflow_inputs: Path,
    tmp_path: Path,
    capsys,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    page = (Path("docs/en") / f"{topic}.md").resolve()
    examples = _examples_with_output(page)
    assert examples and any(output for _, output in examples)
    # The bilingual contract checks code and parameters. Run the shared calculation once.
    translated = _examples_with_output(Path("docs/zh") / f"{topic}.md")
    assert [output for _, output in examples] == [output for _, output in translated]
    source = page.read_text(encoding="utf-8")
    directory = re.search(r"format-examples\.zip\).*?`([\w-]+)/`|assets/examples/(\w+)/", source)
    folder = (directory[1] or directory[2]) if directory else ""
    if "assets/examples/quickstart.zip" in source:
        shutil.copytree(workflow_inputs, tmp_path, dirs_exist_ok=True)
        scripts = {
            "getting_started/quickstart": "quickstart.py",
            "getting_started/python-api": "python_api.py",
            "getting_started/concepts": "concepts.py",
            "guides/substituent-replacement": "substitution.py",
        }
        if topic in scripts:
            script = (tmp_path / scripts[topic]).read_text(encoding="utf-8")
            assert script == "\n".join(code for code, _ in examples)
    elif folder:
        shutil.copytree(reference_inputs / folder, tmp_path, dirs_exist_ok=True)
    else:
        for path in reference_inputs.iterdir():
            if path.is_file():
                shutil.copy(path, tmp_path)
    if topic == "reference/periodic":
        for path in EXAMPLE_DIR.glob("*.xyz"):
            shutil.copy(path, tmp_path)
    if topic == "reference/model_fields":
        shutil.copy(EXAMPLE_DIR / "ts_endpoint_additional_sampling.log", tmp_path)
    if topic == "tutorials/qm-summary":
        shutil.copy(METAL_COMPLEX_EXAMPLE, tmp_path)
        shutil.copy(EXAMPLE_DIR / "gfn1_sp.out", tmp_path)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(molopconfig, "show_progress_bar", False)
    monkeypatch.setattr(molopconfig, "max_jobs", 1)
    if page.stem == "openbabel-fallback":
        shutil.copy("polyacetylene.xyz", "molecule.unknown")
    if page.stem == "vaspinp":
        potential = Path("my-potentials/Al/POTCAR")
        potential.parent.mkdir(parents=True)
        potential.write_bytes(b"PAW_PBE Al synthetic\r\nEnd of Dataset\r\n")

    context = {}
    for code, expected in examples:
        exec(compile(code, str(page), "exec"), context)
        assert capsys.readouterr().out.splitlines() == expected.splitlines()
    if topic == "getting_started/quickstart":
        _check_quickstart_outputs(context["batch"], context["restored"])
    if topic == "guides/conversion":
        for source_path, text in context["preview"].outputs.items():
            path = Path("converted-xyz") / Path(source_path).with_suffix(".xyz").name
            assert path.read_bytes() == text.encode()
        assert context["strict_plan"].status == "ready"
        assert context["after"].value == context["frame"].format_transform("xyz")
    if topic == "guides/substituent-replacement":
        _check_substituent_examples(page, context)
    if topic == "reference/periodic":
        assert context["restored"] == context["larger"]
    if page.stem == "vaspinp":
        assert Path("run-al/POTCAR").read_bytes() == potential.read_bytes()
    if topic == "tutorials/qm-summary":
        rows = {job.detected_format_id: job[-1] for job in context["batch"]}
        assert set(rows) == {"g16log", "orcaout", "xtbout"}
        assert rows["g16log"].energies.total_energy.m_as("hartree") == pytest.approx(-2182.472195)
        assert rows["orcaout"].energies.total_energy.m_as("hartree") == pytest.approx(
            -74.999374598107
        )
        assert context["summary"].shape == (3, 23)


def _check_substituent_examples(page: Path, context: dict) -> None:
    # The SVG uses the same atom indices as the three structures in the workflow.
    filename = "mn_substituents.svg"
    assets = page.parents[2] / "assets/examples"
    assert filename in page.read_text(encoding="utf-8")
    assert filename in (assets / "SOURCE.txt").read_text(encoding="utf-8")
    svg = (assets / filename).read_text(encoding="utf-8")
    panels = re.split(r"(?:<path class='legend'[^>]*>\s*)+", svg)
    ethyl_group = Chem.MolFromSmarts("[P]-[CH2]-[CH3]")
    for name, panel, count in zip(
        ("parent", "single", "triple"), panels[:3], (0, 1, 3), strict=True
    ):
        molecule = context[name]
        assert len(molecule.rdmol.GetSubstructMatches(ethyl_group)) == count
        labels = Counter(map(int, re.findall(r"class='atom-(\d+)'", panel)))
        assert all(labels[i] == 1 for i, atom in enumerate(molecule.atoms) if atom == 1)
    for file, name in (("monoethyl.sdf", "single"), ("triethyl.sdf", "triple")):
        restored = AutoFileParser(file)[0]
        job = AutoFileParser(Path("substitution-inputs") / Path(file).with_suffix(".inp"))[0]
        assert job.task_requests[0].task_type == "opt"
        assert job.atoms == restored.atoms == context[name].atoms
        assert job.coords.m_as("angstrom") == pytest.approx(
            restored.coords.m_as("angstrom"), abs=1e-8
        )
        assert restored.coords.m_as("angstrom") == pytest.approx(
            context[name].coords.m_as("angstrom"), abs=5e-5
        )


def _run_doc_cli(command: str) -> str:
    executable, *args = shlex.split(command.replace("\\\n", " "))
    assert executable == "molop"
    # CliRunner shares the test process. Contain --max-jobs and -q per invocation.
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(molopconfig, "max_jobs", None)
        patch.setattr(molopconfig, "show_progress_bar", True)
        patch.setattr(moloplogger, "handlers", moloplogger.handlers.copy())
        result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, (result.output, result.exception)
    return result.stdout


@pytest.mark.parametrize(
    "topic",
    [
        "getting_started/cli",
        "guides/batch",
        "guides/filtering",
        "guides/conversion",
        "guides/cli-recipes",
        "reference/cli",
    ],
)
def test_cli_examples_match_their_displayed_results(
    topic: str, workflow_inputs: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    blocks = _examples_with_output(Path("docs/en") / f"{topic}.md", "bash")
    translated = _examples_with_output(Path("docs/zh") / f"{topic}.md", "bash")
    assert blocks and blocks == translated
    shutil.copytree(workflow_inputs, tmp_path, dirs_exist_ok=True)
    monkeypatch.chdir(tmp_path)
    for commands, expected in blocks:
        if not expected:  # JSON output is compared to the Python payload separately.
            continue
        for command in commands.replace("\\\n", " ").splitlines():
            call, _, redirect = command.partition(" > ")
            stdout = _run_doc_cli(call)
            if redirect:
                Path(redirect).write_text(stdout, encoding="utf-8")
        if "--help" in commands:
            continue
        if not redirect and any(flag in commands for flag in ("--check", "--no-write", "--report")):
            assert expected.strip() in stdout
        else:
            for path in expected.splitlines():
                assert Path(path).is_file(), path

    if topic == "getting_started/cli":
        assert Path("cli.sh").read_text() == "set -e\n\n" + "\n".join(c for c, _ in blocks)
        runpy.run_path("python_api.py")
        pd.testing.assert_frame_equal(
            pd.read_csv("cli-optimized.csv"), pd.read_csv("python-optimized.csv")
        )
        assert len(AutoFileParser("cli-trajectories/cu_ts.xyz")) == 13
    if topic == "guides/filtering":
        assert json.loads(Path("candidate_frames.json").read_text()) == [
            {"file_path": str(Path("jobs/cu_ts.log").resolve()), "frame_id": 12}
        ]
        assert len(pd.read_csv("candidate_files_frames.csv")) == 13
    if topic == "guides/cli-recipes":
        assert [
            len(pd.read_csv(f"{name}.csv")) for name in ("final", "trajectory", "optimized")
        ] == [8, 32, 3]
        assert json.loads(Path("candidates.json").read_text()) == [
            str(Path("jobs/cu_ts.log").resolve())
        ]
    if topic == "reference/cli":
        assert "Energy.total_energy.hartree" in pd.read_csv("cli-summary.csv").columns
        report = json.loads(Path("parse-report.json").read_text(encoding="utf-8"))
        assert report["summary"] == {"total": 9, "succeeded": 8, "failed": 1}


@pytest.mark.parametrize("use_cli", [False, True], ids=["python", "cli"])
def test_tutorial_exports_frequency_verified_minimum_and_nonfinal_ts(
    use_cli: bool, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    page = "tutorials/select-results.md"
    parse, read_csv, select = _doc_blocks(page, "python")
    (command,) = _doc_blocks(page, "bash")
    ts_name = "ts_endpoint_additional_sampling.log"
    water_name = "water_opt_freq.log"
    shutil.copy(EXAMPLE_DIR / water_name, tmp_path)
    # The additional single-point job makes the TS the penultimate frame.
    (tmp_path / ts_name).write_bytes(
        (EXAMPLE_DIR / ts_name).read_bytes() + b"\n" + METAL_COMPLEX_EXAMPLE.read_bytes()
    )
    monkeypatch.chdir(tmp_path)
    context = {}
    if use_cli:
        _run_doc_cli(command)
        exec(read_csv, context)
    else:
        exec(parse, context)
    exec(select, context)

    frames = context["frames"]
    ts_file = frames["DiskStorage.FilePath"].map(lambda path: Path(path).name == ts_name)
    assert frames.loc[ts_file, "General.FrameID"].max() > 12
    for name, source, frame_id in [
        ("optimized.csv", water_name, 4),
        ("transition_states.csv", ts_name, 12),
    ]:
        rows = pd.read_csv(name)
        assert rows["DiskStorage.FilePath"].map(lambda path: Path(path).name).tolist() == [source]
        assert rows["General.FrameID"].tolist() == [frame_id]


def test_documented_payload_energy_and_summary_json(
    workflow_inputs: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    payload_blocks = _doc_blocks("reference/behavior/serialization.md", "python")
    command = next(
        block for block in _doc_blocks("reference/cli.md", "bash") if "--out summary.json" in block
    )
    reference = Path("docs/en/reference/cli.md").read_text(encoding="utf-8")
    example = re.search(r"JSON output\"\s+```json\n(.*?)\n\s+```", reference, re.DOTALL)
    assert example
    expected = json.loads(example[1])
    shutil.copytree(workflow_inputs, tmp_path, dirs_exist_ok=True)
    shutil.copy(workflow_inputs / "jobs/water_mp2.out", tmp_path)
    monkeypatch.chdir(tmp_path)
    context = {}
    for block in payload_blocks:
        exec(block, context)
    _run_doc_cli(command)
    records = json.loads(Path("summary.json").read_text())
    assert len(records) == 8
    by_name = {Path(row["DiskStorage.FilePath"]).name: row for row in records}
    for name, fields in zip(("OUTCAR", "xtb_opt.out"), expected, strict=True):
        actual = {key: by_name[name][key] for key in fields}
        energy = "Energy.total_energy.hartree"
        actual[energy] = round(actual[energy], 10)
        assert actual == fields
    assert context["energy"] == pytest.approx(
        by_name["water_mp2.out"]["Energy.total_energy.hartree"]
    )
    assert context["summary"].loc[0, "Energy.total_energy.hartree"] == context["energy"]


def test_cli_reference_lists_all_parse_flags_and_defaults() -> None:
    text = Path("docs/en/reference/cli.md").read_text(encoding="utf-8")
    table = text.split("## `parse` options", 1)[1].strip().split("\n\n", 1)[0]
    documented = {}
    for row in table.splitlines():
        _, flags, default, *_ = row.split("|")
        documented.update(
            dict.fromkeys(re.findall(r"--[a-z][a-z-]*", flags), default.strip().strip("`"))
        )
    command = app.commands["parse"]
    ctx = click.Context(command)
    options = [option for option in command.params if isinstance(option, click.Option)]
    assert set(documented) == {
        flag
        for option in options
        for flag in option.opts + option.secondary_opts
        if flag.startswith("--")
    }
    for option in options:
        flag = next(flag for flag in option.opts if flag.startswith("--"))
        # Click 8.5 resolves implicit flag defaults lazily.
        default = option.get_default(ctx)
        if option.multiple:
            expected = "none"
        elif default is None:
            expected = (
                "source value"
                if option.name in {"total_charge", "total_multiplicity"}
                else "configured value"
            )
        elif option.is_bool_flag:
            expected = "release" if default else "off"
        else:
            expected = str(default)
        assert documented[flag] == expected, flag
