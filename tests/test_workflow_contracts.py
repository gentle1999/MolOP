from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest


SCRIPT = Path(__file__).parents[1] / "scripts" / "resolve_docs_version.py"
WORKFLOW_DIR = Path(__file__).parents[1] / ".github" / "workflows"


def _resolve(
    source_ref: str, update_latest: bool = False, versions: Path | None = None
) -> dict[str, str]:
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            source_ref,
            str(update_latest).lower(),
            *(["--versions", str(versions)] if versions else []),
        ],
        capture_output=True,
        check=False,
        text=True,
    )
    if result.returncode != 0:
        raise ValueError(result.stderr)
    return dict(line.split("=", maxsplit=1) for line in result.stdout.splitlines())


@pytest.mark.parametrize(
    ("source_ref", "expected_version", "promoted"),
    [
        ("v1.2.3", "1.2.3", True),
        ("v1.2.3rc1", "1.2.3rc1", False),
        ("v1.2.3.post1", "1.2.3.post1", True),
        ("v1.2.3.dev4", "1.2.3.dev4", False),
        ("v0.2.1dev", "0.2.1dev", False),
    ],
)
def test_resolve_docs_version_accepts_release_tags(
    source_ref: str, expected_version: str, promoted: bool
) -> None:
    resolved = _resolve(source_ref, update_latest=True)

    assert resolved == {
        "snapshot_kind": "tag",
        "version": expected_version,
        "source_version": expected_version,
        "channel": "release",
        "update_latest": str(promoted).lower(),
    }


@pytest.mark.parametrize(
    ("tag", "request_latest", "expected"),
    [
        ("v0.2.9", True, False),
        ("v0.2.21", True, True),
        ("v0.3.0", False, False),
        ("v0.2.21.post1", True, True),
        ("v0.3.0rc1", True, False),
    ],
)
def test_latest_promotion_respects_the_published_alias(
    tmp_path: Path, tag: str, request_latest: bool, expected: bool
) -> None:
    versions = tmp_path / "versions.json"
    versions.write_text(
        json.dumps(
            [
                {"version": "main", "aliases": ["dev"]},
                {"version": "0.2.21", "aliases": ["latest"]},
            ]
        )
    )
    resolved = _resolve(tag, request_latest, versions)
    assert resolved["published_latest"] == "0.2.21"
    assert resolved["update_latest"] == str(expected).lower()


def test_resolve_docs_version_handles_main() -> None:
    resolved = _resolve("main", update_latest=True)

    assert resolved == {
        "snapshot_kind": "development",
        "version": "main",
        "source_version": "",
        "channel": "development",
        "update_latest": "false",
    }


@pytest.mark.parametrize("source_ref", ["v1.2", "1.2.3", "v1.2.3.post", "feature/test"])
def test_resolve_docs_version_rejects_unsupported_refs(source_ref: str) -> None:
    with pytest.raises(ValueError, match="source_ref must be main"):
        _resolve(source_ref)


def test_github_actions_use_version_tags() -> None:
    uses_pattern = re.compile(r"^\s+uses:\s+[^@]+@(?:v\d+(?:\.\d+)*|release/v\d+)$")
    for workflow in WORKFLOW_DIR.iterdir():
        if workflow.suffix not in {".yml", ".yaml"}:
            continue
        for line in workflow.read_text(encoding="utf-8").splitlines():
            if " uses: " in line:
                assert uses_pattern.match(line), (
                    f"Action must use a version tag in {workflow}: {line}"
                )


def test_pages_deployment_uses_a_unique_uploaded_artifact_version() -> None:
    workflow_text = (WORKFLOW_DIR / "docs-deploy.yml").read_text(encoding="utf-8")

    assert "id: pages-artifact" in workflow_text
    assert "pages_artifact_id" in workflow_text
    assert "pages_build_version" in workflow_text
    assert "actions/github-script@v8" in workflow_text
    assert "actions/deploy-pages@" not in workflow_text
    assert '"POST /repos/{owner}/{repo}/pages/deployments"' in workflow_text
    assert "id: pages-build" in workflow_text
    assert "git rev-parse --verify 'gh-pages^{commit}'" in workflow_text
    assert "pages_build_version: buildVersion" in workflow_text
    assert "PAGES_BUILD_VERSION" in workflow_text
    assert 'environment: "github-pages"' not in workflow_text
    assert '"GET /repos/{owner}/{repo}/pages/deployments/{pages_deployment_id}"' in workflow_text
    assert "versions.json?deployment=" in workflow_text


def test_release_deployment_requires_a_manually_created_github_release() -> None:
    workflow_text = (WORKFLOW_DIR / "ci.yaml").read_text(encoding="utf-8")

    assert "gh release view" in workflow_text
    assert "gh release upload" in workflow_text
    assert "Create and publish it manually" in workflow_text
    assert "gh release create" not in workflow_text


def test_docs_banner_check_detects_a_stale_development_alias(tmp_path: Path) -> None:
    checker = SCRIPT.with_name("check_docs_banners.py")
    (tmp_path / "versions.json").write_text(
        json.dumps([{"version": "0.2.21", "aliases": ["latest"]}]), encoding="utf-8"
    )
    for name in ("main", "dev", "latest", "0.2.21"):
        for locale, label in [("", "最近发布"), ("en", "Latest release")]:
            page = tmp_path / name / locale / "developer/release/versioning/index.html"
            page.parent.mkdir(parents=True, exist_ok=True)
            guide = tmp_path / name / locale / "guides/parsing/index.html"
            guide.parent.mkdir(parents=True)
            guide.write_text("<article>Parsing</article>", encoding="utf-8")
            development = name in {"main", "dev"}
            ref = "main@abcdef123456" if development else "v0.2.21@123456abcdef"
            version_label = label if development else "MolOP"
            page.write_text(
                f"<span>{version_label} <code>0.2.21</code></span><code>{ref}</code>",
                encoding="utf-8",
            )
    command = [
        sys.executable,
        str(checker),
        str(tmp_path),
        "abcdef123456",
        "--release-commit",
        "123456abcdef",
    ]
    result = subprocess.run(command, check=True, capture_output=True, text=True)
    assert len(result.stdout.splitlines()) == 12
    stale = tmp_path / "dev/en/developer/release/versioning/index.html"
    stale.write_text(
        stale.read_text(encoding="utf-8").replace("0.2.21", "0.2.20"), encoding="utf-8"
    )
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode != 0
    assert "dev/en/developer/release/versioning/index.html" in result.stderr


def _run_runtime_audit(
    tmp_path: Path, report: str, exit_code: int = 1
) -> subprocess.CompletedProcess[str]:
    output = tmp_path / "report.json"
    # An error before pip-audit emits JSON must not reuse a previous successful report.
    output.write_text(
        '{"dependencies":[{"name":"pillow","version":"12","vulns":[{"id":"OLD"}]}]}',
        encoding="utf-8",
    )
    (tmp_path / "pip_audit.py").write_text(
        f"print({report!r}, end='')\nraise SystemExit({exit_code})\n", encoding="utf-8"
    )
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT.with_name("audit_runtime_dependencies.py")),
            "requirements.txt",
            str(output),
        ],
        env={**os.environ, "PYTHONPATH": str(tmp_path)},
        capture_output=True,
        text=True,
    )
    assert output.read_text(encoding="utf-8") == report
    return result


@pytest.mark.parametrize(("name", "version"), [("pillow", "12.3.0"), ("Pillow", "13.0.0")])
def test_runtime_audit_logs_all_pillow_findings(tmp_path: Path, name: str, version: str) -> None:
    deps = [
        {"name": name, "version": version, "vulns": [{"id": "PYSEC-2026-4327"}, {"id": "NEW"}]},
        {"name": "another-package", "version": "1", "vulns": []},
    ]
    result = _run_runtime_audit(tmp_path, json.dumps({"dependencies": deps, "fixes": []}))
    assert result.returncode == 0, result.stderr
    assert result.stdout.splitlines() == [
        f"Report only: {name} {version} PYSEC-2026-4327",
        f"Report only: {name} {version} NEW",
    ]


@pytest.mark.parametrize("package", ["another-package", "pillow-simd"])
def test_runtime_audit_blocks_other_findings_alongside_pillow(tmp_path: Path, package: str) -> None:
    deps = [
        {"name": package, "version": "1", "vulns": [{"id": "SHARED"}]},
        {"name": "pillow", "version": "1", "vulns": [{"id": "SHARED"}]},
    ]
    result = _run_runtime_audit(tmp_path, json.dumps({"dependencies": deps, "fixes": []}))
    assert result.returncode == 1
    assert f"Blocking: {package} 1 SHARED" in result.stdout
    assert "Report only: pillow 1 SHARED" in result.stdout


@pytest.mark.parametrize(
    ("report", "exit_code"),
    [
        ('{"dependencies":[]}', 0),
        ('{"dependencies":[]}', 1),
        ("", 1),
        ("{", 1),
        ('{"dependencies":[{"name":"pillow","skip_reason":"error"}]}', 1),
        ('{"dependencies":[{"name":"pillow","version":"1","vulns":{}}]}', 1),
        ('{"dependencies":[{"name":"pillow","version":"1","vulns":[{"id":null}]}]}', 1),
        ('{"dependencies":[{"name":"pillow","version":"1","vulns":[{"id":"NEW"}]}]}', 2),
    ],
)
def test_runtime_audit_preserves_clean_and_error_statuses(
    tmp_path: Path, report: str, exit_code: int
) -> None:
    assert _run_runtime_audit(tmp_path, report, exit_code).returncode == exit_code
