"""Check the rendered version details and emit checksums for Pages verification."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def checked_pages(site: Path, main_commit: str, release_commit: str | None) -> dict[str, str]:
    versions = json.loads((site / "versions.json").read_text(encoding="utf-8"))
    (latest,) = (entry["version"] for entry in versions if "latest" in entry["aliases"])
    checksums = {}
    snapshots = ["main", "dev"]
    if release_commit:
        snapshots.extend([latest, "latest"])
    for snapshot in snapshots:
        for locale, label in [("", "最近发布"), ("en/", "Latest release")]:
            path = f"{snapshot}/{locale}developer/release/versioning/index.html"
            content = (site / path).read_bytes()
            page = content.decode("utf-8")
            if snapshot in {"main", "dev"}:
                version = f"{label} <code>{latest}</code>"
                ref = f"main@{main_commit[:12]}"
            else:
                version = f"MolOP <code>{latest}</code>"
                assert release_commit is not None
                ref = f"v{latest}@{release_commit[:12]}"
            if version not in page or f"<code>{ref}</code>" not in page:
                raise ValueError(f"{path}: expected {version} and {ref} in the version details")
            if (
                snapshot in {"main", "dev"}
                and release_commit
                and main_commit[:12] == release_commit[:12]
            ):
                source_label = "Source" if locale else "源码"
                if f"{source_label} <code>{latest}</code>" not in page:
                    raise ValueError(
                        f"{path}: expected source version {latest} for the tagged commit"
                    )
            checksums[path] = hashlib.sha256(content).hexdigest()
    for snapshot in ("dev", "latest"):
        for locale in ("", "en/"):
            path = f"{snapshot}/{locale}guides/parsing/index.html"
            content = (site / path).read_bytes()
            if any(
                marker in content
                for marker in (b'class="molop-docs-version"', b'class="molop-snapshot-info"')
            ):
                raise ValueError(f"{path}: unexpected site-wide version information")
            checksums[path] = hashlib.sha256(content).hexdigest()
    return checksums


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("site", type=Path)
    parser.add_argument("main_commit")
    parser.add_argument("--release-commit")
    args = parser.parse_args()
    for path, digest in checked_pages(args.site, args.main_commit, args.release_commit).items():
        print(f"{digest}  {path}")
