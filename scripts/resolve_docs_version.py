"""Resolve a documentation deployment ref into mike version metadata."""

from __future__ import annotations

import argparse
import json
import re
from dataclasses import dataclass
from pathlib import Path

from packaging.version import Version


_RELEASE_TAG = re.compile(
    r"^v(?P<version>[0-9]+\.[0-9]+\.[0-9]+"
    r"(?:(?:a|b|rc)[0-9]+|dev[0-9]*|\.(?:post|dev)[0-9]+)?)$"
)


@dataclass(frozen=True)
class DocsVersion:
    snapshot_kind: str
    version: str
    source_version: str
    channel: str
    update_latest: bool

    def github_output(self) -> str:
        values = {
            "snapshot_kind": self.snapshot_kind,
            "version": self.version,
            "source_version": self.source_version,
            "channel": self.channel,
            "update_latest": str(self.update_latest).lower(),
        }
        return "\n".join(f"{key}={value}" for key, value in values.items())


def resolve_docs_version(
    source_ref: str, *, update_latest: bool = False, published_latest: str = ""
) -> DocsVersion:
    if source_ref == "main":
        return DocsVersion(
            snapshot_kind="development",
            version="main",
            source_version="",
            channel="development",
            update_latest=False,
        )

    match = _RELEASE_TAG.fullmatch(source_ref)
    if match is None:
        raise ValueError(
            "source_ref must be main or a PEP 440 release tag such as "
            f"v1.2.3, v1.2.3rc1, or v1.2.3.post1; got: {source_ref}"
        )

    version = match.group("version")
    candidate = Version(version)
    promote = (
        update_latest
        and not candidate.is_prerelease
        and (not published_latest or candidate >= Version(published_latest))
    )
    return DocsVersion(
        snapshot_kind="tag",
        version=version,
        source_version=version,
        channel="release",
        update_latest=promote,
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("source_ref")
    parser.add_argument("update_latest", choices=("true", "false"))
    parser.add_argument("--versions", type=Path, help="Existing mike versions.json")
    args = parser.parse_args()
    published_latest = ""
    if args.versions:
        entries = json.loads(args.versions.read_text(encoding="utf-8"))
        published_latest = next(
            (entry["version"] for entry in entries if "latest" in entry["aliases"]), ""
        )
    print(
        resolve_docs_version(
            args.source_ref,
            update_latest=args.update_latest == "true",
            published_latest=published_latest,
        ).github_output()
    )
    if args.versions:
        print(f"published_latest={published_latest}")


if __name__ == "__main__":
    main()
