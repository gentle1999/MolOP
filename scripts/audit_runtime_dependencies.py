"""Audit the locked runtime requirements and retain the full JSON report."""

import argparse
import json
import subprocess
import sys
from pathlib import Path


# Pillow 13 requires Python 3.11. Retire this exception when 3.10 has a fixed release.
PILLOW_PY310_ADVISORIES = (
    Path(__file__).resolve().parents[1] / ".github/pip-audit/pillow-12.3.0-py310.txt"
)


def audit(requirements: Path, report: Path) -> int:
    with report.open("w", encoding="utf-8") as output:
        result = subprocess.run(
            [
                sys.executable,
                "-m",
                "pip_audit",
                "--requirement",
                str(requirements),
                "--require-hashes",
                "--disable-pip",
                "--strict",
                "--progress-spinner",
                "off",
                "--format",
                "json",
            ],
            stdout=output,
            check=False,
        )
    if result.returncode != 1:
        return result.returncode

    # pip-audit also exits 1 on execution errors. Only a completed report
    # containing exclusively accepted findings can override that status.
    allowed = set(PILLOW_PY310_ADVISORIES.read_text(encoding="utf-8").splitlines())
    try:
        dependencies = json.loads(report.read_text(encoding="utf-8"))["dependencies"]
        findings = [
            (dep["name"], dep["version"], vuln["id"])
            for dep in dependencies
            for vuln in dep["vulns"]
        ]
    except (ValueError, KeyError, TypeError) as error:
        print(f"Incomplete pip-audit report: {error}", file=sys.stderr)
        return 1

    blocked = False
    for name, version, advisory in findings:
        accepted = (
            sys.version_info[:2] == (3, 10)
            and name == "pillow"
            and version == "12.3.0"
            and advisory in allowed
        )
        print(f"{'Accepted' if accepted else 'Blocking'}: {name} {version} {advisory}")
        if not accepted:
            blocked = True
    return int(blocked or not findings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("requirements", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    sys.exit(audit(args.requirements, args.report))
