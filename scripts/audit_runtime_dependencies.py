"""Audit runtime dependencies, reporting Pillow findings without blocking CI."""

import argparse
import json
import subprocess
import sys
from pathlib import Path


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

    # pip-audit exits 1 for both findings and execution errors. Require a
    # complete report with at least one finding before overriding that status.
    try:
        dependencies = json.loads(report.read_text(encoding="utf-8"))["dependencies"]
        findings = []
        for dep in dependencies:
            name, version, vulns = dep["name"], dep["version"], dep["vulns"]
            if not isinstance(vulns, list):
                raise ValueError("expected a list of vulnerabilities")
            for vuln in vulns:
                fields = (name, version, vuln["id"])
                if not all(isinstance(field, str) and field.strip() for field in fields):
                    raise ValueError("invalid package name, version or advisory ID")
                findings.append(fields)
    except (ValueError, KeyError, TypeError) as error:
        print(f"Incomplete pip-audit report: {error}", file=sys.stderr)
        return 1

    blocked = False
    for name, version, advisory in findings:
        if name.lower() == "pillow":
            print(f"Report only: {name} {version} {advisory}")
        else:
            print(f"Blocking: {name} {version} {advisory}")
            blocked = True
    return int(blocked or not findings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("requirements", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    sys.exit(audit(args.requirements, args.report))
