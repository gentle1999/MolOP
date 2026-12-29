"""Build the bilingual matrix and its CSV download from the built-in writers."""

from __future__ import annotations

import argparse
import ast
import csv
import json
from io import StringIO
from pathlib import Path

from molop.io.codec_registry import Registry
from molop.io.codecs.catalog import load_builtin_codecs


EXAMPLES = Path(__file__).with_name("writer_examples.csv")
REQUIREMENTS = Path(__file__).parents[2] / "docs/assets/writer-requirements.csv"
LABELS = {
    "atoms": ("元素", "Elements"),
    "coords": ("坐标", "Positions"),
    "state": ("电子态", "State"),
    "graph": ("分子图", "Graph"),
    "cell": ("晶胞", "Cell"),
    "pbc": ("周期轴", "PBC"),
    "settings": ("计算设置", "Job"),
    "sampling": ("k 点采样", "K points"),
    "additional_settings": ("附加设置", "Extra settings"),
    "orbitals": ("轨道数据", "Orbitals"),
    "occupations": ("占据数", "Occupancy"),
    "vibrations": ("振动", "Modes"),
    "grid": ("网格", "Grid"),
    "energies": ("能量", "Energy"),
    "selective_dynamics": ("弛豫标志", "T/F flags"),
    "properties": ("原子与键属性", "Atom and bond properties"),
    "metadata": ("附加信息", "Metadata"),
}


def arguments(row):
    """Resolve the literal keyword arguments used by a published example."""
    expression = ast.parse(f"writer({row['example_options']})", mode="eval").body
    assert isinstance(expression, ast.Call) and not expression.args
    return {kw.arg: ast.literal_eval(kw.value) for kw in expression.keywords}


def writer_matrix():
    # Installed entry points must never change the published built-in catalog.
    registry = Registry(autoload_defaults=False)
    load_builtin_codecs(registry)
    declarations = {}
    for target in registry.get_supported_writer_formats():
        modes = registry.get_writer_requirements(target)
        if not modes or modes != registry.get_writer_requirements(target, domain="frame"):
            raise ValueError(f"Missing or inconsistent writer declarations for {target}")
        for mode in modes:
            key = f"{target}-{mode.name}"
            if key in declarations:
                raise ValueError(f"Duplicate writer declaration for {key}")
            declarations[key] = mode

    stream = StringIO()
    headers = (
        "target",
        "mode",
        "label_zh",
        "label_en",
        *LABELS,
        "required_args",
        "optional_args",
        "profile",
        "example_options",
    )
    writer = csv.DictWriter(stream, fieldnames=headers, lineterminator="\n")
    writer.writeheader()
    rows = {}
    paths = {key: [] for key in LABELS}
    # The example file determines display order, translations and example input only.
    with EXAMPLES.open(encoding="utf-8", newline="") as handle:
        for example in csv.DictReader(handle):
            key = f"{example['target']}-{example['mode']}"
            if key not in declarations:
                raise ValueError(f"Unknown or repeated writer example for {key}")
            mode = declarations.pop(key)
            row = {**example, **dict.fromkeys(LABELS, "")}
            row["required_args"] = " ".join(mode.required_args)
            row["optional_args"] = " ".join(mode.optional_args)
            sources, overrides = {}, {}
            for level, fields in mode.field_groups:
                for field in fields:
                    name = field.name
                    row[name] = level + ("+" if field.arguments else "")
                    groups = field.representations
                    sources[name] = " / ".join(", ".join(group) for group in groups if group)
                    for group in groups:
                        for path in group:
                            if path not in paths[name]:
                                paths[name].append(path)
                    if field.argument_groups:
                        overrides[name] = " / ".join(
                            ", ".join(group) for group in field.argument_groups
                        )
            writer.writerow(row)
            rows[key] = {
                **row,
                "sources": sources,
                "overrides": overrides,
                "aliases": dict(mode.aliases),
            }
    if declarations:
        raise ValueError(f"Missing writer examples for {', '.join(declarations)}")
    columns = {name: (*label, " / ".join(paths[name])) for name, label in LABELS.items()}
    return {"modes": rows, "columns": columns, "csv": stream.getvalue()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="Return page data to MkDocs")
    options = parser.parse_args()
    matrix = writer_matrix()
    if options.json:
        print(json.dumps(matrix))
    else:
        REQUIREMENTS.write_text(matrix["csv"], encoding="utf-8")
