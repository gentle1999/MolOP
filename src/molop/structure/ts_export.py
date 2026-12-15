"""File export helpers for inferred transition-state endpoints."""

from __future__ import annotations

import os
from collections.abc import Callable
from pathlib import Path
from typing import Literal

from rdkit import Chem

from molop.io._output_paths import check_output_paths
from molop.utils.types import RdMol


EndpointFormat = Literal["xyz", "sdf"]
XYZSerializer = Callable[[RdMol], str]


def endpoint_paths(
    output_dir: os.PathLike[str] | str, prefix: str, format: EndpointFormat
) -> tuple[Path, Path]:
    """Resolve both names in the requested directory before either write."""
    normalized = format.lower()
    if normalized not in {"xyz", "sdf"}:
        raise ValueError(f"Unsupported endpoint format: {format!r}. Use 'xyz' or 'sdf'.")
    if not prefix or Path(prefix).name != prefix or prefix in {".", ".."}:
        raise ValueError("Endpoint prefix must be a filename without directories")
    destination = Path(output_dir)
    return destination / f"{prefix}_pre.{normalized}", destination / f"{prefix}_post.{normalized}"


def export_ts_endpoints(
    output_dir: os.PathLike[str] | str,
    pre_rdmol: RdMol,
    post_rdmol: RdMol,
    *,
    prefix: str,
    format: EndpointFormat = "xyz",
    xyz_serializer: XYZSerializer,
) -> tuple[Path, Path]:
    """Write inferred pre- and post-TS endpoint molecules to disk."""

    pre_path, post_path = endpoint_paths(output_dir, prefix, format)
    check_output_paths((), (str(pre_path), str(post_path)))
    encoded: list[bytes] = []
    for name, molecule in (
        ("pre-TS endpoint candidate", pre_rdmol),
        ("post-TS endpoint candidate", post_rdmol),
    ):
        if format.lower() == "xyz":
            block = xyz_serializer(molecule)
        else:
            endpoint = Chem.Mol(molecule)
            endpoint.SetProp("_Name", name)
            block = Chem.SDWriter.GetText(endpoint)
        if not block.strip():
            raise ValueError(f"Cannot write empty {name}")
        encoded.append(block.encode("utf-8"))

    pre_path.parent.mkdir(parents=True, exist_ok=True)
    pre_path.write_bytes(encoded[0])
    post_path.write_bytes(encoded[1])
    return pre_path, post_path


__all__ = ["EndpointFormat", "XYZSerializer", "endpoint_paths", "export_ts_endpoints"]
