"""Write grid images returned by RDKit and rdkit-dof."""

from __future__ import annotations

import sys
import xml.etree.ElementTree as ET
from collections.abc import Callable, Sequence
from io import BytesIO
from pathlib import Path
from typing import Any

from PIL import Image

from molop.io._output_paths import staged_output


def rdkit_grid_renderer(draw: Any) -> Callable[..., Any]:
    """Use RDKit's grid function even when its notebook preview is installed."""
    renderer = draw.MolsToGridImage
    # Importing IPythonConsole would itself install the hook. Its ShowMols
    # truncates at 50 structures and wraps SVG strings and PNG bytes for display.
    console = sys.modules.get("rdkit.Chem.Draw.IPythonConsole")
    if console is not None and renderer is getattr(console, "ShowMols", None):
        # RDKit versions store the original on either Draw or IPythonConsole.
        for owner in (draw, console):
            original = getattr(owner, "_MolsToGridImageSaved", None)
            if callable(original):
                return original
    return renderer


def select_grid_values(
    values: Sequence[Any], indices: list[int], selected: int, total: int, name: str
) -> list[Any]:
    """Apply the grid's file limit and omission of missing graphs to caller options."""
    if isinstance(values, (str, bytes)):
        raise TypeError(f"{name} must contain one value per molecule")
    if len(values) in (selected, total):
        return [values[i] for i in indices]
    if len(values) == len(indices):
        return list(values)
    raise ValueError(f"{name} must match the batch, selected files or rendered molecules")


def _save_raster(image: Image.Image, path: Path) -> None:
    if path.suffix.lower() in {".jpg", ".jpeg"} and (
        "A" in image.getbands() or "transparency" in image.info
    ):
        rgba = image.convert("RGBA")
        image = Image.new("RGB", image.size, "white")
        image.paste(rgba, mask=rgba.getchannel("A"))
    image.save(path)


def write_grid_image(image: object, out: Path) -> None:
    """Validate the selected format and replace the output after encoding succeeds."""
    if image is None:
        raise ValueError("No molecules available for the grid image.")
    with staged_output(out) as path:
        data = getattr(image, "data", image)
        if out.suffix.lower() == ".svg":
            error = "The grid renderer did not return an SVG image."
            try:
                if isinstance(data, bytes):
                    data = data.decode("utf-8")
                if not isinstance(data, str) or ET.fromstring(data).tag not in {
                    "svg",
                    "{http://www.w3.org/2000/svg}svg",
                }:
                    raise ValueError(error)
            except (ET.ParseError, UnicodeError, LookupError) as exc:
                raise ValueError(error) from exc
            path.write_text(data, encoding="utf-8")
        elif isinstance(image, Image.Image):
            _save_raster(image, path)
        elif isinstance(data, bytes):
            with Image.open(BytesIO(data)) as raster:
                if path.suffix.lower() == ".png" and raster.format == "PNG":
                    raster.verify()
                    path.write_bytes(data)
                else:
                    _save_raster(raster, path)
        elif callable(save := getattr(image, "save", None)):
            save(path)
        else:
            raise ValueError("Unsupported image object returned by RDKit.")
