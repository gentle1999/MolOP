"""Animated molecular rendering backed by :mod:`rdkit_dof`."""

from __future__ import annotations

import os
import struct
from collections.abc import Callable, Sequence
from contextlib import nullcontext
from pathlib import Path
from typing import Any, Literal, Protocol, TypeVar, cast

import numpy as np
from rdkit import Chem

from molop.io._output_paths import check_model_output_paths, check_output_paths, staged_output
from molop.io.base_models.data_classes.vibrations import Vibration, Vibrations
from molop.utils.functions import integer_index


AnimationFormat = Literal["gif", "svg"]
FrameValueT = TypeVar("FrameValueT")
_GIF_MAX_DELAY_MS = 65535 * 10


class _HasRDKitMol(Protocol):
    @property
    def rdmol(self) -> Chem.Mol | None: ...


def vibration_animation_legends(
    candidates: Sequence[Any],
    *,
    vibration_id: int | None,
    vibration: Vibration | None,
    vibrations: Vibrations | None,
) -> list[str]:
    """Build default legends for a normal-mode animation."""

    selected_vibration = vibration
    selected_id = vibration_id
    if selected_vibration is None:
        selected_id = 0 if selected_id is None else selected_id
        if vibrations is None:
            raise ValueError(
                "Building default legends requires a vibration or vibration collection"
            )
        selected_vibration = vibrations[selected_id]

    mode_label = "Mode" if selected_id is None else f"Mode {selected_id}"
    frequency_label = "frequency unavailable"
    if selected_vibration.frequency is not None:
        try:
            frequency = float(selected_vibration.frequency.m_as("cm^-1"))
            frequency_label = f"frequency = {frequency:.2f} cm^-1"
        except (AttributeError, TypeError, ValueError):
            pass
    return [
        f"{mode_label} | {frequency_label} | geometry {index}/{len(candidates)}"
        for index in range(1, len(candidates) + 1)
    ]


def _select_rendered_frame_values(
    values: Sequence[FrameValueT],
    rendered_indices: Sequence[int],
    original_count: int,
    parameter_name: str,
) -> list[FrameValueT]:
    if isinstance(values, (str, bytes, bytearray)):
        raise TypeError(f"{parameter_name} must contain one value per molecule")
    if len(values) != original_count:
        raise ValueError(f"{parameter_name} must have the same length as molecules")
    return [values[index] for index in rendered_indices]


def _duration_ms(value: object, *, gif: bool) -> int:
    duration = integer_index(value, message="duration must be a positive integer in milliseconds")
    if duration < 1:
        raise ValueError("duration must be a positive integer in milliseconds")
    if gif:
        # GIF stores an unsigned 16-bit centisecond count. Pillow truncates
        # fractions and omits the delay entirely if the result is zero.
        if duration > _GIF_MAX_DELAY_MS:
            raise ValueError(f"GIF frame duration cannot exceed {_GIF_MAX_DELAY_MS} ms")
        return max(10, duration // 10 * 10)
    return duration


def render_molecule_animation(
    molecules: Sequence[_HasRDKitMol],
    *,
    image_format: AnimationFormat = "gif",
    file_path: os.PathLike[str] | str | None = None,
    duration: int | Sequence[int] = 200,
    loop: int = 0,
    legends: Sequence[str | None] | None = None,
    **kwargs: Any,
) -> Any:
    """Render a sequence of MolOP molecules as an animated GIF or SVG.

    Every renderable molecule becomes one animation frame. Molecules without a
    usable RDKit graph are skipped; rendering fails only when none are usable.
    """

    normalized_format = image_format.lower()
    if normalized_format not in {"gif", "svg"}:
        raise ValueError("image_format must be 'gif' or 'svg'")
    loop = integer_index(loop, message="loop must be a non-negative integer")
    if loop < 0 or (normalized_format == "gif" and loop > 65535):
        raise ValueError("loop must be non-negative and fit a 16-bit integer for GIF")
    output = Path(file_path) if file_path is not None else None
    if (
        output is not None
        and output.suffix.lower() in {".gif", ".svg"}
        and output.suffix.lower() != f".{normalized_format}"
    ):
        raise ValueError("image_format must match the animation file extension")
    if output is not None:
        check_output_paths(
            (getattr(frame, "file_path", "") for frame in molecules),
            [os.fspath(output)],
        )
    if not molecules:
        raise ValueError("molecules must contain at least one molecule")
    if legends is not None and len(legends) != len(molecules):
        raise ValueError("legends must have the same length as molecules")

    rdmols: list[Chem.Mol] = []
    rendered_indices: list[int] = []
    for index, molecule in enumerate(molecules):
        rdmol = molecule.rdmol
        if (
            rdmol is None
            or getattr(molecule, "topology_reconstruction_status", None) == "suspicious_fallback"
        ):
            continue
        rdmols.append(rdmol)
        rendered_indices.append(index)
    if not rdmols:
        raise ValueError("No animation frames have a usable RDKit molecule")

    rendered_legends = (
        _select_rendered_frame_values(legends, rendered_indices, len(molecules), "legends")
        if legends is not None
        else None
    )
    rendered_duration: int | Sequence[int]
    gif = normalized_format == "gif"
    if isinstance(duration, (Sequence, np.ndarray)):
        times = _select_rendered_frame_values(
            duration, rendered_indices, len(molecules), "duration"
        )
        rendered_duration = [_duration_ms(value, gif=gif) for value in times]
    else:
        rendered_duration = _duration_ms(duration, gif=gif)

    rendered_kwargs = dict(kwargs)
    for parameter_name in ("highlightAtomLists", "highlightBondLists"):
        values = rendered_kwargs.get(parameter_name)
        if values is not None:
            rendered_kwargs[parameter_name] = _select_rendered_frame_values(
                cast(Sequence[Any], values),
                rendered_indices,
                len(molecules),
                parameter_name,
            )

    if gif:
        from rdkit_dof import MolsToDofGif as render
    else:
        from rdkit_dof import MolsToDofSvgAnimation as render

    with staged_output(output) if output is not None else nullcontext() as destination:
        try:
            return render(
                rdmols,
                legends=rendered_legends,
                duration=rendered_duration,
                loop=loop,
                filename=os.fspath(destination) if destination is not None else None,
                **rendered_kwargs,
            )
        except (struct.error, OverflowError) as exc:
            # Pillow combines the delays of consecutive pixel-identical frames.
            # Its GIF writer uses either struct.pack or int.to_bytes.
            total = (
                rendered_duration * len(rdmols)
                if isinstance(rendered_duration, int)
                else sum(rendered_duration)
            )
            if gif and total > _GIF_MAX_DELAY_MS:
                raise ValueError(
                    f"GIF duration after merging identical frames cannot exceed {_GIF_MAX_DELAY_MS} ms"
                ) from exc
            raise


def render_vibration_animation(
    vibration_runner: Callable[..., Sequence[Any]],
    *,
    vibration_id: int | None = None,
    vibration: Vibration | None = None,
    vibrations: Vibrations | None = None,
    ratio: float = 1.75,
    steps: int = 7,
    image_format: AnimationFormat = "gif",
    file_path: os.PathLike[str] | str | None = None,
    duration: int | Sequence[int] = 200,
    loop: int = 0,
    legends: Sequence[str | None] | None = None,
    prewarm: Callable[..., Any] | None = None,
    legend_builder: Callable[..., Sequence[str | None]] | None = None,
    renderer: Callable[..., Any] = render_molecule_animation,
    **kwargs: Any,
) -> Any:
    """Generate and render a normal-mode animation through explicit services."""

    if file_path is not None:
        # A bound runner returns new geometries without the original path.
        check_model_output_paths(getattr(vibration_runner, "__self__", None), [file_path])
    candidates = vibration_runner(
        vibration_id=vibration_id,
        vibration=vibration,
        ratio=ratio,
        steps=steps,
    )
    if prewarm is not None:
        prewarm(candidates, retain_results=False)

    candidate_legends = legends
    if candidate_legends is None:
        if legend_builder is None:
            candidate_legends = vibration_animation_legends(
                candidates,
                vibration_id=vibration_id,
                vibration=vibration,
                vibrations=vibrations,
            )
        else:
            candidate_legends = legend_builder(
                candidates,
                vibration_id=vibration_id,
                vibration=vibration,
            )
    return renderer(
        candidates,
        image_format=image_format,
        file_path=file_path,
        duration=duration,
        loop=loop,
        legends=candidate_legends,
        **kwargs,
    )
