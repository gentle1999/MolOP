"""Shared physical validation and format-specific wavefunction frame containers."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from functools import partial
from typing import Any, ClassVar, cast

from numpy.typing import ArrayLike
from pint.facets.plain import PlainQuantity
from pydantic import model_validator
from typing_extensions import Self

from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.DataClasses import ScalarGrid
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan, boolean_option
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs._shared.writer_helpers import SingleRecordFrameMixin
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.export_report import record_writer_mode
from molop.io.logic.wavefunction import _cube_renderer, _molden_renderer, _wfn_renderer
from molop.io.logic.wavefunction._diagnostics import CUBE_PROFILE, MOLDEN_PROFILE, WFN_PROFILE
from molop.io.logic.wavefunction._requirements import (
    CUBE_GRID,
    CUBE_MODES,
    DEFAULT_MAX_VALUES,
    FIELD_REQUIREMENTS,
    MOLDEN_MODES,
    WFN_MODES,
    needs_field,
)
from molop.io.logic.wavefunction.sampling import GaussianField, prepare_sampling


class WavefunctionFileFrameMixin:
    @model_validator(mode="after")
    def physical_check(self) -> Self:
        # Molden also allows selected modes or all 3N unprojected modes.
        frame = cast(Any, self)
        if frame.vibrations and len(frame.vibrations) > 3 * len(frame.atoms):
            raise ValueError("More vibrational modes than Cartesian coordinates")
        return self


class WavefunctionFileFrameMemory(
    MemoryStorageMixin, WavefunctionFileFrameMixin, BaseCalcFrame["WavefunctionFileFrameMemory"]
): ...


class WavefunctionFileFrameDisk(
    DiskStorageMixin, WavefunctionFileFrameMixin, BaseCalcFrame["WavefunctionFileFrameDisk"]
): ...


WavefunctionFileFrameMemory.model_rebuild()
WavefunctionFileFrameDisk.model_rebuild()


_ORBITAL_OPTION_HELP = {
    "occupied_only": "Write only orbitals with positive occupation, including fractional values."
}


class WFNFileFrameMixin(SingleRecordFrameMixin):
    single_record_name: ClassVar[str] = "wavefunction"
    export_profile: ClassVar[ExportProfile] = WFN_PROFILE
    option_help: ClassVar[dict[str, str]] = _ORBITAL_OPTION_HELP
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = WFN_MODES

    @classmethod
    def _prepare_record(
        cls, *, occupied_only: bool = False, **options: Any
    ) -> Callable[[object], WriterPlan[str]]:
        occupied_only = boolean_option(occupied_only, "occupied_only")
        return partial(_wfn_renderer.prepare_wfn, occupied_only=occupied_only)

    def _render(
        self,
        *,
        occupied_only: bool = False,
        **kwargs: Any,
    ) -> str:
        """Write the Gaussian basis and orbitals. Set occupied_only to omit virtual orbitals."""
        return self._plan_export(
            self,
            occupied_only=occupied_only,
            **kwargs,
        ).render()


class WFNFileFrameMemory(WFNFileFrameMixin, WavefunctionFileFrameMemory): ...


class WFNFileFrameDisk(WFNFileFrameMixin, WavefunctionFileFrameDisk): ...


class MoldenFileFrameMixin(SingleRecordFrameMixin):
    single_record_name: ClassVar[str] = "Molden record"
    export_profile: ClassVar[ExportProfile] = MOLDEN_PROFILE
    option_help: ClassVar[dict[str, str]] = _ORBITAL_OPTION_HELP
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = MOLDEN_MODES

    @classmethod
    def _prepare_record(
        cls, *, occupied_only: bool = False, structure_only: bool = False, **options: Any
    ) -> Callable[[object], WriterPlan[str]]:
        structure_only = boolean_option(structure_only, "structure_only")
        occupied_only = boolean_option(occupied_only, "occupied_only")
        if structure_only and occupied_only:
            raise ValueError("Molden structure_only and occupied_only cannot both be true")
        return partial(
            _molden_renderer.prepare_molden,
            structure_only=structure_only,
            occupied_only=occupied_only,
        )

    def _render(
        self,
        *,
        occupied_only: bool = False,
        structure_only: bool = False,
        **kwargs: Any,
    ) -> str:
        """Write Gaussian orbitals, or complete normal modes when no wavefunction is present.

        Parameters
        ----------
        structure_only : bool
            Write only coordinates, using Molden XYZ for multiple geometries.
        occupied_only : bool
            Require orbitals and write only those with positive occupation.
        """
        return self._plan_export(
            self,
            occupied_only=occupied_only,
            structure_only=structure_only,
            **kwargs,
        ).render()


class MoldenFileFrameMemory(MoldenFileFrameMixin, WavefunctionFileFrameMemory): ...


class MoldenFileFrameDisk(MoldenFileFrameMixin, WavefunctionFileFrameDisk): ...


_CUBE_ARGUMENTS = frozenset(arg for mode in CUBE_MODES for arg in mode.allowed_args)


class CubeFileFrameMixin(SingleRecordFrameMixin):
    single_record_name: ClassVar[str] = "grid"
    export_profile: ClassVar[ExportProfile] = CUBE_PROFILE
    # ArrayLike and the grid model have more Python representations than JSON.
    option_kinds: ClassVar[dict[str, tuple[str, ...]]] = {
        "origin": ("array",),
        "axes": ("array",),
        "grid": ("object",),
    }
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = CUBE_MODES

    @classmethod
    def _prepare_record(
        cls, *, grid: ScalarGrid | None = None, field: GaussianField | None = None, **sampling: Any
    ) -> Callable[[object], WriterPlan[str]]:
        if unexpected := sampling.keys() - _CUBE_ARGUMENTS:
            raise TypeError(f"Unknown Cube options: {', '.join(sorted(unexpected))}")
        if field is None:
            if needs_field(sampling):
                raise MissingExportData(
                    "Specify field when requesting wavefunction sampling", "field"
                )
            record_writer_mode(CUBE_GRID)
            return partial(_cube_renderer.prepare_cube, grid=grid)
        if grid is not None:
            raise ValueError("Choose either an existing grid or a wavefunction field")
        if field not in FIELD_REQUIREMENTS:
            raise ValueError(f"Unsupported Gaussian field {field!r}")
        record_writer_mode(FIELD_REQUIREMENTS[field])

        def prepare(source: object) -> WriterPlan[str]:
            sampled = prepare_sampling(source, field=field, **sampling)
            return _cube_renderer.prepare_sampled_cube(sampled)

        return prepare

    def _render(
        self,
        *,
        grid: ScalarGrid | None = None,
        field: GaussianField | None = None,
        orbitals: int | Sequence[int] | None = None,
        origin: ArrayLike | PlainQuantity | None = None,
        axes: ArrayLike | PlainQuantity | None = None,
        shape: Sequence[int] | None = None,
        spacing: float | PlainQuantity | None = None,
        padding: float | PlainQuantity | None = None,
        max_values: int | None = DEFAULT_MAX_VALUES,
        **kwargs: Any,
    ) -> str:
        """Write a stored Cube grid or sample a molecular Gaussian field on request.

        Parameters
        ----------
        grid : ScalarGrid, optional
            Sampled field to write. The CLI accepts a JSON object for small grids.
        field : str, optional
            Compute electron_density, spin_density or orbital from the wavefunction.
        orbitals : int or sequence of int, optional
            Zero-based MO rows for an orbital field, in output order.
        origin : array, optional
            First grid point in bohr. Supply with axes and shape.
        axes : array, optional
            Three step vectors in bohr, one per row.
        shape : sequence of int, optional
            Three positive sample counts. The CLI accepts JSON arrays.
        spacing : float, optional
            Step in bohr for an automatic Cartesian grid. Defaults to 0.25.
        padding : float, optional
            Margin in bohr around the centers. Defaults to 5.
        max_values : int, optional
            Limit on computed scalar values across all channels. None disables it.
        """
        return self._plan_export(
            self,
            grid=grid,
            field=field,
            orbitals=orbitals,
            origin=origin,
            axes=axes,
            shape=shape,
            spacing=spacing,
            padding=padding,
            max_values=max_values,
            **kwargs,
        ).render()


class CubeFileFrameMemory(CubeFileFrameMixin, WavefunctionFileFrameMemory): ...


class CubeFileFrameDisk(CubeFileFrameMixin, WavefunctionFileFrameDisk): ...


__all__ = [
    "CubeFileFrameDisk",
    "CubeFileFrameMemory",
    "MoldenFileFrameDisk",
    "MoldenFileFrameMemory",
    "WavefunctionFileFrameDisk",
    "WavefunctionFileFrameMemory",
    "WFNFileFrameDisk",
    "WFNFileFrameMemory",
]
