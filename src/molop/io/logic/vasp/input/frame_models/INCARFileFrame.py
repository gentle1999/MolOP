"""VASP electronic and run controls, independent of any structure."""

from __future__ import annotations

from collections.abc import Callable
from typing import Any, ClassVar

from pydantic import SkipValidation

from molop.io.base_models.ChemFileFrame import BaseChemFileFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs._shared.writer_helpers import SingleRecordFrameMixin
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.logic.vasp.input._diagnostics import INCAR_PROFILE
from molop.io.logic.vasp.input._requirements import INCAR_MODES
from molop.io.logic.vasp.input.incar import IncarInput, IncarPlan, prepare_incar


def resolve_incar(source: object, incar: IncarInput | None = None) -> str:
    return INCARFields._prepare_incar(source, incar).render()


class INCARFields:
    # Preserve raw values so that stored settings and keyword overrides use
    # the same validation, including NumPy arrays and boolean values.
    incar: SkipValidation[IncarInput] | None = None

    @staticmethod
    def _prepare_incar(source: object, incar: IncarInput | None = None) -> IncarPlan:
        """Use explicitly supplied controls or the frame's native INCAR data."""

        if incar is None:
            incar = getattr(source, "incar", None)
        if incar is None:
            raise MissingExportData(
                "INCAR requires control settings",
                "incar",
                hint="Provide incar= as a mapping or INCAR text.",
            )
        return prepare_incar(incar)


class INCARFileFrameMixin(SingleRecordFrameMixin, INCARFields):
    single_record_name: ClassVar[str] = "INCAR frame"
    export_profile: ClassVar[ExportProfile] = INCAR_PROFILE
    output_basenames: ClassVar[frozenset[str]] = frozenset({"incar"})
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = INCAR_MODES

    @classmethod
    def _prepare_record(
        cls, *, incar: IncarInput | None = None, **kwargs: Any
    ) -> Callable[[object], WriterPlan[str]]:
        if kwargs:
            raise TypeError(f"Unsupported INCAR writer option: {next(iter(kwargs))}")
        return lambda source: WriterPlan(cls._prepare_incar(source, incar).render)

    def _render(
        self,
        *,
        incar: IncarInput | None = None,
        **kwargs: Any,
    ) -> str:
        """Write only the INCAR controls for each selected frame.

        Parameters
        ----------
        incar : IncarInput, optional
            INCAR text or a mapping of VASP tags to values, replacing the frame's controls.
        """
        return self._plan_export(
            self,
            incar=incar,
            **kwargs,
        ).render()


class INCARFileFrameMemory(
    MemoryStorageMixin, INCARFileFrameMixin, BaseChemFileFrame["INCARFileFrameMemory"]
): ...


class INCARFileFrameDisk(
    DiskStorageMixin, INCARFileFrameMixin, BaseChemFileFrame["INCARFileFrameDisk"]
): ...
