"""A VASP sampling mesh, weighted reciprocal points or a KPOINTS document."""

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
from molop.io.logic.vasp.input._diagnostics import KPOINTS_PROFILE
from molop.io.logic.vasp.input._requirements import KPOINTS_MODES
from molop.io.logic.vasp.input.kpoints import KpointsInput, prepare_kpoints


def resolve_kpoints(
    source: object, kpoints: KpointsInput | None = None, *, title: str | None = None
) -> str:
    return KPOINTSFields._prepare_kpoints(source, kpoints, title=title).render()


class KPOINTSFields:
    # Preserve raw values so that stored settings and keyword overrides use
    # the same validation, including NumPy arrays and boolean values.
    kpoints: SkipValidation[KpointsInput] | None = None

    @staticmethod
    def _prepare_kpoints(
        source: object, kpoints: KpointsInput | None = None, *, title: str | None = None
    ) -> WriterPlan[str]:
        """Use the explicitly supplied mesh, points or text before consulting the frame."""

        if kpoints is None:
            kpoints = getattr(source, "kpoints", None)
        if kpoints is None:
            raise MissingExportData(
                "KPOINTS requires a sampling specification",
                "kpoints",
                hint="Provide kpoints= as a mesh, a weighted point list or KPOINTS text.",
            )
        return prepare_kpoints(kpoints, title=title)


class KPOINTSFileFrameMixin(SingleRecordFrameMixin, KPOINTSFields):
    single_record_name: ClassVar[str] = "KPOINTS frame"
    export_profile: ClassVar[ExportProfile] = KPOINTS_PROFILE
    output_basenames: ClassVar[frozenset[str]] = frozenset({"kpoints"})
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = KPOINTS_MODES

    @classmethod
    def _prepare_record(
        cls, *, kpoints: KpointsInput | None = None, title: str | None = None, **kwargs: Any
    ) -> Callable[[object], WriterPlan[str]]:
        if kwargs:
            raise TypeError(f"Unsupported KPOINTS writer option: {next(iter(kwargs))}")
        return lambda source: cls._prepare_kpoints(source, kpoints, title=title)

    def _render(
        self,
        *,
        kpoints: KpointsInput | None = None,
        title: str | None = None,
        **kwargs: Any,
    ) -> str:
        """Write only the KPOINTS sampling specification for each selected frame.

        Parameters
        ----------
        kpoints : KpointsInput, optional
            KPOINTS text, three mesh divisions or a mapping describing the mesh or weighted list.
        title : str, optional
            Replace the first line of the KPOINTS document.
        """
        return self._plan_export(
            self,
            kpoints=kpoints,
            title=title,
            **kwargs,
        ).render()


class KPOINTSFileFrameMemory(
    MemoryStorageMixin, KPOINTSFileFrameMixin, BaseChemFileFrame["KPOINTSFileFrameMemory"]
): ...


class KPOINTSFileFrameDisk(
    DiskStorageMixin, KPOINTSFileFrameMixin, BaseChemFileFrame["KPOINTSFileFrameDisk"]
): ...
