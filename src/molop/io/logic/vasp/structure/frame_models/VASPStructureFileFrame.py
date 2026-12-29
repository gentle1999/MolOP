"""VASP structures retain the cell, coordinate convention and relaxation flags."""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any, ClassVar, Literal

from pydantic import Field

from molop.io.base_models.ChemFileFrame import BaseCoordsFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_types import WriterPlan
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.logic.qm.periodic import PeriodicGeometryFields
from molop.io.logic.qm.periodic_writer import CellInput
from molop.io.logic.vasp.structure._diagnostics import POSCAR_PROFILE, XDATCAR_PROFILE
from molop.io.logic.vasp.structure._requirements import POSCAR_MODES, XDATCAR_MODES
from molop.io.logic.vasp.structure.renderer import StructureDocument, prepare_document


class VASPStructureFields(PeriodicGeometryFields):
    coordinate_mode: Literal["direct", "cartesian"] | None = Field(
        default=None,
        description="Original coordinate convention, unset for new structures (written as direct)",
    )
    selective_dynamics: list[tuple[bool, bool, bool]] | None = Field(
        default=None, description="Allowed displacements along the three direct lattice vectors"
    )
    configuration_index: int | None = Field(
        default=None, ge=0, description="Configuration number printed in XDATCAR"
    )


class VASPStructureFileFrameMemory(
    MemoryStorageMixin, VASPStructureFields, BaseCoordsFrame["VASPStructureFileFrameMemory"]
): ...


class VASPStructureFileFrameDisk(
    DiskStorageMixin, VASPStructureFields, BaseCoordsFrame["VASPStructureFileFrameDisk"]
): ...


class _StructureRecordMixin:
    _trajectory: ClassVar[bool]
    _document_name: ClassVar[str]

    @classmethod
    def _prepare_document(
        cls,
        sources: Iterable[tuple[int, Any]],
        *,
        cell: CellInput | None = None,
        coordinate_mode: Literal["direct", "cartesian"] | None = None,
        title: str | None = None,
        **options: Any,
    ) -> StructureDocument:
        flags = options.pop("include_selective_dynamics", None) if cls._trajectory else None
        if options:
            raise TypeError(
                f"Unsupported {cls._document_name} writer option: {next(iter(options))}"
            )
        return prepare_document(
            sources,
            trajectory=cls._trajectory,
            cell=cell,
            coordinate_mode=coordinate_mode,
            title=title,
            include_selective_dynamics=flags,
        )

    @classmethod
    def _plan_export(
        cls, source: object, *, file_path: str | None = None, **options: Any
    ) -> WriterPlan[str]:
        return WriterPlan(cls._prepare_document([(0, source)], **options).render)


class POSCARFileFrameMixin(_StructureRecordMixin):
    _document_name = "POSCAR"
    _trajectory = False
    export_profile: ClassVar[ExportProfile] = POSCAR_PROFILE
    output_basenames: ClassVar[frozenset[str]] = frozenset({"poscar", "contcar"})
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = POSCAR_MODES

    def _render(
        self,
        *,
        cell: CellInput | None = None,
        coordinate_mode: Literal["direct", "cartesian"] | None = None,
        title: str | None = None,
        **kwargs: Any,
    ) -> str:
        """Write one POSCAR geometry per document, preserving selective dynamics.

        Parameters
        ----------
        cell : CellInput, optional
            Supply lattice vectors in angstrom or a PeriodicCell. Cartesian positions stay fixed.
        coordinate_mode : str, optional
            Write direct or cartesian positions. Defaults to the source mode or direct.
        title : str, optional
            Replace the first line of the file with a single-line title.
        """
        return self._plan_export(
            self,
            cell=cell,
            coordinate_mode=coordinate_mode,
            title=title,
            **kwargs,
        ).render()


class POSCARFileFrameMemory(POSCARFileFrameMixin, VASPStructureFileFrameMemory): ...


class POSCARFileFrameDisk(POSCARFileFrameMixin, VASPStructureFileFrameDisk): ...


class XDATCARFileFrameMixin(_StructureRecordMixin):
    _document_name = "XDATCAR"
    _trajectory = True
    export_profile: ClassVar[ExportProfile] = XDATCAR_PROFILE
    output_basenames: ClassVar[frozenset[str]] = frozenset({"xdatcar"})
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = XDATCAR_MODES

    def _render(
        self,
        *,
        cell: CellInput | None = None,
        coordinate_mode: Literal["direct", "cartesian"] | None = None,
        title: str | None = None,
        include_selective_dynamics: bool | None = None,
        **kwargs: Any,
    ) -> str:
        """Write selected XDATCAR configurations, retaining changes in the lattice.

        Parameters
        ----------
        cell : CellInput, optional
            Override the cell for every selected frame, keeping Cartesian positions fixed.
        coordinate_mode : str, optional
            Write direct or cartesian positions. Defaults to direct for new trajectories.
        title : str, optional
            Use this single-line title for each segment.
        include_selective_dynamics : bool, optional
            Include available T/F flags as an extension. By default only preserve existing
            XDATCAR flags. Set to false for readers that expect three numbers per row.
        """
        return self._plan_export(
            self,
            cell=cell,
            coordinate_mode=coordinate_mode,
            title=title,
            include_selective_dynamics=include_selective_dynamics,
            **kwargs,
        ).render()


class XDATCARFileFrameMemory(XDATCARFileFrameMixin, VASPStructureFileFrameMemory): ...


class XDATCARFileFrameDisk(XDATCARFileFrameMixin, VASPStructureFileFrameDisk): ...
