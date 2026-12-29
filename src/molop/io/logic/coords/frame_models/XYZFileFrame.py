"""XYZ frame models and comment selection for coordinate export."""

from collections.abc import Sequence
from dataclasses import dataclass
from functools import partial
from typing import Any, ClassVar, cast

from molop.io.base_models.ChemFileFrame import BaseCoordsFrame
from molop.io.base_models.data_classes.periodic_cell import PeriodicCell, _validate_pbc
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan, boolean_option
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs._shared.frame_data import (
    borrowed_cartesian_positions,
    frame_atom_sequence,
    frame_fields,
)
from molop.io.codecs.writer_requirements import STATE, WriterMode
from molop.io.logic.coords._diagnostics import XYZ_PROFILE
from molop.io.logic.coords._requirements import XYZ_MODES
from molop.io.logic.coords._xyz_comment import stored_xyz_comment, xyz_boundaries, xyz_cell_and_axes
from molop.io.logic.coords.frame_models._comments import CoordinateCommentMixin
from molop.io.logic.coords.frame_models._coords_renderers import (
    prepare_xyz_comment,
    render_xyz_frame,
)
from molop.io.logic.coords.frame_models._xyz import render_molecule_xyz
from molop.io.logic.qm.periodic import PeriodicGeometryFields
from molop.structure.utils import pt
from molop.utils.functions import integer_index
from molop.utils.types import PintArrayNx3


@dataclass(frozen=True, slots=True)
class XYZGeometry:
    """The comment needs scalar metadata. Only rendering needs the element symbols."""

    atoms: Sequence[int]
    coords: PintArrayNx3
    charge: int
    multiplicity: int
    cell: Any = None
    pbc: tuple[bool, bool, bool] | None = None

    @property
    def atom_symbols(self) -> list[str]:
        return [pt.GetElementSymbol(number) for number in self.atoms]


def _xyz_plan(
    target: XYZGeometry | BaseCoordsFrame,
    *,
    comment: str | None,
    blank_comment: bool,
    stored: str,
    known_state: bool,
) -> WriterPlan[str]:
    if boolean_option(blank_comment, "blank_comment"):
        if comment is not None:
            raise ValueError("Choose either comment or blank_comment=True")
        return WriterPlan(lambda: render_molecule_xyz(target.atom_symbols, target.coords))
    line = prepare_xyz_comment(
        target,
        comment=comment,
        stored_comment=stored,
        known_state=known_state,
        checked_coords=isinstance(target, XYZGeometry),
    )
    return WriterPlan(partial(render_xyz_frame, target, prepared_comment=line))


class XYZFileFrameMixin(CoordinateCommentMixin):
    export_profile: ClassVar[ExportProfile] = XYZ_PROFILE
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = XYZ_MODES
    _comment_format = "xyz"

    @staticmethod
    def _writer_fields_with_options(source: Any, options: dict[str, Any]) -> dict[str, Any]:
        """Only extended XYZ comments need the live lattice and boundary flags."""
        if options.get("comment") or options.get("blank_comment"):
            return {}
        comment = stored_xyz_comment(source)
        if not comment:
            return {}
        if not (bounds := xyz_boundaries(comment)):
            return {"comment": comment}
        # A frame-like object may only carry its lattice in the comment.
        # An explicit None on a parsed frame instead records a removed cell.
        cell, pbc = xyz_cell_and_axes(source, bounds)
        return {"comment": comment, "cell": cell, "pbc": pbc}

    @classmethod
    def adapt_writer_payload(cls, data: dict[str, Any]) -> dict[str, Any]:
        missing = cls.writer_requirements[0].missing_fields(data)
        if missing:
            raise MissingExportData(
                "XYZ output requires elements and Cartesian coordinates for each atom",
                *missing,
                hint="Supply a conformer with the same atoms in the same order.",
            )
        return data

    @classmethod
    def _plan_export(
        cls, source: object, *, file_path: str | None = None, **options: Any
    ) -> WriterPlan[str]:
        """Prepare directly from borrowed geometry, without constructing a periodic frame."""
        atoms = frame_atom_sequence(source)
        coords = getattr(source, "coords", None)
        state = frame_fields(source, STATE.attributes)
        metadata = cls._writer_fields_with_options(source, options)
        cls.adapt_writer_payload(
            {
                **state,
                **metadata,
                "atoms": atoms or None,
                "coords": coords if coords is not None and len(coords) else None,
            }
        )
        positions = borrowed_cartesian_positions(coords)
        if len(positions) != len(atoms):
            raise ValueError("Coordinates must contain one finite vector per atom")
        cell = metadata.get("cell")
        pbc = _validate_pbc(metadata.get("pbc"))
        geometry = XYZGeometry(
            atoms,
            positions,
            integer_index(state.get("charge", 0), message="charge must be an integer"),
            integer_index(state.get("multiplicity", 1), message="multiplicity must be an integer"),
            PeriodicCell(vectors=cell, pbc=pbc).vectors if cell is not None else None,
            pbc,
        )
        if geometry.multiplicity < 1:
            raise ValueError("multiplicity must be positive")
        return _xyz_plan(
            geometry,
            comment=options.get("comment"),
            blank_comment=options.get("blank_comment", False),
            stored=metadata.get("comment", ""),
            known_state=len(state) == len(STATE.attributes),
        )

    def _prepare_export(
        self, comment: str | None = None, blank_comment: bool = False, **kwargs: Any
    ) -> WriterPlan[str]:
        target = cast(BaseCoordsFrame, self)
        return _xyz_plan(
            target,
            comment=comment,
            blank_comment=blank_comment,
            stored=self.comment or target.comments.first_text(kind="comment"),
            known_state={"charge", "multiplicity"} <= target.model_fields_set,
        )

    def _render(self, comment: str | None = None, blank_comment: bool = False, **kwargs) -> str:
        """Render the XYZ file frame as a string.

        Args:
            comment (str | None): The comment to use. Defaults to None.
            blank_comment (bool): Use the blank comment and fixed precision of to_XYZ().

        Returns:
            str: The rendered XYZ file frame.
        """
        return self._prepare_export(comment, blank_comment, **kwargs).render()


class XYZFileFrameMemory(
    MemoryStorageMixin, XYZFileFrameMixin, BaseCoordsFrame["XYZFileFrameMemory"]
): ...


class XYZFileFrameDisk(
    DiskStorageMixin, XYZFileFrameMixin, BaseCoordsFrame["XYZFileFrameDisk"]
): ...


class ExtendedXYZFileFrameMemory(PeriodicGeometryFields, XYZFileFrameMemory):
    """XYZ with explicit lattice or periodic boundary declarations."""


class ExtendedXYZFileFrameDisk(PeriodicGeometryFields, XYZFileFrameDisk):
    """Disk-backed XYZ with explicit lattice or periodic boundary declarations."""
