from typing import ClassVar

from molop.io.base_models.ChemFileFrame import BaseCoordsFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs._shared.frame_data import (
    borrowed_cartesian_positions,
    frame_atom_sequence,
)
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.export_report import record_writer_mode

from .._diagnostics import MYFMT_PROFILE
from .._requirements import MYFMT_MODES


class MyFmtFileFrameMixin:
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = MYFMT_MODES
    export_profile: ClassVar[ExportProfile] = MYFMT_PROFILE

    @classmethod
    def _plan_export(cls, source: object, *, file_path: str | None = None) -> WriterPlan[str]:
        mode = cls.writer_requirements[0]
        atoms = frame_atom_sequence(source)
        raw = getattr(source, "coords", None)
        missing = mode.missing_fields({"atoms": atoms or None, "coords": raw})
        if missing:
            raise MissingExportData("Supply atoms and Cartesian positions", *missing)
        coords = borrowed_cartesian_positions(raw)
        if len(atoms) != len(coords):
            raise ValueError("Expected one position per atom")
        record_writer_mode(mode)

        def render() -> str:
            rows = zip(atoms, coords.m_as("angstrom"), strict=True)
            lines = [f"{n} {float(x)} {float(y)} {float(z)}" for n, (x, y, z) in rows]
            return "MYFMT\n" + "\n".join(lines)

        return WriterPlan(render)

    def _render(self, **kwargs) -> str:
        """Write one MYFMT record with Cartesian positions in angstrom."""
        return self._plan_export(self, **kwargs).render()


class MyFmtFileFrameDisk(
    DiskStorageMixin, MyFmtFileFrameMixin, BaseCoordsFrame["MyFmtFileFrameDisk"]
): ...


class MyFmtFileFrameMemory(
    MemoryStorageMixin, MyFmtFileFrameMixin, BaseCoordsFrame["MyFmtFileFrameMemory"]
): ...
