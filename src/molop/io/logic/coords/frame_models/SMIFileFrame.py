"""SMILES frame models and graph export options."""

from typing import Any, ClassVar, cast

from molop.io.base_models.ChemFileFrame import BaseCoordsFrame, _HasCoords
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_types import WriterPlan, boolean_option
from molop.io.codecs._export.prepared import immediately_rendering
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs._shared.graph_input import _missing_graph, prepare_graph
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.logic.coords._diagnostics import SMI_PROFILE, check_smi_input
from molop.io.logic.coords._requirements import SMI_MODES, smi_keep_hydrogens
from molop.io.logic.coords.frame_models import _coords_renderers as renderers


SMILES_MODES = SMI_MODES


class SMIFileFrameMixin:
    export_profile: ClassVar[ExportProfile] = SMI_PROFILE
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = SMI_MODES
    # Legacy clone_frame transfers the graph separately, without a model dump.
    _writer_fields: ClassVar[frozenset[str]] = frozenset()

    @classmethod
    def _plan_export(
        cls, source: object, *, file_path: str | None = None, **options: Any
    ) -> WriterPlan[str]:
        keep = smi_keep_hydrogens(options)
        graph = prepare_graph(source, modes=cls.writer_requirements)
        immediate = immediately_rendering()
        if (frame := graph.available) is not None:
            check_smi_input(frame)

        def render() -> str:
            result = renderers.render_smi_frame(graph.materialize(), keep_hydrogens=keep)
            if not result and not immediate:
                raise _missing_graph()
            return result

        return renderers.graph_plan(graph, render)

    def _render(self, keep_hydrogens: bool = True, **kwargs) -> str:
        """Render the graph as SMILES.

        Args:
            keep_hydrogens (bool): Keep explicit hydrogen atoms by default. Set False for compact SMILES.
        """
        typed_self = cast(_HasCoords, self)
        return renderers.render_smi_frame(
            typed_self, keep_hydrogens=boolean_option(keep_hydrogens, "keep_hydrogens")
        )


class SMIFileFrameMemory(
    MemoryStorageMixin, SMIFileFrameMixin, BaseCoordsFrame["SMIFileFrameMemory"]
): ...


class SMIFileFrameDisk(
    DiskStorageMixin, SMIFileFrameMixin, BaseCoordsFrame["SMIFileFrameDisk"]
): ...
