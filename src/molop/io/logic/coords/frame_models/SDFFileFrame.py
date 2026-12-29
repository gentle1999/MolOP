"""SDF frame models and optional electronic properties."""

from typing import Any, ClassVar, Literal, cast

from molop.io.base_models.ChemFileFrame import BaseCoordsFrame, _HasCoords
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.prepared import immediately_rendering
from molop.io.codecs._shared.export_diagnostics import ExportProfile, StoredFields
from molop.io.codecs._shared.graph_input import (
    GRAPH_OPTION_HELP,
    _missing_graph,
    prepare_graph,
    rejected_graph,
)
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.logic.coords._diagnostics import SDF_PROFILE
from molop.io.logic.coords._requirements import SDF_MODES, sdf_options
from molop.io.logic.coords.frame_models import _coords_renderers as renderers
from molop.io.logic.coords.frame_models._sdf import (
    check_stored_sdf_fields,
    embed_qm_properties,
    prepare_qm_properties,
    render_sdf_graph,
)
from molop.utils.types import RdMol


class SDFFileFrameMixin:
    option_help: ClassVar[dict[str, str]] = GRAPH_OPTION_HELP
    export_profile: ClassVar[ExportProfile] = SDF_PROFILE
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = SDF_MODES
    # Legacy clone_frame attaches both the graph and requested annotations separately.
    _writer_fields: ClassVar[frozenset[str]] = frozenset()

    @staticmethod
    def _prepare_writer_graph(source: object, graph: RdMol, options: dict[str, Any]) -> RdMol:
        """Read only the requested properties from the original, atom-aligned frame."""
        _, flags = sdf_options(options)
        if not any(flags.values()):
            return graph
        return embed_qm_properties(source, graph, **flags)

    @classmethod
    def _plan_export(
        cls, source: object, *, file_path: str | None = None, **options: Any
    ) -> WriterPlan[str]:
        engine, flags = sdf_options(options)
        graph = prepare_graph(source, modes=cls.writer_requirements)
        immediate = immediately_rendering()
        checked = check_stored_sdf_fields(graph.available)
        annotate = (
            prepare_qm_properties(source, **flags)
            if any(flags.values()) and not rejected_graph(StoredFields(source))
            else None
        )

        def render() -> str:
            frame = graph.materialize()
            if annotate is not None:
                rd = frame.rdmol
                if rd is None or frame.topology_reconstruction_status in {
                    "failed",
                    "suspicious_fallback",
                }:
                    if immediate:
                        return ""
                    raise _missing_graph()
                return render_sdf_graph(frame, annotate(frame, rd))
            result = renderers.render_sdf_frame(frame, engine=engine, checked_fields=checked)
            if not result and not immediate:
                raise _missing_graph()
            return result

        return renderers.graph_plan(graph, render)

    def _render(
        self,
        engine: Literal["rdkit", "openbabel"] = "rdkit",
        embed_populations: bool = False,
        embed_bond_orders: bool = False,
        embed_nmr: bool = False,
        **kwargs,
    ) -> str:
        """
        Render the SDFFileFrame as a string.

        Args:
            engine (Literal["rdkit", "openbabel"], optional): The engine to use for rendering. Defaults to "rdkit".
            embed_populations (bool): Include available atomic populations with RDKit.
            embed_bond_orders (bool): Annotate existing bonds with available bond orders.
            embed_nmr (bool): Include available atomic shielding properties in ppm.

        Returns:
            str: The rendered SDFFileFrame.
        """
        if engine != "rdkit" and (embed_populations or embed_bond_orders or embed_nmr):
            raise ValueError("Embedding QM properties requires engine='rdkit'")
        typed_self = cast(_HasCoords, self)
        return renderers.render_sdf_frame(typed_self, engine=engine)


class SDFFileFrameMemory(
    MemoryStorageMixin, SDFFileFrameMixin, BaseCoordsFrame["SDFFileFrameMemory"]
): ...


class SDFFileFrameDisk(
    DiskStorageMixin, SDFFileFrameMixin, BaseCoordsFrame["SDFFileFrameDisk"]
): ...
