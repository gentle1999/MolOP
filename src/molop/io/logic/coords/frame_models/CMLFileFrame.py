"""A CML record can use a molecular graph or a complete geometry for inference."""

from __future__ import annotations

from types import SimpleNamespace
from typing import Any, ClassVar, Literal

from molop.io.base_models.ChemFileFrame import BaseCoordsFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.base_models.Molecule import Molecule
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.prepared import immediately_rendering
from molop.io.codecs._shared.export_diagnostics import ExportProfile, StoredFields
from molop.io.codecs._shared.graph_input import (
    GRAPH_OPTION_HELP,
    graph_provider,
    lazy_graph_field,
    prepare_graph,
    rejected_graph,
)
from molop.io.codecs._shared.writer_helpers import write_prepared
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.export_report import record_writer_mode
from molop.io.logic.coords._diagnostics import (
    CML_PROFILE,
    CMLLosses,
    missing_cml_graph,
    warn_cml_losses,
)
from molop.io.logic.coords._requirements import CML_MODES, cml_embeds_qm, graph_engine
from molop.io.logic.coords.frame_models import _coords_renderers as renderers
from molop.io.logic.coords.frame_models._comments import CoordinateCommentMixin
from molop.io.logic.coords.frame_models._sdf import prepare_qm_properties


class CMLFileFrameMixin(CoordinateCommentMixin):
    # Coordinate-only CML reads historically exposed the same comment field as XYZ.
    _comment_format = "cml"
    option_help: ClassVar[dict[str, str]] = GRAPH_OPTION_HELP
    export_profile: ClassVar[ExportProfile] = CML_PROFILE
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = CML_MODES
    _writer_fields: ClassVar[frozenset[str]] = frozenset()
    _allow_backend_proxies: ClassVar[bool] = False

    @classmethod
    def _plan_record(
        cls, source: object, engine: Literal["rdkit", "openbabel"]
    ) -> tuple[CMLLosses | None, WriterPlan[tuple[str, CMLLosses]]]:
        """Keep providers lazy and retain only a loss summary with the rendered record."""
        stored = StoredFields(source)
        embedded = cml_embeds_qm(stored, engine)
        if not isinstance(source, Molecule) and (
            embedded
            or (engine == "openbabel" and lazy_graph_field(source, "omol"))
            or (
                cls._allow_backend_proxies
                and immediately_rendering()
                and renderers.opaque_cml_graph(stored, engine)
            )
        ):
            # Bypass RDKit for an Open Babel provider so its metadata survives.
            record_writer_mode(cls.writer_requirements[0])
            if rejected_graph(stored):
                raise missing_cml_graph(engine)
            provider = graph_provider(source)

            def render_provider() -> tuple[str, CMLLosses]:
                target = renderers.external_cml_target(provider(), engine, cls.writer_requirements)
                text, graph = renderers.render_cml_frame(target, engine=engine)
                return text, CMLLosses.inspect(graph)

            return None, WriterPlan(render_provider, in_process=True)
        try:
            plan = prepare_graph(
                source, modes=cls.writer_requirements, prefer_openbabel=engine == "openbabel"
            )
        except MissingExportData as exc:
            # The immediate codec historically identifies an untrusted native
            # representation by backend. Keep ordinary missing-input hints intact.
            if (
                not isinstance(source, Molecule)
                and exc.fields == ("graph",)
                and renderers.provided_native_cml_graph(stored, engine)
            ):
                raise missing_cml_graph(engine) from None
            raise
        # Native graph preparation synchronizes edits made via a coordinate
        # alias. It can invalidate a previous failure and restore QM export.
        annotate = None
        if embedded and not rejected_graph(stored):
            annotate = prepare_qm_properties(
                source, embed_populations=True, embed_bond_orders=True, embed_nmr=True
            )

        available = plan.available if plan.available is not None else plan.openbabel
        known = CMLLosses.inspect(available) if available is not None else None

        def render() -> tuple[str, CMLLosses]:
            if engine == "openbabel" and plan.openbabel is not None:
                target: object = SimpleNamespace(omol=plan.materialize_openbabel())
            else:
                frame = plan.materialize()
                target = frame
                if annotate is not None:
                    graph = frame._usable_rdmol()
                    if graph is None or frame.topology_reconstruction_status in {
                        "failed",
                        "suspicious_fallback",
                    }:
                        raise missing_cml_graph(engine)
                    target = SimpleNamespace(rdmol=annotate(frame, graph))
            text, rendered = renderers.render_cml_frame(target, engine=engine)
            return text, known or CMLLosses.inspect(rendered)

        return known, renderers.graph_plan(plan, render)

    @classmethod
    def _plan_export(
        cls, source: object, *, file_path: str | None = None, **options: Any
    ) -> WriterPlan[str]:
        engine = graph_engine(options.get("engine", "rdkit"))
        known, plan = cls._plan_record(source, engine)
        if known is not None:
            warn_cml_losses((known,))

        def render() -> str:
            block, losses = plan.render()
            if known is None:
                warn_cml_losses((losses,))
            return block

        return WriterPlan(
            render,
            graph_frames=plan.graph_frames,
            before_graph=plan.before_graph,
            in_process=plan.in_process,
        )

    def _render(self, engine: Literal["rdkit", "openbabel"] = "rdkit", **kwargs: Any) -> str:
        """Render a molecule as Marvin XML with RDKit or as CML with Open Babel."""
        return write_prepared(self._plan_export, self, "frame", engine=engine, **kwargs)


class CMLFileFrameMemory(
    MemoryStorageMixin, CMLFileFrameMixin, BaseCoordsFrame["CMLFileFrameMemory"]
): ...


class CMLFileFrameDisk(
    DiskStorageMixin, CMLFileFrameMixin, BaseCoordsFrame["CMLFileFrameDisk"]
): ...
