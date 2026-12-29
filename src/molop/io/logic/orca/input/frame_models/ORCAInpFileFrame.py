from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any, ClassVar, cast

from pydantic import Field, ValidationInfo, model_validator
from typing_extensions import Self

from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.DataClasses import Comment, ExplicitSolventRequest
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.logic.orca.common import (
    ORCABlock,
    ORCACommentLine,
    ORCACommonQMFieldsMixin,
    ORCAExcitedStateSemantic,
    ORCAExplicitSolventSemantic,
    ORCAGeometry,
    ORCAKeywordLine,
    ORCAMultiReferenceSemantic,
    ORCAOutputPrintSetting,
    project_orca_geometry_to_qm_frame,
)
from molop.io.logic.orca.input._diagnostics import ORCAINP_PROFILE
from molop.io.logic.orca.input._orca_inp_tokens import (
    CARTESIAN_TYPES,
    EXTERNAL_TYPES,
)
from molop.io.logic.orca.input._requirements import (
    ORCAINP_INPUTS,
    ORCAINP_MODES,
    ORCAINP_OPTION_HELP,
)
from molop.io.logic.orca.input._source import input_keywords
from molop.io.logic.qm._writer_data import MolecularInputFrameMixin
from molop.io.logic.qm.input import InputTask
from molop.utils.types import PintArrayNx3


class ORCAInpFileFrameMixin(MolecularInputFrameMixin, ORCACommonQMFieldsMixin):
    _input_source = ORCAINP_INPUTS
    option_help: ClassVar[dict[str, str]] = ORCAINP_OPTION_HELP
    export_profile: ClassVar[ExportProfile] = ORCAINP_PROFILE
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = ORCAINP_MODES

    @classmethod
    def adapt_writer_payload(
        cls,
        data: Mapping[str, Any],
        *,
        geometry_edits: Mapping[str, Any] | None = None,
        defer_render: bool = False,
    ) -> dict[str, Any]:
        from molop.io.logic.orca.input import _orca_inp_renderer as renderer

        payload = renderer.geometry_payload(
            data, geometry_edits=geometry_edits, defer_render=defer_render
        )
        # Only interpret shared free text as ORCA syntax when its dialect is known.
        # Structured ORCA records (including keyword_lines and blocks) carry their
        # own meaning regardless of the program that supplied the frame.
        qm_software = str(payload.get("qm_software", "")).strip().lower()
        if qm_software != "orca":
            # Common QM validation reprojects raw_keywords from this container
            # onto the compatibility field during construction of the writer frame.
            payload.pop("model_chemistry", None)
            payload["keywords"] = ""
        elif not payload.get("blocks") and isinstance(raw := payload.get("resources_raw"), str):
            # Output frames retain the echoed blocks as text.
            payload["blocks"] = renderer.resource_blocks(raw)
        return payload

    comment_lines: list[ORCACommentLine] = Field(default_factory=list)
    keyword_lines: list[ORCAKeywordLine] = Field(default_factory=list)
    blocks: list[ORCABlock] = Field(default_factory=list)
    geometry: ORCAGeometry | None = Field(default=None)
    excited_state_semantic: ORCAExcitedStateSemantic = Field(
        default_factory=ORCAExcitedStateSemantic,
        description="Structured excited-state task semantics",
    )
    multi_reference_semantic: ORCAMultiReferenceSemantic = Field(
        default_factory=ORCAMultiReferenceSemantic,
        description="Structured multi-reference task semantics",
    )
    explicit_solvent_semantic: ORCAExplicitSolventSemantic = Field(
        default_factory=ORCAExplicitSolventSemantic,
        description="Structured explicit-solvent semantics",
    )
    explicit_solvent_requests: list[ExplicitSolventRequest] = Field(default_factory=list)
    trailing_lines: list[str] = Field(default_factory=list)
    has_mixed_basis: bool = Field(
        default=False,
        description="Whether atom-level basis overrides were found",
    )
    output_print_settings: list[ORCAOutputPrintSetting] = Field(default_factory=list)

    def _render(
        self,
        keywords: str | Sequence[str] | None = None,
        nprocs: int | None = None,
        maxcore: int | None = None,
        blocks: str | Mapping[str, Any] | Sequence[ORCABlock] | None = None,
        charge: int | None = None,
        multiplicity: int | None = None,
        coordinate_decimal_places: int = 10,
        method: str | None = None,
        basis_set: str | None = None,
        task: InputTask | None = None,
        **kwargs: Any,
    ) -> str:
        """Render a canonical ORCA input frame.

        Explicit render arguments replace matching structured values for this
        render only. Unknown ORCA blocks can be supplied as raw block text or a
        mapping whose keys are block names.

        Parameters
        ----------
        method : str, optional
            Start a new calculation with the named method and basis_set.
        basis_set : str, optional
            Global orbital basis for the new calculation, such as def2-TZVP.
        task : str, optional
            Calculation task. Defaults to a single point for a new request.
        """

        return self._prepare_export(
            _use_sites=False,
            keywords=keywords,
            nprocs=nprocs,
            maxcore=maxcore,
            blocks=blocks,
            charge=charge,
            multiplicity=multiplicity,
            coordinate_decimal_places=coordinate_decimal_places,
            method=method,
            basis_set=basis_set,
            task=task,
            **kwargs,
        ).render()

    def _prepare_export(
        self,
        /,
        _use_sites: bool = True,
        keywords: str | Sequence[str] | None = None,
        nprocs: int | None = None,
        maxcore: int | None = None,
        blocks: str | Mapping[str, Any] | Sequence[ORCABlock] | None = None,
        charge: int | None = None,
        multiplicity: int | None = None,
        coordinate_decimal_places: int = 10,
        method: str | None = None,
        basis_set: str | None = None,
        task: InputTask | None = None,
        **kwargs: Any,
    ) -> WriterPlan[str]:
        request = input_keywords(
            method=method,
            basis_set=basis_set,
            task=task,
            keywords=keywords,
            route_section=kwargs.get("route_section"),
            route=kwargs.get("route"),
            additional_sections=kwargs.get("additional_sections"),
            parsed_additional_sections=kwargs.get("parsed_additional_sections"),
            suffix=kwargs.get("suffix"),
            blocks=blocks,
        )
        if request is not None:
            if self.has_mixed_basis:
                raise ValueError(
                    "Use keywords for ORCA geometry with atom-specific basis overrides"
                )
            keywords = request
        molecule = cast(BaseQMInputFrame, self)
        geometry = self.geometry
        sites = None
        if _use_sites and molecule.atoms and len(molecule.coords):
            if not all(molecule.atoms):
                raise ValueError("Replace wildcard atoms before generating ORCA input")
            sites = molecule.atoms, molecule.coords
            if geometry is None:
                geometry = ORCAGeometry(charge=molecule.charge, multiplicity=molecule.multiplicity)
        fallback_comments = self.comment_lines or [
            ORCACommentLine(text=comment.text)
            for comment in molecule.comments
            if comment.kind == "comment"
        ]
        return ORCAInpFileFrameMixin._prepare_input(
            fallback_keywords=molecule.keywords,
            fallback_keyword_lines=self.keyword_lines,
            fallback_blocks=self.blocks if request is None else (),
            fallback_comments=fallback_comments,
            fallback_trailing_lines=self.trailing_lines if request is None else (),
            geometry=geometry,
            sites=sites,
            keywords=keywords,
            nprocs=nprocs,
            maxcore=maxcore,
            blocks=blocks,
            charge=charge,
            multiplicity=multiplicity,
            coordinate_decimal_places=coordinate_decimal_places,
        )

    @staticmethod
    def _prepare_input(
        *,
        fallback_keywords: str,
        fallback_keyword_lines: Sequence[Any],
        fallback_blocks: Sequence[ORCABlock],
        fallback_comments: Sequence[Any],
        fallback_trailing_lines: Sequence[str],
        geometry: ORCAGeometry | None,
        sites: tuple[Sequence[int], PintArrayNx3] | None = None,
        keywords: str | Sequence[str] | None = None,
        nprocs: int | None = None,
        maxcore: int | None = None,
        blocks: str | Mapping[str, Any] | Sequence[ORCABlock] | None = None,
        charge: int | None = None,
        multiplicity: int | None = None,
        coordinate_decimal_places: int = 10,
    ) -> WriterPlan[str]:
        from molop.io.logic.orca.input import _orca_inp_renderer as renderer

        keyword_lines = renderer._resolve_keyword_lines(
            keywords, fallback_keywords, fallback_keyword_lines
        )
        if geometry is None or (
            sites is None
            and not len(geometry)
            and not geometry.point_charges
            and geometry.ctype not in EXTERNAL_TYPES
            # The reader rejects empty sections but retains a literal '...' in
            # manual examples as an empty Cartesian star or %coords section.
            and not (geometry.ctype in CARTESIAN_TYPES and geometry.source != "unknown")
        ):
            raise MissingExportData("ORCA input rendering requires molecular geometry.", "coords")
        for key, value in (
            ("nprocs", nprocs),
            ("maxcore", maxcore),
            ("multiplicity", multiplicity),
        ):
            if value is not None:
                renderer._validate_integer(key, value, positive=True)
        if charge is not None:
            renderer._validate_integer("charge", charge)
        renderer._validate_integer("coordinate_decimal_places", coordinate_decimal_places)
        if not 0 <= coordinate_decimal_places <= 18:
            raise ValueError("coordinate_decimal_places must be between 0 and 18.")

        resolved_blocks = [
            block
            for block in renderer._merge_blocks(list(fallback_blocks), blocks)
            if block.name.lower() != "coords"
        ]
        # Native block-only examples (including %coords) must round-trip. Resource
        # settings alone cannot turn a Cartesian frame into a new calculation.
        saved_request = keywords is None and any(
            geometry.source != "unknown" or block.name.lower() not in {"pal", "maxcore", "coords"}
            for block in fallback_blocks
        )
        if (
            not keyword_lines
            and not saved_request
            and not any(block.name.lower() == "compound" for block in resolved_blocks)
        ):
            raise MissingExportData(
                "ORCA input rendering requires at least one keyword line.",
                "keywords",
                hint="Pass method and basis_set, or keywords with the desired ORCA settings.",
            )
        keyword_lines = renderer.process_keywords(
            keyword_lines, resolved_blocks, replacing=nprocs is not None
        )
        if nprocs is not None:
            resolved_blocks = [block for block in resolved_blocks if block.name.lower() != "pal"]
        if maxcore is not None:
            resolved_blocks = [
                block for block in resolved_blocks if block.name.lower() != "maxcore"
            ]

        # A lone %coords block becomes a star geometry. Keep a simple input line
        # so the resulting file can still be recognized as ORCA input.
        if not keyword_lines and not resolved_blocks and nprocs is None and maxcore is None:
            keyword_lines.append(renderer.length_unit_keyword(geometry))
        length_scale = renderer.coordinate_scale(
            geometry, keyword_lines, explicit=keywords is not None
        )
        parameters, resolved_blocks = renderer.coordinate_parameters(geometry, resolved_blocks)
        for block in resolved_blocks:
            renderer._check_block(block)
        coordinates = renderer._prepare_geometry(
            geometry,
            sites=sites,
            charge=charge,
            multiplicity=multiplicity,
            decimal_places=coordinate_decimal_places,
            length_scale=length_scale,
        )

        return WriterPlan(
            lambda: renderer.render_sections(
                fallback_comments=fallback_comments,
                keyword_lines=keyword_lines,
                nprocs=nprocs,
                maxcore=maxcore,
                parameters=parameters,
                resolved_blocks=resolved_blocks,
                coordinates=coordinates,
                fallback_trailing_lines=fallback_trailing_lines,
            )
        )

    @model_validator(mode="after")
    def set_orca_properties(self, info: ValidationInfo) -> Self:
        if info.context and info.context.get("defer_render"):
            # The writer uses the native coordinates directly. Projecting a
            # Z-matrix onto Cartesian sites would solve it unnecessarily.
            self.has_mixed_basis = any(atom.basis_overrides for atom in self.geometry or ())
            return self
        typed_self = cast(BaseQMInputFrame, self)
        self.has_mixed_basis = project_orca_geometry_to_qm_frame(
            typed_self,
            self.geometry,
            default_version="Any",
        )
        typed_self._remember_input_projection()
        return self

    @model_validator(mode="after")
    def sync_common_comments(self, info: ValidationInfo) -> Self:
        if info.context and info.context.get("defer_render"):
            return self
        typed_self = cast(BaseQMInputFrame, self)
        if self.comment_lines:
            for line in self.comment_lines:
                typed_self.comments.ensure(
                    Comment(
                        text=line.text,
                        marker="#",
                        source_format="orcainp",
                    )
                )
        elif typed_self.comments:
            self.comment_lines = [
                ORCACommentLine(text=comment.text)
                for comment in typed_self.comments
                if comment.kind == "comment"
            ]
        return self


class ORCAInpFileFrameMemory(
    MemoryStorageMixin, ORCAInpFileFrameMixin, BaseQMInputFrame["ORCAInpFileFrameMemory"]
): ...


class ORCAInpFileFrameDisk(
    DiskStorageMixin, ORCAInpFileFrameMixin, BaseQMInputFrame["ORCAInpFileFrameDisk"]
): ...
