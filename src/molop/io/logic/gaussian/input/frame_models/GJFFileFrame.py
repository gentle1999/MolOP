"""
Author: TMJ
Date: 2025-07-28 23:09:31
LastEditors: TMJ
LastEditTime: 2026-04-05 17:29:39
Description: 请填写简介
"""

from collections.abc import Mapping
from typing import Any, Literal, cast

from pydantic import Field, model_validator

from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.DataClasses import Comment
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFAtomSpecification as GJFAtomSpecification,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFGICLine as GJFGICLine,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFGICOption as GJFGICOption,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFGICSection as GJFGICSection,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFLink0 as GJFLink0,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFLink0Commands as GJFLink0Commands,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFModRedundantLine as GJFModRedundantLine,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFModRedundantSection as GJFModRedundantSection,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFMoleculeSpecifications as GJFMoleculeSpecifications,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFMoleculeSpecificationsFragment as GJFMoleculeSpecificationsFragment,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFNBOSection as GJFNBOSection,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFRouteSection as GJFRouteSection,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFSectionParsingDiagnostic as GJFSectionParsingDiagnostic,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFTitleCard as GJFTitleCard,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    GJFUnknownSection as GJFUnknownSection,
)
from molop.io.logic.gaussian.input.GaussianInput import (
    adapt_gjf_writer_payload,
    normalize_gjf_frame_geometry_payload,
    resolve_gjf_render_parts,
)
from molop.io.logic.gaussian.input.GaussianRoute import (
    populate_gaussian_legacy_qm_fields_from_semantic,
)
from molop.io.logic.qm.input import InputTask, input_keywords
from molop.structure.FormatConverter import rdmol_to_gjf_connectivity
from molop.utils.functions import integer_index


class GJFFileFrameMixin:
    @classmethod
    def adapt_writer_payload(
        cls, data: dict[str, Any], *, geometry_edits: Mapping[str, Any] | None = None
    ) -> dict[str, Any]:
        return adapt_gjf_writer_payload(data, geometry_edits=geometry_edits)

    @model_validator(mode="before")
    @classmethod
    def normalize_frame_payload(cls, data: Any):
        if not isinstance(data, Mapping):
            return data

        return normalize_gjf_frame_geometry_payload(data)

    link0_commands: GJFLink0Commands = Field(
        default=GJFLink0Commands(), description="Link0 commands, define the calculation options"
    )
    route_section: GJFRouteSection = Field(
        default=GJFRouteSection(), description="Route section, define the calculation keywords"
    )
    title_card: GJFTitleCard = Field(default=GJFTitleCard(), description="Title card")
    molecule_specifications: GJFMoleculeSpecifications = Field(
        default=GJFMoleculeSpecifications(), description="Molecule specifications"
    )
    additional_sections: str = Field(default="", description="Additional sections")
    parsed_additional_sections: list[
        GJFGICSection | GJFModRedundantSection | GJFNBOSection | GJFUnknownSection
    ] = Field(default_factory=list, description="Parsed additional sections")
    additional_section_diagnostics: list[GJFSectionParsingDiagnostic] = Field(
        default_factory=list, description="Diagnostics for additional section parsing"
    )

    def _render(
        self,
        link0_commands: str | GJFLink0Commands | dict[str, str | None] | None = None,
        route_section: str | GJFRouteSection | None = None,
        title_card: str | GJFTitleCard | None = None,
        molecule_specifications: str | GJFMoleculeSpecifications | None = None,
        additional_sections: str | None = None,
        parsed_additional_sections: list[
            GJFGICSection | GJFModRedundantSection | GJFNBOSection | GJFUnknownSection
        ]
        | None = None,
        chk: str | bool | None = None,
        old_chk: bool | str | None = None,
        coords_type: Literal["cartesian", "internal", "auto"] = "auto",
        add_gjf_connectivity: bool = False,
        method: str | None = None,
        basis_set: str | None = None,
        task: InputTask | None = None,
        charge: int | None = None,
        multiplicity: int | None = None,
        **kwargs,
    ) -> str:
        """
        Render the current GJF frame as Gaussian input text.

        The method assembles the output in standard Gaussian input order:
        1. Link0 commands
        2. Route section
        3. Title card
        4. Molecule specifications
        5. Additional sections

        Callers may temporarily override any of these parts for a single render
        without mutating the instance first. Any argument left as ``None`` falls
        back to the corresponding attribute on ``self``.

        Parameters
        ----------
        method : str, optional
            Start a new calculation with the named method and basis_set.
        basis_set : str, optional
            Global orbital basis for the new calculation, such as def2-TZVP.
        task : str, optional
            Calculation task. Defaults to a single point for a new request.
        charge : int, optional
            Override the total molecular charge for this output.
        multiplicity : int, optional
            Override the spin multiplicity for this output.
        link0_commands : str | GJFLink0Commands | dict[str, str | None] | None, optional
            Link0 content, i.e. the resource and job-control directives at the
            beginning of the file such as ``%mem``, ``%nprocshared``, and
            ``%chk``.

            Actual behavior:
            - ``str``: parsed as Link0 syntax into ``GJFLink0Commands``;
            - ``dict``: converted into a Link0 keyword list;
            - ``GJFLink0Commands``: used directly;
            - ``None``: falls back to ``self.link0_commands``.

        route_section : str | GJFRouteSection | None, optional
            Gaussian route section, i.e. the keyword line beginning with ``#``,
            for example ``#p b3lyp/6-31g(d) opt freq``.

            Actual behavior:
            - ``str``: converted to ``GJFRouteSection`` and normalized there;
            - ``GJFRouteSection``: used directly;
            - ``None``: falls back to ``self.route_section``.

        title_card : str | GJFTitleCard | None, optional
            Gaussian title section.

            Actual behavior:
            - ``str``: converted to ``GJFTitleCard``;
            - ``GJFTitleCard``: used directly;
            - ``None``: falls back to ``self.title_card``;
            - if the final title is empty, it falls back to ``self.pure_filename``
              or, if unavailable, ``"title"``.

        molecule_specifications : str | GJFMoleculeSpecifications | None, optional
            Molecule specification block, i.e. the charge/multiplicity line plus
            the coordinate block that follows it.

            Actual behavior:
            - ``str``: parsed as Gaussian molecule-block syntax into
              ``GJFMoleculeSpecifications``;
            - ``GJFMoleculeSpecifications``: used directly;
            - ``None``: falls back to ``self.molecule_specifications``.

        additional_sections : str | None, optional
            Raw additional-section text appended after the main molecule block,
            such as GIC, ModRedundant, NBO, or other Gaussian extra-input blocks.

            Actual behavior:
            - whenever this argument is explicitly provided, it has top priority;
            - even an empty string overrides the structured additional-section
              sources.

        parsed_additional_sections : list[...] | None, optional
            Structured additional sections. Each section is rendered via its own
            ``_render()`` and then joined with blank lines.

            Actual behavior:
            - only used when ``additional_sections is None``;
            - when provided, it takes priority over
              ``self.parsed_additional_sections``;
            - sections whose rendered text is blank are skipped.

            Additional-section priority is:
            1. ``additional_sections``
            2. ``parsed_additional_sections``
            3. ``self.parsed_additional_sections``
            4. ``self.additional_sections``
            5. empty string

        chk : str | bool | None, optional
            Whether to append an extra ``%chk`` Link0 keyword for this render.

            Actual behavior:
            - ``None`` / ``False``: do not append anything;
            - ``True``: append ``%chk=<basename>.chk``;
            - ``str``: append ``%chk=<given string>``.

            ``<basename>`` is taken from ``self.pure_filename`` when available,
            otherwise from the final title card. This is an append operation, not
            a replacement, and existing ``%chk`` entries are not deduplicated.

        old_chk : str | bool | None, optional
            Whether to append an extra ``%oldchk`` Link0 keyword for this render,
            typically to reference a previous checkpoint file.

            Actual behavior matches ``chk``:
            - ``None`` / ``False``: do not append anything;
            - ``True``: append ``%oldchk=<basename>.chk``;
            - ``str``: append ``%oldchk=<given string>``.

            This is also an append operation and does not replace or deduplicate
            existing ``%oldchk`` entries.

        coords_type : {"cartesian", "internal", "auto"}, default "auto"
            Controls the preferred output form of the coordinate block.

            Actual behavior in the current implementation:
            - ``"auto"``: preserve the stored representation. Each atom
              specification renders itself according to the structure of its own
              ``coords_part``: Cartesian coordinates, internal coordinates, or
              raw text.
            - ``"cartesian"``: require the molecule block to be rendered in
              Cartesian coordinates.
              - If all atoms in a fragment already store Cartesian coordinates,
                they are rendered directly in their current order.
              - If a fragment stores internal coordinates, the fragment is first
                converted through ``frag.coords()`` and then reconstructed as
                Cartesian atom lines.
              - If the fragment contains dummy atoms or ghost atoms, the
                conversion is rejected with ``ValueError`` because the current
                ``coords()`` / ``to_XYZ_block()`` path only returns coordinates
                for real atoms and cannot be aligned back to the original atom
                list safely.
            - ``"internal"``: require the molecule block to be rendered in
              internal-coordinate form.
              - If all atoms in a fragment already store internal coordinates,
                they are rendered directly in their current order.
              - If a fragment stores Cartesian coordinates, the fragment is
                converted with ``InternalCoords.from_cartesian_coords()`` and
                then reconstructed as Gaussian Z-matrix-style atom lines.
              - If the fragment contains dummy atoms or ghost atoms, the
                conversion is rejected with ``ValueError`` because the current
                Cartesian -> internal conversion path operates on the real-atom
                symbol/coordinate sequence returned by ``self.symbols()`` and
                ``self.coords()``, so it cannot be mapped back to the original
                mixed atom list safely.

            In other words, ``coords_type`` is now an active rendering control,
            but its supported scope is intentionally limited:
            - internal -> Cartesian is supported;
            - Cartesian -> internal is supported for ordinary real-atom
              fragments;
            - fragments containing dummy or ghost atoms are not converted
              implicitly in either direction.

        add_gjf_connectivity : bool, default False
            Whether to append a Gaussian connectivity section after the molecule
            coordinate block.

            When enabled, use the graph for the rendered molecule. An explicit
            molecule specification supplies its own geometry. A missing or
            unverified graph raises ``ValueError`` before any output is written.

        **kwargs
            Extra keyword arguments forwarded to downstream section, fragment,
            and atom ``_render()`` methods. This method consumes only a small
            subset directly; the rest are interpreted by child renderers if they
            recognize them.

        Returns
        -------
        str
            Complete Gaussian input text. The returned string always ends with
            two trailing newlines.

        Notes
        -----
        - This is a render-time override interface: supplied arguments affect
          only the current output and are not meant to be permanent field
          updates.
        - ``chk`` / ``old_chk`` append keywords only to a temporary Link0 copy
          used for this render.
        """
        # Accept the older writer argument names without overriding explicit sections.
        if link0_commands is None:
            link0_commands = kwargs.pop("options", None)
        if route_section is None:
            route_section = kwargs.pop("route", None)
        if additional_sections is None and parsed_additional_sections is None:
            additional_sections = kwargs.pop("suffix", None)
        request = input_keywords(
            "gjf",
            method=method,
            basis_set=basis_set,
            task=task,
            route_section=route_section,
            keywords=kwargs.get("keywords"),
            blocks=kwargs.get("blocks"),
            additional_sections=additional_sections,
            parsed_additional_sections=parsed_additional_sections,
        )
        if request is not None:
            route_section = request
            # A new job must not reuse a checkpoint or a basis/constraint section.
            if link0_commands is None:
                link0_commands = GJFLink0Commands()
            additional_sections = ""
        render_parts = resolve_gjf_render_parts(
            link0_commands=link0_commands,
            route_section=route_section,
            title_card=title_card,
            molecule_specifications=molecule_specifications,
            fallback_link0_commands=self.link0_commands,
            fallback_route_section=self.route_section,
            fallback_title_card=self.title_card,
            fallback_molecule_specifications=self.molecule_specifications,
        )
        link0_commands_to_use = render_parts.link0_commands
        route_section_to_use = render_parts.route_section
        title_card_to_use = render_parts.title_card
        molecule_specifications_to_use = render_parts.molecule_specifications
        if charge is not None or multiplicity is not None:
            molecule_specifications_to_use = molecule_specifications_to_use.model_copy()
            if charge is not None:
                molecule_specifications_to_use.total_charge = integer_index(
                    charge, message="charge must be an integer"
                )
            if multiplicity is not None:
                spin = integer_index(multiplicity, message="multiplicity must be an integer")
                if spin < 1:
                    raise ValueError("multiplicity must be greater than zero")
                molecule_specifications_to_use.spin_multiplicity = spin

        if not title_card_to_use.title_card.strip():
            title_card_to_use = GJFTitleCard(
                title_card=getattr(self, "pure_filename", None) or "title"
            )
            if not title_card_to_use.title_card:
                title_card_to_use = GJFTitleCard(title_card="title")
        if additional_sections is not None:
            additional_sections_to_use = additional_sections
        elif parsed_additional_sections is not None:
            additional_sections_to_use = "\n\n".join(
                section._render(**kwargs)
                for section in parsed_additional_sections
                if section._render(**kwargs).strip()
            )
        elif self.parsed_additional_sections:
            additional_sections_to_use = "\n\n".join(
                section._render(**kwargs)
                for section in self.parsed_additional_sections
                if section._render(**kwargs).strip()
            )
        elif self.additional_sections:
            additional_sections_to_use = self.additional_sections
        else:
            additional_sections_to_use = ""
        # Whitespace after a blank section terminator is not an additional section.
        additional_sections_to_use = additional_sections_to_use.rstrip("\r\n")
        if additional_sections_to_use:
            additional_sections_to_use += "\n\n"

        chk_basename = getattr(self, "pure_filename", None) or title_card_to_use.title_card

        if chk or old_chk:
            link0_commands_to_use = link0_commands_to_use.model_copy(deep=True)
        if chk:
            link0_commands_to_use.add_link0_keyword(
                "chk", chk if isinstance(chk, str) else f"{chk_basename}.chk"
            )
        if old_chk:
            link0_commands_to_use.add_link0_keyword(
                "oldchk",
                old_chk if isinstance(old_chk, str) else f"{chk_basename}.chk",
            )
        render_kwargs = dict(kwargs)
        preamble = link0_commands_to_use._render(**render_kwargs) + route_section_to_use._render(
            **render_kwargs
        )
        geom = route_section_to_use.effective_semantic.geom_options
        if geom.allcheck:
            return preamble + additional_sections_to_use
        preamble += title_card_to_use._render(**render_kwargs)
        if geom.check or geom.checkpoint:
            return (
                preamble
                + molecule_specifications_to_use.charge_multiplicity_line()
                + "\n\n"
                + additional_sections_to_use
            )
        # A bare section model can still be used to render additional input in isolation.
        if (route_section_to_use.route or not additional_sections_to_use.strip()) and not any(
            fragment.atom_specifications
            for fragment in molecule_specifications_to_use.molecule_fragments
        ):
            raise MissingExportData(
                "Gaussian input requires coordinates or a checkpoint geometry route",
                "coords",
                hint="Provide molecule_specifications or a route that reads checkpoint geometry.",
            )
        connectivity_text: str | None = None
        if add_gjf_connectivity:
            if molecule_specifications is not None:
                connectivity_text = molecule_specifications_to_use.connectivity()
            else:
                graph = cast(BaseQMInputFrame, self)._require_rdmol()
                connectivity_text = rdmol_to_gjf_connectivity(graph)
        return (
            preamble
            + molecule_specifications_to_use._render(
                coords_type=coords_type,
                coordinate_units=route_section_to_use.coordinate_units,
                add_gjf_connectivity=add_gjf_connectivity,
                connectivity_text=connectivity_text,
                **render_kwargs,
            )
            + additional_sections_to_use
        )

    @model_validator(mode="after")
    def set_properties(self):
        typed_self = cast(BaseQMInputFrame, self)
        semantic_route = self.route_section.semantic_route
        typed_self.qm_software = "Gaussian"
        typed_self.qm_software_version = "Any"
        typed_self.keywords = self.route_section.route
        typed_self.resources_raw = self.link0_commands._render()
        typed_self.request_num_cpu = self.link0_commands.cpu_request()
        typed_self.request_memory = self.link0_commands.memory_request()
        typed_self.charge = self.molecule_specifications.total_charge
        typed_self.multiplicity = self.molecule_specifications.spin_multiplicity
        typed_self.atoms = self.molecule_specifications.atomic_numbers()
        typed_self.coords = self.molecule_specifications.coords()
        typed_self._remember_input_projection()
        populate_gaussian_legacy_qm_fields_from_semantic(
            typed_self, semantic_route, from_input=True
        )
        title_text = self.title_card.title_card
        if title_text:
            typed_self.comments.ensure(
                Comment(
                    text=title_text,
                    kind="title",
                    source_format="gjf",
                )
            )
        else:
            title_comment = typed_self.comments.first(kind="title") or typed_self.comments.first(
                kind="comment"
            )
            if title_comment is not None:
                self.title_card = GJFTitleCard(title_card=title_comment.text)
        return self


class GJFFileFrameMemory(
    MemoryStorageMixin, GJFFileFrameMixin, BaseQMInputFrame["GJFFileFrameMemory"]
): ...


class GJFFileFrameDisk(
    DiskStorageMixin, GJFFileFrameMixin, BaseQMInputFrame["GJFFileFrameDisk"]
): ...
