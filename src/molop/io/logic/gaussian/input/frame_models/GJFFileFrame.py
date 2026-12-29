"""Gaussian input frames with native directives and geometry."""

from collections.abc import Mapping
from typing import Any, ClassVar, Literal, cast

from pydantic import Field, ValidationInfo, model_validator

from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.DataClasses import Comment
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.base_models.Molecule import Molecule, _StructureView
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan, boolean_option
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs._shared.graph_input import GraphPlan, prepare_graph
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.export_report import record_writer_mode, warn_on_export
from molop.io.logic.gaussian._connectivity import GaussianConnectivityFields
from molop.io.logic.gaussian.input._diagnostics import DIRECTION_LOSS, GJF_PROFILE
from molop.io.logic.gaussian.input._requirements import GJF_INPUTS, GJF_MODES, GJF_OPTION_HELP
from molop.io.logic.gaussian.input._source import input_keywords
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
    GJFRenderParts,
    adapt_gjf_writer_payload,
    build_gjf_molecule_specifications_from_frame_payload,
    check_gjf_connectivity_section,
    normalize_gjf_frame_geometry_payload,
    resolve_gjf_render_parts,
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
from molop.io.logic.gaussian.input.GaussianRoute import (
    populate_gaussian_legacy_qm_fields_from_semantic,
)
from molop.io.logic.qm._writer_data import MolecularInputFrameMixin
from molop.io.logic.qm.input import InputTask
from molop.structure.FormatConverter import _gjf_connectivity
from molop.utils.functions import integer_index


class GJFFileFrameMixin(GaussianConnectivityFields, MolecularInputFrameMixin):
    _input_source = GJF_INPUTS
    option_help: ClassVar[dict[str, str]] = GJF_OPTION_HELP
    export_profile: ClassVar[ExportProfile] = GJF_PROFILE
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = GJF_MODES

    @classmethod
    def adapt_writer_payload(
        cls,
        data: dict[str, Any],
        *,
        geometry_edits: Mapping[str, Any] | None = None,
        defer_render: bool = False,
    ) -> dict[str, Any]:
        return adapt_gjf_writer_payload(
            data, geometry_edits=geometry_edits, defer_render=defer_render
        )

    @model_validator(mode="before")
    @classmethod
    def normalize_frame_payload(cls, data: Any, info: ValidationInfo):
        # A checked export keeps Cartesian sites numeric. Creating an atom
        # specification formats every coordinate and belongs to execution.
        if info.context and info.context.get("defer_render"):
            return data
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
    # A minimal round-trip dump contains only raw text for an unknown section.
    parsed_additional_sections: list[
        GJFUnknownSection | GJFGICSection | GJFModRedundantSection | GJFNBOSection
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
            Enable ``Geom=Connectivity`` and write one connectivity section. Reuse
            an explicit section or a saved Gaussian table with known bond orders
            before considering the molecular graph. A replacement molecule needs
            its own table or geometry. False preserves a native connectivity
            section without requesting new bonds.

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
        return self._prepare_export(
            None,
            link0_commands=link0_commands,
            route_section=route_section,
            title_card=title_card,
            molecule_specifications=molecule_specifications,
            additional_sections=additional_sections,
            parsed_additional_sections=parsed_additional_sections,
            chk=chk,
            old_chk=old_chk,
            coords_type=coords_type,
            add_gjf_connectivity=add_gjf_connectivity,
            method=method,
            basis_set=basis_set,
            task=task,
            charge=charge,
            multiplicity=multiplicity,
            **kwargs,
        ).render()

    @classmethod
    def _plan_export(
        cls, source: object, *, file_path: str | None, **options: Any
    ) -> WriterPlan[str]:
        from molop.io.codecs._shared.writer_helpers import clone_frame

        target = clone_frame(
            source,
            cast(Any, cls),
            file_path=file_path,
            target=cls._input_source.format_id,
            options=options,
            defer_graph=True,
        )
        return target._prepare_export(source, **options)

    def _render_parts(
        self, *, fallback: GJFMoleculeSpecifications, **sections: Any
    ) -> GJFRenderParts:
        return resolve_gjf_render_parts(
            **sections,
            fallback_link0_commands=self.link0_commands,
            fallback_route_section=self.route_section,
            fallback_title_card=self.title_card,
            fallback_molecule_specifications=fallback,
        )

    def _prepare_export(
        self,
        source: object | None,
        /,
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
    ) -> WriterPlan[str]:
        if coords_type not in ("cartesian", "internal", "auto"):
            raise ValueError("coords_type must be 'cartesian', 'internal' or 'auto'")
        for name, checkpoint in (("chk", chk), ("old_chk", old_chk)):
            if isinstance(checkpoint, str):
                if not checkpoint.strip():
                    raise ValueError(f"{name} requires a non-empty checkpoint filename")
            elif checkpoint is not None:
                boolean_option(checkpoint, name)
        boolean_option(add_gjf_connectivity, "add_gjf_connectivity")
        # Accept the older writer argument names without overriding explicit sections.
        if link0_commands is None:
            link0_commands = kwargs.pop("options", None)
        if route_section is None:
            route_section = kwargs.pop("route", None)
        if additional_sections is None and parsed_additional_sections is None:
            additional_sections = kwargs.pop("suffix", None)
        request = input_keywords(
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
        target = cast(BaseQMInputFrame, self)
        inline = (
            source is not None
            and molecule_specifications is None
            and "molecule_specifications" not in target.model_fields_set
            and bool(target.atoms)
            and bool(len(target.coords))
        )
        if inline and not all(target.atoms):
            raise ValueError("Replace wildcard atoms before generating Gaussian input")
        fallback = (
            GJFMoleculeSpecifications(
                total_charge=target.charge, spin_multiplicity=target.multiplicity
            )
            if inline
            else self.molecule_specifications
        )
        render_parts = self._render_parts(
            link0_commands=link0_commands,
            route_section=route_section,
            title_card=title_card,
            molecule_specifications=molecule_specifications,
            fallback=fallback,
        )
        link0_commands_to_use = render_parts.link0_commands
        route_section_to_use = render_parts.route_section
        job, template = self.writer_requirements
        # A bare route marker (with or without a print level) has no job settings.
        route = "".join(route_section_to_use.route.lower().split())
        mode = template if route in {"", "#", "#p", "#n", "#t"} else job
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
        raw = additional_sections
        parsed = parsed_additional_sections
        inherited = raw is None and parsed is None
        if inherited:
            parsed = self.parsed_additional_sections
            if not parsed:
                raw = self.additional_sections
        if raw is not None and not isinstance(raw, str):
            raise TypeError("Gaussian additional_sections must be text")
        if (
            raw is None
            and parsed is not None
            and any(not callable(getattr(section, "_render", None)) for section in parsed)
        ):
            raise TypeError("Invalid Gaussian additional section")

        def extra_sections() -> str:
            if raw is not None:
                text = raw
            else:
                rendered = (section._render(**kwargs) for section in parsed or ())
                text = "\n\n".join(item for item in rendered if item.strip())
            text = text.rstrip("\r\n")
            return text + "\n\n" if text else ""

        chk_basename = getattr(self, "pure_filename", None) or " ".join(
            title_card_to_use.title_card.splitlines()
        )

        if chk or old_chk:
            link0_commands_to_use = link0_commands_to_use.model_copy(
                update={"link0_keywords": list(link0_commands_to_use.link0_keywords)}
            )
        if chk:
            link0_commands_to_use.add_link0_keyword(
                "chk", chk if isinstance(chk, str) else f"{chk_basename}.chk"
            )
        if old_chk:
            link0_commands_to_use.add_link0_keyword(
                "oldchk",
                old_chk if isinstance(old_chk, str) else f"{chk_basename}.chk",
            )
        commands = [command.checked_line() for command in link0_commands_to_use.link0_keywords]
        geom = route_section_to_use.effective_semantic.geom_options
        if add_gjf_connectivity and (geom.allcheck or geom.check or geom.checkpoint):
            raise ValueError("Cannot write explicit connectivity with a checkpoint geometry route")
        if add_gjf_connectivity and (
            geom.mod_connectivity or geom.gen_connectivity or geom.zm_connectivity
        ):
            raise ValueError("Cannot append connectivity with a different Geom connectivity mode")
        if (
            inherited
            and parsed
            and (
                molecule_specifications is not None
                or not (add_gjf_connectivity or geom.connectivity)
            )
        ):
            # The old atom numbers do not belong to a replacement molecule.
            parsed = [block for block in parsed if block.section_type != "connectivity"]
        if add_gjf_connectivity:
            route_section_to_use = route_section_to_use.with_connectivity(True)
        elif (
            geom.connectivity
            and route_section is None
            and (
                (inherited and molecule_specifications is not None)
                or (not inherited and not raw and not parsed)
            )
        ):
            route_section_to_use = route_section_to_use.with_connectivity(False)
        geom = route_section_to_use.effective_semantic.geom_options
        if geom.allcheck or geom.check or geom.checkpoint:
            record_writer_mode(mode, per_frame=True)
        title = "" if geom.allcheck else title_card_to_use.checked_title()

        def preamble() -> str:
            link0 = "".join(line + "\n" for line in commands)
            route_text = route_section_to_use._render(**kwargs)
            return link0 + route_text + ("" if geom.allcheck else title + "\n\n")

        if geom.allcheck:
            return WriterPlan(lambda: preamble() + extra_sections())
        if geom.check or geom.checkpoint:
            if molecule_specifications is not None:
                # An empty replacement has no state, even though the section
                # model has defaults used for incomplete input previews.
                fields = molecule_specifications_to_use.model_fields_set
                missing = tuple(
                    name
                    for name, key in (
                        ("charge", "total_charge"),
                        ("multiplicity", "spin_multiplicity"),
                    )
                    if key not in fields
                )
                if missing:
                    raise MissingExportData("Geom=Check needs a charge and multiplicity", *missing)
            return WriterPlan(
                lambda: (
                    preamble()
                    + molecule_specifications_to_use.charge_multiplicity_line()
                    + "\n\n"
                    + extra_sections()
                )
            )
        # A bare section model can still render additional input in isolation.
        isolated_section = (
            route_section is None
            and not route_section_to_use.route
            and (bool((raw or "").strip()) or bool(parsed))
        )
        if (
            not isolated_section
            and not inline
            and not any(
                fragment.atom_specifications
                for fragment in molecule_specifications_to_use.molecule_fragments
            )
        ):
            raise MissingExportData(
                "Gaussian input requires coordinates or a checkpoint geometry route",
                "coords",
                hint="Provide molecule_specifications or a route that reads checkpoint geometry.",
            )

        output_options: dict[str, Any] = dict(
            coords_type=coords_type,
            coordinate_units=route_section_to_use.coordinate_units,
            **kwargs,
        )
        specifications = molecule_specifications_to_use
        if (
            not inline
            and source is not None
            and molecule_specifications is None
            and len(target.coords)
        ):
            output_options["edited_positions"] = target.coords
        elif not inline and (source is not None or molecule_specifications is not None):
            specifications.check_site_records()
        append_table = False
        saved = None
        if geom.reads_connectivity_table:
            numbers = target.atoms if inline else specifications.connectivity_centers()
            table = self.gaussian_connectivity if molecule_specifications is None else None
            existing = check_gjf_connectivity_section(raw, parsed, numbers)
            if table is not None and (inherited or not existing):
                table.check_atoms(numbers)
            if not existing:
                if 0 in numbers:
                    raise MissingExportData(
                        "A Gaussian geometry with dummy or ghost centers needs an explicit "
                        "connectivity section",
                        "gaussian_connectivity",
                    )
                if table is not None and (inherited or add_gjf_connectivity):
                    if any(order is None for _, _, order in table.bonds):
                        raise MissingExportData(
                            "The Gaussian connectivity table is missing bond orders",
                            "gaussian_connectivity",
                            hint="Supply a complete connectivity section with explicit orders.",
                        )
                    saved = table
                elif not add_gjf_connectivity:
                    raise MissingExportData(
                        "Geom=Connectivity requires an explicit connectivity section",
                        "gaussian_connectivity",
                        hint="Supply the section or request add_gjf_connectivity=True.",
                    )
                append_table = True
        use_graph = append_table and saved is None and molecule_specifications is None
        keep_bonds = (
            geom.reads_connectivity_table
            and molecule_specifications is None
            and (inherited or append_table)
        )
        record_writer_mode(mode, per_frame=True, fields=("bonds",) if keep_bonds else ())
        graph = None
        inference: Molecule = target
        if use_graph and source is not None:
            inference, graph = self._prepare_connectivity(
                source, specifications, inline=inline, output_options=output_options
            )

        native_render = (
            None
            if inline
            else specifications._prepare_specification(append_table, **output_options)
        )

        def render() -> str:
            connectivity = saved.gjf_lines() if saved is not None else None
            if use_graph:
                materialized = inference if graph is None else graph.materialize()
                if len(materialized.atoms) != len(inference.atoms) or any(
                    a != b for a, b in zip(materialized.atoms, inference.atoms, strict=True)
                ):
                    raise ValueError("The supplied graph must match the rendered atoms in order")
                try:
                    mol = materialized._require_rdmol()
                except ValueError as exc:
                    raise MissingExportData(
                        str(exc),
                        "graph",
                        hint="Check the requested charge and multiplicity or supply connectivity.",
                    ) from exc
                connectivity, directional = _gjf_connectivity(mol)
                if directional:
                    warn_on_export(DIRECTION_LOSS, only_unreported=True)
            if native_render is None:
                built = build_gjf_molecule_specifications_from_frame_payload(
                    {
                        "atoms": target.atoms,
                        "coords": target.coords,
                        "charge": specifications.total_charge,
                        "multiplicity": specifications.spin_multiplicity,
                    }
                )
                assert built is not None
                molecule = built._render(
                    add_gjf_connectivity=append_table,
                    connectivity_text=connectivity,
                    **output_options,
                )
            else:
                molecule = native_render(connectivity)
            return preamble() + molecule + extra_sections()

        return WriterPlan(
            render,
            graph_frames=graph.graph_frames if graph else (),
            before_graph=graph.before_graph if graph else (),
            in_process=graph.in_process if graph else False,
        )

    def _prepare_connectivity(
        self,
        source: object,
        specifications: GJFMoleculeSpecifications,
        *,
        inline: bool,
        output_options: dict[str, Any],
    ) -> tuple[Molecule, GraphPlan]:
        """Bind a graph to the final geometry without fitting native coordinates yet."""
        target = cast(BaseQMInputFrame, self)
        inference: Molecule = target
        resolve_coordinates = None
        if not inline:
            # Resolve native rows only if inference or Cartesian rendering
            # needs them. A supplied graph can bypass this step entirely.
            geometry = specifications._combined_geometry()
            numbers = geometry.atomic_numbers()
            # Native graph plans build their own working molecule at
            # execution. A lazy external provider can use this one directly.
            context = (
                {"structure_view": _StructureView(Molecule, atoms=numbers)}
                if isinstance(source, Molecule)
                else None
            )
            inference = Molecule.model_validate(
                {
                    "atoms": numbers,
                    "charge": specifications.total_charge,
                    "multiplicity": specifications.spin_multiplicity,
                },
                context=context,
            )
            if "edited_positions" in output_options:

                def edited_coordinates():
                    return target.coords

                resolve_coordinates = edited_coordinates
            else:
                resolve_coordinates = geometry._deferred_coordinates()
                if output_options["coords_type"] == "cartesian":
                    output_options["resolve_coordinates"] = resolve_coordinates
        graph = prepare_graph(source, inference=inference, resolve_coordinates=resolve_coordinates)
        known_atoms = graph.atoms
        if known_atoms is not None and (
            len(known_atoms) != len(inference.atoms)
            or any(a != b for a, b in zip(known_atoms, inference.atoms, strict=True))
        ):
            raise ValueError("The supplied graph must match the rendered atoms in order")
        return inference, graph

    @model_validator(mode="after")
    def set_properties(self, info: ValidationInfo):
        typed_self = cast(BaseQMInputFrame, self)
        if not (info.context and info.context.get("defer_render")):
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
        if title_text and not (info.context and info.context.get("defer_render")):
            typed_self.comments.ensure(
                Comment(
                    text=title_text,
                    kind="title",
                    source_format="gjf",
                )
            )
        elif not title_text:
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
