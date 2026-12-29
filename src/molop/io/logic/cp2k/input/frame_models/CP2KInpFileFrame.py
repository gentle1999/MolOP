"""Explicit CP2K subsystem geometry and calculation settings."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, ClassVar

import numpy as np
from pydantic import Field

from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.export_report import record_writer_mode
from molop.io.logic.cp2k.common import CP2KFields
from molop.io.logic.cp2k.input import renderer
from molop.io.logic.cp2k.input._diagnostics import CP2KINP_PROFILE
from molop.io.logic.cp2k.input._requirements import (
    CP2KINP_MODES,
    QUICKSTEP,
    REUSE,
    TEMPLATE,
    input_mode,
)
from molop.io.logic.cp2k.input._settings import chemistry
from molop.io.logic.cp2k.input.locators import Section
from molop.io.logic.qm.input import validate_request_geometry
from molop.io.logic.qm.periodic import PeriodicGeometryFields
from molop.io.logic.qm.periodic_writer import CellInput


class CP2KInpFields(PeriodicGeometryFields, CP2KFields):
    export_profile: ClassVar[ExportProfile] = CP2KINP_PROFILE
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = CP2KINP_MODES

    kind_labels: list[str] = Field(default_factory=list, description="CP2K kind for each atom")
    cp2k_sections: list[Section] = Field(
        default_factory=list,
        description="Shared controls and one FORCE_EVAL without coordinate rows",
        repr=False,
        exclude_if=lambda sections: not sections,
    )
    coordinate_suffixes: list[tuple[str, ...]] = Field(
        default_factory=list,
        description="Optional molecule tags following each CP2K position",
        exclude_if=lambda rows: not rows,
    )

    def __setstate__(self, state: dict[str, Any]) -> None:
        state["__dict__"].setdefault("cp2k_sections", [])
        state["__dict__"].setdefault("coordinate_suffixes", [])
        super().__setstate__(state)

    @staticmethod
    def _prepare_evaluation(
        source: object,
        *,
        method: str | None = None,
        basis_set: str | Mapping[str, str] | None = None,
        potential: str | Mapping[str, str] | None = None,
        basis_set_file: str | None = None,
        potential_file: str | None = None,
        project_name: str | None = None,
        run_type: str | None = None,
        charge: int | None = None,
        multiplicity: int | None = None,
        cell: CellInput | None = None,
        pbc: tuple[bool, bool, bool] | None = None,
        structure_only: bool = False,
        **kwargs: Any,
    ) -> tuple[list[Section], WriterPlan[str]]:
        """Plan one FORCE_EVAL, keeping shared sections available for the file container."""
        if kwargs:
            raise TypeError(f"Unknown CP2K writer options: {', '.join(kwargs)}")
        if not isinstance(structure_only, (bool, np.bool_)):
            raise ValueError("CP2K structure_only must be boolean")
        settings = {
            "method": method,
            "basis_set": basis_set,
            "potential": potential,
            "basis_set_file": basis_set_file,
            "potential_file": potential_file,
            "structure_only": structure_only,
        }
        if structure_only and any(
            v is not None and k not in TEMPLATE.allowed_args for k, v in settings.items()
        ):
            raise ValueError("CP2K structure_only cannot be combined with calculation settings")
        overrides = {
            "project_name": project_name,
            "run_type": run_type,
            "charge": charge,
            "multiplicity": multiplicity,
            "pbc": pbc,
            "cell": cell if pbc is not None or isinstance(cell, PeriodicCell) else None,
        }

        validate_request_geometry(source, "cp2kinp", {})
        frame = renderer.cp2k_source(source, overrides=overrides)
        saved = frame.cp2k_sections
        controls: list[Section] = [] if structure_only else list(saved or ())
        mode = input_mode(template=structure_only, saved=bool(saved))
        record_writer_mode(mode, per_frame=True, fields=("cp2k_sections",) if saved else ())
        native = mode is REUSE
        fresh = mode is QUICKSTEP
        if missing := mode.missing_args(settings):
            raise MissingExportData(
                f"A new CP2K calculation requires {', '.join(missing)}",
                *missing,
                hint="Supply calculation settings or use structure_only=True for a geometry template.",
            )

        root = Section(
            "ROOT",
            children=[
                renderer._control_view(section, shared=section.name != "FORCE_EVAL")
                for section in controls
            ],
        )
        global_settings = renderer._ensure(root, "GLOBAL")
        project = getattr(frame, "project_name", None) if project_name is None else project_name
        run = run_type
        if run is None and native:
            run = getattr(frame, "run_type", None)
        if project is not None:
            renderer._set(
                global_settings,
                "PROJECT",
                renderer._word(project, "project_name", spaces=True),
                "PROJECT_NAME",
            )
        renderer._set(
            global_settings,
            "RUN_TYPE",
            renderer._word("ENERGY_FORCE" if run is None else run, "run_type").upper(),
        )
        common = [s for s in root.children if s.name != "FORCE_EVAL"]
        evaluation = renderer._ensure(root, "FORCE_EVAL")
        if not native:
            renderer._set(evaluation, "METHOD", "Quickstep")
            renderer._ensure(evaluation, "DFT")
        kinds, geometry = renderer._geometry(
            frame,
            evaluation,
            mode=mode,
            cell=cell,
            pbc=pbc,
        )
        atomic_sum = sum(geometry.atoms)
        q, mult = renderer._electronic_state(
            frame,
            charge=charge,
            multiplicity=multiplicity,
            atomic_sum=atomic_sum,
            structure_only=structure_only,
        )
        functional, basis = method, basis_set
        if native and (model := getattr(frame, "model_chemistry", None)) is not None:
            # A global basis and functional depend on the distinct kinds, not
            # the multiplicity of sites assigned to each one.
            original = chemistry(
                evaluation, [label for label, _ in kinds.values()], [n for _, n in kinds.values()]
            )
            if (
                method is None
                and (edited := getattr(model, "functional", None)) != original.functional
            ):
                functional = edited
            if (
                basis_set is None
                and (edited := getattr(model, "basis_set", None)) != original.basis_set
            ):
                basis = edited
            renderer._kind_edits(model, evaluation.section("SUBSYS"))
        if (
            evaluation.sections("DFT")
            or q
            or mult != 1 + atomic_sum % 2
            or any(x is not None for x in (functional, basis_set_file, potential_file))
        ):
            renderer._dft(
                renderer._ensure(evaluation, "DFT"),
                method=functional,
                basis_set_file="BASIS_MOLOPT"
                if fresh and basis_set_file is None
                else basis_set_file,
                potential_file="GTH_POTENTIALS"
                if fresh and potential_file is None
                else potential_file,
                charge=q,
                multiplicity=mult,
                atomic_sum=atomic_sum,
                native=native,
            )
        renderer._write_kinds(
            evaluation.section("SUBSYS"),
            kinds,
            basis_set=basis,
            potential=potential,
            native=native,
        )
        renderer._prepare_section(evaluation)
        return common, WriterPlan(
            lambda: "\n".join(
                renderer._lines(evaluation, template=structure_only, geometry=geometry)
            )
        )

    @classmethod
    def _plan_export(
        cls, source: object, *, file_path: str | None = None, **options: Any
    ) -> WriterPlan[str]:
        shared, evaluation = cls._prepare_evaluation(source, **options)
        return renderer.prepare_document(
            shared, (0,), {0: evaluation}, template=options.get("structure_only", False)
        )

    def _render(
        self,
        *,
        method: str | None = None,
        basis_set: str | Mapping[str, str] | None = None,
        potential: str | Mapping[str, str] | None = None,
        basis_set_file: str | None = None,
        potential_file: str | None = None,
        project_name: str | None = None,
        run_type: str | None = None,
        charge: int | None = None,
        multiplicity: int | None = None,
        cell: CellInput | None = None,
        pbc: tuple[bool, bool, bool] | None = None,
        structure_only: bool = False,
        **kwargs: Any,
    ) -> str:
        """Render selected CP2K force evaluations or build a new Quickstep input.

        Parameters
        ----------
        method : str, optional
            XC_FUNCTIONAL shortcut, for example PBE. Required for new calculations.
        basis_set : str or mapping, optional
            Orbital basis for all sites or by CP2K kind or element.
        potential : str or mapping, optional
            Potential for all sites or by CP2K kind or element.
        basis_set_file : str, optional
            Basis library. New calculations use BASIS_MOLOPT by default.
        potential_file : str, optional
            Potential library. New calculations use GTH_POTENTIALS by default.
        project_name : str, optional
            CP2K project name shared by the selected evaluations.
        run_type : str, optional
            GLOBAL run type. New calculations default to ENERGY_FORCE.
        charge : int, optional
            Total charge for the selected evaluations.
        multiplicity : int, optional
            Positive spin multiplicity.
        cell : array or PeriodicCell, optional
            Three lattice vectors as rows. Bare values are in angstrom.
        pbc : tuple of bool, optional
            Periodicity along the three lattice vectors.
        structure_only : bool, optional
            Write a geometry template without electronic calculation settings.
        """
        return self._plan_export(
            self,
            method=method,
            basis_set=basis_set,
            potential=potential,
            basis_set_file=basis_set_file,
            potential_file=potential_file,
            project_name=project_name,
            run_type=run_type,
            charge=charge,
            multiplicity=multiplicity,
            cell=cell,
            pbc=pbc,
            structure_only=structure_only,
            **kwargs,
        ).render()


class CP2KInpFileFrameMemory(
    MemoryStorageMixin, CP2KInpFields, BaseQMInputFrame["CP2KInpFileFrameMemory"]
): ...


class CP2KInpFileFrameDisk(
    DiskStorageMixin, CP2KInpFields, BaseQMInputFrame["CP2KInpFileFrameDisk"]
): ...


CP2KInpFileFrameMemory.model_rebuild()
CP2KInpFileFrameDisk.model_rebuild()
