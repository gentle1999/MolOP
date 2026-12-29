"""A VASP calculation combines one structure with controls and optional local datasets."""

from __future__ import annotations

import os
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any, ClassVar, Literal

from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import (
    BundleLayout,
    ConversionWarning,
    FileBundle,
    WriterPlan,
    boolean_option,
)
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs._shared.frame_data import frame_atom_sequence
from molop.io.codecs._shared.writer_helpers import SingleRecordFrameMixin
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.export_report import record_writer_mode, warn_on_export
from molop.io.logic.qm.periodic_writer import CellInput
from molop.io.logic.vasp.input._diagnostics import VASPINP_PROFILE
from molop.io.logic.vasp.input._requirements import (
    _MESH,
    _SPACING,
    VASPINP_MODES,
)
from molop.io.logic.vasp.input.frame_models.INCARFileFrame import INCARFields
from molop.io.logic.vasp.input.frame_models.KPOINTSFileFrame import KPOINTSFields
from molop.io.logic.vasp.input.incar import IncarInput
from molop.io.logic.vasp.input.kpoints import KpointsInput
from molop.io.logic.vasp.input.potcar import PotcarInput, potcar_files, prepare_potcar
from molop.io.logic.vasp.structure.frame_models.VASPStructureFileFrame import (
    POSCARFileFrameMixin,
    VASPStructureFields,
)
from molop.structure.utils import pt


class VASPInputFileFrameMixin(
    SingleRecordFrameMixin, INCARFields, KPOINTSFields, VASPStructureFields
):
    single_record_name: ClassVar[str] = "VASP structure"
    export_profile: ClassVar[ExportProfile] = VASPINP_PROFILE
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = VASPINP_MODES
    output_members: ClassVar[tuple[str, ...]] = ("POSCAR", "INCAR", "KPOINTS", "POTCAR")

    @staticmethod
    def additional_inputs(source: object, options: Mapping[str, Any]) -> tuple[Path, ...]:
        """Reserve local datasets before workers start, without loading POTCAR twice."""
        potcar = options.get("potcar")
        directory = options.get("potential_dir")
        if potcar is None and directory is None:
            return ()
        species = [pt.GetElementSymbol(n) for n in dict.fromkeys(frame_atom_sequence(source))]
        files = potcar_files(
            species, potcar=potcar, potential_dir=directory, potentials=options.get("potentials")
        )
        return (files,) if isinstance(files, Path) else tuple(files.values())

    @classmethod
    def _prepare_record(
        cls,
        *,
        cell: CellInput | None = None,
        coordinate_mode: Literal["direct", "cartesian"] | None = None,
        title: str | None = None,
        incar: IncarInput | None = None,
        kpoints: KpointsInput | None = None,
        kpoints_title: str | None = None,
        potcar: PotcarInput | None = None,
        potential_dir: str | os.PathLike[str] | None = None,
        potentials: Mapping[str, str] | None = None,
        require_potcar: bool = False,
        overwrite: bool = False,
        **kwargs: Any,
    ) -> Callable[[object], WriterPlan[FileBundle]]:
        if kwargs:
            raise TypeError(f"Unsupported VASP input option: {next(iter(kwargs))}")
        require_potcar = boolean_option(require_potcar, "require_potcar")
        overwrite = boolean_option(overwrite, "overwrite")

        def prepare_record(selected: Any) -> WriterPlan[FileBundle]:
            structure = POSCARFileFrameMixin._prepare_document(
                [(0, selected)],
                cell=cell,
                title=title,
                coordinate_mode=coordinate_mode,
            )
            species = structure.species
            control = cls._prepare_incar(selected, incar)
            members = ["POSCAR", "INCAR"]
            mesh = None
            if "KSPACING" in control.tags:
                record_writer_mode(_SPACING)
                if kpoints is not None or kpoints_title is not None:
                    raise ValueError(
                        "KPOINTS overrides KSPACING. Specify only one sampling method."
                    )
            else:
                record_writer_mode(_MESH)
                mesh = cls._prepare_kpoints(selected, kpoints, title=kpoints_title)
                members.append("KPOINTS")
            potential = None
            if potcar is not None or potential_dir is not None or potentials is not None:
                potential = prepare_potcar(
                    species, potcar=potcar, potential_dir=potential_dir, potentials=potentials
                )
                members.append("POTCAR")
            else:
                message = "Supply a local POTCAR for the POSCAR species in order: " + " ".join(
                    species
                )
                if require_potcar:
                    raise MissingExportData(message, "potcar")
                warn_on_export(
                    ConversionWarning("missing_potcar", message, ("potcar",)), only_unreported=True
                )
            paths = tuple(map(str, potential.paths)) if potential is not None else ()
            layout = BundleLayout(tuple(members), paths, overwrite)

            def render() -> FileBundle:
                files: dict[str, str | bytes] = {
                    "POSCAR": structure.render(),
                    "INCAR": control.render(),
                }
                if mesh is not None:
                    files["KPOINTS"] = mesh.render()
                if potential is not None:
                    files["POTCAR"] = potential.render()
                return FileBundle(files, input_paths=paths, overwrite=overwrite)

            return WriterPlan(render, bundles=(layout,))

        return prepare_record

    def _render(
        self,
        *,
        cell: CellInput | None = None,
        coordinate_mode: Literal["direct", "cartesian"] | None = None,
        title: str | None = None,
        incar: IncarInput | None = None,
        kpoints: KpointsInput | None = None,
        kpoints_title: str | None = None,
        potcar: PotcarInput | None = None,
        potential_dir: str | os.PathLike[str] | None = None,
        potentials: Mapping[str, str] | None = None,
        require_potcar: bool = False,
        overwrite: bool = False,
        **kwargs: Any,
    ) -> FileBundle:
        """Render one VASP calculation directory per selected structure.

        Parameters
        ----------
        cell : CellInput, optional
            Supply lattice vectors in angstrom or a PeriodicCell.
        coordinate_mode : str, optional
            Write direct or cartesian positions.
        title : str, optional
            Set the POSCAR title.
        incar : IncarInput, optional
            INCAR text or a mapping of tags. KSPACING replaces KPOINTS.
        kpoints : KpointsInput, optional
            A mesh, weighted list or KPOINTS text.
        kpoints_title : str, optional
            Set the KPOINTS title.
        potcar : PotcarInput, optional
            A local concatenated POTCAR path or a mapping from elements to local files.
        potential_dir : str, optional
            Local library containing a POTCAR file under each potential name.
        potentials : Mapping, optional
            Map elements to potential names in that library.
        require_potcar : bool, optional
            Reject an incomplete job if local potentials are unavailable.
        overwrite : bool, optional
            Allow replacing existing members without overwriting sources or links.
        """
        return self._plan_export(
            self,
            cell=cell,
            coordinate_mode=coordinate_mode,
            title=title,
            incar=incar,
            kpoints=kpoints,
            kpoints_title=kpoints_title,
            potcar=potcar,
            potential_dir=potential_dir,
            potentials=potentials,
            require_potcar=require_potcar,
            overwrite=overwrite,
            **kwargs,
        ).render()


class VASPInputFileFrameMemory(
    MemoryStorageMixin, VASPInputFileFrameMixin, BaseQMInputFrame["VASPInputFileFrameMemory"]
): ...


class VASPInputFileFrameDisk(
    DiskStorageMixin, VASPInputFileFrameMixin, BaseQMInputFrame["VASPInputFileFrameDisk"]
): ...


VASPInputFileFrameMemory.model_rebuild()
VASPInputFileFrameDisk.model_rebuild()
