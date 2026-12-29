"""Q-Chem input model and the shared conversion entry point."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from math import isfinite
from typing import Any, ClassVar

from pydantic import Field

from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.DataClasses import ImplicitSolvation
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.prepared import note_array_view
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.logic.qchem.input._diagnostics import QCHEMINP_PROFILE
from molop.io.logic.qchem.input._requirements import QCHEMINP_INPUTS, QCHEMINP_MODES
from molop.io.logic.qchem.input._units import input_bohr
from molop.io.logic.qm._writer_data import MODEL_CHEMISTRY
from molop.io.logic.qm.input import EXTENDED_METHODS, InputTask, InputVocabulary, input_request
from molop.io.logic.qm.input_geometry import NativeInputFields
from molop.utils.arrays import all_finite
from molop.utils.types import PintArrayNx3


_VOCABULARY = InputVocabulary("rem", EXTENDED_METHODS | {"RI-MP2", "SOS-MP2", "CIS", "TDHF"})


_JOBS = {"sp": "SP", "gradient": "FORCE", "opt": "OPT", "freq": "FREQ", "opt+freq": "OPT"}
_CONTROL = {"method", "basis", "jobtype", "exchange", "correlation"}


def _values(options: Mapping[str, Any]) -> dict[str, str]:
    if not isinstance(options, Mapping):
        raise ValueError("Q-Chem rem must be a mapping")
    items = {}
    for key, value in options.items():
        if not isinstance(key, str) or not key.isidentifier():
            raise ValueError(f"Invalid Q-Chem $rem key {key!r}")
        name = "jobtype" if key.lower() == "job_type" else key.lower()
        if name in items:
            raise ValueError(f"Duplicate Q-Chem $rem key {key!r}")
        if (
            not isinstance(value, (str, int, float))
            or isinstance(value, float)
            and not isfinite(value)
        ):
            raise ValueError(f"Invalid Q-Chem value for {key!r}")
        token = str(value).upper() if isinstance(value, bool) else str(value)
        if not token or any(c.isspace() or c in "$!#=" for c in token):
            raise ValueError(f"Expected a single Q-Chem value for {key!r}")
        items[name] = token
    return items


def _additional(blocks: Mapping[str, str]) -> dict[str, str]:
    if not isinstance(blocks, Mapping):
        raise ValueError("Q-Chem sections must be a mapping")
    result = {}
    for key, body in blocks.items():
        if not isinstance(key, str):
            raise ValueError(f"Invalid Q-Chem section name {key!r}")
        name = key.lower().removeprefix("$")
        if (
            name in result
            or not name.replace("-", "_").isidentifier()
            or not "a" <= name[0] <= "z"
            or name.endswith("-")
            or name in {"molecule", "rem", "end"}
        ):
            raise ValueError(f"Invalid additional Q-Chem section {key!r}")
        if not isinstance(body, str) or any(
            line.lstrip().lower().startswith("$end")
            or (
                name != "comment" and line.lstrip().lower().startswith(("$rem", "$molecule", "@@@"))
            )
            for line in body.splitlines()
        ):
            raise ValueError(f"Expected only the body of Q-Chem section {key}")
        result[name] = body.strip()
    return result


class QChemInpFileFrameMixin(NativeInputFields):
    _input_source = QCHEMINP_INPUTS
    export_profile: ClassVar[ExportProfile] = QCHEMINP_PROFILE
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = QCHEMINP_MODES

    rem: dict[str, str] = Field(default_factory=dict)
    sections: dict[str, str] = Field(default_factory=dict)
    product_coords: PintArrayNx3 | None = Field(default=None, exclude_if=lambda x: x is None)
    solvent: ImplicitSolvation | None = None

    def _prepare_export(self, **options: Any) -> WriterPlan[str]:
        return self._prepare_job(self, **options)

    @classmethod
    def _prepare_job(
        cls,
        frame: Any,
        *,
        method: str | None = None,
        basis_set: str | None = None,
        task: InputTask | None = None,
        rem: Mapping[str, Any] | None = None,
        sections: Mapping[str, str] | None = None,
        charge: int | None = None,
        multiplicity: int | None = None,
        coordinate_decimal_places: int = 10,
        **kwargs: Any,
    ) -> WriterPlan[str]:
        from molop.io.logic.qchem.input import renderer

        dialect = cls._input_source.format_id
        if kwargs and method is None and basis_set is None and task is None:
            raise ValueError(f"Unsupported qcheminp options: {', '.join(kwargs)}")
        request = input_request(
            _VOCABULARY, method=method, basis_set=basis_set, task=task, **kwargs
        )
        options = _values(rem) if rem is not None else {}
        blocks = _additional(sections) if sections is not None else {}
        if request:
            if _CONTROL.intersection(options):
                raise ValueError("Do not repeat method, basis or job type in rem")
            name = request.method
            settings = {"jobtype": _JOBS[request.task], "method": name, "basis": request.basis_set}
            if name in {"RHF", "UHF", "ROHF"}:
                settings.update(method="HF", unrestricted="TRUE" if name == "UHF" else "FALSE")
                if "unrestricted" in options:
                    raise ValueError("The requested method already specifies the spin treatment")
            if (
                frame.input_geometry
                and frame.input_geometry.dialect == dialect
                and frame.input_geometry.unit == "bohr"
            ):
                settings["input_bohr"] = "TRUE"
            settings.update(options)
        else:
            settings = {**_values(frame.rem), **options}
            blocks = {**_additional(frame.sections), **blocks}
            if not (frame.rem and frame.input_geometry and frame.input_geometry.dialect == dialect):
                missing = MODEL_CHEMISTRY.missing(
                    {
                        "method": settings.get("method")
                        or settings.get("exchange")
                        or settings.get("correlation"),
                        "basis_set": settings.get("basis"),
                    }
                )
                if missing:
                    raise MissingExportData(
                        "Q-Chem input requires a method and a basis",
                        *missing,
                        hint="Supply method and basis_set, or a complete rem mapping.",
                    )
        bohr = input_bohr(settings)
        geometry = renderer.prepare_geometry(
            frame,
            dialect,
            charge=charge,
            multiplicity=multiplicity,
            coordinate_decimal_places=coordinate_decimal_places,
            bohr=bohr,
        )
        points = None
        atoms: Sequence[int] = ()
        if settings.get("jobtype", "sp").lower() == "fsm" and not (
            frame.input_geometry and frame.input_geometry.read is not None
        ):
            if frame.product_coords is None:
                raise MissingExportData("Q-Chem FSM requires a product geometry", "product_coords")
            points = frame.product_coords
            atoms = frame.atoms
            note_array_view(points.m)
            if points.shape != (len(atoms), 3) or not all_finite(points.m):
                raise ValueError("Invalid Q-Chem FSM product geometry")
            if not points.check("[length]"):
                raise ValueError("Q-Chem FSM product geometry requires length units")

        frequency_followup = request is not None and request.task == "opt+freq"
        return WriterPlan(
            lambda: renderer.render_jobs(
                geometry.render(),
                settings,
                blocks,
                frequency_followup=frequency_followup,
                atoms=atoms,
                points=points,
                bohr=bohr,
                coordinate_decimal_places=coordinate_decimal_places,
            )
        )

    def _render(
        self,
        method: str | None = None,
        basis_set: str | None = None,
        task: InputTask | None = None,
        rem: Mapping[str, Any] | None = None,
        sections: Mapping[str, str] | None = None,
        charge: int | None = None,
        multiplicity: int | None = None,
        coordinate_decimal_places: int = 10,
        **kwargs: Any,
    ) -> str:
        """Render a Q-Chem input deck. An optimization followed by frequencies uses two jobs.

        Parameters
        ----------
        method : str, optional
            Start a new request with this method and basis_set.
        basis_set : str, optional
            Global orbital basis for a new request.
        task : str, optional
            Calculation task. Defaults to a single point for a new request.
        rem : mapping, optional
            Q-Chem job settings, for example {"scf_convergence": 9}.
        sections : mapping, optional
            Additional section bodies keyed by name, without $end.
        """
        return self._prepare_export(
            method=method,
            basis_set=basis_set,
            task=task,
            rem=rem,
            sections=sections,
            charge=charge,
            multiplicity=multiplicity,
            coordinate_decimal_places=coordinate_decimal_places,
            **kwargs,
        ).render()


class QChemInpFileFrameMemory(
    MemoryStorageMixin, QChemInpFileFrameMixin, BaseQMInputFrame["QChemInpFileFrameMemory"]
): ...


class QChemInpFileFrameDisk(
    DiskStorageMixin, QChemInpFileFrameMixin, BaseQMInputFrame["QChemInpFileFrameDisk"]
): ...


QChemInpFileFrameMemory.model_rebuild()
QChemInpFileFrameDisk.model_rebuild()
