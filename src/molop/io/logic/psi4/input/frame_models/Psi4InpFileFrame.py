"""Static Psithon molecular inputs."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any, ClassVar, cast

from pydantic import Field

from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.DataClasses import ImplicitSolvation
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._shared.export_diagnostics import ExportProfile
from molop.io.codecs.writer_requirements import WriterMode
from molop.io.logic.psi4.input._diagnostics import PSI4INP_PROFILE
from molop.io.logic.psi4.input._requirements import (
    PSI4INP_INPUTS,
    PSI4INP_MODES,
    PSI4INP_OPTION_HELP,
)
from molop.io.logic.psi4.input.driver import (
    Psi4Driver,
    identifier,
    memory_spec,
    option_token,
    render_literal,
)
from molop.io.logic.qm._writer_data import MODEL_CHEMISTRY
from molop.io.logic.qm.input import (
    EXTENDED_METHODS,
    InputRequest,
    InputTask,
    InputVocabulary,
    input_request,
)
from molop.io.logic.qm.input_geometry import NativeInputFields
from molop.io.logic.qm.render_geometry import integer


_VOCABULARY = InputVocabulary(
    "a Psithon input",
    EXTENDED_METHODS
    | {"SCF", "DF-MP2", "TD-HF", "TD-B3LYP", "TD-PBE0", "TD-CAM-B3LYP", "EOM-CCSD"},
)


_DRIVER = {"sp": "energy", "gradient": "gradient", "opt": "optimize", "freq": "frequency"}


def _new_job(request: InputRequest, mult: int, options: dict[str, Any]) -> list[Psi4Driver]:
    if "basis" in options:
        raise ValueError("Do not repeat basis_set in Psi4 options")
    options["basis"] = request.basis_set
    method = request.method.lower()
    if method == "df-mp2":
        if str(options.get("mp2_type", "df")).lower() != "df":
            raise ValueError("Psi4 mp2_type conflicts with DF-MP2")
        options["mp2_type"] = "df"
        method = "mp2"
    reference = options.get("scf__reference", options.get("reference"))
    if method in {"uhf", "rhf", "rohf"}:
        if reference is not None and str(reference).lower() != method:
            raise ValueError("Psi4 reference conflicts with method")
        options["reference"] = method
        method = "hf"
    elif mult != 1 and reference is None:
        hf_based = method in {
            "hf",
            "scf",
            "mp2",
            "mp3",
            "scs-mp2",
            "ccsd",
            "ccsd(t)",
            "eom-ccsd",
            "td-hf",
        }
        options["reference"] = "uhf" if hf_based else "uks"
    return [Psi4Driver(name=_DRIVER[task], method=method) for task in request.task.split("+")]


Declarations = dict[str, tuple[int, str]]


@dataclass(frozen=True, slots=True)
class Psi4Sections:
    resources: tuple[str, ...]
    name: str
    start: int | None
    molecule: str
    commands: tuple[str, ...]

    def render(self, declarations: Declarations | None) -> str:
        # Re-declaring an optimized molecule would discard its latest state.
        # A change to a preceding job can affect this decision on every reuse.
        label = self.name
        reuse = False
        if declarations is not None and self.start is not None:
            label = self.name or f"molop_molecule_{self.start}"
            current = (self.start, self.molecule)
            reuse = declarations.get(label) == current
            declarations[label] = current
        if reuse:
            declaration = f"activate({label})"
        else:
            title = "molecule " + (label + " " if label else "")
            declaration = title + "{\n" + self.molecule + "\n}"
        return "\n".join((*self.resources, declaration, *self.commands)) + "\n"


@dataclass(frozen=True, slots=True)
class Psi4Job:
    sections: Callable[[], Psi4Sections]

    def __call__(self, declarations: Declarations | None) -> str:
        return self.sections().render(declarations)


class Psi4InpFileFrameMixin(NativeInputFields):
    _input_source = PSI4INP_INPUTS
    option_help: ClassVar[dict[str, str]] = PSI4INP_OPTION_HELP
    export_profile: ClassVar[ExportProfile] = PSI4INP_PROFILE
    writer_requirements: ClassVar[tuple[WriterMode, ...]] = PSI4INP_MODES

    molecule_name: str = ""
    molecule_start: int | None = None
    psi4_options: dict[str, Any] = Field(default_factory=dict)
    drivers: list[Psi4Driver] = Field(default_factory=list)
    memory_spec: str | int = ""
    psi4_blocks: dict[str, str] = Field(default_factory=dict)
    solvent: ImplicitSolvation | None = None

    def _prepare_job(
        self,
        /,
        *,
        method: str | None = None,
        basis_set: str | None = None,
        task: InputTask | None = None,
        options: Mapping[str, Any] | None = None,
        memory: str | None = None,
        nprocs: int | None = None,
        charge: int | None = None,
        multiplicity: int | None = None,
        coordinate_decimal_places: int = 10,
        **kwargs: Any,
    ) -> Psi4Job:
        from molop.io.logic.psi4.input import renderer

        frame = cast(BaseQMInputFrame, self)
        if kwargs and method is None and basis_set is None and task is None:
            raise ValueError(f"Unsupported psi4inp options: {', '.join(kwargs)}")
        request = input_request(
            _VOCABULARY, method=method, basis_set=basis_set, task=task, **kwargs
        )
        if options is not None and not isinstance(options, Mapping):
            raise ValueError("Psi4 options must be a mapping")
        values = {}
        for key, item in (options or {}).items():
            if not isinstance(key, str) or key.lower() in values:
                raise ValueError(f"Invalid or repeated Psi4 option {key!r}")
            values[key.lower()] = item
        geometry = renderer.prepare_geometry(
            self,
            "psi4inp",
            charge=charge,
            multiplicity=multiplicity,
            coordinate_decimal_places=coordinate_decimal_places,
        )
        name = ""
        blocks = {}
        resources = []
        if request:
            drivers = _new_job(
                request, frame.multiplicity if multiplicity is None else multiplicity, values
            )
        elif self.drivers or (self.input_geometry and self.input_geometry.dialect == "psi4inp"):
            name = self.molecule_name
            values = {**self.psi4_options, **values}
            drivers = self.drivers
            if (
                options
                and any(key.lower() == "basis" for key in options)
                and (
                    any(k.split()[0] == "basis" for k in self.psi4_blocks)
                    or any("/" in call.method for call in drivers)
                )
            ):
                raise ValueError("Cannot override a basis block or inline basis with options")
            blocks = self.psi4_blocks
            if memory is None:
                if isinstance(self.memory_spec, int):
                    count = integer(self.memory_spec, "set_memory_bytes", positive=True)
                    resources.append(f"psi4.core.set_memory_bytes({count})")
                else:
                    memory = self.memory_spec or None
            if nprocs is None:
                nprocs = frame.resource_request.num_cpu
        else:
            raise MissingExportData(
                "Psi4 input requires a method and a basis",
                *MODEL_CHEMISTRY.attributes,
                hint="Supply method and basis_set.",
            )
        if memory is not None:
            size, unit = memory_spec(memory)
            resources.append(f"memory {size} {unit}")
        if nprocs is not None:
            resources.append(f"set_num_threads({integer(nprocs, 'nprocs', positive=True)})")
        if name:
            identifier(name)
        prepared_blocks = {
            key: (renderer._block_title(key, body), body) for key, body in blocks.items()
        }
        settings: list[tuple[str | None, str]] = []
        for key, value in values.items():
            module, _, item = key.rpartition("__")
            setting = (identifier(module) + " " if module else "") + identifier(item)
            token = option_token(value)
            if token is None:
                settings.append((None, render_literal({key: value})))
            else:
                settings.append((setting, token))
        calls = [call.prepare() for call in drivers]
        start = self.molecule_start if calls else None

        def sections() -> Psi4Sections:
            return renderer.render_sections(
                tuple(resources), name, start, geometry.render(), prepared_blocks, settings, calls
            )

        return Psi4Job(sections)

    def _prepare_export(self, **kwargs: Any) -> WriterPlan[str]:
        render = self._prepare_job(**kwargs)
        return WriterPlan(lambda: render(None))

    def _render(
        self,
        method: str | None = None,
        basis_set: str | None = None,
        task: InputTask | None = None,
        options: Mapping[str, Any] | None = None,
        memory: str | None = None,
        nprocs: int | None = None,
        charge: int | None = None,
        multiplicity: int | None = None,
        coordinate_decimal_places: int = 10,
        **kwargs: Any,
    ) -> str:
        """Render a Psi4 Psithon input with literal options and driver calls.

        Parameters
        ----------
        method : str, optional
            Start a new request with this method and basis_set.
        basis_set : str, optional
            Global orbital basis for a new request.
        task : str, optional
            Calculation task. Defaults to a single point for a new request.
        options : mapping, optional
            Psithon options. Use module__key for a module-local setting.
        memory : str, optional
            Total memory with units, such as 2 GB.
        nprocs : int, optional
            Number of Psi4 threads.
        """
        return self._prepare_export(
            method=method,
            basis_set=basis_set,
            task=task,
            options=options,
            memory=memory,
            nprocs=nprocs,
            charge=charge,
            multiplicity=multiplicity,
            coordinate_decimal_places=coordinate_decimal_places,
            **kwargs,
        ).render()


class Psi4InpFileFrameMemory(
    MemoryStorageMixin, Psi4InpFileFrameMixin, BaseQMInputFrame["Psi4InpFileFrameMemory"]
): ...


class Psi4InpFileFrameDisk(
    DiskStorageMixin, Psi4InpFileFrameMixin, BaseQMInputFrame["Psi4InpFileFrameDisk"]
): ...


Psi4InpFileFrameMemory.model_rebuild()
Psi4InpFileFrameDisk.model_rebuild()
