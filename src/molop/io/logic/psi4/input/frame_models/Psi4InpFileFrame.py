"""Static Psithon molecular inputs."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from pydantic import Field

from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.DataClasses import ImplicitSolvation
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.psi4.input.driver import Psi4Driver
from molop.io.logic.psi4.input.renderer import render_psi4
from molop.io.logic.qm.input import InputTask
from molop.io.logic.qm.input_geometry import NativeInputFields


class Psi4InpFileFrameMixin(NativeInputFields):
    molecule_name: str = ""
    molecule_start: int | None = None
    psi4_options: dict[str, Any] = Field(default_factory=dict)
    drivers: list[Psi4Driver] = Field(default_factory=list)
    memory_spec: str | int = ""
    psi4_blocks: dict[str, str] = Field(default_factory=dict)
    solvent: ImplicitSolvation | None = None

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
        return render_psi4(
            self,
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
        )


class Psi4InpFileFrameMemory(
    MemoryStorageMixin, Psi4InpFileFrameMixin, BaseQMInputFrame["Psi4InpFileFrameMemory"]
): ...


class Psi4InpFileFrameDisk(
    DiskStorageMixin, Psi4InpFileFrameMixin, BaseQMInputFrame["Psi4InpFileFrameDisk"]
): ...


Psi4InpFileFrameMemory.model_rebuild()
Psi4InpFileFrameDisk.model_rebuild()
