"""Q-Chem input model and the shared conversion entry point."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from pydantic import Field

from molop.io.base_models.ChemFileFrame import BaseQMInputFrame
from molop.io.base_models.DataClasses import ImplicitSolvation
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.qchem.input.renderer import render_qchem
from molop.io.logic.qm.input import InputTask
from molop.io.logic.qm.input_geometry import NativeInputFields
from molop.utils.types import PintArrayNx3


class QChemInpFileFrameMixin(NativeInputFields):
    rem: dict[str, str] = Field(default_factory=dict)
    sections: dict[str, str] = Field(default_factory=dict)
    product_coords: PintArrayNx3 | None = Field(default=None, exclude_if=lambda x: x is None)
    solvent: ImplicitSolvation | None = None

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
        return render_qchem(
            self,
            method=method,
            basis_set=basis_set,
            task=task,
            rem=rem,
            sections=sections,
            charge=charge,
            multiplicity=multiplicity,
            coordinate_decimal_places=coordinate_decimal_places,
            **kwargs,
        )


class QChemInpFileFrameMemory(
    MemoryStorageMixin, QChemInpFileFrameMixin, BaseQMInputFrame["QChemInpFileFrameMemory"]
): ...


class QChemInpFileFrameDisk(
    DiskStorageMixin, QChemInpFileFrameMixin, BaseQMInputFrame["QChemInpFileFrameDisk"]
): ...


QChemInpFileFrameMemory.model_rebuild()
QChemInpFileFrameDisk.model_rebuild()
