"""ORCA native geometry and site settings checked before coordinate transfer."""

from collections.abc import Mapping
from typing import Any

from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.logic.qm._writer_data import InputSource
from molop.io.logic.qm.input import COMMON_METHODS, InputTask, InputVocabulary, input_request


class ORCAInputSource(InputSource):
    format_id = "orcainp"
    geometry_field = "geometry"
    geometry_state = ("charge", "multiplicity")
    new_job_fields = ("blocks", "trailing_lines")

    def cartesian_paths(self, source: StoredFields | None) -> frozenset[str]:
        geometry = getattr(source, self.geometry_field, None)
        if geometry is None:
            return frozenset({self.geometry_field})
        from molop.io.logic.orca.common import ORCAGeometry

        if not isinstance(geometry, ORCAGeometry):
            return frozenset({self.geometry_field})
        return frozenset(
            {
                "geometry.point_charges",
                "geometry.items.is_dummy",
                "geometry.items.is_ghost",
                "geometry.items.frozen",
                "geometry.items.basis_overrides",
                "geometry.items.isotope",
                "geometry.items.nuclear_charge",
                "geometry.items.fragment_id",
                "geometry.items.charge",
            }
        )

    def validate_cartesian_export(self, source: Any) -> None:
        geometry = getattr(source, "geometry", None)
        if isinstance(geometry, Mapping):
            from molop.io.logic.orca.common import ORCAGeometry

            geometry = ORCAGeometry.model_validate(geometry)
        if geometry is None or not hasattr(geometry, "point_charges"):
            return
        if geometry.point_charges or any(
            atom.is_dummy
            or atom.is_ghost
            or atom.frozen
            or atom.basis_overrides
            or atom.isotope
            or atom.nuclear_charge
            or atom.fragment_id is not None
            or atom.charge is not None
            for atom in geometry
        ):
            raise ValueError("ORCA special centers or atom settings need explicit geometry")


_VOCABULARY = InputVocabulary("keywords", COMMON_METHODS | {"B3LYP/G"})
_ACTION = {"sp": "SP", "gradient": "EnGrad", "opt": "Opt", "freq": "Freq", "opt+freq": "Opt Freq"}


SOURCE = ORCAInputSource()


def input_keywords(
    *, method: str | None, basis_set: str | None, task: InputTask | None, **native: object
) -> str | None:
    request = input_request(_VOCABULARY, method=method, basis_set=basis_set, task=task, **native)
    if request is None:
        return None
    return f"{request.method} {request.basis_set} {_ACTION[request.task]}"
