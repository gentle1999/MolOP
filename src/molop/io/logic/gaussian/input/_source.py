"""Gaussian route and site semantics for molecular geometry transfer."""

from collections.abc import Mapping
from functools import lru_cache
from typing import Any, Literal

from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.logic.qm._writer_data import InputSource
from molop.io.logic.qm.input import COMMON_METHODS, InputTask, InputVocabulary, input_request


def gjf_route_option(options: Mapping[str, Any]) -> Any:
    """An explicit route section takes precedence over the legacy route alias."""
    route = options.get("route_section")
    return options.get("route") if route is None else route


@lru_cache(maxsize=64)
def _text_checkpoint_mode(route: str) -> Literal["allcheck", "check"] | None:
    """Remember only the immutable route option and its geometry selector."""
    from molop.io.logic.gaussian.input.GaussianInput import GJFRouteSection

    return gjf_checkpoint_mode(GJFRouteSection.from_str(route))


def gjf_checkpoint_mode(route: Any) -> Literal["allcheck", "check"] | None:
    """Use the same geometry options as the Gaussian renderer."""
    if route is None:
        return None
    from molop.io.logic.gaussian.input.GaussianInput import GJFRouteSection

    if type(route) is str and len(route) <= 4096:
        return _text_checkpoint_mode(route)
    if isinstance(route, str):
        route = GJFRouteSection.from_str(route)
    elif isinstance(route, Mapping):
        route = GJFRouteSection.model_validate(route)
    if isinstance(route, GJFRouteSection):
        flags = route.effective_semantic.geom_options
        if flags.allcheck:
            return "allcheck"
        if flags.check or flags.checkpoint:
            return "check"
    return None


def _checkpoint_option(options: Mapping[str, Any]) -> Literal["allcheck", "check"] | None:
    """Use the cached text selector, leaving validation and mutable options to the writer."""
    route = gjf_route_option(options)
    if type(route) is str and len(route) <= 4096:
        try:
            return _text_checkpoint_mode(route)
        except (ValueError, TypeError):
            pass
    return None


class GaussianInputSource(InputSource):
    format_id = "gjf"
    geometry_field = "molecule_specifications"
    geometry_state = ("total_charge", "spin_multiplicity")
    new_job_fields = ("additional_sections",)
    # Native names accepted as portable input by all molecular writers.
    method_aliases = (("PBE1PBE", "PBE0"), ("PBEPBE", "PBE"), ("M062X", "M06-2X"))

    def uses_source_geometry(self, options: Mapping[str, Any]) -> bool:
        return options.get("molecule_specifications") is None

    def projects_source_geometry(self, options: Mapping[str, Any]) -> bool:
        return self.uses_source_geometry(options) and _checkpoint_option(options) != "allcheck"

    def uses_source_positions(self, options: Mapping[str, Any], *, validating: bool = True) -> bool:
        if validating:
            return gjf_checkpoint_mode(gjf_route_option(options)) is None
        return _checkpoint_option(options) is None

    def cartesian_paths(self, source: StoredFields | None) -> frozenset[str]:
        geometry = getattr(source, self.geometry_field, None)
        if geometry is None:
            return frozenset({self.geometry_field})
        from molop.io.logic.gaussian.input.GaussianInput import GJFMoleculeSpecifications

        if not isinstance(geometry, GJFMoleculeSpecifications):
            return frozenset({self.geometry_field})
        # Dummy and ghost identities are computed from element_label and atom_type.
        return frozenset(
            f"{self.geometry_field}.molecule_fragments.atom_specifications.{name}"
            for name in ("element_label", "atom_type", "params", "frozen_tag", "charge")
        )

    def validate_cartesian_export(self, source: Any) -> None:
        spec = getattr(source, "molecule_specifications", None)
        if isinstance(spec, (str, Mapping)):
            from molop.io.logic.gaussian.input.GaussianInput import GJFMoleculeSpecifications

            spec = (
                GJFMoleculeSpecifications.from_str(spec)
                if isinstance(spec, str)
                else GJFMoleculeSpecifications.model_validate(spec)
            )
        if spec is not None and (
            len(spec.molecule_fragments) > 1
            or any(
                atom.is_ghost
                or atom.is_dummy
                or atom.params
                or atom.frozen_tag == "-1"
                or atom.atom_type is not None
                or atom.charge is not None
                for part in spec.molecule_fragments
                for atom in part.atom_specifications
            )
        ):
            raise ValueError(
                "Gaussian special centers, fragments or atom settings need explicit geometry"
            )


_VOCABULARY = InputVocabulary(
    "route_section",
    COMMON_METHODS | {"B3LYP/G"},
    {"B3LYP/G": "B3LYP", "PBE": "PBEPBE", "PBE0": "PBE1PBE", "M06-2X": "M062X"},
    def2_prefix="Def2",
)
_ACTION = {"sp": "SP", "gradient": "Force", "opt": "Opt", "freq": "Freq", "opt+freq": "Opt Freq"}


SOURCE = GaussianInputSource()


def input_keywords(
    *, method: str | None, basis_set: str | None, task: InputTask | None, **native: object
) -> str | None:
    request = input_request(_VOCABULARY, method=method, basis_set=basis_set, task=task, **native)
    if request is None:
        return None
    return f"#p {request.method}/{request.basis_set} {_ACTION[request.task]}"
