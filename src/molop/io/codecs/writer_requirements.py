"""Frame data and keyword arguments consumed by a writer.

Writers check their own projections. Looking up every possible attribute on
the original frame here could trigger graph reconstruction, load a large grid,
or require Cartesian positions for a native geometry reference.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, replace
from typing import Any

from molop.io.codecs._shared.export_diagnostics import StoredFields


@dataclass(frozen=True, slots=True)
class WriterField:
    """One group of frame attributes, with alternative representations and overrides.

    Each tuple of paths describes one representation. Paths are relative to
    the frame. An empty primary tuple denotes data supplied entirely by arguments.
    Each group of arguments can supply the whole field. Individual matching
    names can also fill gaps, e.g. charge=0 on a frame with multiplicity.
    """

    name: str
    attributes: tuple[str, ...]
    alternatives: tuple[tuple[str, ...], ...] = ()
    argument_groups: tuple[tuple[str, ...], ...] = ()
    # Inputs to validation or inference, never extra requirements for the caller.
    extra_paths: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        for group in (*self.alternatives, *self.argument_groups):
            if not group or len(set(group)) != len(group):
                raise ValueError(f"Invalid alternative for writer field {self.name}")

    @property
    def arguments(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(key for group in self.argument_groups for key in group))

    @property
    def representations(self) -> tuple[tuple[str, ...], ...]:
        return (self.attributes, *self.alternatives)

    @property
    def paths(self) -> frozenset[str]:
        return frozenset(self.extra_paths).union(*self.representations)

    def _supplied(self, options: Mapping[str, object]) -> set[str] | None:
        """None means the caller supplied an entire representation."""
        supplied: set[str] = set()
        for group in self.argument_groups:
            values = {key for key in group if options.get(key) is not None}
            if len(values) == len(group):
                return None
            supplied.update(values)
        return supplied

    def accepting(self, *names: str) -> WriterField:
        """Declare another set of options that together can supply this field."""
        return replace(self, argument_groups=(*self.argument_groups, names))

    def missing(
        self, data: Mapping[str, object], options: Mapping[str, object] | None = None
    ) -> tuple[str, ...]:
        """Check normalized paths. Zero, False and empty but valid arrays are values."""

        supplied = self._supplied(options or {})
        if supplied is None:
            return ()

        def present(key: str) -> bool:
            return data.get(key) is not None or key in supplied

        missing = tuple(key for key in self.attributes if not present(key))
        if missing and any(all(map(present, group)) for group in self.alternatives):
            return ()
        return missing


@dataclass(frozen=True, slots=True)
class WriterMode:
    """One way to write a format, shared by the file and frame interfaces."""

    name: str
    required: tuple[WriterField, ...]
    optional: tuple[WriterField, ...] = ()
    required_args: tuple[str, ...] = ()
    extra_args: tuple[str, ...] = ()
    aliases: tuple[tuple[str, str], ...] = ()
    graph_when: Callable[[Mapping[str, object]], bool] | None = None
    extra_paths: tuple[str, ...] = ()
    dependencies: (
        Callable[[StoredFields, Mapping[str, Any], frozenset[str]], Iterable[str]] | None
    ) = None
    # Paths relative to mutable keyword values, e.g. "grid.values". The
    # default observes every supplied argument. This projection is shared
    # across the batch, so it must not depend on an individual frame.
    option_dependencies: Callable[[Mapping[str, Any]], Iterable[str]] | None = None

    def __post_init__(self) -> None:
        names = self.required_fields + self.optional_fields
        if len(set(names)) != len(names):
            raise ValueError(f"Duplicate field in writer mode {self.name}")
        if set(self.required_args).intersection(self.extra_args):
            raise ValueError(f"Conflicting arguments in writer mode {self.name}")
        if len(dict(self.aliases)) != len(self.aliases):
            raise ValueError(f"Duplicate argument alias in writer mode {self.name}")
        for alias, key in self.aliases:
            if key not in self.allowed_args or alias in self.allowed_args:
                raise ValueError(f"Invalid writer alias {alias} for {key}")

    @property
    def required_fields(self) -> tuple[str, ...]:
        return tuple(field.name for field in self.required)

    @property
    def optional_fields(self) -> tuple[str, ...]:
        return tuple(field.name for field in self.optional)

    @property
    def field_groups(self) -> tuple[tuple[str, tuple[WriterField, ...]], ...]:
        """Expose the same field groups to the matrix and to prepared exports."""
        return (("required", self.required), ("optional", self.optional))

    @property
    def paths(self) -> frozenset[str]:
        """All candidate inputs, before applying options or selecting a representation."""
        return frozenset(self.extra_paths).union(
            *(field.paths for _, fields in self.field_groups for field in fields)
        )

    def dependency_paths(self, source: StoredFields, options: Mapping[str, Any]) -> frozenset[str]:
        """Resolve live inputs without loading properties or validating a second time.

        A conditional writer can narrow its paths using the same selectors as
        its projection. Re-evaluate these selectors on reuse so an absent field
        or a higher-priority alternative can change the selected mode.
        """
        if self.dependencies is not None:
            selected = self.dependencies(source, options, self.paths)
            return frozenset((selected,)) if isinstance(selected, str) else frozenset(selected)
        values = self._canonical(options)
        paths = set(self.extra_paths)
        for _, fields in self.field_groups:
            for field in fields:
                supplied = field._supplied(values)
                if supplied is not None:
                    paths.update(field.paths - supplied)
        return frozenset(paths)

    @property
    def optional_args(self) -> tuple[str, ...]:
        overrides = (
            name
            for field in (*self.required, *self.optional)
            for name in field.arguments
            if name not in self.required_args
        )
        return tuple(dict.fromkeys((*overrides, *self.extra_args)))

    @property
    def allowed_args(self) -> tuple[str, ...]:
        """Canonical format-specific options, excluding common dispatch arguments."""
        return self.required_args + self.optional_args

    def _canonical(self, options: Mapping[str, object]) -> Mapping[str, object]:
        if not self.aliases:
            return options
        names = dict(self.aliases)
        return {names.get(key, key): value for key, value in options.items() if value is not None}

    def missing_args(self, options: Mapping[str, object]) -> tuple[str, ...]:
        values = self._canonical(options)
        return tuple(key for key in self.required_args if values.get(key) is None)

    def missing_fields(
        self,
        data: Mapping[str, object],
        options: Mapping[str, object] | None = None,
        *,
        groups: tuple[str, ...] | None = None,
    ) -> tuple[str, ...]:
        """Check a writer's resolved fields, optionally just the current validation stage.

        The writer resolves native sections, defaults and units and passes a
        flat mapping of paths. It can check positions separately from orbitals,
        for example, once it knows the coordinate orientation.
        """
        if options is not None:
            options = self._canonical(options)
        return tuple(
            key
            for field in self.required
            if groups is None or field.name in groups
            for key in field.missing(data, options)
        )


def declared_modes(writer: object) -> tuple[WriterMode, ...]:
    """Read an opt-in declaration on a writer or its shared renderer class."""
    return tuple(getattr(writer, "writer_requirements", ()) or ())


def requests_graph(modes: tuple[WriterMode, ...], options: Mapping[str, object]) -> bool:
    """Use the same conditional graph request for prewarming and rendering."""
    return any(mode.graph_when is not None and mode.graph_when(options) for mode in modes)


ATOMS = WriterField("atoms", ("atoms",), alternatives=(("atom_symbols",),))
COORDS = WriterField("coords", ("coords",))
ORIENTED_COORDS = WriterField("coords", ("coords",), alternatives=(("standard_coords",),))
STATE = WriterField("state", ("charge", "multiplicity"))
BOND_PROPERTIES = ("formal_charges", "formal_num_radicals")
GRAPH = WriterField(
    "graph",
    ("rdmol",),
    alternatives=(
        ("omol",),
        ("atoms", "bonds", *BOND_PROPERTIES),
        ("atom_symbols", "bonds", *BOND_PROPERTIES),
    ),
    extra_paths=(
        "cell",
        "pbc",
        "periodic_bonds.image_shift",
        "topology_reconstruction_status",
        "topology_reconstruction_diagnostics.code",
        "topology_reconstruction_diagnostics.message",
        "topology_reconstruction_backend",
        "topology_reconstruction_failure_policy",
        "topology_make_dative_bonds",
        "topology_make_stereochemistry",
        "__pydantic_private__._rdmol",
    ),
)
CELL = WriterField("cell", ("cell",))
PBC = WriterField("pbc", ("pbc",), alternatives=(("cell.pbc",),))
VIBRATIONS = WriterField("vibrations", ("vibrations.frequencies", "vibrations.vibration_modes"))
