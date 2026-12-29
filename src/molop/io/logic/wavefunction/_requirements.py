"""Field declarations and dependency selection for Cube, Molden and WFN."""

from collections import UserList, deque
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

from molop.io.base_models.data_classes.comments import CommentContainer
from molop.io.base_models.data_classes.thermochemistry import ENERGY_FIELDS, Energies
from molop.io.base_models.DataClasses import GaussianBasis, GaussianBasisFunction, ScalarGrid
from molop.io.codecs._shared.export_diagnostics import StoredFields
from molop.io.codecs._shared.frame_data import atom_paths
from molop.io.codecs.writer_requirements import (
    ATOMS,
    COORDS,
    ORIENTED_COORDS,
    STATE,
    VIBRATIONS,
    WriterField,
    WriterMode,
)


_EXPANSION = (
    ATOMS,
    ORIENTED_COORDS,
    WriterField(
        "orbitals",
        ("wavefunction.basis", "wavefunction.coefficients", "wavefunction.nuclear_charges"),
        extra_paths=(
            *(
                f"wavefunction.basis.{key}"
                for key in GaussianBasis.model_fields
                if key != "functions"
            ),
            *(f"wavefunction.basis.functions.{key}" for key in GaussianBasisFunction.model_fields),
        ),
    ),
)
_OCCUPATIONS = WriterField("occupations", ("wavefunction.occupations",))
EXPANSION_ARRAYS = ("coefficients", "occupations", "nuclear_charges")
ORBITAL_FIELDS = (*_EXPANSION, _OCCUPATIONS)
_CENTERS = ("wavefunction.orientation", "wavefunction.ao_center_indices")
_CHANNELS = (*_CENTERS, "wavefunction.spins", "wavefunction.spin_resolved")
ORBITAL_METADATA = (*_CHANNELS, "wavefunction.orbital_kind")
DYNAMIC = object()


def stored_input(source: StoredFields, name: str) -> Any:
    """Distinguish a missing input from an unread property, including on slotted frames."""
    value = getattr(source, name, DYNAMIC)
    return None if value is DYNAMIC and not source.is_dynamic(name) else value


def stored_orientation(record: object, default: str = "source") -> object:
    if record is DYNAMIC:
        return "unknown"
    value = stored_input(StoredFields(record), "orientation")
    return default if value is None else value


def oriented_paths(
    source: StoredFields, paths: frozenset[str], orientation: object
) -> frozenset[str]:
    """Unknown orientation requires comparing both coordinate tables."""
    paths = atom_paths(source, paths)
    if not isinstance(orientation, str) or orientation == "unknown":
        return paths
    return paths - {"coords" if orientation == "standard" else "standard_coords"}


def _incomplete_expansion(record: StoredFields, paths: frozenset[str]) -> frozenset[str]:
    """Observe the fields that can affect an early missing-data failure."""
    missing = set()
    unchecked = set()
    for key in ("basis", *EXPANSION_ARRAYS):
        path = f"wavefunction.{key}"
        if path not in paths:
            continue
        value = stored_input(record, key)
        if value is DYNAMIC:
            return frozenset()
        if value is None:
            missing.add(path)
        elif key != "basis":
            if (isinstance(value, np.ndarray) and not value.size) or (
                isinstance(value, (tuple, list)) and not value
            ):
                missing.add(path)
            elif not isinstance(value, np.ndarray):
                # np.size can itself fail on ragged rows. Watch those
                # columns without also scanning unrelated numeric arrays.
                unchecked.add(path)
    return frozenset(missing | unchecked) if missing else frozenset()


def orbital_paths(source: StoredFields, paths: frozenset[str]) -> frozenset[str]:
    # Use the same basis fields as validated_wavefunction, without inspecting
    # unrelated arrays on a duck-typed expansion or any of its components.
    wf = stored_input(source, "wavefunction")
    if wf is None:
        return frozenset()
    if wf is not DYNAMIC and (early := _incomplete_expansion(StoredFields(wf), paths)):
        return early
    return oriented_paths(source, paths - {"wavefunction.basis"}, stored_orientation(wf))


def record_attributes(mode: WriterMode, record: str) -> tuple[str, ...]:
    """Attributes of a nested record needed for this specific output."""
    prefix = record + "."
    return tuple(
        path.removeprefix(prefix)
        for field in (*mode.required, *mode.optional)
        for path in field.attributes
        if path.startswith(prefix)
    )


def option_flag(options: Mapping[str, Any], key: str) -> bool | None:
    """Invalid flags are rejected before selecting any frame data."""
    value = options.get(key, False)
    return bool(value) if isinstance(value, (bool, np.bool_)) else None


DEFAULT_MAX_VALUES = 16_777_216
_GRID_PATHS = tuple(f"grid.{name}" for name in ScalarGrid.model_fields)
GRID_REQUIRED = ("origin", "axes", "values")
_COMMENT_PATHS = ("comments.text", "comments.source_format")
_CONTAINER_PATHS = ("comments.items.text", "comments.items.source_format")
_GRID_DETAILS = (*_GRID_PATHS, *_COMMENT_PATHS, *_CONTAINER_PATHS)
_SAMPLING = ("spacing", "padding", "origin", "axes", "shape")


def needs_field(options: Mapping[str, Any]) -> bool:
    """Sampling options without a field fail before looking for a stored grid."""
    return any(options.get(key) is not None for key in ("orbitals", *_SAMPLING)) or (
        options.get("max_values", DEFAULT_MAX_VALUES) != DEFAULT_MAX_VALUES
    )


def _comment_paths(source: StoredFields) -> tuple[str, ...]:
    """Only a pair of Cube comments can supply the title and loop order."""
    comments = stored_input(source, "comments")
    if comments is None:
        return ()
    container = isinstance(comments, CommentContainer)
    rows = stored_input(StoredFields(comments), "items") if container else comments
    fallback = _CONTAINER_PATHS if container else _COMMENT_PATHS
    if not isinstance(rows, (list, tuple)):
        return fallback
    prefix = "comments.items" if container else "comments"
    selected = []
    for i, row in enumerate(rows):
        fields = StoredFields(row)
        origin = stored_input(fields, "source_format")
        if origin is not None and not isinstance(origin, str):
            return fallback
        if origin == "cube":
            # A malformed row can fail even before the count is known.
            if fields.static("text") is None:
                return fallback
            selected.append(f"{prefix}.{i}.text")
    return tuple(selected) if len(selected) == 2 else ()


def stored_grid_selected(source: StoredFields, supplied: object) -> bool:
    """Recognize the same stored grid without loading a lazy property."""
    return supplied is None or supplied is getattr(source, "grid", None)


def _missing_grid_fields(grid: Any) -> frozenset[str]:
    # Before the required fields are present the writer never examines the
    # samples. Recompute presence on reuse, without loading custom mappings.
    if grid is DYNAMIC or (isinstance(grid, Mapping) and type(grid) is not dict):
        return frozenset()
    fields = StoredFields(grid)
    return frozenset(
        f"grid.{key}"
        for key in GRID_REQUIRED
        if (grid.get(key) if type(grid) is dict else stored_input(fields, key)) is None
    )


def _grid_data_paths(grid: object) -> tuple[str, ...]:
    # Mappings are checked for unknown keys. Attribute providers may contain
    # arbitrary metadata beyond the grid columns.
    return ("grid",) if isinstance(grid, Mapping) else _GRID_PATHS


def _grid_options(options: Mapping[str, Any]) -> frozenset[str]:
    if options.get("field") is not None:
        return frozenset()
    budget = frozenset({"max_values"}) if "max_values" in options else frozenset()
    grid = options.get("grid")
    if grid is None or needs_field(options):
        return budget
    return budget.union(_missing_grid_fields(grid) or _grid_data_paths(grid))


def _sampling_options(options: Mapping[str, Any]) -> frozenset[str]:
    # The presence of both keywords is a conflict, regardless of their data.
    if options.get("field") is None or options.get("grid") is not None:
        return frozenset()
    return frozenset(options)


def _grid_paths(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    if options.get("field") is not None or needs_field(options):
        return frozenset()
    supplied = options.get("grid")
    on_frame = stored_grid_selected(source, supplied)
    grid = stored_input(source, "grid") if supplied is None else supplied
    if grid is None:
        return frozenset()
    if missing := _missing_grid_fields(grid):
        return missing if supplied is None else frozenset()
    paths = paths.difference(_GRID_DETAILS, ("grid", "comments"))
    if supplied is None:
        paths = paths.union(_grid_data_paths(grid))
    if on_frame:
        paths = paths.union(_comment_paths(source))
    else:
        # An atom-free export needs evidence of an empty center table on
        # the original frame, even when the samples come from an option.
        atoms = getattr(source, "atoms", None)
        if atoms is None:
            atoms = getattr(source, "atom_symbols", None)
        if not (
            (isinstance(atoms, (list, tuple)) and len(atoms))
            or (isinstance(atoms, np.ndarray) and atoms.size)
        ):
            paths = paths | {"grid.nuclear_charges"}

    if isinstance(grid, dict):
        orientation = dict.get(grid, "orientation")
        charges = dict.get(grid, "nuclear_charges")
    elif isinstance(grid, Mapping):
        # Do not invoke a custom mapping's accessors to inspect its layout.
        return oriented_paths(source, paths, "unknown")
    else:
        orientation = stored_orientation(grid)
        charges = getattr(StoredFields(grid), "nuclear_charges", None)
    if charges is not None:
        paths = paths - {"wavefunction.nuclear_charges"}
    return oriented_paths(source, paths, "source" if orientation is None else orientation)


CUBE_GRID = WriterMode(
    "grid",
    (ATOMS, ORIENTED_COORDS, WriterField("grid", ("grid",)).accepting("grid")),
    (WriterField("metadata", ("comments", "wavefunction.nuclear_charges")),),
    extra_paths=_GRID_DETAILS,
    dependencies=_grid_paths,
    option_dependencies=_grid_options,
)


@dataclass(frozen=True, slots=True)
class _SamplePaths:
    field: str

    def __call__(
        self, source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
    ) -> frozenset[str]:
        selected = options.get("field")
        if (
            not isinstance(selected, str)
            or selected != self.field
            or options.get("grid") is not None
        ):
            return frozenset()
        indices = options.get("orbitals")
        if (indices is not None) != (self.field == "orbital"):
            return frozenset()
        if (isinstance(indices, (list, tuple)) and not indices) or (
            isinstance(indices, np.ndarray) and (indices.ndim != 1 or not indices.size)
        ):
            return frozenset()
        wf = StoredFields(getattr(source, "wavefunction", None))
        orientation = getattr(wf, "orientation", None)
        if isinstance(orientation, str) and orientation == "unknown":
            # Unlike orbital files, sampling cannot fall back to comparing
            # the two geometries. It rejects an unknown orientation first.
            paths -= ATOMS.paths | ORIENTED_COORDS.paths | {"multiplicity"}
        if self.field == "spin_density":
            # Multiplicity only gates the implicit closed-shell case. Beta labels
            # also identify explicit channels on records without spin_resolved.
            spins = getattr(wf, "spins", None)
            if (
                isinstance(spins, (tuple, list))
                and spins
                and (
                    getattr(wf, "spin_resolved", None) is True
                    or any(isinstance(label, str) and label == "beta" for label in spins)
                )
            ):
                paths = paths - {"multiplicity"}
        return orbital_paths(source, paths)


FIELD_REQUIREMENTS = {
    "orbital": WriterMode(
        "orbital",
        _EXPANSION,
        (WriterField("metadata", _CENTERS),),
        required_args=("field", "orbitals"),
        extra_args=(*_SAMPLING, "max_values"),
        option_dependencies=_sampling_options,
        dependencies=_SamplePaths("orbital"),
    ),
    "electron_density": WriterMode(
        "density",
        ORBITAL_FIELDS,
        (WriterField("metadata", _CHANNELS),),
        required_args=("field",),
        extra_args=(*_SAMPLING, "max_values"),
        option_dependencies=_sampling_options,
        dependencies=_SamplePaths("electron_density"),
    ),
    "spin_density": WriterMode(
        "spin",
        ORBITAL_FIELDS,
        (WriterField("metadata", (*_CHANNELS, "multiplicity")),),
        required_args=("field",),
        extra_args=(*_SAMPLING, "max_values"),
        option_dependencies=_sampling_options,
        dependencies=_SamplePaths("spin_density"),
    ),
}
CUBE_MODES = (CUBE_GRID, *FIELD_REQUIREMENTS.values())


def _molden_geometry_paths(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    if option_flag(options, "structure_only") and option_flag(options, "occupied_only") is False:
        return atom_paths(source, paths)
    return frozenset()


def _molden_orbital_paths(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    if (
        option_flag(options, "structure_only") is not False
        or option_flag(options, "occupied_only") is None
    ):
        return frozenset()
    # A partial expansion must be repaired, never replaced with normal modes.
    return orbital_paths(source, paths)


def has_coefficients(rows: Any) -> bool:
    return rows is not None and any(row is not None for row in rows)


def _has_rows(column: Any) -> bool | None:
    """Only narrow a missing-column failure when its counterpart has a length."""
    if column is DYNAMIC:
        return None
    try:
        return column is not None and len(column) > 0
    except TypeError:
        # A scalar changes the selector's failure before the missing check.
        return None


def _molden_vibration_paths(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    if (
        option_flag(options, "structure_only") is not False
        or option_flag(options, "occupied_only") is not False
        or getattr(source, "wavefunction", None) is not None
    ):
        return frozenset()
    # Only the presence of any MO vector blocks the vibration fallback. The
    # selected path set changes if such a row appears or disappears.
    vibrations = stored_input(source, "vibrations")
    orbitals = StoredFields(getattr(source, "molecular_orbitals", None))
    rows = getattr(orbitals, "coefficients", None)
    if (
        rows is None
        or isinstance(rows, (tuple, list, UserList, deque))
        or (isinstance(rows, np.ndarray) and rows.ndim)
    ):
        if vibrations is None or has_coefficients(rows):
            return frozenset()
        paths = paths - {"molecular_orbitals.coefficients"}
    fields = StoredFields(vibrations)
    if vibrations is not DYNAMIC:
        modes = _has_rows(stored_input(fields, "vibration_modes"))
        frequencies = _has_rows(stored_input(fields, "frequencies"))
        selectors = {"molecular_orbitals.coefficients", "vibrations.orientation"}
        if modes is False and frequencies is False:
            # The selector inspects rows before looking for modes. An invalid
            # scalar can change the error even on a frame without vibrations.
            return paths & selectors
        if modes and frequencies is False:
            # A mode with no frequency always fails before displacement
            # validation. Its amplitudes cannot affect the missing field.
            return paths & (selectors | {"vibrations.frequencies"})
        if frequencies and modes is False:
            # Frequency-only fallback also checks for a matching geometry.
            paths &= (
                selectors | {"vibrations.vibration_modes"} | ATOMS.paths | ORIENTED_COORDS.paths
            )
    return oriented_paths(source, paths, stored_orientation(vibrations, "unknown"))


MOLDEN_ORBITALS = WriterMode(
    "orbitals",
    ORBITAL_FIELDS,
    (
        STATE,
        WriterField("energies", ("wavefunction.energies",)),
        WriterField("metadata", (*ORBITAL_METADATA, "wavefunction.symmetries")),
    ),
    extra_args=("occupied_only",),
    dependencies=_molden_orbital_paths,
)
MOLDEN_VIBRATIONS = WriterMode(
    "modes",
    (ATOMS, ORIENTED_COORDS, VIBRATIONS),
    (
        STATE,
        WriterField(
            "metadata",
            (
                "vibrations.orientation",
                "vibrations.normalization",
                "vibrations.mass_weighting",
                "vibrations.axis_order",
                "vibrations.atom_order",
                "vibrations.source_mode_indices",
                "vibrations.IR_intensities",
                "vibrations.raman_activities",
            ),
        ),
    ),
    extra_paths=("molecular_orbitals.coefficients",),
    dependencies=_molden_vibration_paths,
)
MOLDEN_GEOMETRY = WriterMode(
    "geometry",
    (ATOMS, COORDS),
    (STATE,),
    required_args=("structure_only",),
    dependencies=_molden_geometry_paths,
)
MOLDEN_MODES = (MOLDEN_ORBITALS, MOLDEN_VIBRATIONS, MOLDEN_GEOMETRY)


_ENERGY_PATHS = tuple(f"energies.{name}" for name in ENERGY_FIELDS)


def _wfn_paths(
    source: StoredFields, options: Mapping[str, Any], paths: frozenset[str]
) -> frozenset[str]:
    if option_flag(options, "occupied_only") is None:
        return frozenset()
    paths = orbital_paths(source, paths).difference(_ENERGY_PATHS)
    if "energies.total_energy" not in paths:
        return paths
    energies = getattr(source, "energies", None)
    if not isinstance(energies, Energies):
        return paths  # A frame may carry a directly stored energies.total_energy.
    # Inspect the inputs of the native property in its own priority order.
    paths = paths - {"energies.total_energy"}
    fields = StoredFields(energies)
    for name in ENERGY_FIELDS:
        if getattr(fields, name, None) is not None:
            return paths | {f"energies.{name}"}
    return paths


WFN = WriterMode(
    "orbitals",
    ORBITAL_FIELDS,
    (
        STATE,
        WriterField(
            "energies",
            ("wavefunction.energies", "energies.total_energy", "wavefunction.virial_ratio"),
        ),
        WriterField("metadata", ORBITAL_METADATA),
    ),
    extra_args=("occupied_only",),
    extra_paths=_ENERGY_PATHS,
    dependencies=_wfn_paths,
)
WFN_MODES = (WFN,)
