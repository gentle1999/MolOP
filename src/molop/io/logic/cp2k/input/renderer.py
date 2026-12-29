"""Render explicit CP2K input while keeping unselected settings on the source."""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, replace
from math import isfinite
from typing import Any, cast

import numpy as np
from pydantic import TypeAdapter

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell, _validate_pbc
from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_types import WriterPlan
from molop.io.codecs._export.records import render_records
from molop.io.codecs._shared.frame_data import borrowed_cartesian_positions
from molop.io.codecs.writer_requirements import STATE, WriterMode
from molop.io.logic.cp2k.input._requirements import (
    CELL_AXES,
    COORD_CONTROLS,
    TEMPLATE,
    changed_kind,
    missing_controls,
)
from molop.io.logic.cp2k.input.frame_parsers._geometry import (
    _cell,
    _element,
    _kinds,
    _length_scale,
    _repetitions,
)
from molop.io.logic.cp2k.input.locators import Section
from molop.io.logic.qm.periodic_writer import (
    CellInput,
    periodic_export_structure,
    periodic_sites,
    positions_agree,
)
from molop.io.logic.qm.render_geometry import integer, position_values
from molop.structure.utils import pt
from molop.utils.types import PintArrayNx3


CP2K_TEMPLATE_PBC_NOTE = (
    "Unknown cell periodicity. CP2K defaults to XYZ. Set PERIODIC before running."
)


# The &XC_FUNCTIONAL section parameter accepts shortcuts, not arbitrary LibXC IDs.
_FUNCTIONALS = {
    "B3LYP",
    "PBE0",
    "BLYP",
    "BP",
    "PADE",
    "LDA",
    "PBE",
    "TPSS",
    "HCTH120",
    "OLYP",
    "BEEFVDW",
}
_AXES = ("X", "Y", "Z")
_SPIN = ("UKS", "UNRESTRICTED_KOHN_SHAM", "LSD", "SPIN_POLARIZED")
_ABSENT = object()
_SECTIONS = TypeAdapter(list[Section])


@dataclass(slots=True)
class _SavedFields:
    """Supply unduplicated CP2K fields without touching the source or copying site arrays."""

    source: Any
    saved: dict[str, Any]

    def __getattr__(self, name: str) -> Any:
        return self.saved[name] if name in self.saved else getattr(self.source, name)


def cp2k_source(source: Any, *, overrides: Mapping[str, Any] | None = None) -> Any:
    """Recover omitted attributes from saved sections before stripping or editing controls."""
    if isinstance(source, _SavedFields):
        return source
    controls = getattr(source, "cp2k_sections", None)
    if controls is not None and (
        not isinstance(controls, (list, tuple))
        or not all(isinstance(item, Section) for item in controls)
    ):
        # A projected model_dump contains section mappings, not dataclass instances.
        controls = _SECTIONS.validate_python(controls)
    # A provider may compute its sections on demand. Keep that one result
    # for both branch selection and preparation, including an empty result.
    attributes: dict[str, Any] = {"cp2k_sections": controls}
    resolved = _SavedFields(source, attributes)
    if not controls:
        return resolved
    root = Section("ROOT", children=list(controls))
    if not root.sections("FORCE_EVAL"):
        raise MissingExportData("Saved CP2K controls require a FORCE_EVAL section", "cp2k_sections")
    evaluation = root.section("FORCE_EVAL", required=True)
    missing = missing_controls(source, overrides)
    if not missing:
        return resolved
    subsystem = evaluation.section("SUBSYS")
    if missing.intersection(("cell", "pbc")):
        box = subsystem.section("CELL")
        cell, axes = _cell(box)
        if "cell" in missing and cell is not None:
            attributes["cell"] = cell.vectors * _repetitions(box)[:, None]
        if "pbc" in missing and axes is not None:
            attributes["pbc"] = axes
    if missing.intersection(("kind_labels", "coordinate_suffixes")):
        sites = [
            row
            for row in subsystem.section("COORD").records
            if row[0].upper() not in COORD_CONTROLS
        ]
        if "kind_labels" in missing:
            attributes["kind_labels"] = [row[0] for row in sites]
        if "coordinate_suffixes" in missing:
            attributes["coordinate_suffixes"] = [row[1:] for row in sites]
    settings = root.section("GLOBAL")
    dft = evaluation.section("DFT")
    if "run_type" in missing and (run := settings.scalar("RUN_TYPE")):
        attributes["run_type"] = run
    if "project_name" in missing and (project := settings.scalar("PROJECT_NAME", "PROJECT")):
        attributes["project_name"] = project
    if "charge" in missing and (charge := dft.scalar("CHARGE")):
        attributes["charge"] = int(charge)
    if "multiplicity" in missing and (spin := dft.scalar("MULTIPLICITY", "MULTIP")) and int(spin):
        attributes["multiplicity"] = int(spin)
    return resolved


def _word(value: str, field: str, *, spaces: bool = False) -> str:
    if (
        not isinstance(value, str)
        or not value.strip()
        or not value.isprintable()
        or value.startswith(("@", "&"))
        or value.endswith("\\")
        or "$" in value
        or (not spaces and any(c in value for c in "\t !#\"'"))
    ):
        raise ValueError(f"Invalid CP2K {field} value {value!r}")
    return value


def _quote(token: str) -> str:
    if (
        not isinstance(token, str)
        or not token.isprintable()
        or "$" in token
        or token.endswith("\\")
    ):
        raise ValueError(f"Invalid CP2K token {token!r}")
    if token and not any(c in token for c in " !#,=\"'"):
        return token
    for delimiter in ('"', "'"):
        if delimiter not in token:
            return f"{delimiter}{token}{delimiter}"
    raise ValueError(f"Cannot quote CP2K token {token!r}")


def _control_view(section: Section, *, shared: bool) -> Section:
    """Isolate edited section headers and child lists, borrowing immutable records."""
    return replace(
        section,
        # Leading comments and whitespace can shift otherwise identical
        # shared controls. Only FORCE_EVAL uses offsets to detect absence.
        start=-1 if shared else section.start,
        children=[_control_view(child, shared=shared) for child in section.children],
        # KIND is the only section whose existing records are edited in place.
        records=list(section.records) if section.name == "KIND" else section.records,
    )


def _prepare_section(section: Section) -> None:
    """Check the tokens without allocating a parallel tree of quoted records."""
    _word(section.name, "section name")
    for token in section.arguments:
        _quote(token)
    for row in section.records:
        if not row or row[0].startswith(("&", "@")):
            raise ValueError("Invalid CP2K keyword record")
        for token in row:
            _quote(token)
    for child in section.children:
        _prepare_section(child)


@dataclass(frozen=True, slots=True)
class _Geometry:
    """Keep site coordinates numeric until the selected evaluation is rendered."""

    section: Section
    cell: Section
    vectors: np.ndarray | None
    positions: PintArrayNx3
    scale: float | None
    atoms: Sequence[int]
    labels: Sequence[str] | None
    suffixes: Sequence[Sequence[str]] | None

    def records(self, section: Section) -> Iterator[tuple[str, ...]]:
        if section is self.cell and self.vectors is not None:
            # Keep the three vectors immediately before the PERIODIC directive.
            index = len(section.records) - int(bool(section.scalar("PERIODIC")))
            yield from section.records[:index]
            for axis, vector in zip("ABC", self.vectors, strict=True):
                yield (axis, *_numbers(vector))
            yield from section.records[index:]
            return
        if section is not self.section:
            yield from section.records
            return

        # A replacement cell may make the original SCALED convention lossy.
        # In that case drop both UNIT and SCALED and write Cartesian angstrom.
        cartesian = position_values(self.positions)
        positions = self._converted_positions(cartesian)
        if positions is not None:
            yield from section.records
        else:
            positions = cartesian
        for i, (atom, point) in enumerate(zip(self.atoms, positions, strict=True)):
            label = self.labels[i] if self.labels is not None else pt.GetElementSymbol(atom)
            tail = self.suffixes[i] if self.suffixes is not None else ()
            yield (label, *_numbers(point), *tail)

    def _converted_positions(self, positions: np.ndarray) -> np.ndarray | None:
        if self.scale == 1.0:
            return positions
        with np.errstate(over="ignore", invalid="ignore", under="ignore"):
            if self.scale is None:
                assert self.vectors is not None
                converted = np.linalg.solve(self.vectors.T, positions.T).T
                restored = converted @ self.vectors
            else:
                converted = positions / self.scale
                restored = converted * self.scale
        return converted if positions_agree(positions, restored) else None


def _lines(
    section: Section, indent: str = "", *, template: bool = False, geometry: _Geometry | None = None
) -> Iterator[str]:
    name = section.name
    yield " ".join([f"{indent}&{name}", *map(_quote, section.arguments)])
    if template and name == "CELL" and not section.scalar("PERIODIC"):
        yield f"{indent}  ! {CP2K_TEMPLATE_PBC_NOTE}"
    records = geometry.records(section) if geometry is not None else section.records
    for row in records:
        yield indent + "  " + " ".join(map(_quote, row))
    for child in section.children:
        yield from _lines(child, indent + "  ", template=template, geometry=geometry)
    yield f"{indent}&END {name}"


def _ensure(parent: Section, name: str, *arguments: str) -> Section:
    if parent.sections(name):
        return parent.section(name)
    section = Section(name, arguments=arguments)
    parent.children.append(section)
    return section


def _set(parent: Section, key: str, value: str, *aliases: str) -> None:
    parent.records = [row for row in parent.records if row[0].upper() not in (key, *aliases)]
    parent.records.append((key, value))


def _numbers(values: Sequence[float] | np.ndarray) -> tuple[str, ...]:
    if not all(map(isfinite, values)):
        raise ValueError("Non-finite CP2K geometry")
    return tuple(str(float(v)).removesuffix(".0") for v in values)


def _periodic(axes: tuple[bool, bool, bool]) -> str:
    return "".join(axis for axis, on in zip(_AXES, axes, strict=True) if on) or "NONE"


def _boundaries(
    evaluation: Section, box: Section, old_axes: Any, axes: tuple[bool, bool, bool]
) -> None:
    """Keep independent reference cells and non-default electrostatics explicit."""
    new = _periodic(axes)
    if (
        box.sections("CELL_REF")
        and box.section("CELL_REF").scalar("PERIODIC", default="XYZ").upper() != new
    ):
        raise ValueError("Changing pbc conflicts with the CP2K CELL_REF periodicity")
    if not evaluation.sections("DFT"):
        return
    dft = evaluation.section("DFT")
    if not dft.sections("POISSON") and all(axes):
        return
    poisson = _ensure(dft, "POISSON")
    electrostatic = poisson.scalar("PERIODIC").upper()
    if (
        electrostatic
        and electrostatic != new
        and (old_axes is None or electrostatic != _periodic(old_axes))
    ):
        raise ValueError("Cannot overwrite independent CP2K POISSON periodicity")
    solver = poisson.scalar("POISSON_SOLVER", "POISSON", "PSOLVER", default="PERIODIC").upper()
    if solver not in {"PERIODIC", "ANALYTIC"} and electrostatic != new:
        raise ValueError(f"Changing pbc requires reviewing the CP2K POISSON solver {solver}")
    _set(poisson, "PERIODIC", new)
    if solver in {"PERIODIC", "ANALYTIC"}:
        _set(
            poisson, "POISSON_SOLVER", "PERIODIC" if all(axes) else "ANALYTIC", "POISSON", "PSOLVER"
        )


def _geometry(
    frame: Any,
    evaluation: Section,
    *,
    mode: WriterMode,
    cell: CellInput | None,
    pbc: tuple[bool, bool, bool] | None,
) -> tuple[dict[str, tuple[str, int]], _Geometry]:
    subsystem = _ensure(evaluation, "SUBSYS")
    inherit_axes = pbc is None and not isinstance(cell, PeriodicCell)
    original = getattr(frame, "cell", None) if cell is None or inherit_axes else None
    box_input = original if cell is None else cell
    data = {"cell": original}
    if inherit_axes and not (isinstance(original, PeriodicCell) and original.pbc is not None):
        data["pbc"] = getattr(frame, "pbc", None)
    axes = _validate_pbc(CELL_AXES.resolve(data, {"cell": cell, "pbc": pbc}))
    if "cell" not in mode.required_fields and box_input is None:
        atoms, raw = periodic_sites(frame, mode)
        positions = borrowed_cartesian_positions(raw)
        vectors = None
    else:
        structure = periodic_export_structure(frame, mode, cell=box_input, pbc=axes)
        # Retaining a box in a saved job also requires known boundaries.
        if mode is not TEMPLATE and CELL_AXES.missing({"cell": structure.cell}):
            raise MissingExportData(
                "CP2K requires explicit pbc for a cell",
                "pbc",
                hint="Specify pbc=(x, y, z) or use structure_only=True for a geometry template.",
            )
        atoms = structure.atoms
        positions = structure.coords
        vectors = structure.cell.vectors.m_as("angstrom")
    if positions.shape != (len(atoms), 3) or not all(atoms):
        raise ValueError("CP2K requires one position per real atom")
    names = getattr(frame, "kind_labels", None)
    if isinstance(names, (str, bytes, Mapping, set)):
        raise ValueError("CP2K kind_labels must be an ordered sequence of labels")
    labels = names if names is not None and len(names) else None
    suffixes = getattr(frame, "coordinate_suffixes", None)
    if suffixes is not None and not len(suffixes):
        suffixes = None
    if any(col is not None and len(col) != len(atoms) for col in (labels, suffixes)):
        raise ValueError("CP2K kinds and coordinate tags must match the atom count")
    if suffixes is not None:
        for row in suffixes:
            if isinstance(row, (str, bytes)):
                raise ValueError("CP2K coordinate_suffixes must be given as rows of tokens")
            for token in row:
                _quote(token)

    box = subsystem.section("CELL")
    old_cell, old_axes = _cell(box)
    if vectors is None and old_cell is not None:
        raise MissingExportData("A CP2K cell was removed. Supply a replacement cell.", "cell")
    if vectors is not None or axes is not None:
        box = _ensure(subsystem, "CELL")
        if vectors is not None:
            # SCALED coordinates refer to the cell before MULTIPLE_UNIT_CELL.
            # Explicit vectors in angstrom also work in readers that only
            # support the restart-file form, without ABC or angle keywords.
            vectors = vectors / _repetitions(box)[:, None]
            box.records = [
                row
                for row in box.records
                if row[0].upper() not in {"A", "B", "C", "ABC", "ALPHA_BETA_GAMMA", "ANGLES"}
            ]
            if not np.isfinite(vectors).all():
                raise ValueError("Non-finite CP2K geometry")
        if axes is not None:
            if axes != old_axes:
                _boundaries(evaluation, box, old_axes, axes)
            _set(box, "PERIODIC", _periodic(axes))

    # A restart's full inline geometry supersedes its initial XYZ file.
    # Leaving the reference in place would make CP2K try to open it again.
    topology = subsystem.section("TOPOLOGY")
    if topology.scalar("COORD_FILE_FORMAT", "COORDINATE").upper() == "XYZ":
        topology.records = [
            row
            for row in topology.records
            if row[0].upper()
            not in {"COORD_FILE_NAME", "COORD_FILE", "COORD_FILE_FORMAT", "COORDINATE"}
        ]
    coords = _ensure(subsystem, "COORD")
    controls = [row for row in coords.records if row[0].upper() in COORD_CONTROLS]
    count = len(coords.records) - len(controls)
    if count and count != len(atoms):
        raise ValueError("Changed CP2K kind assignment requires corresponding KIND controls")
    known = _kinds(subsystem) if count else {}
    prior = (row[0] for row in coords.records if row[0].upper() not in COORD_CONTROLS)
    kinds: dict[str, tuple[str, int]] = {}
    assignments = dict.fromkeys(atoms) if labels is None and not count else atoms
    for i, atom in enumerate(assignments):
        label = labels[i] if labels is not None else pt.GetElementSymbol(atom)
        key = _word(label, "kind").upper()
        if key in COORD_CONTROLS:
            raise ValueError(f"Reserved CP2K kind label {label!r}")
        if count and next(prior).upper() != key and key not in known:
            raise ValueError("Changed CP2K kind assignment requires corresponding KIND controls")
        if kinds.setdefault(key, (label, atom))[1] != atom:
            raise ValueError(f"CP2K kind {label} names multiple elements")
    coords.records = controls
    scale = None
    if coords.enabled("SCALED"):
        if vectors is None:
            raise MissingExportData("CP2K scaled coordinates require a cell", "cell")
    else:
        scale = _length_scale(coords.scalar("UNIT", default="angstrom"))
    return kinds, _Geometry(coords, box, vectors, positions, scale, atoms, labels, suffixes)


def _assignment(
    option: str | Mapping[str, str] | None,
    field: str,
    label: str,
    symbol: str,
) -> str | None:
    if option is None:
        return None
    if isinstance(option, Mapping):
        entries = {_word(k, field).upper(): v for k, v in option.items()}
        if len(entries) != len(option):
            raise ValueError(f"Duplicate CP2K {field} mapping keys")
        option = entries.get(label.upper(), entries.get(symbol.upper()))
        if option is None:
            raise MissingExportData(f"Missing CP2K {field} for kind {label}", field)
    return _word(option, field)


def _write_kinds(
    subsystem: Section,
    assignments: dict[str, tuple[str, int]],
    *,
    basis_set: str | Mapping[str, str] | None,
    potential: str | Mapping[str, str] | None,
    native: bool,
) -> None:
    kinds = _kinds(subsystem)
    for key, (label, n) in assignments.items():
        symbol = pt.GetElementSymbol(n)
        kind = kinds.get(key)
        if kind is not None and _element(label, kind) != n:
            raise ValueError(f"CP2K kind {label} conflicts with the current atom")
        if kind is None:
            if native and basis_set is None and potential is None:
                if _element(label, None) != n:
                    raise ValueError(f"CP2K kind {label} conflicts with the current atom")
                continue
            kind = Section("KIND", arguments=(label,), records=[("ELEMENT", symbol)])
            subsystem.children.append(kind)
        if basis := _assignment(basis_set, "basis_set", label, symbol):
            orbital = [
                i
                for i, row in enumerate(kind.records)
                if row[0].upper() == "BASIS_SET" and (len(row) == 2 or row[1].upper() == "ORB")
            ]
            if len(orbital) > 1:
                raise ValueError(f"Cannot override multiple orbital basis sets for kind {label}")
            if orbital:
                i = orbital[0]
                kind.records[i] = (*kind.records[i][:-1], basis)
            else:
                kind.records.append(("BASIS_SET", basis))
        if pseudopotential := _assignment(potential, "potential", label, symbol):
            _set(kind, "POTENTIAL", pseudopotential)


def _electronic_state(
    frame: Any,
    *,
    charge: int | None,
    multiplicity: int | None,
    atomic_sum: int,
    structure_only: bool,
) -> tuple[int | None, int | None]:
    """Retain native settings and distinguish standalone defaults from unknown values."""
    q = getattr(frame, "charge", 0) if charge is None else charge
    mult = getattr(frame, "multiplicity", _ABSENT) if multiplicity is None else multiplicity
    missing = STATE.missing({"charge": q, "multiplicity": mult})
    if missing and not structure_only:
        raise MissingExportData(
            "Unknown CP2K electronic state: " + ", ".join(missing),
            *missing,
            hint="Supply the missing electronic settings or use structure_only=True.",
        )
    q = integer(q, "charge") if q is not None else None
    if mult is _ABSENT:
        mult = 1 + (atomic_sum - q) % 2 if q is not None else None
    if mult is not None:
        mult = integer(mult, "multiplicity", positive=True)
    return q, mult


def _dft(
    section: Section,
    *,
    method: str | None,
    basis_set_file: str | None,
    potential_file: str | None,
    charge: int | None,
    multiplicity: int | None,
    atomic_sum: int,
    native: bool,
) -> None:
    old_charge = int(section.scalar("CHARGE", default="0"))
    if charge is not None and (not native or old_charge != charge):
        _set(section, "CHARGE", str(charge))
    spin = int(section.scalar("MULTIPLICITY", "MULTIP", default="0"))
    if multiplicity is not None and (
        not native
        or charge != old_charge
        or (spin or 1 + (atomic_sum - old_charge) % 2) != multiplicity
    ):
        _set(section, "MULTIPLICITY", str(multiplicity), "MULTIP")
        if multiplicity > 1 and not section.enabled("ROKS", "RESTRICTED_OPEN_KOHN_SHAM"):
            _set(section, "UKS", "TRUE", *_SPIN[1:])
    for key, value in (
        ("BASIS_SET_FILE_NAME", basis_set_file),
        ("POTENTIAL_FILE_NAME", potential_file),
    ):
        if value is not None:
            _set(section, key, _word(value, key, spaces=True))
    if method is not None:
        shortcut = _word(method, "method").upper()
        if shortcut not in _FUNCTIONALS:
            raise ValueError(f"Unsupported CP2K XC_FUNCTIONAL shortcut {shortcut!r}")
        xc = _ensure(section, "XC")
        functional = _ensure(xc, "XC_FUNCTIONAL")
        if functional.arguments != (shortcut,):
            if xc.sections("HF") or functional.children or functional.records:
                raise ValueError("Cannot replace a compound CP2K XC functional with a shortcut")
            functional.arguments = (shortcut,)


def _kind_edits(model: Any, subsystem: Section) -> None:
    """Apply per-kind names edited in the public chemistry model to the original records."""
    kinds = _kinds(subsystem)
    for entry in getattr(model, "basis_sets", None) or ():
        if not changed_kind(entry):
            continue
        label = entry.options.get("kind", "").upper()
        kind = kinds.get(label)
        if kind is None:
            raise ValueError(f"Missing CP2K KIND for edited basis or potential {label}")
        matches = [i for i, row in enumerate(kind.records) if " ".join(row) == entry.raw]
        if len(matches) != 1:
            raise ValueError(f"Ambiguous edited CP2K basis or potential for kind {label}")
        i = matches[0]
        kind.records[i] = (*kind.records[i][:-1], _word(entry.name, "basis or potential"))


def prepare_document(
    shared: Sequence[Section],
    indices: Sequence[int],
    evaluations: Mapping[int, WriterPlan[str]],
    *,
    template: bool,
) -> WriterPlan[str]:
    """Validate the shared sections once and defer text generation."""
    for section in shared:
        _prepare_section(section)
    first = [s for s in shared if s.name == "GLOBAL"]
    last = [s for s in shared if s.name != "GLOBAL"]

    def lines() -> Iterator[str]:
        for section in first:
            yield from _lines(section, template=template)
        yield from render_records(indices, evaluations)
        for section in last:
            yield from _lines(section, template=template)

    return WriterPlan(lambda: "\n".join(lines()) + "\n")


def prepare_cp2k(
    frames: Sequence[Any],
    *,
    indices: Sequence[int] | None = None,
    method: str | None,
    basis_set: str | Mapping[str, str] | None,
    potential: str | Mapping[str, str] | None,
    basis_set_file: str | None,
    potential_file: str | None,
    project_name: str | None,
    run_type: str | None,
    charge: int | None,
    multiplicity: int | None,
    cell: CellInput | None,
    pbc: tuple[bool, bool, bool] | None,
    structure_only: bool,
) -> WriterPlan[str]:
    """Retain the original helper via the CP2K input container."""
    from molop.io.logic.cp2k.input.models.CP2KInpFile import CP2KInpFileMixin

    return cast(
        WriterPlan[str],
        CP2KInpFileMixin._plan_export(
            frames,
            range(len(frames)) if indices is None else indices,
            embed_in_one_file=True,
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
        ),
    )
