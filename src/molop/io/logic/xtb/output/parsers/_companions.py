"""Opt-in association of independent xTB artifacts with a single stdout run."""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import ChargeSpinPopulations, MolecularOrbitals, Vibrations
from molop.io.base_models.FrameParser import FrameParseContext
from molop.io.base_models.source import normalize_parser_line_endings
from molop.io.logic.coords.parsers._coords_file_extractors import locate_xyz_frames
from molop.io.logic.qm._merge import check_orbital_levels
from molop.io.logic.xtb.output.parsers._xtb_auxiliary import (
    GEOMETRY_KINDS,
    auxiliary_kind,
    extract_auxiliary,
)
from molop.io.logic.xtb.output.parsers._xtb_electronic import read_xtb_json, xtb_json_metadata
from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
    _command_tokens,
    _option_value,
)
from molop.io.sidecars import SidecarTrace, discoverable, read_sidecar, select_sidecars


def _discover(
    log: Path, metadata: Mapping[str, Any], fields: dict[str, Any], *, structure_only: bool
) -> list[Path]:
    """Prefer a declared namespace or matching stem. Never follow a path from a log."""
    if structure_only and fields.get("atoms"):
        return []
    tokens = _command_tokens(metadata.get("keywords", ""))
    namespace = _option_value(tokens, "--namespace")
    if namespace is not None and (
        not namespace or Path(namespace).name != namespace or namespace in {".", ".."}
    ):
        raise ValueError("Invalid xTB namespace for sidecar discovery")
    directory = log.parent
    prefixes = [namespace + "."] if namespace else [log.stem + ".", ""]
    paths = []

    def add(*names: str, qualified: bool = False) -> bool:
        for prefix in prefixes:
            if qualified and not prefix:
                continue
            for name in names:
                candidate = directory / (prefix + name)
                if candidate != log and discoverable(candidate):
                    paths.append(candidate)
                    return True
        return False

    tasks = {task.task_type for task in metadata.get("task_requests", []) if task.enabled}
    standalone = metadata.get("qm_software") == "g-xTB"
    input_name = Path(metadata.get("input_file_name", "")).name
    flags = {token.lower() for token in tokens}
    if "--lmo" in flags:
        add("xtblmoinfo", "lmocent.coord")
    if "opt" in tasks:
        add("xtbopt.xyz", "xtbopt.coord")
    elif "gradient" in tasks:
        add("gradient", Path(input_name).stem + ".engrad", "engrad")
    if "freq" in tasks or fields.get("vibrations") is not None:
        if not structure_only:
            add("vibspec" if standalone else "vibspectrum")
        add("g98.out", "g98")
        if not structure_only:
            add("hessian")
    if not structure_only:
        if "gradient" in tasks or standalone:
            add("energy")
        if not standalone and not fields.get("vertical_states"):
            if metadata.get("method") == "GFN-FF":
                add("gfnff_lists.json")
                add("gfnff_charges")
            else:
                add("xtbout.json")
                add("charges")
                if "--ceh" in flags:
                    add("ceh.charges")
                add("wbo")
    if not fields.get("vertical_states") and not add("molden.input", "molden"):
        add("wfn", qualified=True)
    if not structure_only:
        add("cube", "cub", "CUBE", "CUB", qualified=True)
    # For single-point jobs the input may be the only geometry. During
    # optimization it generally differs from the final structure.
    if (
        "opt" not in tasks
        and not fields.get("atoms")
        and (input_name.lower().endswith((".xyz", ".coord")) or input_name == "coord")
    ):
        candidate = directory / input_name
        if candidate != log and discoverable(candidate):
            paths.append(candidate)
    return paths


def _same(left: Any, right: Any, name: str, tolerance: float) -> None:
    if np.shape(left) != np.shape(right) or not np.allclose(left, right, atol=tolerance, rtol=0):
        raise ValueError(f"inconsistent {name} between xTB sources")


def _modes(main: Vibrations, extra: Vibrations, kind: str, trace: SidecarTrace) -> Vibrations:
    # stdout has two decimal places, while g98 and JSON retain more.
    # Never sort frequencies separately from vectors, IR or Raman channels.
    data = main.model_dump(round_trip=True)
    for name in (
        "frequencies",
        "IR_intensities",
        "raman_activities",
        "raman_scattering_cross_sections",
        "reduced_masses",
    ):
        old, new = getattr(main, name), getattr(extra, name)
        if not len(new):
            continue
        if len(old):
            trace.checked.add("vibrations." + name)
            _same(
                old.magnitude,
                new.magnitude,
                name,
                1e-20 if name == "raman_scattering_cross_sections" else 0.0051,
            )
        if (
            not len(old)
            or kind in {"json", "vibspec"}
            or (kind == "g98" and name in {"frequencies", "reduced_masses"})
            or (kind == "vibspectrum" and name != "frequencies")
        ):
            data[name] = new
            trace.provided.add("vibrations." + name)
    if extra.vibration_modes:
        if main.vibration_modes:
            raise ValueError("multiple normal mode vector sources")
        for name in (
            "vibration_modes",
            "orientation",
            "axis_order",
            "atom_order",
            "normalization",
            "mass_weighting",
        ):
            data[name] = getattr(extra, name)
            trace.provided.add("vibrations." + name)
    if kind == "vibspectrum" and any(i is not None for i in extra.source_mode_indices):
        data["source_mode_indices"] = extra.source_mode_indices
        trace.provided.add("vibrations.source_mode_indices")
    return Vibrations.model_validate(data)


def _orbitals(
    main: MolecularOrbitals,
    extra: MolecularOrbitals,
    trace: SidecarTrace,
    declared: int | None = None,
) -> MolecularOrbitals:
    if main.orbital_basis != extra.orbital_basis:
        raise ValueError("inconsistent spin channels between xTB sources")
    partial = bool(declared and len(extra) < declared)
    if partial:
        # PTB JSON provides consecutive levels through HOMO + 8. Use the
        # matching stdout suffix, including any holes in the printed table.
        if declared != len(main) or main.orbital_basis != "shared_spatial":
            raise ValueError("inconsistent PTB orbital count between xTB sources")
        energies = main.alpha_energies.copy()
        energies[: len(extra)] = extra.alpha_energies
        extra = MolecularOrbitals.from_spatial_orbitals(
            energies,
            extra.total_occupancies + main.total_occupancies[len(extra) :],
            closed_shell=extra.occupancy_origin == "restricted_equal_split",
            high_spin=extra.occupancy_origin == "high_spin",
        )
    if declared and declared < len(main):
        raise ValueError("xTB sidecar omits previously observed orbitals")
    check_orbital_levels(main, extra, trace, atol=0.00051)
    # WFN and Molden can omit virtual orbitals in one or both spin channels.
    # The occupied coefficients remain accessible on the separate wavefunction.
    if len(extra) < len(main) or (
        extra.spin_channel_sizes is not None and min(extra.spin_channel_sizes) < len(main)
    ):
        return main
    if (
        main.occupancy_origin in {"high_spin", "restricted_equal_split"}
        and extra.occupancy_origin == "unknown"
    ):
        extra = MolecularOrbitals.from_spatial_orbitals(
            extra.alpha_energies,
            extra.total_occupancies,
            closed_shell=main.occupancy_origin == "restricted_equal_split",
            high_spin=main.occupancy_origin == "high_spin",
            symmetries=extra.alpha_symmetries,
        ).model_copy(update={"coefficients": extra.coefficients})
    extra.reported_homo_index = main.reported_homo_index
    extra.reported_lumo_index = main.reported_lumo_index
    if partial:
        trace.merged.add("molecular_orbitals")
    else:
        trace.provided.update(
            "molecular_orbitals." + key
            for key in type(extra).model_fields
            if key not in {"reported_homo_index", "reported_lumo_index"}
            and getattr(extra, key) is not None
            and (not isinstance(getattr(extra, key), list) or getattr(extra, key))
        )
    return extra


def _merge(
    fields: dict[str, Any],
    extra: dict[str, Any],
    kind: str,
    trace: SidecarTrace,
) -> None:
    atoms = fields.get("atoms") or fields.get("source_atomic_numbers", [])
    count = len(atoms) or fields.get("source_atom_count")
    new_count = len(extra.get("atoms", [])) or extra.get("source_atom_count")
    if count and new_count and count != new_count:
        raise ValueError("inconsistent atom count between xTB sources")
    if count and new_count:
        trace.checked.add("source_atom_count")
    if "atoms" in extra:
        if atoms and atoms != extra["atoms"]:
            raise ValueError("inconsistent atom order between xTB sources")
        if atoms:
            trace.checked.add("atoms")
        if fields.get("atoms"):
            trace.checked.add("coords")
            _same(
                fields["coords"].m_as("angstrom"),
                extra["coords"].m_as("angstrom"),
                "coordinates",
                1e-4,
            )
            # The primary coordinate table owns its evidence too.
            for name in ("coordinate_source", "coordinate_provenance"):
                extra.pop(name, None)
    if "energies" in fields and "energies" in extra:
        trace.checked.add("energies.total_energy")
        _same(
            fields["energies"].total_energy.m_as("hartree"),
            extra["energies"].total_energy.m_as("hartree"),
            "total energy",
            1e-6,
        )
    for name in ("forces", "hessian"):
        if name in fields and name in extra:
            _same(fields[name].magnitude, extra[name].magnitude, name, 1e-7)
            trace.checked.add(name)
    if "vibrations" in extra and "vibrations" in fields:
        fields["vibrations"] = _modes(fields["vibrations"], extra["vibrations"], kind, trace)
    if "molecular_orbitals" in fields and "molecular_orbitals" in extra:
        fields["molecular_orbitals"] = _orbitals(
            fields["molecular_orbitals"],
            extra["molecular_orbitals"],
            trace,
            extra.get("source_orbital_count"),
        )
    if "wavefunction" in extra and "wavefunction" in fields:
        raise ValueError("multiple wavefunction sources")
    if "grid" in extra and "grid" in fields:
        raise ValueError("Choose one Cube sidecar per log")
    if "lmo_info" in extra and "lmo_info" in fields:
        previous, incoming = fields["lmo_info"], extra["lmo_info"]
        _same(previous.centers.m_as("bohr"), incoming.centers.m_as("bohr"), "LMO centers", 1e-8)
        trace.checked.add("lmo_info.centers")
        if incoming.type_codes:
            fields["lmo_info"] = incoming
            trace.provided.add("lmo_info")
    if "charge_spin_populations" in fields and "charge_spin_populations" in extra:
        old = fields["charge_spin_populations"].populations
        new = extra["charge_spin_populations"].populations
        for key in old.keys() & new.keys():
            _same(old[key].values, new[key].values, key, 0.00051)
            trace.checked.add("charge_spin_populations.populations." + key)
            new[key].metadata = {**old[key].metadata, **new[key].metadata}
        trace.provided.update("charge_spin_populations.populations." + key for key in new)
        fields["charge_spin_populations"] = ChargeSpinPopulations(populations={**old, **new})
    if "bond_orders" in fields and "bond_orders" in extra:
        old_values = fields["bond_orders"]["wiberg_bond_order"].values
        record = extra["bond_orders"]["wiberg_bond_order"]
        if old_values.shape != record.values.shape:
            raise ValueError("inconsistent Wiberg bond-order dimensions")
        observed = np.isfinite(old_values) & np.isfinite(record.values)
        _same(old_values[observed], record.values[observed], "Wiberg bond orders", 0.001)
        if observed.any():
            trace.checked.add("bond_orders")
        missing = ~np.isfinite(record.values)
        if np.any(missing & np.isfinite(old_values)):
            trace.merged.add("bond_orders")
        else:
            trace.provided.add("bond_orders")
        record.values[missing] = old_values[missing]
        fields["bond_orders"] = extra["bond_orders"]
    for key, value in extra.items():
        if key not in {"charge", "multiplicity", "method"} and fields.get(key) is None:
            fields[key] = value
            if value is not None:
                trace.provided.add(key)


def supplement_xtb_result(text: str, fields: dict[str, Any], context: FrameParseContext) -> None:
    options = context.parse_options
    if options is None:
        return
    metadata = context.additional_data
    if metadata.get("auxiliary_kind"):
        if options.sidecars and options.sidecars is not True:
            raise ValueError("Select xTB stdout as the primary file for explicit sidecars")
        return
    paths = select_sidecars(
        metadata.get("file_path"),
        options.sidecars,
        lambda log: _discover(log, metadata, fields, structure_only=options.only_extract_structure),
    )
    if not paths:
        return
    sources = []

    # Resolve real atoms before splitting He center markers or sparse WBO
    # pairs. Apply JSON before Molden to keep spin-resolved coefficients.
    def priority(path: Path) -> int:
        name = path.name.lower()
        if name == "lmocent.coord" or name.endswith(".lmocent.coord"):
            return 3
        suffix = name.rsplit(".", 1)[-1]
        return {"json": 1, "input": 2, "molden": 2, "wfn": 2, "wbo": 4}.get(suffix, 0)

    for path in sorted(paths, key=priority):
        trace = SidecarTrace()
        try:
            if options.only_extract_structure and path.name.lower().rsplit(".", 1)[-1] in {
                "hessian",
                "hess",
                "vibspec",
                "vibspectrum",
                "charges",
                "gfnff_charges",
                "wbo",
                "energy",
                "json",
            }:
                continue
            source = read_sidecar(path, options)
            block = normalize_parser_line_endings(source.parser_text())
            kind = auxiliary_kind(block, path, companion=True)
            if options.only_extract_structure and kind not in GEOMETRY_KINDS:
                continue
            if kind == "xyz":
                frames = locate_xyz_frames(block)
                if not frames:
                    raise ValueError("missing XYZ geometry")
                final_frame = frames[-1]
                if len(frames) > 1 and path.suffix.lower() != ".log":
                    raise ValueError("ambiguous multi-frame XYZ companion")
                block = final_frame.text(block)
            json_data = None
            if kind == "json":
                json_data = read_xtb_json(block)
                info = xtb_json_metadata(json_data)
                if (
                    info["method"]
                    and metadata.get("method")
                    and info["method"].lower() != metadata["method"].lower()
                ):
                    raise ValueError("inconsistent method between xTB sources")
                if info["method"] and metadata.get("method"):
                    trace.checked.add("method")
                # Defaults (neutral, singlet) do not identify a job. Compare
                # only states explicitly printed in the JSON or program call.
                tokens = _command_tokens(info["keywords"])
                for key, flags in (
                    ("charge", ("--charge", "--chrg", "-c")),
                    ("multiplicity", ("--uhf", "-u")),
                ):
                    if _option_value(tokens, *flags) is not None or (
                        key == "multiplicity" and "number of unpaired electrons" in json_data
                    ):
                        if info[key] != metadata.get(key):
                            raise ValueError(f"inconsistent {key} between xTB sources")
                        trace.checked.add(key)
            count = len(fields.get("atoms", [])) or fields.get("source_atom_count")
            extra = extract_auxiliary(
                block,
                kind,
                structure_only=options.only_extract_structure,
                evidence=options.capture_source_evidence,
                method=metadata.get("method"),
                atom_count=count,
                json_data=json_data,
            )
            for key in ("charge", "multiplicity"):
                if key in extra and key in metadata and extra[key] != metadata[key]:
                    raise ValueError(f"inconsistent {key} between xTB sources")
                if key in extra and key in metadata:
                    trace.checked.add(key)
            _merge(fields, extra, kind, trace)
        except (ValueError, OSError) as exc:
            raise ValueError(f"Invalid xTB sidecar {path.name}: {exc}") from exc
        sources.append(trace.source(path, kind, source, options))
    fields["sidecar_sources"] = sources
