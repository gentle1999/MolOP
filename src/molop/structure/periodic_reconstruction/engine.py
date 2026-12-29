"""Run finite MolGR calculations and compare projections in one source cell."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace
from math import prod
from typing import Literal

import numpy as np
from molgr import ReconstructionError
from molgr.config import CONFIG as MOLGR_CONFIG
from pint.facets.plain import PlainQuantity
from scipy.spatial import KDTree

from molop.config import molopconfig
from molop.io.base_models.data_classes import periodic_structure
from molop.io.base_models.data_classes.periodic_topology import (
    _ContactLimitExceeded,
    _search_periodic_bonds,
)
from molop.structure import topology_reconstruction
from molop.structure.serialization import xyz_block
from molop.utils.functions import integer_index

from .cluster import alternate_offsets, build_cluster, exceeds_cluster_budget, required_repeats
from .models import (
    Backend,
    Offset,
    PeriodicReconstructionAttempt,
    PeriodicReconstructionResult,
    Repeats,
    Termination,
)
from .projection import MAPPING_ATOL, MAX_COORDINATION, project_center


_ORIGIN: Offset = (0.0, 0.0, 0.0)


def _explicit_repeats(
    repeats: Literal["auto"] | Sequence[int], axes: tuple[bool, bool, bool]
) -> Repeats | None:
    message = "repeats must be 'auto' or three positive odd integers"
    if isinstance(repeats, str) and repeats == "auto":
        return None
    if (
        not isinstance(repeats, (tuple, list, np.ndarray))
        or np.shape(repeats) != (3,)
        or np.ma.is_masked(repeats)
    ):
        raise ValueError(message)
    a, b, c = (integer_index(v, message=message) for v in repeats)
    for n, periodic in zip((a, b, c), axes, strict=True):
        if n <= 0 or n % 2 == 0:
            raise ValueError(message)
        if not periodic and n != 1:
            raise ValueError("repeats must be 1 on nonperiodic axes")
    return a, b, c


def _plan(
    scaffold: periodic_structure.PeriodicStructure, compare: bool
) -> tuple[Repeats, tuple[Offset, ...]]:
    """Cover the central shell for every cut, including long image translations."""
    minimum = required_repeats(scaffold, _ORIGIN)
    cuts = [_ORIGIN]
    if compare and minimum != (1, 1, 1):
        a, b, c = minimum
        # Move one plane at a time. Translating all axes together can leave
        # the same cut on a diagonal chain.
        for offset in alternate_offsets(scaffold, (a > 1, b > 1, c > 1)):
            cuts.append(offset)
            ra, rb, rc = required_repeats(scaffold, offset)
            a, b, c = max(a, ra), max(b, rb), max(c, rc)
        minimum = (a, b, c)
    return minimum, tuple(cuts)


def _attempt(
    scaffold: periodic_structure.PeriodicStructure,
    repeats: Repeats,
    offset: Offset,
    *,
    backend: Backend,
    termination: Termination,
    max_atoms: int,
    total_charge: int,
    spin_multiplicity: int,
    shell_depth: int | None,
) -> PeriodicReconstructionAttempt:
    copies = prod(repeats)
    # Neutral terminal H atoms add no net charge. Replicate the specified
    # unpaired electrons with parallel spins, including for disconnected copies.
    attempt = PeriodicReconstructionAttempt(
        repeats=repeats,
        offset=offset,
        shell_depth=shell_depth,
        cluster_charge=total_charge * copies,
        cluster_multiplicity=1 + (spin_multiplicity - 1) * copies,
    )
    try:
        cluster = build_cluster(
            scaffold, repeats, offset, termination, max_atoms=max_atoms, shell_depth=shell_depth
        )
    except ValueError as exc:
        return replace(attempt, issues=(f"cluster: {exc}",))
    attempt = replace(attempt, atom_count=len(cluster.symbols), cap_count=cluster.cap_count)
    if attempt.cap_count:
        # The source-site check cannot see the new H positions. For each cap
        # the nearest point is itself, so check its second neighbor.
        caps = cluster.coords[-attempt.cap_count :]
        distances, _ = KDTree(cluster.coords).query(caps, k=2)
        if np.any(distances[:, 1] <= MAPPING_ATOL):
            return replace(attempt, issues=("cluster: a hydrogen cap overlaps another atom",))
    try:
        mol = topology_reconstruction.reconstruct_single_topology(
            xyz_block(cluster.symbols, cluster.coords),
            attempt.cluster_charge,
            attempt.cluster_multiplicity,
            backend=backend,
            make_dative_bonds=molopconfig.make_dative_bonds,
            make_stereochemistry=molopconfig.make_stereochemistry,
            config=topology_reconstruction.config_for_policy(MOLGR_CONFIG, "raise"),
        )
    except ReconstructionError as exc:
        reason = exc.diagnostics
        return replace(
            attempt,
            diagnostics=reason,
            issues=(f"molgr: {reason.code} at {reason.stage} ({reason.message})",),
        )
    if mol is None:
        return replace(attempt, issues=("molgr: no graph returned",))
    candidate = project_center(
        scaffold, cluster, mol, total_charge=total_charge, spin_multiplicity=spin_multiplicity
    )
    return replace(
        attempt,
        bonds=candidate.bonds,
        formal_charges=candidate.formal_charges,
        radicals=candidate.radicals,
        issues=candidate.issues,
    )


def _disagreement(
    first: PeriodicReconstructionAttempt, second: PeriodicReconstructionAttempt
) -> str | None:
    if first.bonds != second.bonds:
        return "connectivity or bond orders"
    if first.formal_charges != second.formal_charges:
        return "formal charges"
    if first.radicals != second.radicals:
        return "unpaired electron counts"
    return None


def reconstruct_periodic_bonds(
    structure: periodic_structure.PeriodicStructure,
    *,
    backend: Literal["molgr"] = "molgr",
    molgr_backend: Backend | None = None,
    repeats: Literal["auto"] | Sequence[int] = "auto",
    termination: Termination = "auto",
    check_convergence: bool = True,
    max_sizes: int = 3,
    max_atoms: int = 2048,
    total_charge: int = 0,
    spin_multiplicity: int = 1,
    cutoff: float | PlainQuantity | None = None,
    scale: float | None = None,
) -> PeriodicReconstructionResult:
    """Reconstruct explicit-H periodic connectivity and bond orders with MolGR.

    Existing periodic bonds define the connectivity to check. Orders other
    than 1 are constraints. When no bonds exist or a cutoff or scale is given,
    generate a new geometric scaffold with `PeriodicStructure.infer_bonds`.

    `repeats` is the initial odd cluster size along each axis. Auto selects
    the smallest size covering the central neighbors. For neutral singlets,
    auto grows bonded neighborhoods if the required rectangular expansions
    would exceed `max_atoms`. Explicit repeats always use complete cells.
    `termination="auto"` estimates the number of H atoms for the cut ends.
    `"hydrogen"` adds one H per severed end and `"none"` leaves it open.

    By default, extended components must agree for two consecutive sizes
    and across distinct cuts, with at most `max_sizes` sizes. Each step adds
    a layer on both sides of the active axes or one more bonded shell.
    `max_atoms` includes caps. Fully unfolded molecules need one size. Local mapping,
    periodic equivalence and chemistry checks always run.

    Charge and multiplicity describe one source cell. Copies have parallel
    spins and caps are neutral. `molgr_backend` defaults to the configured
    MolGR engine. Rejected attempts remain in the result. The input structure
    and the finite-molecule reconstruction policy are never modified.
    """
    if backend != "molgr":
        raise ValueError("Only backend='molgr' is supported")
    engine = molopconfig.graph_reconstruction_backend if molgr_backend is None else molgr_backend
    if engine not in ("cpp", "python"):
        raise ValueError("molgr_backend must be 'cpp' or 'python'")
    if termination not in ("auto", "hydrogen", "none"):
        raise ValueError("termination must be 'auto', 'hydrogen' or 'none'")
    if not isinstance(check_convergence, bool):
        raise TypeError("check_convergence must be a boolean")
    max_sizes = integer_index(max_sizes, message="max_sizes must be an integer")
    max_atoms = integer_index(max_atoms, message="max_atoms must be an integer")
    total_charge = integer_index(total_charge, message="total_charge must be an integer")
    spin_multiplicity = integer_index(
        spin_multiplicity, message="spin_multiplicity must be an integer"
    )
    if min(max_sizes, max_atoms, spin_multiplicity) < 1:
        raise ValueError("max_sizes, max_atoms and spin_multiplicity must be positive")
    if structure.pbc is None:
        raise ValueError("Periodic bond reconstruction requires known periodic axes")
    initial = _explicit_repeats(repeats, structure.pbc)
    source = structure.model_copy()
    attempts: list[PeriodicReconstructionAttempt] = []
    issues: list[str] = []

    def result(converged: bool | None, *problems: str) -> PeriodicReconstructionResult:
        return PeriodicReconstructionResult(
            structure=source if problems else source.with_bonds(attempts[-1].bonds),
            termination=termination,
            molgr_backend=engine,
            attempts=tuple(attempts),
            converged=converged,
            issues=tuple(dict.fromkeys(problems)),
        )

    if len(source.atoms) > max_atoms:
        return result(None, f"cluster: source cell already exceeds max_atoms={max_atoms}")
    use_stored = bool(source.periodic_bonds) and cutoff is None and scale is None
    try:
        # An explicit graph requires only the overlap check. Its connectivity
        # is independent of the geometric search and its covalent radii.
        bonds = _search_periodic_bonds(
            source.atoms,
            source.coords,
            source.cell,
            cutoff=MAPPING_ATOL if use_stored else cutoff,
            scale=1.2 if scale is None else scale,
            max_coordination=MAX_COORDINATION,
            min_distance=MAPPING_ATOL,
        )
    except _ContactLimitExceeded as exc:
        return result(None, f"chemistry: {exc}. Check the cell, cutoff and connectivity.")
    scaffold = source if use_stored else source.with_bonds(bonds)
    minimum, cuts = _plan(scaffold, check_convergence)
    compare = check_convergence and minimum != (1, 1, 1)
    size = initial or minimum
    if any(n < need for n, need in zip(size, minimum, strict=True)):
        return result(
            False if compare else None,
            f"cluster: repeats={size} would truncate the center, need at least {minimum}",
        )
    # A full rectangular tile can contain thousands of unrelated images of
    # a diagonal chain. Grow bonded shells when even the first two sizes
    # cannot fit. Fractional cells have no general charge or spin scaling.
    a, b, c = minimum
    step = (min(2, a - 1), min(2, b - 1), min(2, c - 1))
    next_size = (a + step[0], b + step[1], c + step[2]) if compare and max_sizes > 1 else minimum
    compact = (
        initial is None
        and total_charge == 0
        and spin_multiplicity == 1
        and exceeds_cluster_budget(scaffold, next_size, cuts, termination, max_atoms)
    )
    if compact:
        # A single bond can span multiple tiles. Record the enclosing box
        # of the shell even when its interior is only partially populated.
        step = (a - 1, b - 1, c - 1)
    previous: PeriodicReconstructionAttempt | None = None
    for index in range(max_sizes if compare else 1):
        current = [
            _attempt(
                scaffold,
                size,
                offset,
                backend=engine,
                termination=termination,
                max_atoms=max_atoms,
                total_charge=total_charge,
                spin_multiplicity=spin_multiplicity,
                shell_depth=index + 1 if compact else None,
            )
            for offset in cuts
        ]
        attempts.extend(current)
        issues.extend(issue for trial in current for issue in trial.issues)
        if any(trial.atom_count == 0 for trial in current):
            # An unsupported cut or an oversized cluster cannot be fixed by growing it.
            break
        reference = current[0]
        valid = all(trial.ok for trial in current)
        for trial in current[1:]:
            mismatch = _disagreement(reference, trial)
            if mismatch and reference.formal_charges and trial.formal_charges:
                issues.append(
                    f"periodicity: {mismatch} differ between cuts at {size} and offset {trial.offset}"
                )
                valid = False
        if valid:
            if not compare:
                return result(None)
            if previous is not None:
                mismatch = _disagreement(previous, reference)
                if mismatch is None:
                    return result(True)
                issues.append(
                    f"convergence: {mismatch} differ between {previous.repeats} and {size}"
                )
        previous = reference if valid else None
        size = (size[0] + step[0], size[1] + step[1], size[2] + step[2])
    if compare:
        issues.append("convergence: no two consecutive sizes agreed for every cut")
    return result(False if compare else None, *issues)
