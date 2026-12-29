"""Public inputs and results of explicit periodic graph reconstruction."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal, TypeAlias, TypedDict

from molgr import ReconstructionDiagnostics
from pint.facets.plain import PlainQuantity

from molop.io.base_models.data_classes import periodic_structure
from molop.io.base_models.data_classes.periodic_topology import PeriodicBond


Backend: TypeAlias = Literal["cpp", "python"]
Termination: TypeAlias = Literal["auto", "hydrogen", "none"]
Repeats: TypeAlias = tuple[int, int, int]
Offset: TypeAlias = tuple[float, float, float]


class PeriodicReconstructionOptions(TypedDict, total=False):
    """Keywords shared by the standalone, structure and frame entry points."""

    backend: Literal["molgr"]
    molgr_backend: Backend | None
    repeats: Literal["auto"] | Sequence[int]
    termination: Termination
    check_convergence: bool
    max_sizes: int
    max_atoms: int
    total_charge: int
    spin_multiplicity: int
    cutoff: float | PlainQuantity | None
    scale: float | None


@dataclass(frozen=True, slots=True, kw_only=True)
class PeriodicReconstructionAttempt:
    """One finite cluster and its projection, including rejected candidates.

    The fractional offset describes the cut in the source lattice. When
    `shell_depth` is set, `repeats` gives a bounding box for a bonded
    neighborhood, not a fully populated supercell. Atom count includes caps.
    Only source sites and original image labels occur in the projected fields.
    A failed build has no atoms or projected fields.
    """

    repeats: Repeats
    offset: Offset
    shell_depth: int | None = None
    atom_count: int = 0
    cap_count: int = 0
    cluster_charge: int = 0
    cluster_multiplicity: int = 1
    bonds: tuple[PeriodicBond, ...] = ()
    formal_charges: tuple[int, ...] = ()
    radicals: tuple[int, ...] = ()
    issues: tuple[str, ...] = ()
    diagnostics: ReconstructionDiagnostics | None = None

    @property
    def ok(self) -> bool:
        """Whether this projection passed the local checks, before size comparison."""
        return bool(self.formal_charges) and not self.issues


@dataclass(frozen=True, slots=True, kw_only=True)
class PeriodicReconstructionResult:
    """Decision and audit trail for one periodic reconstruction.

    On failure, `structure` is an independent copy of the input with all
    original bonds intact. A finite component that could be completely
    unfolded needs no size comparison. Its `converged` is `None`, as it is
    when the caller explicitly skips convergence testing.
    """

    structure: periodic_structure.PeriodicStructure
    molgr_backend: Backend
    termination: Termination
    attempts: tuple[PeriodicReconstructionAttempt, ...]
    converged: bool | None
    issues: tuple[str, ...] = ()

    @property
    def ok(self) -> bool:
        """Whether the reconstruction was accepted under the requested checks."""
        return (
            bool(self.attempts)
            and self.attempts[-1].ok
            and self.converged is not False
            and not self.issues
        )

    @property
    def formal_charges(self) -> tuple[int, ...]:
        """Accepted formal charges in source atom order, empty on failure."""
        return self.attempts[-1].formal_charges if self.ok else ()

    @property
    def radicals(self) -> tuple[int, ...]:
        """Accepted unpaired electron counts in source atom order, empty on failure."""
        return self.attempts[-1].radicals if self.ok else ()

    def require_success(self) -> periodic_structure.PeriodicStructure:
        """Return the accepted structure or raise with the failure reasons."""
        if not self.ok:
            raise ValueError("Periodic bond reconstruction failed. " + " | ".join(self.issues))
        return self.structure
