"""Domain-specific structured calculation data classes."""

from .comments import Comment, CommentContainer, CommentKind
from .coordinates import (
    AtomInInternalCoords,
    CoordinateContainer,
    CoordinateParameter,
    CoordinateParameters,
    InternalCoords,
)
from .electronic import (
    ElectronicConfiguration,
    ElectronicState,
    ElectronicStates,
    MultireferenceResult,
)
from .grid import ScalarGrid
from .orbitals import (
    MolecularOrbitals,
    MoleculeOrbital,
    NaturalAtomicOrbital,
    NaturalAtomicOrbitals,
    NaturalBondOrbital,
    NaturalBondOrbitals,
)
from .periodic_cell import PeriodicCell
from .periodic_structure import PeriodicStructure
from .periodic_topology import PeriodicBond, PeriodicComponent, PeriodicTopology
from .populations import AtomicPopulationSeries, ChargeSpinPopulations, TotalSpin
from .properties import (
    BondOrderMatrix,
    BondOrders,
    Dispersions,
    Polarizability,
    SinglePointProperties,
)
from .qm_requests import (
    ActiveSpace,
    ExcitedStateRequest,
    ExplicitSolventRequest,
    MultireferenceRequest,
    MultireferenceStateBlock,
    QMBasisSet,
    QMModelChemistry,
    QMResourceRequest,
    QMTaskRequest,
)
from .solvation import ImplicitSolvation
from .spectroscopy import NMR, ShieldingTensor
from .status import GeometryOptimizationStatus, Status
from .thermochemistry import Energies, EnergyObservation, ThermalInformations
from .vibrations import Vibration, Vibrations
from .wavefunction import GaussianBasis, GaussianBasisFunction, Wavefunction


__all__ = [
    "ActiveSpace",
    "AtomInInternalCoords",
    "AtomicPopulationSeries",
    "BondOrderMatrix",
    "BondOrders",
    "ChargeSpinPopulations",
    "Comment",
    "CommentContainer",
    "CommentKind",
    "Dispersions",
    "CoordinateContainer",
    "CoordinateParameter",
    "CoordinateParameters",
    "ElectronicConfiguration",
    "ElectronicState",
    "ElectronicStates",
    "Energies",
    "EnergyObservation",
    "ExplicitSolventRequest",
    "GaussianBasis",
    "GaussianBasisFunction",
    "ExcitedStateRequest",
    "GeometryOptimizationStatus",
    "ImplicitSolvation",
    "InternalCoords",
    "MultireferenceRequest",
    "MultireferenceResult",
    "MultireferenceStateBlock",
    "MolecularOrbitals",
    "MoleculeOrbital",
    "NMR",
    "NaturalAtomicOrbital",
    "NaturalAtomicOrbitals",
    "NaturalBondOrbital",
    "NaturalBondOrbitals",
    "PeriodicBond",
    "PeriodicCell",
    "PeriodicComponent",
    "PeriodicStructure",
    "PeriodicTopology",
    "Polarizability",
    "QMBasisSet",
    "QMModelChemistry",
    "QMResourceRequest",
    "QMTaskRequest",
    "SinglePointProperties",
    "Status",
    "ScalarGrid",
    "ShieldingTensor",
    "ThermalInformations",
    "TotalSpin",
    "Vibration",
    "Vibrations",
    "Wavefunction",
]
