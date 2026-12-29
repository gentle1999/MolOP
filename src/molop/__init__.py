"""Read chemical data, inspect calculation results and export structures and inputs."""

import importlib.metadata

from molop._runtime import configure_native_thread_limits


configure_native_thread_limits()

# Load RDKit's native Chem extension before MolOP imports Open Babel.
from rdkit import Chem as _rdkit_chem  # noqa: E402, F401

from molop.config import molopconfig, moloplogger  # noqa: E402
from molop.io import (  # noqa: E402
    AutoBytesParser,
    AutoFileParser,
    AutoMemoryParser,
    AutoParser,
    AutoParserMemory,
    AutoTextParser,
    Calculation,
    ExportOutcome,
    ExportReport,
    FileBundle,
    iter_parse_outcomes,
)
from molop.io.base_models.DataClasses import (  # noqa: E402
    PeriodicBond,
    PeriodicCell,
    PeriodicComponent,
    PeriodicStructure,
    PeriodicTopology,
    ScalarGrid,
)
from molop.io.codec_types import ParseOptions  # noqa: E402
from molop.io.logic.wavefunction.sampling import sample_wavefunction  # noqa: E402
from molop.io.parse_outcomes import (  # noqa: E402
    BatchParseError,
    BatchParseResult,
    FileParseOutcome,
    ParseFailure,
)
from molop.structure.periodic_reconstruction import (  # noqa: E402
    PeriodicReconstructionAttempt,
    PeriodicReconstructionOptions,
    PeriodicReconstructionResult,
    reconstruct_periodic_bonds,
)


try:
    __version__ = importlib.metadata.version("molop")
except importlib.metadata.PackageNotFoundError:
    __version__ = "unknown"


__all__ = [
    "__version__",
    "FileBundle",
    "AutoFileParser",
    "AutoBytesParser",
    "AutoMemoryParser",
    "AutoParser",
    "AutoParserMemory",
    "AutoTextParser",
    "BatchParseError",
    "iter_parse_outcomes",
    "BatchParseResult",
    "Calculation",
    "ExportOutcome",
    "ExportReport",
    "FileParseOutcome",
    "ParseFailure",
    "ParseOptions",
    "PeriodicBond",
    "PeriodicCell",
    "PeriodicComponent",
    "PeriodicReconstructionAttempt",
    "PeriodicReconstructionOptions",
    "PeriodicReconstructionResult",
    "PeriodicStructure",
    "PeriodicTopology",
    "reconstruct_periodic_bonds",
    "sample_wavefunction",
    "ScalarGrid",
    "molopconfig",
    "moloplogger",
]
