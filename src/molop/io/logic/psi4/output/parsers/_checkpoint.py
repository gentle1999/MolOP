"""Psi4 uses the FCHK method slot for a limited set of interoperability labels."""

from typing import Any

import numpy as np

from molop.io.base_models.DataClasses import (
    MolecularOrbitals,
    QMBasisSet,
    QMModelChemistry,
    QMTaskRequest,
    Wavefunction,
)
from molop.io.logic.gaussian.fchk.output.parsers._fchk_records import FCHKHeader
from molop.io.logic.qm.parsers.CheckpointFileParser import CheckpointReader


def _describe(header: FCHKHeader) -> dict[str, Any]:
    label = header.method.upper()
    # Psi4 also writes RHF/UHF for RKS/UKS and CCSD for CCSD(T). Preserve
    # the header without inferring a functional or a particular triples treatment.
    spin = label[:-2] if label in {"RHF", "UHF", "ROHF", "RKS", "UKS"} else None
    basis = header.basis_set
    model = QMModelChemistry(
        method_family="MP2" if label in {"MP2", "DF-MP2"} else "CCSD" if label == "CCSD" else None,
        method="MP2" if label in {"MP2", "DF-MP2"} else None,
        reference_method=label if spin else None,
        spin_treatment=spin,
        basis_set=basis or None,
        basis_sets=[QMBasisSet(name=basis)] if basis else [],
        raw_keywords=header.method,
        options={"fchk_method": header.method},
    )
    task = {"SP": "sp", "FREQ": "freq", "OPT": "opt", "FORCE": "gradient"}.get(
        header.job_type.upper()
    )
    return {
        "model_chemistry": model,
        "task_requests": [QMTaskRequest(task_type=task, source_keywords=[header.job_type])]
        if task
        else [],
    }


def _spatial_orbitals(header: FCHKHeader, wf: Wavefunction) -> MolecularOrbitals | None:
    """Preserve both source matrices. Expose shared spatial MOs only with evidence."""
    if wf.occupations is None or wf.energies is None or not wf.n_orbitals:
        return None
    method = header.method.upper()
    if (
        method in {"MP2", "DF-MP2", "CCSD"}
        and not wf.spin_resolved
        and np.all(np.isin(wf.occupations, (0, 2)))
    ):
        # The correlation label replaces RHF in the header.
        result = wf.to_molecular_orbitals()
    elif method == "ROHF" and wf.spin_resolved:
        # Psi4 may repeat the spatial coefficients in both spin blocks.
        n = wf.n_orbitals // 2
        if (
            wf.spins != ["alpha"] * n + ["beta"] * n
            or not np.array_equal(wf.energies.m[:n], wf.energies.m[n:])
            or not np.array_equal(wf.coefficients[:n], wf.coefficients[n:])
        ):
            return None
        result = MolecularOrbitals.from_spatial_orbitals(
            wf.energies[:n], (wf.occupations[:n] + wf.occupations[n:]).tolist(), high_spin=True
        )
        result.coefficients = list(wf.coefficients[:n])
    else:
        return None
    if result is not None:
        result.occupancy_origin = "electron_counts"
    return result


PSI4_CHECKPOINT = CheckpointReader("Psi4", "psi4fchk", _describe, _spatial_orbitals)


def prefer_checkpoint_orbitals(printed: Wavefunction, checkpoint: Wavefunction) -> bool:
    # Psi4 reorders and rescales components in its normalized checkpoint
    # basis. Prefer the complete set, never individual AO arrays.
    return (
        checkpoint.basis is not None
        and printed.n_functions == checkpoint.n_functions
        and printed.spin_resolved == checkpoint.spin_resolved
    )
