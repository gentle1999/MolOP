"""Q-Chem's formatted checkpoint shares Gaussian record syntax, not route semantics."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from molop.io.base_models.source import DecodedSource, normalize_parser_line_endings
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.codec_types import ParseOptions
from molop.io.logic.gaussian.fchk.output.parsers._fchk_extractors import (
    extract_fchk_atomic_masses,
    extract_fchk_derivatives,
    extract_fchk_energies,
    extract_fchk_orbital_fields,
    extract_fchk_polarizability,
    extract_fchk_populations,
    extract_fchk_state,
    extract_fchk_structure,
    parse_fchk_frame_records,
)
from molop.io.logic.gaussian.fchk.output.parsers._fchk_records import (
    FCHKRecord,
    ensure_fchk_content,
    fchk_producer,
    parse_fchk_header,
)
from molop.io.logic.qchem.output.parsers._metadata import model_chemistry, tasks
from molop.io.logic.qm.sidecars import CUBE, MOLDEN, WFN, CompanionReader, QMSidecars


def check_checkpoint(text: str) -> None:
    ensure_fchk_content(text)
    if fchk_producer(text) != "Q-Chem":
        raise FormatMismatchError("Missing Q-Chem formatted checkpoint records")


def checkpoint_header(text: str) -> dict[str, Any]:
    header = parse_fchk_header(text)
    return {
        "qm_software": "Q-Chem",
        "model_chemistry": model_chemistry(header.method, header.basis_set),
        "task_requests": tasks(header.job_type),
    }


def checkpoint_records(text: str, *, structure_only: bool) -> dict[str, Any]:
    records = parse_fchk_frame_records(
        text, only_extract_structure=structure_only, include_metadata=True
    )
    charge, mult = extract_fchk_state(records)
    data: dict[str, Any] = {"_source_records": records}
    if charge is not None:
        data["charge"] = charge
    if mult is not None:
        data["multiplicity"] = mult
    return data


def checkpoint_results(
    text: str,
    records: Mapping[str, FCHKRecord],
    *,
    structure_only: bool,
    evidence: bool,
) -> dict[str, Any]:
    atoms, coords = extract_fchk_structure(records)
    fields: dict[str, Any] = {"atoms": atoms, "coords": coords}
    if evidence:
        fields["coordinate_source"] = "observed"
        fields["coordinate_provenance"] = (
            "Q-Chem fchk Current cartesian coordinates in source atom order"
        )
    if (masses := extract_fchk_atomic_masses(records, len(atoms))) is not None:
        fields.update(atomic_masses=masses, atomic_masses_source="qchem_fchk_real_atomic_weights")
    if structure_only:
        return fields

    header = parse_fchk_header(text)
    fields.update(
        extract_fchk_orbital_fields(
            records,
            atoms,
            reference_method=header.method,
            source_format="qchemfchk",
        )
    )
    fields.update(
        extract_fchk_derivatives(
            records,
            len(atoms),
            capture_source_evidence=evidence,
            program="Q-Chem",
        )
    )
    if energies := extract_fchk_energies(
        records, method="Q-Chem", capture_source_evidence=evidence
    ):
        fields["energies"] = energies
    if populations := extract_fchk_populations(records, len(atoms)):
        fields["charge_spin_populations"] = populations
    if response := extract_fchk_polarizability(records):
        fields["polarizability"] = response
    return fields


def _checkpoint(source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
    text = normalize_parser_line_endings(source.parser_text())
    check_checkpoint(text)
    # Compare the observed state, without applying overrides from the log.
    fields = checkpoint_header(text) | checkpoint_records(text, structure_only=False)
    fields.update(
        checkpoint_results(
            text,
            fields.pop("_source_records"),
            structure_only=False,
            evidence=options.capture_source_evidence,
        )
    )
    return fields


_CHECKPOINT = CompanionReader("qchemfchk", ("fchk", "fch", "fck"), _checkpoint)
QCHEM_SIDECARS = QMSidecars(((_CHECKPOINT, MOLDEN, WFN), (CUBE,)))
