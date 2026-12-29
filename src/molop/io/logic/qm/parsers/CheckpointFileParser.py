"""Formatted checkpoint readers for programs using Gaussian records with their own headers."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from enum import Enum, auto
from typing import Any, ClassVar, cast

from molop.io.base_models.DataClasses import MolecularOrbitals, Wavefunction
from molop.io.base_models.FileParser import _HasFileParseMethod
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.base_models.source import (
    DecodedSource,
    LocatedSourceSegment,
    normalize_parser_line_endings,
)
from molop.io.codec_exceptions import FormatMismatchError
from molop.io.codec_types import ParseOptions
from molop.io.logic.gaussian.fchk.output.locators import locate_fchk_content
from molop.io.logic.gaussian.fchk.output.parsers._fchk_extractors import (
    extract_fchk_atomic_masses,
    extract_fchk_connectivity,
    extract_fchk_derivatives,
    extract_fchk_energies,
    extract_fchk_orbital_fields,
    extract_fchk_polarizability,
    extract_fchk_populations,
    extract_fchk_state,
    extract_fchk_structure,
    merge_fchk_connectivity,
    parse_fchk_frame_records,
)
from molop.io.logic.gaussian.fchk.output.parsers._fchk_records import (
    FCHK_FORMATS,
    FCHKHeader,
    FCHKRecord,
    ensure_fchk_content,
    fchk_producer,
    parse_fchk_header,
)
from molop.io.logic.qm.sidecars import CompanionReader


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


@dataclass(frozen=True)
class CheckpointReader:
    program: str
    format_id: str
    describe: Callable[[FCHKHeader], dict[str, Any]]
    spatial_orbitals: Callable[[FCHKHeader, Wavefunction], MolecularOrbitals | None] | None = None

    def check(self, text: str, *, partial: bool = False) -> None:
        ensure_fchk_content(text, partial=partial)
        producer = fchk_producer(text, partial=partial)
        if partial and not producer:
            # The distinguishing records can follow a very large MO matrix.
            return
        if producer != self.program:
            raise FormatMismatchError(f"Missing {self.program} formatted checkpoint records")

    def header(self, text: str) -> dict[str, Any]:
        return {"qm_software": self.program, **self.describe(parse_fchk_header(text))}

    def results(
        self,
        text: str,
        records: Mapping[str, FCHKRecord],
        *,
        structure_only: bool,
        evidence: bool,
    ) -> dict[str, Any]:
        atoms, coords = extract_fchk_structure(records)
        fields: dict[str, Any] = {"atoms": atoms, "coords": coords}
        fields.update(extract_fchk_connectivity(records, atoms, coords))
        if evidence:
            fields["coordinate_source"] = "observed"
            fields["coordinate_provenance"] = (
                f"{self.program} fchk Current cartesian coordinates in source atom order"
            )
        if (masses := extract_fchk_atomic_masses(records, len(atoms))) is not None:
            fields.update(
                atomic_masses=masses,
                atomic_masses_source=f"{self.program.lower().replace('-', '')}_fchk_real_atomic_weights",
            )
        if structure_only:
            return fields

        header = parse_fchk_header(text)
        fields.update(
            extract_fchk_orbital_fields(
                records,
                atoms,
                reference_method=header.method,
                source_format=self.format_id,
            )
        )
        if (
            self.spatial_orbitals
            and "molecular_orbitals" in fields
            and "wavefunction" in fields
            and (spatial := self.spatial_orbitals(header, fields["wavefunction"])) is not None
        ):
            fields["molecular_orbitals"] = spatial
        fields.update(
            extract_fchk_derivatives(
                records,
                len(atoms),
                capture_source_evidence=evidence,
                program=self.program,
            )
        )
        if energies := extract_fchk_energies(
            records, method=self.program, capture_source_evidence=evidence
        ):
            fields["energies"] = energies
        if populations := extract_fchk_populations(records, len(atoms)):
            fields["charge_spin_populations"] = populations
        if response := extract_fchk_polarizability(records):
            fields["polarizability"] = response
        return fields

    def _read(self, source: DecodedSource, options: ParseOptions) -> dict[str, Any]:
        text = normalize_parser_line_endings(source.parser_text())
        self.check(text)
        # Compare the observed state, without applying overrides from the log.
        fields = self.header(text) | checkpoint_records(text, structure_only=False)
        fields.update(
            self.results(
                text,
                fields.pop("_source_records"),
                structure_only=False,
                evidence=options.capture_source_evidence,
            )
        )
        return fields

    def companion(
        self, *, prefer_orbitals: Callable[[Wavefunction, Wavefunction], bool] | None = None
    ) -> CompanionReader:
        return CompanionReader(
            self.format_id,
            FCHK_FORMATS,
            self._read,
            prefer_orbitals=prefer_orbitals,
            merge_structure=merge_fchk_connectivity,
        )


class CheckpointMetadataParsePhase(Enum):
    HEADER = auto()
    RECORDS = auto()
    DONE = auto()


class CheckpointFileParserMixin:
    checkpoint: ClassVar[CheckpointReader]
    allowed_formats: ClassVar[tuple[str, ...]] = FCHK_FORMATS

    @classmethod
    def _quick_check_file_format(cls, file_content: str) -> None:
        cls.checkpoint.check(file_content)

    @classmethod
    def _quick_check_file_prefix(cls, prefix: str) -> None:
        cls.checkpoint.check(prefix, partial=True)

    def _locate_segments(self, file_content: str) -> Sequence[LocatedSourceSegment]:
        return locate_fchk_content(file_content)

    def _run_header_metadata_phase(
        self, text: str, result: ModelParseResult
    ) -> CheckpointMetadataParsePhase:
        result.update(self.checkpoint.header(text))
        return CheckpointMetadataParsePhase.RECORDS

    def _run_records_metadata_phase(
        self, text: str, result: ModelParseResult
    ) -> CheckpointMetadataParsePhase:
        result.update(
            checkpoint_records(
                text, structure_only=cast(_HasFileParseMethod, self).only_extract_structure
            )
        )
        return CheckpointMetadataParsePhase.DONE

    def _parse_segment_metadata_result(self, text: str) -> ModelParseResult:
        result = ModelParseResult()
        phase = CheckpointMetadataParsePhase.HEADER
        while phase is not CheckpointMetadataParsePhase.DONE:
            if phase is CheckpointMetadataParsePhase.HEADER:
                phase = self._run_header_metadata_phase(text, result)
            elif phase is CheckpointMetadataParsePhase.RECORDS:
                phase = self._run_records_metadata_phase(text, result)
            else:
                raise AssertionError(f"Unexpected checkpoint phase {phase!r}")
        return result

    def _parse_segment_metadata(
        self,
        segment_content: str,
        *,
        artifact_metadata: Mapping[str, Any],
    ) -> dict[str, Any]:
        return self._parse_segment_metadata_result(segment_content).model_data()
