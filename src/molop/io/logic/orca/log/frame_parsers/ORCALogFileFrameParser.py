from __future__ import annotations

from collections.abc import Mapping
from enum import Enum, auto
from typing import Any, ClassVar, cast

from molop.io.base_models.data_classes.vibrations import compatible_mode_count
from molop.io.base_models.FrameParser import (
    BaseFrameParser,
    FrameParseContext,
    SidecarHandler,
    _HasParseMethod,
)
from molop.io.base_models.ParseContainers import ModelParseResult
from molop.io.logic.orca.log.frame_models.ORCALogFileFrame import (
    ORCALogFileFrameDisk,
    ORCALogFileFrameMemory,
)
from molop.io.logic.orca.log.frame_parsers._orca_extractors import (
    extract_orca_atomic_masses,
    extract_orca_bond_orders,
    extract_orca_coords,
    extract_orca_electronic_states,
    extract_orca_energies,
    extract_orca_forces,
    extract_orca_geometry_optimization_status,
    extract_orca_nmr,
    extract_orca_orbitals,
    extract_orca_polarizability,
    extract_orca_populations,
    extract_orca_solvent,
    extract_orca_thermochemistry,
    extract_orca_total_spin,
    extract_orca_vibrations,
)
from molop.io.logic.orca.log.frame_parsers._orca_sidecars import ORCA_SIDECARS
from molop.io.logic.orca.log.frame_parsers._orca_wavefunction import extract_orca_wavefunction
from molop.io.logic.orca.log.parsers._orca_log_shared import (
    extract_orca_cpu_timing,
    extract_orca_running_time,
    extract_orca_status,
)


class ORCALogParsePhase(Enum):
    """Explicit stages for ORCA output frame parsing."""

    STRUCTURE = auto()
    STRUCTURE_ONLY_CHECK = auto()
    ENERGY = auto()
    GRADIENT = auto()
    ORBITALS = auto()
    VIBRATION = auto()
    THERMOCHEMISTRY = auto()
    POPULATION = auto()
    NMR = auto()
    POLARIZABILITY = auto()
    STATUS = auto()
    OPTIMIZATION = auto()
    SOLVENT = auto()
    ELECTRONIC_STATES = auto()
    DONE = auto()


class ORCALogFileFrameParserMixin:
    """Explicit-state ORCA output frame parser."""

    sidecar_handler: ClassVar[SidecarHandler | None] = ORCA_SIDECARS

    @staticmethod
    def _num_atoms_from_result(result: ModelParseResult) -> int | None:
        atoms = result.fields.get("atoms")
        if isinstance(atoms, list):
            return len(atoms)
        return None

    def _run_structure_phase(self, text: str, result: ModelParseResult) -> ORCALogParsePhase:
        capture_source_evidence = cast(_HasParseMethod, self).capture_source_evidence
        atoms, coords, coordinate_decimal_places = extract_orca_coords(
            text,
            capture_source_evidence=capture_source_evidence,
        )
        if atoms is not None and coords is not None:
            result.set("atoms", atoms)
            result.set("coords", coords)
            if (
                atomic_masses := extract_orca_atomic_masses(
                    text,
                    expected_atom_count=len(atoms),
                    atoms=atoms,
                )
            ) is not None:
                result.set("atomic_masses", atomic_masses)
                result.set("atomic_masses_source", "orca_cartesian_au_mass")
            if capture_source_evidence:
                result.set("coordinate_source", "observed")
                result.set(
                    "coordinate_provenance",
                    "ORCA CARTESIAN COORDINATES (ANGSTROEM) in source atom order",
                )
                if coordinate_decimal_places is not None:
                    result.set("coordinate_decimal_places", coordinate_decimal_places)
        return ORCALogParsePhase.STRUCTURE_ONLY_CHECK

    def _run_structure_only_check(self) -> ORCALogParsePhase:
        return (
            ORCALogParsePhase.DONE
            if cast(_HasParseMethod, self).only_extract_structure
            else ORCALogParsePhase.ENERGY
        )

    def _run_energy_phase(
        self,
        text: str,
        result: ModelParseResult,
        context: FrameParseContext,
    ) -> ORCALogParsePhase:
        typed_self = cast(_HasParseMethod, self)
        energies = extract_orca_energies(
            text,
            capture_source_evidence=typed_self.capture_source_evidence,
            model_chemistry=context.additional_data.get("model_chemistry"),
        )
        if energies is not None:
            result.set("energies", energies)
        if "CARTESIAN GRADIENT" in text or "The final MP2 gradient" in text:
            return ORCALogParsePhase.GRADIENT
        return ORCALogParsePhase.ORBITALS

    def _run_gradient_phase(self, text: str, result: ModelParseResult) -> ORCALogParsePhase:
        forces = extract_orca_forces(
            text, self._num_atoms_from_result(result), result.fields.get("atoms")
        )
        if forces is not None:
            result.set("forces", forces)
            result.set("forces_axis_order", ("atom", "cartesian"))
            result.set("forces_atom_order", "source")
            result.set("forces_orientation", "source")
            if cast(_HasParseMethod, self).capture_source_evidence:
                result.set("force_source_field", "gradient")
                result.set(
                    "force_transformation",
                    "Elementwise negation of the ORCA Cartesian gradient in source atom order",
                )
        return ORCALogParsePhase.ORBITALS

    def _run_orbitals_phase(
        self, text: str, result: ModelParseResult, context: FrameParseContext
    ) -> ORCALogParsePhase:
        if orbitals := extract_orca_orbitals(text):
            result.set("molecular_orbitals", orbitals)
        extract_orca_wavefunction(text, result.fields, context.source_records or {})
        if "VIBRATIONAL FREQUENCIES" in text:
            return ORCALogParsePhase.VIBRATION
        return self._after_vibrations(text)

    @staticmethod
    def _after_vibrations(text: str) -> ORCALogParsePhase:
        if "THERMOCHEMISTRY AT" in text:
            return ORCALogParsePhase.THERMOCHEMISTRY
        return ORCALogParsePhase.POPULATION

    def _run_vibration_phase(self, text: str, result: ModelParseResult) -> ORCALogParsePhase:
        atom_count = self._num_atoms_from_result(result)
        vibrations = extract_orca_vibrations(text, atom_count)
        if (
            vibrations is not None
            and atom_count
            and compatible_mode_count(atom_count, len(vibrations))
        ):
            result.set("vibrations", vibrations)
        return self._after_vibrations(text)

    def _run_thermochemistry_phase(self, text: str, result: ModelParseResult) -> ORCALogParsePhase:
        for field, value in extract_orca_thermochemistry(text).items():
            result.set(field, value)
        return ORCALogParsePhase.POPULATION

    def _run_population_phase(self, text: str, result: ModelParseResult) -> ORCALogParsePhase:
        populations = extract_orca_populations(text, result.fields.get("atoms"))
        if populations is not None:
            result.set("charge_spin_populations", populations)
        if (
            bond_orders := extract_orca_bond_orders(
                text, self._num_atoms_from_result(result), atoms=result.fields.get("atoms")
            )
        ) is not None:
            result.set("bond_orders", bond_orders)
        if (total_spin := extract_orca_total_spin(text)) is not None:
            result.set("total_spin", total_spin)
        if "Nucleus" in text or "J[" in text or "SUMMARY OF ISOTROPIC COUPLING" in text:
            return ORCALogParsePhase.NMR
        return ORCALogParsePhase.POLARIZABILITY

    def _run_nmr_phase(self, text: str, result: ModelParseResult) -> ORCALogParsePhase:
        if (
            nmr := extract_orca_nmr(
                text, self._num_atoms_from_result(result), atoms=result.fields.get("atoms")
            )
        ) is not None:
            result.set("nmr", nmr)
        return ORCALogParsePhase.POLARIZABILITY

    def _run_polarizability_phase(self, text: str, result: ModelParseResult) -> ORCALogParsePhase:
        polarizability = extract_orca_polarizability(text)
        if polarizability is not None:
            result.set("polarizability", polarizability)
        return ORCALogParsePhase.STATUS

    def _run_status_phase(
        self,
        text: str,
        result: ModelParseResult,
        context: FrameParseContext,
    ) -> ORCALogParsePhase:
        status = extract_orca_status(text, include_termination=False)
        if status is not None:
            result.set("status", status)
        running_time = extract_orca_running_time(text)
        if running_time is not None:
            result.set("running_time", running_time)
            result.set("wall_time", running_time)
        result.update(
            extract_orca_cpu_timing(
                text,
                running_time,
                cpu_time=result.fields.get("cpu_time"),
                requested_num_cpu=context.additional_data.get("request_num_cpu"),
                inherited_num_cpu=context.additional_data.get("cpu_time_num_processes"),
                keywords=context.additional_data.get("keywords", ""),
            )
        )
        return ORCALogParsePhase.OPTIMIZATION

    def _run_optimization_phase(self, text: str, result: ModelParseResult) -> ORCALogParsePhase:
        opt_status = extract_orca_geometry_optimization_status(
            text,
            capture_source_evidence=cast(_HasParseMethod, self).capture_source_evidence,
        )
        if opt_status is not None:
            result.set("geometry_optimization_status", opt_status)
        return ORCALogParsePhase.SOLVENT

    def _run_solvent_phase(self, text: str, result: ModelParseResult) -> ORCALogParsePhase:
        solvent = extract_orca_solvent(text)
        if solvent is not None:
            # Preserve a specific request such as SMD(toluene) when the
            # output also has a generic CPCM heading or CUSTOM name.
            result.merge_payload_field("solvent", solvent.model_dump(exclude_none=True))
        return ORCALogParsePhase.ELECTRONIC_STATES

    def _run_electronic_states_phase(
        self, text: str, result: ModelParseResult
    ) -> ORCALogParsePhase:
        method = getattr(self, "_orca_method", None)
        electronic_states = extract_orca_electronic_states(text, method)
        if electronic_states is not None:
            result.set("electronic_states", electronic_states)
        return ORCALogParsePhase.DONE

    def _parse_block_to_result(
        self,
        text: str,
        context: FrameParseContext | None = None,
    ) -> ModelParseResult:
        context = context or FrameParseContext(additional_data={})
        result = ModelParseResult({"qm_software": "ORCA"})
        if context.source_records and (solvent := context.source_records.get("solvent")):
            result.merge_payload_field("solvent", solvent)
        phase = ORCALogParsePhase.STRUCTURE
        while phase is not ORCALogParsePhase.DONE:
            if phase is ORCALogParsePhase.STRUCTURE:
                phase = self._run_structure_phase(text, result)
                count = (context.source_records or {}).get("atom_count")
                if count is not None and self._num_atoms_from_result(result) != count:
                    raise ValueError(
                        "ORCA Cartesian coordinate table does not match the atom count"
                    )
            elif phase is ORCALogParsePhase.STRUCTURE_ONLY_CHECK:
                phase = self._run_structure_only_check()
            elif phase is ORCALogParsePhase.ENERGY:
                phase = self._run_energy_phase(text, result, context)
            elif phase is ORCALogParsePhase.GRADIENT:
                phase = self._run_gradient_phase(text, result)
            elif phase is ORCALogParsePhase.ORBITALS:
                phase = self._run_orbitals_phase(text, result, context)
            elif phase is ORCALogParsePhase.VIBRATION:
                phase = self._run_vibration_phase(text, result)
            elif phase is ORCALogParsePhase.THERMOCHEMISTRY:
                phase = self._run_thermochemistry_phase(text, result)
            elif phase is ORCALogParsePhase.POPULATION:
                phase = self._run_population_phase(text, result)
            elif phase is ORCALogParsePhase.NMR:
                phase = self._run_nmr_phase(text, result)
            elif phase is ORCALogParsePhase.POLARIZABILITY:
                phase = self._run_polarizability_phase(text, result)
            elif phase is ORCALogParsePhase.STATUS:
                phase = self._run_status_phase(text, result, context)
            elif phase is ORCALogParsePhase.OPTIMIZATION:
                phase = self._run_optimization_phase(text, result)
            elif phase is ORCALogParsePhase.SOLVENT:
                phase = self._run_solvent_phase(text, result)
            elif phase is ORCALogParsePhase.ELECTRONIC_STATES:
                phase = self._run_electronic_states_phase(text, result)
            else:
                raise AssertionError(f"Unexpected ORCA log frame parse phase: {phase!r}")
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class ORCALogFileFrameParserMemory(
    ORCALogFileFrameParserMixin, BaseFrameParser[ORCALogFileFrameMemory]
):
    _file_frame_class_ = ORCALogFileFrameMemory


class ORCALogFileFrameParserDisk(
    ORCALogFileFrameParserMixin, BaseFrameParser[ORCALogFileFrameDisk]
):
    _file_frame_class_ = ORCALogFileFrameDisk
