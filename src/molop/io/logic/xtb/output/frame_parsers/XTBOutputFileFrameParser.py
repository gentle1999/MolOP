from __future__ import annotations

from collections.abc import Mapping
from copy import deepcopy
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
from molop.io.logic.xtb.output.frame_models.XTBOutputFileFrame import (
    XTBOutputFileFrameDisk,
    XTBOutputFileFrameMemory,
)
from molop.io.logic.xtb.output.parsers._companions import supplement_xtb_result
from molop.io.logic.xtb.output.parsers._gxtb_extractors import (
    extract_gxtb_electronic,
    extract_gxtb_energy,
    gxtb_source_atoms,
)
from molop.io.logic.xtb.output.parsers._xtb_auxiliary import extract_auxiliary
from molop.io.logic.xtb.output.parsers._xtb_derivatives import xyz_version
from molop.io.logic.xtb.output.parsers._xtb_localized import extract_localized_orbitals
from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
    extract_xtb_bond_orders,
    extract_xtb_coords,
    extract_xtb_dipole,
    extract_xtb_final_energy,
    extract_xtb_final_gradient_norm,
    extract_xtb_optimization_status,
    extract_xtb_orbitals,
    extract_xtb_populations,
    extract_xtb_rotation_constants,
    extract_xtb_single_point_properties,
    extract_xtb_status,
    extract_xtb_thermal_information,
    extract_xtb_timings,
    extract_xtb_vibrations,
    split_xtb_vertical_sections,
    xtb_source_atoms,
)


class XTBOutputParsePhase(Enum):
    AUXILIARY = auto()
    GXTB_ENERGY = auto()
    GXTB_ELECTRONIC = auto()
    STRUCTURE = auto()
    STRUCTURE_ONLY_CHECK = auto()
    ENERGY = auto()
    ORBITALS = auto()
    POPULATIONS = auto()
    RESPONSE = auto()
    VIBRATIONS = auto()
    THERMOCHEMISTRY = auto()
    OPTIMIZATION = auto()
    STATUS = auto()
    DONE = auto()


def _observed_atoms(result: ModelParseResult) -> list[int]:
    return result.fields.get("atoms") or result.fields.get("source_atomic_numbers", [])


class XTBOutputFileFrameParserMixin:
    sidecar_handler: ClassVar[SidecarHandler | None] = supplement_xtb_result

    def _run_structure_phase(
        self,
        text: str,
        result: ModelParseResult,
        context: FrameParseContext,
        *,
        standalone: bool,
    ) -> XTBOutputParsePhase:
        if standalone:
            numbers = gxtb_source_atoms(text)
            count = len(numbers) or None
        else:
            atoms, coords, precision, source_label = extract_xtb_coords(text)
            if atoms is not None and coords is not None:
                result.set("atoms", atoms)
                result.set("coords", coords)
                if cast(_HasParseMethod, self).capture_source_evidence:
                    result.set("coordinate_source", "observed")
                    result.set("coordinate_provenance", f"xTB {source_label} in source atom order")
                    if precision is not None:
                        result.set("coordinate_decimal_places", precision)
                return XTBOutputParsePhase.STRUCTURE_ONLY_CHECK
            reference = (context.source_records or {}).get("vertical", (text, {}))[0]
            numbers, count = xtb_source_atoms(reference)
        # These are axes for atom-indexed properties and sidecar checks.
        # They do not constitute an exportable geometry.
        if numbers:
            result.set("source_atomic_numbers", numbers)
        if count:
            result.set("source_atom_count", count)
        return XTBOutputParsePhase.STRUCTURE_ONLY_CHECK

    def _run_structure_only_check(self, *, standalone: bool) -> XTBOutputParsePhase:
        if cast(_HasParseMethod, self).only_extract_structure:
            return XTBOutputParsePhase.DONE
        if standalone:
            return XTBOutputParsePhase.GXTB_ENERGY
        return XTBOutputParsePhase.ENERGY

    def _run_energy_phase(
        self,
        text: str,
        ion_sections: Mapping[str, str],
        result: ModelParseResult,
        context: FrameParseContext,
    ) -> XTBOutputParsePhase:
        typed_self = cast(_HasParseMethod, self)
        model_chemistry = context.additional_data.get("model_chemistry")
        method = getattr(model_chemistry, "method", None)
        energies = extract_xtb_final_energy(
            text,
            method=method,
            capture_source_evidence=typed_self.capture_source_evidence,
        )
        if energies is not None:
            result.set("energies", energies)
        if (gradient := extract_xtb_final_gradient_norm(text)) is not None:
            result.set("final_gradient_norm", gradient)
        atoms = _observed_atoms(result)
        ions = {}
        for kind, section in ion_sections.items():
            properties = {
                "energies": extract_xtb_final_energy(
                    section,
                    method=method,
                    capture_source_evidence=typed_self.capture_source_evidence,
                ),
                "final_gradient_norm": extract_xtb_final_gradient_norm(section),
                "molecular_orbitals": extract_xtb_orbitals(section),
                "charge_spin_populations": extract_xtb_populations(section, atoms),
                "bond_orders": extract_xtb_bond_orders(
                    section, len(result.fields.get("atoms", [])), atoms=atoms
                ),
                "polarizability": extract_xtb_dipole(section),
            }
            # A delta-SCC value alone is a transition property, not an observed
            # total energy or population of the intermediate ion.
            if any(value is not None for value in properties.values()):
                properties["charge"] = context.additional_data.get("charge", 0) + (
                    1 if kind == "ip" else -1
                )
                ions[kind] = properties
        if ions:
            result.set("vertical_states", ions)
        return XTBOutputParsePhase.ORBITALS

    @staticmethod
    def _run_orbitals_phase(
        text: str, result: ModelParseResult, context: FrameParseContext
    ) -> XTBOutputParsePhase:
        multiplicity = (context.source_records or {}).get("multiplicity")
        if orbitals := extract_xtb_orbitals(text, multiplicity=multiplicity):
            result.set("molecular_orbitals", orbitals)
        if localized := extract_localized_orbitals(text):
            result.set("localized_orbitals", localized)
        return XTBOutputParsePhase.POPULATIONS

    @staticmethod
    def _run_populations_phase(text: str, result: ModelParseResult) -> XTBOutputParsePhase:
        atoms = _observed_atoms(result)
        if populations := extract_xtb_populations(text, atoms):
            result.set("charge_spin_populations", populations)
        if bond_orders := extract_xtb_bond_orders(
            text, len(result.fields.get("atoms", [])), atoms=atoms
        ):
            result.set("bond_orders", bond_orders)
        return XTBOutputParsePhase.RESPONSE

    @staticmethod
    def _run_response_phase(text: str, result: ModelParseResult) -> XTBOutputParsePhase:
        if dipole := extract_xtb_dipole(text):
            result.set("polarizability", dipole)
        rotation_constants = extract_xtb_rotation_constants(text)
        if rotation_constants is not None:
            result.set("rotation_constants", rotation_constants)
        return XTBOutputParsePhase.VIBRATIONS

    @staticmethod
    def _run_vibration_phase(
        text: str, result: ModelParseResult, context: FrameParseContext, *, standalone: bool
    ) -> XTBOutputParsePhase:
        method = context.additional_data.get("method")
        count = len(_observed_atoms(result)) or result.fields.get("source_atom_count", 0)
        # Single-point stdout can omit coordinates while printing a complete
        # indexed charge table, including standalone g-xTB's EEQ table.
        if not count and (populations := result.fields.get("charge_spin_populations")):
            count = len(next(iter(populations.populations.values())).values)
        vibrations = extract_xtb_vibrations(
            text, standalone=standalone, method=method, atom_count=count
        )
        if vibrations and (not count or compatible_mode_count(count, len(vibrations))):
            result.set("vibrations", vibrations)
        if standalone:
            return XTBOutputParsePhase.STATUS
        return XTBOutputParsePhase.THERMOCHEMISTRY

    @staticmethod
    def _run_thermochemistry_phase(text: str, result: ModelParseResult) -> XTBOutputParsePhase:
        if thermal := extract_xtb_thermal_information(text):
            result.set("thermal_informations", thermal)
        return XTBOutputParsePhase.OPTIMIZATION

    @staticmethod
    def _run_optimization_phase(
        text: str, result: ModelParseResult, context: FrameParseContext
    ) -> XTBOutputParsePhase:
        tasks = context.additional_data.get("task_requests")
        requested = any(task.task_type == "opt" for task in tasks) if tasks is not None else None
        optimization, gradient_norm, gradient_threshold = extract_xtb_optimization_status(
            text, requested=requested
        )
        if optimization is not None:
            result.set("geometry_optimization_status", optimization)
        if gradient_norm is not None:
            result.set("gradient_norm", gradient_norm)
        if gradient_threshold is not None:
            result.set("gradient_norm_threshold", gradient_threshold)
        return XTBOutputParsePhase.STATUS

    @staticmethod
    def _run_status_phase(
        text: str, result: ModelParseResult, context: FrameParseContext
    ) -> XTBOutputParsePhase:
        if context.source_records is not None:
            result.update(deepcopy(context.source_records["status_fields"]))
        else:
            result.set("status", extract_xtb_status(text))
            result.update(extract_xtb_timings(text))
        return XTBOutputParsePhase.DONE

    def _parse_block_to_result(
        self,
        text: str,
        context: FrameParseContext | None = None,
    ) -> ModelParseResult:
        context = context or FrameParseContext(additional_data={})
        parser = cast(_HasParseMethod, self)
        standalone = context.additional_data.get("qm_software") == "g-xTB"
        kind = context.additional_data.get("auxiliary_kind")
        result = ModelParseResult()
        if kind:
            phase = XTBOutputParsePhase.AUXILIARY
        else:
            result.set("qm_software", "g-xTB" if standalone else "xTB")
            phase = XTBOutputParsePhase.STRUCTURE
        reference = text
        while phase is not XTBOutputParsePhase.DONE:
            if phase is XTBOutputParsePhase.AUXILIARY:
                if kind == "xyz":
                    # Concatenated optimization logs can span xTB builds.
                    result.set("qm_software_version", xyz_version(text) or "")
                result.update(
                    extract_auxiliary(
                        text,
                        context.additional_data["auxiliary_kind"],
                        structure_only=parser.only_extract_structure,
                        evidence=parser.capture_source_evidence,
                        method=context.additional_data.get("method"),
                        json_data=(context.source_records or {}).get("json"),
                    )
                )
                phase = XTBOutputParsePhase.DONE
            elif phase is XTBOutputParsePhase.STRUCTURE:
                phase = self._run_structure_phase(text, result, context, standalone=standalone)
            elif phase is XTBOutputParsePhase.STRUCTURE_ONLY_CHECK:
                phase = self._run_structure_only_check(standalone=standalone)
            elif phase is XTBOutputParsePhase.GXTB_ENERGY:
                result.update(
                    extract_gxtb_energy(
                        text, capture_source_evidence=parser.capture_source_evidence
                    )
                )
                phase = XTBOutputParsePhase.GXTB_ELECTRONIC
            elif phase is XTBOutputParsePhase.GXTB_ELECTRONIC:
                result.update(extract_gxtb_electronic(text, _observed_atoms(result)))
                phase = XTBOutputParsePhase.VIBRATIONS
            elif phase is XTBOutputParsePhase.ENERGY:
                if context.source_records is None:
                    reference, ion_sections = split_xtb_vertical_sections(text)
                else:
                    reference, ion_sections = context.source_records.get("vertical", (text, {}))
                phase = self._run_energy_phase(reference, ion_sections, result, context)
            elif phase is XTBOutputParsePhase.ORBITALS:
                phase = self._run_orbitals_phase(reference, result, context)
            elif phase is XTBOutputParsePhase.POPULATIONS:
                phase = self._run_populations_phase(reference, result)
                if properties := extract_xtb_single_point_properties(text, _observed_atoms(result)):
                    result.set("single_point_properties", properties)
            elif phase is XTBOutputParsePhase.RESPONSE:
                phase = self._run_response_phase(reference, result)
            elif phase is XTBOutputParsePhase.VIBRATIONS:
                phase = self._run_vibration_phase(text, result, context, standalone=standalone)
            elif phase is XTBOutputParsePhase.THERMOCHEMISTRY:
                phase = self._run_thermochemistry_phase(text, result)
            elif phase is XTBOutputParsePhase.OPTIMIZATION:
                phase = self._run_optimization_phase(reference, result, context)
            elif phase is XTBOutputParsePhase.STATUS:
                phase = self._run_status_phase(text, result, context)
            else:
                raise AssertionError(f"Unexpected xTB output parse phase: {phase!r}")
        return result

    def _parse_frame(self, block: str, *, context: FrameParseContext) -> Mapping[str, Any]:
        return self._parse_block_to_result(block, context).model_data()


class XTBOutputFileFrameParserMemory(
    XTBOutputFileFrameParserMixin,
    BaseFrameParser[XTBOutputFileFrameMemory],
):
    _file_frame_class_ = XTBOutputFileFrameMemory


class XTBOutputFileFrameParserDisk(
    XTBOutputFileFrameParserMixin,
    BaseFrameParser[XTBOutputFileFrameDisk],
):
    _file_frame_class_ = XTBOutputFileFrameDisk


__all__ = ["XTBOutputFileFrameParserDisk", "XTBOutputFileFrameParserMemory"]
