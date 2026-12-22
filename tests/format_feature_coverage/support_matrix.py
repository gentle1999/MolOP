from __future__ import annotations

from dataclasses import dataclass
from typing import Literal


FormatGroup = Literal["structure", "qm-input", "qm-output", "special"]
SupportLevel = Literal["supported", "partial", "fixture-covered", "intentionally-unsupported"]


@dataclass(frozen=True)
class FeatureSupport:
    area: str
    support: SupportLevel
    scope: str
    limitations: str
    tests: tuple[str, ...]


@dataclass(frozen=True)
class FormatSupport:
    format_id: str
    group: FormatGroup
    title: str
    extensions: tuple[str, ...]
    read: bool
    write: bool
    registry_role: str
    data_level: str
    summary: str
    features: tuple[FeatureSupport, ...]


BUILTIN_READER_FORMATS = frozenset(
    {
        "g16log",
        "g16fchk",
        "gjf",
        "orcainp",
        "orcaout",
        "orcahess",
        "orcajson",
        "engrad",
        "qchemout",
        "qchemfchk",
        "xtbout",
        "gxtbout",
        "xtbaux",
        "cube",
        "molden",
        "wfn",
        "sdf",
        "smi",
        "xyz",
    }
)
BUILTIN_WRITER_FORMATS = frozenset(
    {"cml", "cube", "fakeg", "gjf", "molden", "orcainp", "sdf", "smi", "wfn", "xyz"}
)
SPECIAL_CODEC_IDS = frozenset({"openbabel-fallback"})

FORMAT_GROUPS: dict[FormatGroup, tuple[str, ...]] = {
    "structure": ("xyz", "sdf", "smi", "cml"),
    "qm-input": ("gjf", "orcainp"),
    "qm-output": (
        "g16log",
        "g16fchk",
        "orcaout",
        "orcahess",
        "orcajson",
        "engrad",
        "qchemout",
        "qchemfchk",
        "xtbout",
        "gxtbout",
        "xtbaux",
        "cube",
        "molden",
        "wfn",
        "fakeg",
    ),
    "special": ("openbabel-fallback",),
}

FORMAT_SUPPORT: dict[str, FormatSupport] = {
    "xyz": FormatSupport(
        format_id="xyz",
        group="structure",
        title="XYZ coordinates",
        extensions=(".xyz",),
        read=True,
        write=True,
        registry_role="reader, file writer, frame writer",
        data_level="coordinates",
        summary="Standard XYZ coordinate IO with charge/multiplicity comment support.",
        features=(
            FeatureSupport(
                area="Reader",
                support="supported",
                scope="Standard multi-frame XYZ files; charge and multiplicity in comments; file-level charge/multiplicity finalized from the first frame.",
                limitations="No graph recovery; malformed atom counts or incomplete frames fail during parse-phase mismatch handling.",
                tests=(
                    "tests/test_parsers_smoke.py::test_autoparser_xyz_smoke",
                    "tests/test_io_registry_and_batch_more.py::test_base_file_parser_finalizes_file_charge_and_multiplicity_from_first_frame",
                ),
            ),
            FeatureSupport(
                area="Writer and conversion",
                support="supported",
                scope="File/frame XYZ rendering, explicit comment override, and registry conversion from coordinate-bearing parsed files.",
                limitations="Writer uses coordinate semantics; graph-only metadata is not encoded by XYZ.",
                tests=(
                    "tests/test_structure_format_features.py::test_xyz_frame_writer_uses_explicit_comment_override",
                    "tests/test_io_convert_registry_smoke.py::test_registry_convert_g16log_smoke",
                    "tests/test_format_transform_output_dir.py::test_format_transform_batch_output_dir_writes_under_requested_dir",
                ),
            ),
            FeatureSupport(
                area="Format mismatch handling",
                support="supported",
                scope="Simple-format mismatch detection is deferred to normal parsing to avoid a second IO probe.",
                limitations="No separate file-level fingerprint is required for XYZ.",
                tests=(
                    "tests/test_io_registry_and_batch_more.py::test_simple_coordinate_readers_defer_mismatch_to_parse_phase",
                ),
            ),
        ),
    ),
    "sdf": FormatSupport(
        format_id="sdf",
        group="structure",
        title="SDF/MOL structures",
        extensions=(".sdf", ".sd", ".mol"),
        read=True,
        write=True,
        registry_role="reader, file writer, frame writer",
        data_level="coordinates on read; graph required on write",
        summary="SDF/MOL structure IO backed by RDKit graph extraction and strict graph writer semantics.",
        features=(
            FeatureSupport(
                area="Reader",
                support="supported",
                scope="SDF/MOL blocks parsed into atom, coordinate, bond, formal charge, radical, total charge, and multiplicity fields.",
                limitations="Arbitrary SD data-field round-trip is not advertised by the tested contract.",
                tests=("tests/test_autoparser_sdf_tmpfile.py::test_autoparser_sdf_tmpfile",),
            ),
            FeatureSupport(
                area="Writer graph policy",
                support="supported",
                scope="SDF file/frame writer requires graph-capable input, defaults to strict graph semantics, and supports RDKit/OpenBabel rendering engines.",
                limitations="Coords-only override is rejected when no coords-only SDF writer exists.",
                tests=(
                    "tests/test_structure_format_features.py::test_sdf_frame_writer_supports_rdkit_openbabel_engines_and_rejects_unknown_engine",
                    "tests/test_io_registry_and_batch_more.py::test_registry_builtin_default_graph_policies_match_format_semantics",
                    "tests/test_io_registry_and_batch_more.py::test_registry_raises_when_coords_override_has_no_coords_writer",
                ),
            ),
            FeatureSupport(
                area="Registry conversion",
                support="supported",
                scope="Parsed structures can be converted to SDF through the codec registry.",
                limitations="Conversion quality depends on recovered or transformed graph data.",
                tests=("tests/test_io_convert_registry_smoke.py::test_registry_convert_xyz_smoke",),
            ),
        ),
    ),
    "smi": FormatSupport(
        format_id="smi",
        group="structure",
        title="SMILES records",
        extensions=(".smi", ".txt"),
        read=True,
        write=True,
        registry_role="reader, file writer, frame writer",
        data_level="coordinates on read; graph required on write",
        summary="SMILES record IO with graph-derived charge/multiplicity and canonical SMILES writing.",
        features=(
            FeatureSupport(
                area="Reader",
                support="supported",
                scope="Non-empty SMILES records; first whitespace token parsed; 2D coordinates, graph, formal charge/radical, charge, and multiplicity derived by RDKit.",
                limitations="Trailing record names or columns are not part of the advertised parsed-data contract; input 3D coordinates cannot be preserved.",
                tests=(
                    "tests/test_autoparser_smi_tmpfile.py::test_autoparser_smi_tmpfile",
                    "tests/test_structure_format_features.py::test_smi_reader_uses_first_token_and_writer_canonicalizes",
                ),
            ),
            FeatureSupport(
                area="Writer graph policy",
                support="supported",
                scope="Canonical graph-derived SMILES writer with strict graph semantics.",
                limitations="Coords-only rendering is not the default writer contract.",
                tests=(
                    "tests/test_structure_format_features.py::test_smi_reader_uses_first_token_and_writer_canonicalizes",
                    "tests/test_io_registry_and_batch_more.py::test_registry_builtin_default_graph_policies_match_format_semantics",
                    "tests/test_io_convert_registry_smoke.py::test_registry_convert_xyz_smoke",
                ),
            ),
            FeatureSupport(
                area="Registry conversion",
                support="supported",
                scope="Gaussian output structures can be converted to SMILES through the registry.",
                limitations="Conversion depends on successful graph recovery or transformation.",
                tests=(
                    "tests/test_io_convert_registry_smoke.py::test_registry_convert_g16log_smoke",
                ),
            ),
        ),
    ),
    "gjf": FormatSupport(
        format_id="gjf",
        group="qm-input",
        title="Gaussian input",
        extensions=(".gjf", ".gif", ".com", ".gau", ".gjc"),
        read=True,
        write=True,
        registry_role="reader, file writer, frame writer",
        data_level="coordinates and QM input semantics",
        summary="Gaussian input parsing/rendering with route, molecule specification, Link1, and additional-section coverage.",
        features=(
            FeatureSupport(
                area="Fixture parse/render inventory",
                support="fixture-covered",
                scope="Maintained Gaussian input fixtures are parseable and renderable.",
                limitations="Coverage is fixture-anchored rather than a complete Gaussian grammar proof.",
                tests=(
                    "tests/test_g16gjf_fixtures_coverage.py::test_g16gjf_all_fixtures_are_parseable_and_renderable",
                ),
            ),
            FeatureSupport(
                area="Route semantics",
                support="partial",
                scope="Model chemistry, job types, dispersion, solvation, population requests, and HF handling are parsed into shared semantic containers.",
                limitations="Functional is populated only for DFT/hybrid/double-hybrid semantics; method-specific Gaussian keywords outside tests may remain raw or unstructured.",
                tests=(
                    "tests/test_gaussian_route_semantics.py::test_shared_gaussian_route_parser_extracts_model_chemistry_and_capabilities",
                    "tests/test_gaussian_route_semantics.py::test_hf_route_does_not_populate_functional",
                    "tests/test_gaussian_route_semantics.py::test_shared_semantic_route_exposes_structured_dispersion_and_solvation",
                    "tests/test_gaussian_route_semantics.py::test_shared_route_parser_supports_more_gaussian_job_types_and_params",
                ),
            ),
            FeatureSupport(
                area="Molecule specification",
                support="partial",
                scope="Cartesian, integer Cartesian, Z-matrix variables, free delimiters, fragments, and invalid-domain diagnostics.",
                limitations="Supported cases are the explicit molecule-spec grammar variants covered by tests.",
                tests=(
                    "tests/test_gjf_spec_cases.py::test_zmat_labeled_variable_blocks_are_applied_to_atom_lines",
                    "tests/test_gjf_spec_cases.py::test_zmat_unlabeled_variable_blocks_are_applied_by_position",
                    "tests/test_gjf_spec_cases.py::test_free_format_delimiters_are_parsed_and_rendered_canonically",
                    "tests/test_gjf_spec_cases.py::test_integer_cartesian_coordinates_are_not_misparsed_as_zmatrix",
                    "tests/test_gjf_spec_cases.py::test_multifragment_assignments_match_declared_pairs",
                    "tests/test_gjf_spec_cases.py::test_invalid_zmatrix_domains_raise_clear_errors",
                ),
            ),
            FeatureSupport(
                area="Additional sections",
                support="partial",
                scope="ModRedundant, GIC, NBO, structured rendering, and mixed-section diagnostics.",
                limitations="Mixed GIC/ModRedundant sections intentionally fall back to unknown with diagnostics.",
                tests=(
                    "tests/test_gjf_spec_cases.py::test_modredundant_additional_section_detected_as_typed_section",
                    "tests/test_gjf_spec_cases.py::test_gic_additional_section_detected_as_typed_section",
                    "tests/test_gjf_spec_cases.py::test_nbo_additional_section_detected_as_typed_section",
                    "tests/test_gjf_spec_cases.py::test_mixed_gic_and_modredundant_section_falls_back_to_unknown_with_diagnostic",
                    "tests/test_gjf_spec_cases.py::test_render_prefers_structured_additional_sections",
                ),
            ),
            FeatureSupport(
                area="Link1, includes, and writer options",
                support="partial",
                scope=(
                    "Link1 uses exact source spans with blank-line validation; Geom=AllCheck "
                    "and checkpoint propagation during transform are supported."
                ),
                limitations=(
                    "@include crosses source artifacts and is rejected with "
                    "MOL.PARSE.GJF_INCLUDE_PROVENANCE_UNSUPPORTED; not every Gaussian writer "
                    "option is covered."
                ),
                tests=(
                    "tests/test_gjf_spec_strictness.py::test_link1_requires_blank_line_before_separator",
                    "tests/test_gjf_spec_strictness.py::test_geom_allcheck_allows_missing_title_and_molecule_sections",
                    "tests/test_gjf_include_handling.py::test_gjf_disk_parser_rejects_include_without_multi_artifact_spans",
                    "tests/test_format_transform_output_dir.py::test_format_transform_gjf_chk_propagation_single_file",
                    "tests/test_qm_inputs.py::test_task_round_trip_and_charge_override",
                    "tests/test_qm_inputs.py::test_common_input_is_a_fresh_non_mutating_request",
                ),
            ),
        ),
    ),
    "g16fchk": FormatSupport(
        format_id="g16fchk",
        group="qm-output",
        title="Gaussian formatted checkpoint",
        extensions=(".fchk", ".fch", ".fck"),
        read=True,
        write=False,
        registry_role="reader",
        data_level="single-frame Gaussian QM results and coordinates",
        summary="Gaussian formatted checkpoint parsing through typed fixed-width records.",
        features=(
            FeatureSupport(
                area="File recognition and fixture inventory",
                support="fixture-covered",
                scope="Reads Gaussian formatted-checkpoint scalar and array records; all maintained fchk fixtures, including large files, produce one result frame.",
                limitations="Binary checkpoint files are not accepted; unknown formatted-checkpoint records are skipped unless mapped to a shared field.",
                tests=(
                    "tests/test_g16fchk_parser.py::test_g16fchk_all_maintained_fixtures_parse",
                    "tests/test_g16fchk_parser.py::test_g16fchk_probe_does_not_claim_gaussian_log",
                    "tests/test_g16fchk_parser.py::test_g16fchk_record_decoder_handles_fixed_width_character_arrays",
                ),
            ),
            FeatureSupport(
                area="Metadata and route semantics",
                support="partial",
                scope="Exposes title, Gaussian version, route, charge, multiplicity, model chemistry, tasks, dispersion, solvation, and open-shell treatment from the route and fchk summary header.",
                limitations="Route semantics follow the shared Gaussian grammar; unknown route tokens remain unstructured, and fchk does not contain runtime or complete Link 0 input text.",
                tests=(
                    "tests/test_g16fchk_parser.py::test_g16fchk_frequency_fixture_exposes_structured_results",
                    "tests/test_g16fchk_parser.py::test_g16fchk_correlated_energy_fields_are_preserved",
                    "tests/test_g16fchk_parser.py::test_g16fchk_record_decoder_handles_fixed_width_character_arrays",
                ),
            ),
            FeatureSupport(
                area="Geometry and Cartesian derivatives",
                support="partial",
                scope="Parses atomic numbers, Bohr coordinates, Cartesian gradients as forces, and packed Cartesian force constants as a symmetric Hessian with source-order conventions.",
                limitations="A formatted checkpoint represents one current geometry rather than an optimization trajectory; coordinate orientation is reported as source orientation without reconstructing the original input transform.",
                tests=(
                    "tests/test_g16fchk_parser.py::test_g16fchk_frequency_fixture_exposes_structured_results",
                    "tests/test_g16fchk_parser.py::test_g16fchk_only_extract_structure_skips_property_arrays",
                    "tests/test_g16fchk_parser.py::test_g16fchk_autoparser_preserves_single_source_span",
                ),
            ),
            FeatureSupport(
                area="Energies, orbitals, and spin",
                support="partial",
                scope="Parses SCF/reference, MP2, MP3, MP4, CCSD, CCSD(T), and final total energies; alpha/beta orbital energies and occupancies; and S-squared spin information.",
                limitations="Occupations derived from electron counts describe the reference. Extra energy labels outside the mapped set stay absent.",
                tests=(
                    "tests/test_g16fchk_parser.py::test_g16fchk_frequency_fixture_exposes_structured_results",
                    "tests/test_g16fchk_parser.py::test_g16fchk_correlated_energy_fields_are_preserved",
                ),
            ),
            FeatureSupport(
                area="Populations and electric response",
                support="partial",
                scope="Parses atom-count-aligned Mulliken, NPA, ESP, APT, Hirshfeld/CM5, and available spin population records plus dipole, packed polarizability, and quadrupole values with atomic-unit conversion.",
                limitations="Only records actually present in the fchk are exposed; bond orders, hyperfine tensors, and higher electric-response arrays are not currently mapped.",
                tests=(
                    "tests/test_g16fchk_parser.py::test_g16fchk_frequency_fixture_exposes_structured_results",
                    "tests/test_g16fchk_parser.py::test_g16fchk_npa_population_is_structured_when_present",
                    "tests/test_g16fchk_parser.py::test_g16fchk_population_records_support_spin_and_extensible_schemes",
                ),
            ),
            FeatureSupport(
                area="Vibrations, thermochemistry, and status",
                support="partial",
                scope="Parses frequencies, masses, force constants, IR, normal modes, derivative-evidenced Raman activity and P/U ratios, thermal totals, derived TCE/TCH/TCG with equations, temperature/pressure when printed, Job Status and optimization completion.",
                limitations="Raman requires complete polarizability derivatives. ROA/VCD and convergence history remain unmapped; thermal totals do not establish an entropy model.",
                tests=(
                    "tests/test_gaussian_xtb_properties.py::test_gaussian_raman_activity_and_both_polarizations_match_fchk",
                    "tests/test_gaussian_xtb_properties.py::test_fchk_thermal_corrections_are_derived_and_export_their_basis",
                    "tests/test_g16fchk_parser.py::test_g16fchk_frequency_fixture_exposes_structured_results",
                ),
            ),
            FeatureSupport(
                area="NMR shielding and spin-spin coupling",
                support="partial",
                scope="Exposes per-atom magnetic shielding tensors and isotropic, anisotropic, and principal values; formatted-checkpoint FC, SD, PSO, and DSO reduced-coupling contributions; and their total K matrix in Hz.",
                limitations="Coverage requires the NMR shielding and isotropic spin-spin records; formatted checkpoints do not provide the isotope information needed to reconstruct J, and referenced chemical shifts and EPR data are not mapped.",
                tests=(
                    "tests/test_g16fchk_parser.py::test_g16fchk_nmr_shielding_matches_corresponding_log",
                    "tests/test_g16fchk_parser.py::test_g16fchk_nmr_spin_spin_components_reconstruct_total_k",
                ),
            ),
            FeatureSupport(
                area="Wavefunction and AO matrices",
                support="partial",
                scope="Reads shell assignments, Gaussian contractions, MO coefficients, the orthonormal basis, and labeled total and spin density matrices.",
                limitations="Only independent orbitals are stored. Invalid or incomplete optional arrays stay absent.",
                tests=(
                    "tests/test_wavefunction.py::test_fchk_independent_function_count_and_density",
                    "tests/test_wavefunction.py::test_gaussian_shared_open_shell_and_orthonormal_basis",
                    "tests/test_wavefunction.py::test_gaussian_natural_occupations_reconstruct_mp2_density",
                ),
            ),
        ),
    ),
    "g16log": FormatSupport(
        format_id="g16log",
        group="qm-output",
        title="Gaussian output",
        extensions=(".log", ".out", ".g16", ".gal", ".irc", ".gau", ".g98", ".fakeg"),
        read=True,
        write=False,
        registry_role="reader",
        data_level="coordinates and QM results",
        summary="Gaussian output parsing for common downstream computational chemistry data: job metadata, route semantics, structures, energies, thermochemistry, vibrations, orbitals, populations, gradients, response properties, archive data, and termination metadata.",
        features=(
            FeatureSupport(
                area="Gaussian job metadata",
                support="fixture-covered",
                scope="Software/version metadata, route text, title, charge, multiplicity, and accumulated running time are exposed where present.",
                limitations="The reader normalizes fields and does not preserve original log line ordering or byte layout.",
                tests=(
                    "tests/test_parsers_smoke.py::test_autoparser_g16log_smoke",
                    "tests/test_g16log_component_tree_payloads.py::test_g16log_first_frame_header_payloads_come_from_frame_data",
                    "tests/test_g16log_numeric_regression.py::test_g16log_file_running_time_is_accumulated_into_model_field",
                    "tests/test_g16log_component_tree.py::test_g16log_component_registry_exposes_declared_component_classes",
                ),
            ),
            FeatureSupport(
                area="Title card",
                support="fixture-covered",
                scope="Gaussian title card text is available as a normalized job title when present.",
                limitations="Only the normalized title text is advertised; surrounding raw Gaussian formatting is not preserved.",
                tests=(
                    "tests/test_g16log_component_tree_payloads.py::test_g16log_first_frame_header_payloads_come_from_frame_data",
                    "tests/test_g16log_component_tree.py::test_g16log_first_frame_includes_link1_header_component_from_frame_data",
                ),
            ),
            FeatureSupport(
                area="Route keywords and calculation setup",
                support="partial",
                scope="Route keywords are exposed as raw text and parsed into model chemistry, job types, dispersion, solvation, population requests, and HF handling where recognized.",
                limitations="Method-specific Gaussian keywords outside covered cases may remain raw instead of structured.",
                tests=(
                    "tests/test_g16log_component_tree_payloads.py::test_g16log_first_frame_header_payloads_come_from_frame_data",
                    "tests/test_gaussian_route_semantics.py::test_g16log_frame_exposes_shared_semantic_route",
                ),
            ),
            FeatureSupport(
                area="Input and standard orientations",
                support="fixture-covered",
                scope="Input orientation and standard orientation blocks provide atoms, coordinates, and standard coordinates where Gaussian prints them.",
                limitations="Distance-matrix and stoichiometry printouts are not advertised as separate structured fields.",
                tests=(
                    "tests/test_parsers_smoke.py::test_autoparser_g16log_smoke",
                    "tests/test_g16log_component_tree.py::test_g16log_component_tree_builds_major_nodes_from_frame_data",
                    "tests/test_g16log_component_tree_payloads.py::test_g16log_component_tree_major_components_expose_model_payloads",
                ),
            ),
            FeatureSupport(
                area="Rotational constants",
                support="fixture-covered",
                scope="Rotational constants are exposed as frame-level frequency quantities when Gaussian prints them.",
                limitations="Raw principal-axis diagnostic text is not preserved as a separate structured field.",
                tests=(
                    "tests/test_g16log_component_tree.py::test_g16log_component_tree_builds_major_nodes_from_frame_data",
                    "tests/test_g16log_component_tree.py::test_g16log_component_registry_exposes_declared_component_classes",
                ),
            ),
            FeatureSupport(
                area="SCF and electronic energies",
                support="partial",
                scope="SCF, Gaussian External, reference, electronic, and method-specific energies are exposed where present; values printed in the main log take precedence over duplicate archive-tail values.",
                limitations="External energies require Gaussian's explicit External result or RExternal archive record; not every Gaussian post-HF or correction energy table is guaranteed structured.",
                tests=(
                    "tests/test_g16log_state_machine_parser.py::test_g16log_state_machine_frame_parser_matches_file_parser_frames",
                    "tests/test_g16log_state_machine_parser.py::test_g16log_state_machine_preserves_live_reference_energy_over_archive_value",
                    "tests/test_g16log_state_machine_parser.py::test_g16log_state_machine_parses_external_energy_and_status",
                    "tests/test_g16log_state_machine_parser.py::test_g16log_external_archive_frame_uses_archive_energy_as_success_evidence",
                    "tests/test_g16log_component_tree.py::test_g16log_cycle_component_renders_scf_summary_from_frame_data",
                ),
            ),
            FeatureSupport(
                area="Molecular orbitals and population analysis",
                support="partial",
                scope="Parses molecular orbital energies and occupancies, atomic population schemes, multipole values, and independent total/alpha/beta NBO Wiberg, overlap-weighted NAO and MO bond-order matrices.",
                limitations="Detailed NBO orbital analysis and population schemes without recognized tables are not mapped.",
                tests=(
                    "tests/test_gaussian_xtb_properties.py::test_gaussian_closed_shell_nbo_matrices_reach_common_container",
                    "tests/test_gaussian_xtb_properties.py::test_gaussian_nbo_spin_channels_are_independent_observations",
                    "tests/test_g16log_mo_regression.py::test_default_g16log_parser_preserves_open_shell_mo_counts",
                    "tests/test_g16log_mo_regression.py::test_default_g16log_parser_handles_concatenated_orbital_energies",
                    "tests/test_g16log_component_tree_payloads.py::test_g16log_component_tree_major_components_expose_model_payloads",
                    "tests/test_g16log_state_machine_parser.py::test_g16log_open_shell_mulliken_and_npa_populations_are_both_retained",
                    "tests/test_g16log_state_machine_parser.py::test_g16log_esp_population_uses_extensible_series",
                ),
            ),
            FeatureSupport(
                area="Vibrational frequencies and IR intensities",
                support="partial",
                scope="Parses frequencies, reduced masses, force constants, IR intensities, displacement vectors, Raman activities and separate P/U depolarization ratios, including a single linear-molecule mode.",
                limitations="VCD, ROA and resonance Raman variants remain outside the tested contract.",
                tests=(
                    "tests/test_gaussian_xtb_properties.py::test_gaussian_raman_activity_and_both_polarizations_match_fchk",
                    "tests/test_gaussian_xtb_properties.py::test_gaussian_linear_one_mode_keeps_displacements_and_raman",
                    "tests/test_g16log_numeric_regression.py::test_default_g16log_parser_handles_concatenated_frequency_values",
                    "tests/test_g16log_component_tree.py::test_g16log_component_tree_expands_l716_child_nodes",
                    "tests/test_g16log_component_tree_payloads.py::test_g16log_l716_vibration_mode_children_expose_per_mode_semantics",
                    "tests/test_g16log_numeric_regression.py::test_gaussian_reader_recovers_xtb_g98_modes_without_placeholder_columns",
                ),
            ),
            FeatureSupport(
                area="Thermochemistry",
                support="partial",
                scope="Thermochemistry exposes temperature, pressure, molecular mass, moments of inertia, rotational symmetry number, rotational and vibrational temperatures, rotational constants, ZPVE, thermal energy, enthalpy, Gibbs free energy, entropy, and heat capacity where present.",
                limitations="Thermochemistry coverage is example-based and tied to frequency-style Gaussian outputs.",
                tests=(
                    "tests/test_g16log_component_tree.py::test_g16log_component_tree_expands_l716_child_nodes",
                    "tests/test_g16log_component_tree_payloads.py::test_g16log_l716_children_decompose_model_payloads",
                    "tests/test_g16log_fakeg_render.py::test_g16log_rendered_fakeg_can_be_reparsed_with_frequency_and_thermochemistry",
                ),
            ),
            FeatureSupport(
                area="Dipole and polarizability",
                support="partial",
                scope="Dipole and polarizability response values are exposed where Gaussian prints covered response-property sections.",
                limitations="Only example-backed response fields are advertised; every Gaussian response-property variant is not guaranteed structured.",
                tests=(
                    "tests/test_g16log_state_machine_parser.py::test_g16log_state_machine_frame_parser_matches_file_parser_frames",
                    "tests/test_g16log_numeric_regression.py::test_extract_labeled_float_tokens_handles_concatenated_polarizability_values",
                    "tests/test_g16log_component_tree_payloads.py::test_g16log_l716_children_decompose_model_payloads",
                ),
            ),
            FeatureSupport(
                area="NMR shielding and spin-spin coupling",
                support="partial",
                scope="Gaussian GIAO output exposes per-atom shielding tensors, observed isotropic and anisotropic values, principal values, total K/J spin-spin coupling matrices, and FC, SD, PSO, and DSO contribution matrices in Hz.",
                limitations="Coverage is fixture-backed for the standard SCF GIAO print family; referenced chemical shifts, EPR, and other gauges are not structured.",
                tests=(
                    "tests/test_g16log_nmr.py::test_g16log_nmr_shielding_tensors_are_attached_to_property_frame",
                    "tests/test_g16log_nmr.py::test_g16log_nmr_total_spin_spin_coupling_matrices_are_structured",
                ),
            ),
            FeatureSupport(
                area="Cartesian gradients and forces",
                support="partial",
                scope="Cartesian force arrays are exposed when Gaussian prints the covered force section.",
                limitations="Only the normalized force array is advertised; auxiliary force diagnostics are not separately documented.",
                tests=(
                    "tests/test_g16log_state_machine_parser.py::test_g16log_state_machine_frame_parser_matches_file_parser_frames",
                    "tests/test_g16log_component_tree.py::test_g16log_component_tree_builds_major_nodes_from_frame_data",
                ),
            ),
            FeatureSupport(
                area="Cartesian Hessian",
                support="partial",
                scope="Cartesian Hessian data is exposed when Gaussian prints the covered second-derivative section.",
                limitations="The advertised contract is the normalized Hessian field, not every printed second-derivative diagnostic.",
                tests=(
                    "tests/test_g16log_state_machine_parser.py::test_g16log_state_machine_frame_parser_matches_file_parser_frames",
                    "tests/test_g16log_component_tree.py::test_g16log_component_tree_builds_major_nodes_from_frame_data",
                ),
            ),
            FeatureSupport(
                area="Geometry optimization convergence",
                support="partial",
                scope="Berny optimization summaries expose convergence thresholds, force/displacement values, energy change, and optimized-state flags where present.",
                limitations="Only covered Berny summary forms are advertised; optimizer diagnostics outside tested fixtures may remain unstructured.",
                tests=(
                    "tests/test_g16log_state_machine_parser.py::test_g16log_state_machine_frame_parser_matches_file_parser_frames",
                    "tests/test_g16log_component_tree.py::test_g16log_component_tree_builds_major_nodes_from_frame_data",
                    "tests/test_g16log_fakeg_render.py::test_g16log_file_model_can_render_fakeg_for_all_frames",
                ),
            ),
            FeatureSupport(
                area="Gaussian archive section",
                support="partial",
                scope="Archive-tail data can provide metadata, coordinates, energies, thermochemistry, polarizability, and Hessian fallback or augmentation fields.",
                limitations="Live parsed fields take precedence where applicable; only explicit RExternal plus archive energy supplies electronic-success evidence, while temperature and pressure are not inferred.",
                tests=(
                    "tests/test_g16log_state_machine_parser.py::test_g16log_state_machine_uses_archive_energies_without_inventing_live_status",
                    "tests/test_g16log_component_tree_payloads.py::test_g16log_component_tree_major_components_expose_model_payloads",
                    "tests/test_g16log_component_tree.py::test_g16log_components_expose_child_constraint_contracts",
                ),
            ),
            FeatureSupport(
                area="Termination status",
                support="partial",
                scope=(
                    "Gaussian termination evidence is segment-scoped and contributes to the "
                    "file-level aggregate without being copied into frames."
                ),
                limitations=(
                    "Frame status retains frame-local SCF evidence; detailed failure taxonomy "
                    "outside the structured parse diagnostics is not inferred."
                ),
                tests=(
                    "tests/test_io_registry_and_batch_more.py::test_g16_file_parser_preserves_segment_status_over_frame_status",
                    "tests/test_g16log_component_tree_payloads.py::test_g16log_component_tree_major_components_expose_model_payloads",
                    "tests/test_g16log_fakeg_render.py::test_g16log_file_model_can_render_fakeg_for_all_frames",
                ),
            ),
            FeatureSupport(
                area="CPU and elapsed time",
                support="fixture-covered",
                scope="Job CPU and elapsed records populate independent cpu_time and wall_time fields; running_time aliases wall_time. File totals sum like quantities across selected segments, and frames prefer local Link timing without adding job totals again.",
                limitations="Per-link timing rows are not exposed as separate public timing records.",
                tests=(
                    "tests/test_calculation_timing.py::test_gaussian_cpu_and_wall_time_are_never_added",
                    "tests/test_calculation_timing.py::test_gaussian_real_multistep_totals_follow_selected_segment_scope",
                    "tests/test_g16log_numeric_regression.py::test_g16log_file_running_time_is_accumulated_into_model_field",
                    "tests/test_g16log_component_tree_payloads.py::test_g16log_component_tree_major_components_expose_model_payloads",
                    "tests/test_g16log_component_tree.py::test_g16log_components_expose_child_constraint_contracts",
                ),
            ),
            FeatureSupport(
                area="Link1 multi-step jobs",
                support="partial",
                scope="Link1 section metadata is propagated to later frames so multi-step Gaussian jobs keep the expected per-frame context.",
                limitations="Low-level link boundary rows are not exposed as user-facing records.",
                tests=(
                    "tests/test_g16log_component_tree.py::test_g16log_component_registry_exposes_declared_component_classes",
                    "tests/test_g16log_link1_metadata.py::test_g16log_link1_sections_propagate_section_metadata_to_later_frames",
                    "tests/test_g16log_component_tree.py::test_g16log_components_expose_child_constraint_contracts",
                ),
            ),
            FeatureSupport(
                area="Registry conversion",
                support="supported",
                scope="Parsed Gaussian output can be converted to coordinate and graph formats through the registry.",
                limitations="Conversion depends on successful structure and graph recovery.",
                tests=(
                    "tests/test_io_convert_registry_smoke.py::test_registry_convert_g16log_smoke",
                ),
            ),
            FeatureSupport(
                area="Wavefunction and AO matrices",
                support="partial",
                scope="Reads GFInput and GFPrint basis listings, printed molecular or natural orbital columns, AO overlap and densities.",
                limitations="Pop=Regular can provide a subset. Natural orbital eigenvalues describe occupations. Only complete printed blocks supply coefficients.",
                tests=(
                    "tests/test_wavefunction.py::test_wfn_open_shell_and_gaussian_fchk_log_agree",
                    "tests/test_wavefunction.py::test_gaussian_natural_occupations_reconstruct_mp2_density",
                    "tests/test_wavefunction.py::test_gaussian_pop_regular_uses_printed_mo_indices",
                    "tests/test_wavefunction.py::test_gaussian_gfprint_without_mos",
                    "tests/test_qm_sidecars.py::test_gaussian_checkpoint_only_updates_last_geometry",
                    "tests/test_qm_sidecars.py::test_gaussian_wfn_retains_virtual_levels_and_natural_orbitals",
                ),
            ),
        ),
    ),
    "fakeg": FormatSupport(
        format_id="fakeg",
        group="qm-output",
        title="Gaussian-like output renderer",
        extensions=(".fakeg",),
        read=False,
        write=True,
        registry_role="file writer",
        data_level="parsed Gaussian output data",
        summary="Gaussian-like text rendering from parsed Gaussian output data for inspection and compatibility workflows.",
        features=(
            FeatureSupport(
                area="File-level Gaussian-like writer",
                support="partial",
                scope="Renders Gaussian-like files from parsed Gaussian output data through the registered file writer.",
                limitations="Compatibility renderer only; not a byte-for-byte Gaussian log reproduction, and frame-level fakeg rendering is intentionally unsupported.",
                tests=(
                    "tests/test_g16log_fakeg_render.py::test_g16log_file_model_can_render_fakeg_for_all_frames",
                    "tests/test_g16log_fakeg_render.py::test_g16log_file_format_transform_registers_fakeg_file_renderer_only",
                    "tests/test_g16log_fakeg_render.py::test_combined_fakeg_transforms_keep_archive_frames_and_requested_repetitions",
                    "tests/test_g16log_fakeg_render.py::test_fakeg_preserves_each_orca_ts_frequency_frame_and_its_geometry",
                ),
            ),
            FeatureSupport(
                area="Structure and SCF energy rendering",
                support="partial",
                scope="Renders normalized orientation and SCF-cycle text from parsed coordinates and energy fields.",
                limitations="Rendered structure and energy sections are semantic Gaussian-like text, not original log text.",
                tests=(
                    "tests/test_g16log_fakeg_render.py::test_g16log_fakeg_render_contains_expected_gaussian_sections",
                    "tests/test_g16log_component_tree.py::test_g16log_cycle_component_renders_scf_summary_from_frame_data",
                ),
            ),
            FeatureSupport(
                area="Vibrational frequency rendering",
                support="partial",
                scope="Renders frequencies, reduced masses, force constants, IR intensities, Raman activities, depolarization ratios and per-atom displacements.",
                limitations="Missing polarization stays unspecified. VCD and ROA are outside the tested contract.",
                tests=(
                    "tests/test_g16log_fakeg_render.py::test_g16log_fakeg_render_contains_expected_gaussian_sections",
                    "tests/test_g16log_fakeg_render.py::test_g16log_fakeg_can_render_specific_l716_child_nodes",
                    "tests/test_g16log_fakeg_render.py::test_fakeg_raman_values_keep_the_printed_polarization",
                ),
            ),
            FeatureSupport(
                area="Thermochemistry rendering",
                support="partial",
                scope="Renders thermochemistry summary text from parsed temperature, correction, energy, entropy, heat-capacity, mass, inertia, and rotational/vibrational metadata.",
                limitations="Rendered thermochemistry is normalized and example-backed; it is not a complete Gaussian thermochemistry pretty-printer.",
                tests=(
                    "tests/test_g16log_fakeg_render.py::test_g16log_fakeg_render_contains_expected_gaussian_sections",
                    "tests/test_g16log_fakeg_render.py::test_g16log_fakeg_can_render_specific_l716_child_nodes",
                ),
            ),
            FeatureSupport(
                area="Reparseable frequency and thermochemistry output",
                support="supported",
                scope="Rendered frequency and thermochemistry content can be parsed back into frame fields.",
                limitations="The round trip proves supported semantic fields, not byte-for-byte equivalence with Gaussian output.",
                tests=(
                    "tests/test_g16log_fakeg_render.py::test_g16log_rendered_fakeg_can_be_reparsed_with_frequency_and_thermochemistry",
                ),
            ),
        ),
    ),
    "orcainp": FormatSupport(
        format_id="orcainp",
        group="qm-input",
        title="ORCA input",
        extensions=(".inp",),
        read=True,
        write=True,
        registry_role="reader, file writer, frame writer",
        data_level="coordinates and QM input semantics",
        summary="ORCA input parsing with coordinates, multi-job splitting, model chemistry, task-family fixtures, and structured request containers.",
        features=(
            FeatureSupport(
                area="Geometry and job splitting",
                support="partial",
                scope="Direct coordinates, point charges, external xyzfile/pdbfile references, and $new_job splitting.",
                limitations="External geometry references are parsed as references; parser does not require dereferencing external files.",
                tests=(
                    "tests/test_autoparser_orcainp_tmpfile.py::test_autoparser_orcainp_minimal_xyz_parses_atoms_and_coords",
                    "tests/test_autoparser_orcainp_tmpfile.py::test_autoparser_orcainp_point_charges_parse_into_frame_geometry",
                    "tests/test_autoparser_orcainp_tmpfile.py::test_autoparser_orcainp_xyzfile_does_not_require_external_file",
                    "tests/test_autoparser_orcainp_tmpfile.py::test_autoparser_orcainp_new_job_splits_frames",
                ),
            ),
            FeatureSupport(
                area="Model chemistry and options",
                support="partial",
                scope="Method, functional, basis, auxiliary basis, dispersion-as-functional-suffix, mixed basis, print settings, PARAS variables, and scan coordinates.",
                limitations="Unsupported ORCA block options may remain raw/resource fields instead of dedicated semantic containers.",
                tests=(
                    "tests/test_autoparser_orcainp_tmpfile.py::test_autoparser_orcainp_metadata_population_recognizes_d4",
                    "tests/test_autoparser_orcainp_tmpfile.py::test_autoparser_orcainp_mixed_basis_and_output_print_settings",
                    "tests/test_autoparser_orcainp_tmpfile.py::test_autoparser_orcainp_paras_structures_scan_and_resolves_cartesian_variables",
                    "tests/test_orcainp_fixtures_roundtrip.py::test_orcainp_orca6_manual_dispersion_is_functional_suffix",
                ),
            ),
            FeatureSupport(
                area="ORCA 6 manual fixture families",
                support="fixture-covered",
                scope="Single point, SCF stability, optimization, frequency, excited-state, MRCI, and Solvator input examples.",
                limitations="Manual snippets without complete explicit geometry are intentionally excluded from fixture coverage.",
                tests=(
                    "tests/test_orcainp_fixtures_roundtrip.py::test_orcainp_manual_fixture_inventory",
                ),
            ),
            FeatureSupport(
                area="Excited-state and multireference requests",
                support="partial",
                scope="Structured excited-state and multireference task semantics, including MRCI multi-job fixtures.",
                limitations="ORCA excited-state and multireference keyword families outside the covered examples may still be raw.",
                tests=(
                    "tests/test_orcainp_fixtures_roundtrip.py::test_orcainp_excited_state_manual_fixtures_are_structured",
                    "tests/test_orcainp_fixtures_roundtrip.py::test_orcainp_mrci_manual_fixtures_are_structured",
                    "tests/test_orcainp_fixtures_roundtrip.py::test_orcainp_mrci_multijob_manual_fixture_splits_frames_and_structures_last_job",
                ),
            ),
            FeatureSupport(
                area="Optimization, coordinates, frequency, and Solvator structures",
                support="partial",
                scope="Optimization constraints, internal coordinates, fragments, NEB, frequency restart, and Solvator examples.",
                limitations="Coverage follows explicit ORCA manual fixtures and targeted regression examples.",
                tests=(
                    "tests/test_orcainp_fixtures_roundtrip.py::test_orcainp_orca6_optimization_constraints_block_is_not_truncated",
                    "tests/test_orcainp_fixtures_roundtrip.py::test_orcainp_orca6_manual_internal_coords_fill_frame_atoms_and_coords",
                    "tests/test_orcainp_fixtures_roundtrip.py::test_orcainp_orca6_optimization_fragment_mixed_basis_is_structured",
                    "tests/test_orcainp_fixtures_roundtrip.py::test_orcainp_orca6_optimization_neb_block_and_xtb_geometry_are_structured",
                    "tests/test_orcainp_fixtures_roundtrip.py::test_orcainp_orca6_frequency_restart_example_is_structured",
                    "tests/test_orcainp_fixtures_roundtrip.py::test_orcainp_orca6_solvator_fixture_is_structured",
                ),
            ),
            FeatureSupport(
                area="Writer availability",
                support="partial",
                scope="Writes Cartesian and internal coordinates, resource directives, raw blocks and external file references.",
                limitations="Cross-format conversion requires a method and basis or native ORCA keywords. Statement order and whitespace can change.",
                tests=(
                    "tests/test_qm_inputs.py::test_common_input_is_a_fresh_non_mutating_request",
                    "tests/test_qm_inputs.py::test_input_settings_batch_and_cli",
                    "tests/test_autoparser_orcainp_tmpfile.py::test_orcainp_writer_builds_common_sp_input",
                    "tests/test_autoparser_orcainp_tmpfile.py::test_orca_internal_coordinate_layouts_preserve_distances_and_torsion",
                    "tests/test_autoparser_orcainp_tmpfile.py::test_orca_inline_coords_header_retains_units_and_point_charge_expressions",
                    "tests/test_autoparser_orcainp_tmpfile.py::test_orcainp_writer_uses_inp_output_extension",
                ),
            ),
        ),
    ),
    "orcaout": FormatSupport(
        format_id="orcaout",
        group="qm-output",
        title="ORCA output",
        extensions=(".out", ".log", ".orcaout"),
        read=True,
        write=False,
        registry_role="reader",
        data_level="coordinates and QM results",
        summary="ORCA output parsing for user-facing result attributes such as energies, forces, vibrations, populations, solvation, excited states, and response properties.",
        features=(
            FeatureSupport(
                area="Molecular orbitals",
                support="partial",
                scope="Orbital energies, fractional occupations, spin channels and printed symmetry labels are structured in the shared orbital model.",
                limitations="Spin channels are aligned by source orbital index. Unprinted energies use NaN internally and null on JSON export; occupations and symmetry labels use None.",
                tests=(
                    "tests/test_orca_property_extractors.py::test_orca_water_orbitals_mayer_and_thermochemistry_are_numeric",
                    "tests/test_orca_property_extractors.py::test_orca_rocis_spin_and_truncated_spin_channels_are_structured",
                ),
            ),
            FeatureSupport(
                area="Thermochemistry",
                support="partial",
                scope="The last temperature block supplies ZPVE, thermal corrections, internal energy, enthalpy, Gibbs energy, entropy, molecular mass and rotational constants, with frame temperature and pressure.",
                limitations="Entropy energy terms are divided by temperature; heat capacities and additional partition-function diagnostics are unavailable.",
                tests=(
                    "tests/test_orca_property_extractors.py::test_orca_water_orbitals_mayer_and_thermochemistry_are_numeric",
                    "tests/test_orca_property_extractors.py::test_orca_last_temperature_block_and_entropy_energy_semantics",
                ),
            ),
            FeatureSupport(
                area="Software metadata, frames, and status",
                support="fixture-covered",
                scope="Local and cclib ORCA fixtures expose software name/version, frame counts, and normal termination status across legacy and modern ORCA versions.",
                limitations="Coverage is intentionally fixture-driven; malformed or partial outputs outside this set may remain unsupported.",
                tests=(
                    "tests/test_orca_output_fixtures.py::test_orca_output_fixture_manifest_inventory_is_broad",
                    "tests/test_orca_output_fixtures.py::test_orca_output_fixture_versions_cover_legacy_and_modern_orca",
                    "tests/test_orca_output_fixtures.py::test_orca_output_structured_parse_contract",
                ),
            ),
            FeatureSupport(
                area="Energies",
                support="partial",
                scope="Final single-point total energies are exposed in Hartree for fixtures that declare expected final energies.",
                limitations="Only tested ORCA energy fields are advertised; method-specific correction/decomposition tables may remain unstructured.",
                tests=(
                    "tests/test_orca_output_fixtures.py::test_orca_output_structured_parse_contract",
                ),
            ),
            FeatureSupport(
                area="Forces and geometry optimization",
                support="partial",
                scope="Reads printed Cartesian gradients including ORCA 6 analytic gradients, matching engrad files and geometry optimization status.",
                limitations="Coverage follows the local/cclib fixture inventory and does not imply every ORCA optimizer diagnostic is structured.",
                tests=(
                    "tests/test_orca_output_fixtures.py::test_orca_output_structured_parse_contract",
                    "tests/test_orca_output_fixtures.py::test_orca_output_fixture_feature_counts",
                    "tests/test_orca_companions.py::test_orca_six_analytic_gradient_and_engrad",
                ),
            ),
            FeatureSupport(
                area="Vibrations and vibrational spectra",
                support="fixture-covered",
                scope="Frequencies, source mode indices, Cartesian normal modes, legacy/modern IR intensities, Raman activities and depolarization ratios are structured for covered outputs.",
                limitations="Mode-resolved arrays require complete rows aligned to stored frequencies; Raman activities do not include experimental laser or temperature factors.",
                tests=(
                    "tests/test_orca_property_extractors.py::test_orca_water_ir_and_normal_modes_align_with_source_indices",
                    "tests/test_orca_property_extractors.py::test_orca_raman_activities_depolarization_and_modern_ir_are_structured",
                    "tests/test_orca_output_fixtures.py::test_orca_output_fixture_manifest_inventory_is_broad",
                    "tests/test_orca_output_fixtures.py::test_orca_output_structured_parse_contract",
                    "tests/test_orca_output_fixtures.py::test_orca_output_fixture_feature_counts",
                ),
            ),
            FeatureSupport(
                area="Charge and spin populations",
                support="partial",
                scope="Parses Mulliken, Loewdin and Hirshfeld charge/spin tables, printed Mayer bond orders and the expectation value of total spin squared.",
                limitations="Mayer matrices retain unprinted entries as NaN (JSON null) and preserve the print threshold; reduced orbital populations, Mayer valence diagnostics and untested schemes remain unavailable.",
                tests=(
                    "tests/test_orca_property_extractors.py::test_orca_water_orbitals_mayer_and_thermochemistry_are_numeric",
                    "tests/test_orca_property_extractors.py::test_orca_rocis_spin_and_truncated_spin_channels_are_structured",
                    "tests/test_orca_output_fixtures.py::test_orca_output_structured_parse_contract",
                    "tests/test_orca_output_fixtures.py::test_orca_closed_shell_population_schemes_are_all_structured",
                    "tests/test_orca_output_fixtures.py::test_orca_open_shell_mulliken_and_lowdin_charge_spin_tables_are_structured",
                ),
            ),
            FeatureSupport(
                area="Solvation",
                support="partial",
                scope="Solvent or solvation model information is exposed on file or frame models for covered CPCM/SMD solvation outputs.",
                limitations="Only fixture-backed implicit-solvation fields are advertised; detailed solvent energy decompositions may remain unstructured.",
                tests=(
                    "tests/test_orca_output_fixtures.py::test_orca_output_fixture_manifest_inventory_is_broad",
                    "tests/test_orca_output_fixtures.py::test_orca_output_structured_parse_contract",
                    "tests/test_orca_output_fixtures.py::test_orca_output_fixture_feature_counts",
                ),
            ),
            FeatureSupport(
                area="Excited states and multireference results",
                support="partial",
                scope="Electronic state containers are exposed for covered TDDFT, ADC2, EOM-CCSD, STEOM-CCSD, STEOM-DLPNO-CCSD, and ROCIS outputs; multireference result containers are part of the structured contract where present.",
                limitations="Coverage is fixture-driven and does not imply every ORCA excited-state or multireference print variant is normalized.",
                tests=(
                    "tests/test_orca_output_fixtures.py::test_orca_output_fixture_manifest_inventory_is_broad",
                    "tests/test_orca_output_fixtures.py::test_orca_output_structured_parse_contract",
                    "tests/test_orca_output_fixtures.py::test_orca_output_fixture_feature_counts",
                ),
            ),
            FeatureSupport(
                area="Response properties",
                support="partial",
                scope="Polarizability, NMR shielding tensors and isotropic spin-spin J matrices are structured, including printed shielding principal values, anisotropy and FC/SD/PSO/DSO J contributions.",
                limitations="Full Cartesian coupling tensors and SD/FC cross terms are not exposed; coupling matrices retain source atom indices and use NaN (JSON null) for unprinted entries.",
                tests=(
                    "tests/test_orca_property_extractors.py::test_orca_nmr_shielding_and_coupling_tables_are_numeric",
                    "tests/test_orca_output_fixtures.py::test_orca_output_fixture_manifest_inventory_is_broad",
                    "tests/test_orca_output_fixtures.py::test_orca_output_structured_parse_contract",
                    "tests/test_orca_output_fixtures.py::test_orca_output_fixture_feature_counts",
                ),
            ),
            FeatureSupport(
                area="Wavefunction and AO matrices",
                support="partial",
                scope="Reads NewGTO basis listings, spin-resolved MO coefficients, labeled AO rows, overlap and density matrices.",
                limitations="A missing or ambiguous basis listing leaves the radial basis unknown. Only real printed matrices are read.",
                tests=(
                    "tests/test_wavefunction.py::test_orca_unrestricted_mo_order_and_molden_export",
                    "tests/test_wavefunction.py::test_orca_six_retains_ao_labels_when_exponents_are_absent",
                    "tests/test_wavefunction.py::test_orca_explicit_spin_headings_before_coefficients",
                    "tests/test_orca_companions.py::test_orca_six_orbital_headers_complete_truncated_virtual_levels",
                    "tests/test_qm_sidecars.py::test_orca_json_molden_discovery_and_incompatible_sources",
                ),
            ),
        ),
    ),
    "orcahess": FormatSupport(
        format_id="orcahess",
        group="qm-output",
        title="ORCA Cartesian Hessian",
        extensions=(".hess",),
        read=True,
        write=False,
        registry_role="reader",
        data_level="Geometry, Cartesian Hessian and vibrational properties",
        summary="ORCA text Hessians as standalone files or companions to a matching log.",
        features=(
            FeatureSupport(
                area="Geometry and Hessian",
                support="supported",
                scope="Reads the ordered atoms, isotope masses, Cartesian coordinates and complete blocked Hessian.",
                limitations="The file needs an ORCA header and atom records. Zero placeholder energies are omitted.",
                tests=(
                    "tests/test_orca_companions.py::test_orca_hessian_file_and_memory",
                    "tests/test_qm_sidecars.py::test_orca_hessian_sidecar_is_scoped_to_final_frame",
                ),
            ),
            FeatureSupport(
                area="Vibrations, IR and Raman",
                support="partial",
                scope="Reads frequencies, the scale factor, normal modes, IR intensities, Raman activities and depolarization ratios.",
                limitations="The frequencies and displacements must be present to read their respective fields. The Hessian is never diagonalized.",
                tests=(
                    "tests/test_orca_companions.py::test_orca_modern_hessian_fields_and_invalid_columns",
                    "tests/test_orca_companions.py::test_orca_hessian_file_and_memory",
                    "tests/test_orca_companions.py::test_orca_hessian_single_atom_and_repeated_spectrum",
                    "tests/test_orca_companions.py::test_orca_frequency_scale_is_metadata_not_a_second_correction",
                    "tests/test_orca_companions.py::test_orca_hessian_raman_modes_and_depolarization",
                ),
            ),
        ),
    ),
    "orcajson": FormatSupport(
        format_id="orcajson",
        group="qm-output",
        title="ORCA molecular JSON",
        extensions=(".json",),
        read=True,
        write=False,
        registry_role="reader",
        data_level="Molecular geometry, atomic populations and wavefunction",
        summary="Molecule records exported by orca_2json, independently or beside an ORCA log.",
        features=(
            FeatureSupport(
                area="Molecule and populations",
                support="partial",
                scope="Reads geometry, charge, multiplicity, orbital reference and exported Mulliken and Loewdin populations.",
                limitations="Requires a molecular export. Separate property summaries and binary GBW files are unsupported.",
                tests=(
                    "tests/test_orca_companions.py::test_orca_six_json_basis_and_population_columns",
                    "tests/test_qm_sidecars.py::test_orca_json_molden_discovery_and_incompatible_sources",
                ),
            ),
            FeatureSupport(
                area="Wavefunction and AO matrices",
                support="partial",
                scope="Reads ORCA 5 and 6 orbital basis sets, real coefficients, orbital labels, occupations, energies, overlap and AO densities.",
                limitations="Auxiliary bases and higher-order density tensors are excluded. Unrestricted blocks must have equal sizes.",
                tests=(
                    "tests/test_orca_companions.py::test_orca_json_native_basis_overlap_densities_and_spin",
                    "tests/test_orca_companions.py::test_orca_json_rejects_inconsistent_axes",
                ),
            ),
        ),
    ),
    "engrad": FormatSupport(
        format_id="engrad",
        group="qm-output",
        title="Cartesian energy and gradient",
        extensions=(".engrad",),
        read=True,
        write=False,
        registry_role="reader",
        data_level="Geometry, energy and forces",
        summary="Text energy and Cartesian gradient files from ORCA and xTB.",
        features=(
            FeatureSupport(
                area="Energy and gradient",
                support="supported",
                scope="Reads the ordered atoms, coordinates, total energy and gradient. The negative gradient gives the forces.",
                limitations="A standalone file cannot identify its producing program. All three components per atom must be present.",
                tests=(
                    "tests/test_orca_companions.py::test_standalone_engrad_keeps_unknown_program_and_validates_arrays",
                    "tests/test_orca_companions.py::test_orca_six_analytic_gradient_and_engrad",
                    "tests/test_xtb_auxiliary.py::test_xtb_gradient_engrad_and_energy",
                ),
            ),
        ),
    ),
    "qchemout": FormatSupport(
        format_id="qchemout",
        group="qm-output",
        title="Q-Chem output",
        extensions=(".out", ".log", ".qcout", ".qout", ".qchemout"),
        read=True,
        write=False,
        registry_role="reader",
        data_level="coordinates and QM results",
        summary="Q-Chem single points, optimizations, frequencies, IRC, PES scans and excited states.",
        features=(
            FeatureSupport(
                area="Jobs and settings",
                support="partial",
                scope="Reads Q-Chem versions, ordered geometries, task, charge, multiplicity, method, basis, spin treatment, timing and printed solvent parameters.",
                limitations="Uses echoed input and printed results. Only an explicit $molecule read carries a previous job's state forward.",
                tests=(
                    "tests/test_qchem.py::test_qchem_single_points",
                    "tests/test_qchem.py::test_molecule_read_keeps_charge_and_spin_for_last_only",
                    "tests/test_qchem.py::test_same_suffixes_and_grouped_calculations",
                    "tests/test_qchem.py::test_cli_summary_uses_the_same_reader",
                ),
            ),
            FeatureSupport(
                area="Energies and status",
                support="partial",
                scope="Distinguishes SCF, MP2 through MP4, CCD, CCSD and CCSD(T) totals. Tracks SCF convergence and program termination separately.",
                limitations="Unprinted status remains unknown. Excitation energies are stored on the electronic states.",
                tests=(
                    "tests/test_qchem.py::test_mp2_reference_orbitals_and_populations",
                    "tests/test_qchem.py::test_requested_correlated_total",
                    "tests/test_qchem.py::test_scf_and_termination_are_independent",
                    "tests/test_qchem.py::test_trailing_incomplete_job_blocks_companion_and_final_result",
                ),
            ),
            FeatureSupport(
                area="Optimization and derivatives",
                support="partial",
                scope="Reads optimization steps, convergence thresholds, forces and complete Cartesian Hessian tables.",
                limitations="Requires standard nuclear orientations and numbered Cartesian derivative blocks. Repeated optimization summaries add no frame.",
                tests=(
                    "tests/test_qchem.py::test_optimization_retains_five_steps_and_signed_forces",
                    "tests/test_qchem.py::test_hessian_requires_a_complete_consistent_matrix",
                    "tests/test_qchem.py::test_finite_difference_hessian_reproduces_projected_frequencies",
                    "tests/test_qchem.py::test_incomplete_finite_difference_runs_keep_only_reference_data",
                ),
            ),
            FeatureSupport(
                area="Intrinsic reaction coordinates",
                support="partial",
                scope="Links reported RPATH steps to their geometries, branch, energy, gradient norm, displacement, cumulative path length and convergence.",
                limitations="Trial steps stay in the trajectory. Only explicit step reports enter path_frames. The initial mode sign does not identify a chemical product.",
                tests=(
                    "tests/test_qchem_paths.py::test_irc_branches_keep_trials_and_exclude_the_restored_ts",
                    "tests/test_qchem_paths.py::test_irc_requested_initial_direction_and_printed_failures",
                    "tests/test_qchem_paths.py::test_path_selection_and_structure_only_preserve_source_indices",
                ),
            ),
            FeatureSupport(
                area="Potential energy scans",
                support="partial",
                scope="Reads one or two PES axes, relaxed, frozen and restrained settings, reported grid energies and matched constraint values.",
                limitations="Unrecognized or absent axes leave units unknown. Summary-only rows require matching energies in source order.",
                tests=(
                    "tests/test_qchem_paths.py::test_scan_restart_has_its_own_geometry_forces_and_energy",
                    "tests/test_qchem_paths.py::test_scan_grid_obeys_input_axis_order_and_printed_values",
                    "tests/test_qchem_paths.py::test_scan_summary_requires_matching_final_energies",
                    "tests/test_qchem_paths.py::test_restrained_scan_request",
                    "tests/test_qchem_paths.py::test_paths_do_not_cross_jobs_or_files",
                ),
            ),
            FeatureSupport(
                area="Electronic transitions",
                support="partial",
                scope="Reads CIS and TDDFT requests, TDA and full-response roots, state energies, spin, transition dipoles, oscillator strengths, signed amplitudes and unrelaxed state dipoles and populations.",
                limitations="The spectrum uses the final ground-to-excited table. State-to-state and EOM tables need separate readers.",
                tests=(
                    "tests/test_qchem_excited.py::test_rpa_final_spectrum_and_preliminary_states_are_separate",
                    "tests/test_qchem_excited.py::test_open_shell_keeps_printed_roots_spin_and_orbital_spaces",
                    "tests/test_qchem_excited.py::test_printed_transition_energies_and_strengths_match_independent_observables",
                    "tests/test_qchem_excited.py::test_unfinished_rpa_does_not_substitute_the_preliminary_spectrum",
                    "tests/test_qchem_excited.py::test_scan_point_keeps_its_own_vertical_spectrum",
                    "tests/test_qchem_excited.py::test_state_populations_and_permanent_dipoles_do_not_replace_ground_or_transition_data",
                    "tests/test_qchem_excited.py::test_population_tables_require_a_matching_state_and_atom_order",
                ),
            ),
            FeatureSupport(
                area="Orbitals and populations",
                support="partial",
                scope="Reads orbital levels, occupations by spin, symmetry, labelled MO subsets, complete final SCF matrices, atomic populations including SM12 charges, spin expectation and dipole.",
                limitations="An energy table alone supplies no coefficients. The labelled general basis reader checks s, p and sp shells. Use a checkpoint for higher angular momentum.",
                tests=(
                    "tests/test_qchem.py::test_open_shell_keeps_spin_channels_and_density_separate",
                    "tests/test_qchem.py::test_printed_orbital_matrices_use_mo_rows",
                    "tests/test_qchem.py::test_sm12_populations_are_from_the_final_converged_iteration",
                    "tests/test_qchem_excited.py::test_print_orbitals_preserves_the_printed_subset_and_complete_levels",
                    "tests/test_qchem.py::test_restricted_print_orbitals_retains_atom_order_and_writes_only_observed_mos",
                    "tests/test_qchem.py::test_mp2_reference_orbitals_and_populations",
                ),
            ),
            FeatureSupport(
                area="Vibrations and thermochemistry",
                support="partial",
                scope="Reads harmonic modes, IR intensities, Raman activities, depolarization, masses, RRHO and qRRHO corrections in source order.",
                limitations="Optional columns require matching mode counts. The harmonic table excludes auxiliary finite-difference SCFs and anharmonic corrections.",
                tests=(
                    "tests/test_qchem.py::test_harmonic_spectrum_and_thermal_corrections",
                    "tests/test_qchem.py::test_raman_excludes_displaced_calculations",
                    "tests/test_qchem.py::test_rrho_and_qrrho_results_are_distinct_at_each_temperature",
                ),
            ),
            FeatureSupport(
                area="Companion files",
                support="partial",
                scope="Checks a matching Q-Chem FCHK, Molden or WFN file and an optional Cube grid against the last frame.",
                limitations="Companions are opt-in for disk inputs. An interrupted final job without a geometry cannot attach a companion.",
                tests=(
                    "tests/test_qchem.py::test_checkpoint_is_shared_with_the_last_matching_log_frame",
                    "tests/test_qchem.py::test_inconsistent_checkpoint_is_rejected",
                    "tests/test_qchem.py::test_structure_only_does_not_claim_result_fields",
                ),
            ),
        ),
    ),
    "qchemfchk": FormatSupport(
        format_id="qchemfchk",
        group="qm-output",
        title="Q-Chem formatted checkpoint",
        extensions=(".fchk", ".fch", ".fck"),
        read=True,
        write=False,
        registry_role="reader",
        data_level="coordinates and QM results",
        summary="Read a Q-Chem wavefunction directly or alongside its output.",
        features=(
            FeatureSupport(
                area="Producer and geometry",
                support="partial",
                scope="Identifies Q-Chem records, converts coordinates and retains the observed charge, multiplicity, basis name and spin treatment.",
                limitations="One geometry per text file. A bare spin tag gives no method. A compatible file with no producer evidence leaves the software name empty.",
                tests=(
                    "tests/test_qchem.py::test_qchem_checkpoint_is_a_wavefunction_snapshot",
                    "tests/test_qchem.py::test_producer_detection_survives_a_long_prefix_and_preserves_uncertainty",
                ),
            ),
            FeatureSupport(
                area="Basis and wavefunction",
                support="partial",
                scope="Reads contracted shells, MO coefficients, orbital energies, occupations, overlap and density matrices. A complete wavefunction can be exported to Molden or WFN.",
                limitations="Requires consistent orbital and basis dimensions. A standalone checkpoint need not contain a total energy or evidence of job termination.",
                tests=(
                    "tests/test_qchem.py::test_qchem_checkpoint_is_a_wavefunction_snapshot",
                    "tests/test_qchem.py::test_qchem_checkpoint_reuses_standard_writers",
                ),
            ),
            FeatureSupport(
                area="Companion files",
                support="partial",
                scope="Adds matching properties to the final result with field-level source tracking.",
                limitations="The log and checkpoint must agree on geometry, electronic state and shared orbital data at the precision of the log.",
                tests=(
                    "tests/test_qchem.py::test_checkpoint_is_shared_with_the_last_matching_log_frame",
                    "tests/test_qchem.py::test_inconsistent_checkpoint_is_rejected",
                ),
            ),
        ),
    ),
    "xtbout": FormatSupport(
        format_id="xtbout",
        group="qm-output",
        title="xTB output",
        extensions=(".out", ".log", ".xtbout"),
        read=True,
        write=False,
        registry_role="reader",
        data_level="QM results; coordinates when printed in the output",
        summary="xTB 5 and >=6 command-line output parsing across legacy and modern print families.",
        features=(
            FeatureSupport(
                area="Version scope, setup, tasks, and status",
                support="partial",
                scope="Recognizes xTB major version 5 and treats versions >=6 as the modern print family; parses version, program call, coordinate-file name, method, charge, multiplicity, OMP threads, task requests, termination, SCC status, and total wall time.",
                limitations="Versions before 5 are rejected. Future versions are accepted through the modern >=6 contract but remain unverified until real outputs are available; the xTB 5 regression is also a compact compatibility contract.",
                tests=(
                    "tests/test_xtbout_parser.py::test_xtbout_all_maintained_fixtures_parse_with_supported_major_versions",
                    "tests/test_xtbout_parser.py::test_xtbout_legacy_v5_contract_parses_metadata_geometry_and_results",
                    "tests/test_xtbout_parser.py::test_xtbout_major_seven_uses_the_modern_six_contract",
                    "tests/test_xtbout_parser.py::test_xtbout_explicitly_rejects_versions_before_five",
                ),
            ),
            FeatureSupport(
                area="Geometry availability",
                support="partial",
                scope="Parses legacy Bohr $coord blocks, legacy setup coordinates, modern XYZ final structures, and embedded V2000 SDF final structures.",
                limitations="Single-point xTB stdout often references an external coordinate file without printing coordinates. Such logs retain a property frame with empty geometry; the parser does not read adjacent files implicitly.",
                tests=(
                    "tests/test_xtbout_parser.py::test_xtbout_legacy_v5_contract_parses_metadata_geometry_and_results",
                    "tests/test_xtbout_parser.py::test_xtbout_modern_single_point_keeps_results_without_embedded_geometry",
                    "tests/test_xtbout_parser.py::test_xtbout_modern_optimization_parses_xyz_and_sdf_final_structures",
                ),
            ),
            FeatureSupport(
                area="Energies and geometry optimization",
                support="partial",
                scope="Exposes final total energy in Hartree, source-labeled energy evidence, optimization convergence, energy-change criteria, and xTB gradient norm fields.",
                limitations="Standard output reports the final geometry. Read xtbopt.log separately for the trajectory.",
                tests=(
                    "tests/test_xtbout_parser.py::test_xtbout_modern_optimization_parses_xyz_and_sdf_final_structures",
                    "tests/test_xtbout_parser.py::test_autoparser_detects_xtbout_and_preserves_source_evidence",
                ),
            ),
            FeatureSupport(
                area="Orbitals, populations, and dipole",
                support="partial",
                scope="Parses legacy/modern orbitals, GFN1 Mulliken/CM5 and GFN2 Mulliken charges, molecular dipole, rotational constants and thresholded Wiberg AO bond orders with wrapped-neighbor support.",
                limitations="Quadrupoles, dispersion-property tables and omitted orbital ranges are not fully reconstructed. Unprinted bond-order pairs remain unknown.",
                tests=(
                    "tests/test_gaussian_xtb_properties.py::test_xtb_legacy_wiberg_neighbors_are_thresholded_not_mayer",
                    "tests/test_gaussian_xtb_properties.py::test_xtb_modern_wrapped_neighbors_parse_without_inventing_geometry",
                    "tests/test_xtbout_parser.py::test_xtbout_legacy_v5_contract_parses_metadata_geometry_and_results",
                    "tests/test_xtbout_parser.py::test_xtbout_modern_single_point_keeps_results_without_embedded_geometry",
                    "tests/test_xtbout_parser.py::test_xtbout_modern_optimization_parses_xyz_and_sdf_final_structures",
                ),
            ),
            FeatureSupport(
                area="Vibrations and thermochemistry",
                support="partial",
                scope="Parses projected physical frequencies, reduced masses, IR, explicitly unit-qualified Raman activities and frequency/activity method labels, plus printed thermochemical summary values and conditions.",
                limitations="Mode vectors and Hessians need companion files. Raman depolarization and ambiguous legacy Raman columns are omitted.",
                tests=(
                    "tests/test_gaussian_xtb_properties.py::test_xtb_ptb_raman_uses_stdout_units_and_preserves_method_identity",
                    "tests/test_xtbout_parser.py::test_xtbout_frequency_and_thermochemistry_are_structured",
                ),
            ),
            FeatureSupport(
                area="xTB analysis properties",
                support="partial",
                scope="Parses vertical IP, vertical EA, global electrophilicity index, and atom-resolved Fukui indices when requested and printed.",
                limitations="Additional xTB workflows such as FOD, metadynamics, MD, ONIOM, and GFN-FF topology are outside the current stdout contract.",
                tests=(
                    "tests/test_xtbout_parser.py::test_xtbout_modern_single_point_keeps_results_without_embedded_geometry",
                    "tests/test_xtbout_parser.py::test_xtbout_fukui_indices_are_structured",
                    "tests/test_xtbout_parser.py::test_xtbout_vipea_and_gei_properties_are_structured",
                ),
            ),
            FeatureSupport(
                area="g-xTB and companion files",
                support="partial",
                scope="Recognizes xtb --gxtb calculations with tblite spin channels, charges and magnetization. Optional adjacent files supply coordinates, derivatives, mode vectors and orbital coefficients.",
                limitations="Standalone gxtb output has its own reader. Association needs a single selected disk run.",
                tests=(
                    "tests/test_xtb_auxiliary.py::test_xtb_gxtb_unrestricted_stdout",
                    "tests/test_xtb_auxiliary.py::test_xtb_gxtb_method_in_setup_summary_and_energy_evidence",
                    "tests/test_xtb_auxiliary.py::test_xtb_gxtb_citation_does_not_select_method_or_leak_between_runs",
                    "tests/test_xtb_auxiliary.py::test_xtb_json_can_identify_gxtb_without_a_specific_method_field",
                    "tests/test_xtb_auxiliary.py::test_xtb_open_shell_sidecars_and_molden",
                    "tests/test_xtb_auxiliary.py::test_xtb_vibrations_optimization_and_provenance",
                ),
            ),
        ),
    ),
    "gxtbout": FormatSupport(
        format_id="gxtbout",
        group="qm-output",
        title="Standalone g-xTB output",
        extensions=(
            ".out",
            ".log",
            ".gxtbout",
            ".gxtb",
        ),
        read=True,
        write=False,
        registry_role="reader",
        data_level="QM results with optional coordinates",
        summary="Standalone gxtb development builds with optional companion data.",
        features=(
            FeatureSupport(
                area="Standalone runs",
                support="partial",
                scope="Reads the standalone gxtb banner, build date, charge, unpaired electrons, tasks, energy and timing.",
                limitations="The banner gives a build identifier, not a release number. A coordinate filename alone provides no geometry.",
                tests=(
                    "tests/test_xtb_auxiliary.py::test_gxtb_standalone_stdout",
                    "tests/test_xtb_auxiliary.py::test_gxtb_standalone_spin_and_concatenated_runs",
                ),
            ),
            FeatureSupport(
                area="Electronic properties",
                support="partial",
                scope="Reads shared and spin-resolved eigenvalues, EEQ-BC charges, selected Wiberg orders and the final dipole.",
                limitations="The setup dipole belongs to the charge model. Only printed atom pairs have observed bond orders.",
                tests=(
                    "tests/test_xtb_auxiliary.py::test_gxtb_standalone_stdout",
                    "tests/test_xtb_auxiliary.py::test_gxtb_standalone_spin_and_concatenated_runs",
                ),
            ),
            FeatureSupport(
                area="Frequencies and companions",
                support="partial",
                scope="Reads standalone frequency and IR rows and can associate vibspec, g98.out, gradient, energy, coordinates and Molden files.",
                limitations="Mode numbers and displacements are absent from unnumbered stdout rows.",
                tests=("tests/test_xtb_auxiliary.py::test_gxtb_standalone_vibspec_and_g98",),
            ),
        ),
    ),
    "xtbaux": FormatSupport(
        format_id="xtbaux",
        group="qm-output",
        title="xTB and g-xTB auxiliary files",
        extensions=(
            ".vibspectrum",
            ".hessian",
            ".gradient",
            ".energy",
            ".coord",
            ".vibspec",
            ".charges",
            ".wbo",
            ".hess",
            ".xtbopt.xyz",
            ".xtbhess.xyz",
            ".xtbopt.log",
            ".json",
        ),
        read=True,
        write=False,
        registry_role="reader",
        data_level="QM results with optional coordinates",
        summary="Standalone readout of xTB text files, including extensionless native filenames.",
        features=(
            FeatureSupport(
                area="Coordinates and derivatives",
                support="partial",
                scope="Reads native coordinate, optimization, energy, gradient and Cartesian Hessian files, with optional engrad companions.",
                limitations="Arrays that only imply an atom count have no geometry. Only complete symmetric 3N by 3N Hessians are accepted.",
                tests=(
                    "tests/test_xtb_auxiliary.py::test_xtb_cartesian_hessian_and_evidence",
                    "tests/test_xtb_auxiliary.py::test_xtb_gradient_engrad_and_energy",
                    "tests/test_xtb_auxiliary.py::test_xtb_vibrations_optimization_and_provenance",
                ),
            ),
            FeatureSupport(
                area="Vibrational data",
                support="partial",
                scope="Reads vibspectrum and vibspec, including projected frequencies, IR intensities, Raman activities and scattering cross sections.",
                limitations="The Gaussian-like g98.out export uses the Gaussian reader and can supply normal mode vectors when associated.",
                tests=(
                    "tests/test_xtb_auxiliary.py::test_xtb_ptb_raman_and_imaginary_modes",
                    "tests/test_xtb_auxiliary.py::test_gxtb_standalone_vibspec_and_g98",
                ),
            ),
            FeatureSupport(
                area="Electronic data",
                support="partial",
                scope="Reads partial charges, sparse Wiberg orders, energies, dipole, orbitals and vibrational arrays from named tables or xtbout.json.",
                limitations="The filenames identify unlabelled numeric tables. Missing pairs stay unknown.",
                tests=(
                    "tests/test_xtb_auxiliary.py::test_xtb_open_shell_sidecars_and_molden",
                    "tests/test_xtb_auxiliary.py::test_xtb_linear_modes_and_json_properties",
                    "tests/test_xtb_auxiliary.py::test_xtb_batch_auxiliary_names",
                ),
            ),
            FeatureSupport(
                area="Source matching",
                support="partial",
                scope="Matches namespaced or explicitly selected files to one stdout run and checks shared values before merging.",
                limitations="Automatic association is off by default. Files with no identity fields can only be checked by dimension.",
                tests=(
                    "tests/test_xtb_auxiliary.py::test_xtb_namespace_discovery_and_explicit_selection",
                    "tests/test_xtb_auxiliary.py::test_xtb_auto_discovery_selects_one_wavefunction",
                    "tests/test_xtb_auxiliary.py::test_xtb_occupied_wfn_preserves_virtual_levels",
                    "tests/test_xtb_auxiliary.py::test_xtb_occupied_open_shell_molden_keeps_both_spin_channels",
                    "tests/test_xtb_auxiliary.py::test_xtb_conflicting_sources_fail",
                    "tests/test_xtb_auxiliary.py::test_xtb_association_requires_a_single_disk_run",
                ),
            ),
        ),
    ),
    "cube": FormatSupport(
        format_id="cube",
        group="qm-output",
        title="Gaussian Cube",
        extensions=(".cube", ".cub"),
        read=True,
        write=True,
        registry_role="reader, file writer, frame writer",
        data_level="coordinates and sampled scalar fields",
        summary="Real-space grids for orbitals, densities, potentials and unlabelled fields.",
        features=(
            FeatureSupport(
                area="Geometry and lattice",
                support="supported",
                scope="Origin, skew step vectors, atom positions and effective nuclear charges.",
                limitations="Mixed signs for axis counts are ambiguous and rejected.",
                tests=(
                    "tests/test_cube.py::test_multiwfn_grid",
                    "tests/test_cube.py::test_negative_counts_and_structure_only",
                ),
            ),
            FeatureSupport(
                area="Scalar fields and channels",
                support="supported",
                scope="Read scalar samples, NVAL channels, dataset identifiers and loop order.",
                limitations="Unlabelled fields have no inferred physical unit.",
                tests=(
                    "tests/test_cube.py::test_cube_channel_layout_and_permuted_loops",
                    "tests/test_cube.py::test_cube_units_skew_axes_and_effective_charges",
                    "tests/test_cube.py::test_bad_cube_records",
                ),
            ),
            FeatureSupport(
                area="Companions and export",
                support="supported",
                scope="Associate a matching grid with a log and write one grid per Cube.",
                limitations="Export requires sampled values and a matching coordinate orientation.",
                tests=(
                    "tests/test_cube.py::test_cube_sidecars_with_checked_coordinates",
                    "tests/test_cube.py::test_external_grid_and_export_validation",
                    "tests/test_cube.py::test_cube_batch_and_cli",
                ),
            ),
        ),
    ),
    "molden": FormatSupport(
        format_id="molden",
        group="qm-output",
        title="Molden",
        extensions=(
            ".molden",
            ".moldeninput",
            ".moldenin",
            ".mld",
            ".molf",
            ".molden.input",
            ".molden.inp",
        ),
        read=True,
        write=True,
        registry_role="reader, file writer, frame writer",
        data_level="coordinates and QM results",
        summary="Gaussian basis sets, molecular orbitals, coordinates and vibrational data.",
        features=(
            FeatureSupport(
                area="Coordinates and vibrations",
                support="partial",
                scope="Reads [Atoms], [FR-COORD], [FREQ], [FR-NORM-COORD], [INT] and geometry-only XYZ trajectories.",
                limitations="Z-matrix trajectories are not supported. Mode vectors require one row per atom.",
                tests=(
                    "tests/test_wavefunction.py::test_molden_frequencies_and_geometry_trajectory",
                    "tests/test_wavefunction.py::test_wavefunction_public_readers_and_exports",
                ),
            ),
            FeatureSupport(
                area="Basis and orbitals",
                support="partial",
                scope="Reads Gaussian contractions, shell conventions, indexed sparse MO rows, symmetry, energies, occupations and spin.",
                limitations="Slater functions are unsupported. Unknown normalization and incompletely specified spin assignments stay explicit.",
                tests=(
                    "tests/test_wavefunction.py::test_molden_and_wfn_represent_the_same_wavefunction",
                    "tests/test_wavefunction.py::test_molden_pure_cartesian_sp_and_sparse_mos",
                    "tests/test_wavefunction.py::test_orca_unrestricted_mo_order_and_molden_export",
                ),
            ),
            FeatureSupport(
                area="Wavefunction export",
                support="partial",
                scope="Writes atom coordinates, normalized Gaussian contractions through g, angular flags and spin-labeled orbitals.",
                limitations="One wavefunction per file. Requires occupations and a complete Gaussian basis. Vibrational records are read only.",
                tests=(
                    "tests/test_wavefunction.py::test_wavefunction_writer_roundtrip",
                    "tests/test_wavefunction.py::test_wavefunction_writer_occupied_gaussian_orbitals",
                    "tests/test_wavefunction.py::test_molden_pure_cartesian_sp_and_sparse_mos",
                ),
            ),
        ),
    ),
    "wfn": FormatSupport(
        format_id="wfn",
        group="qm-output",
        title="WFN",
        extensions=(".wfn",),
        read=True,
        write=True,
        registry_role="reader, file writer, frame writer",
        data_level="coordinates and QM results",
        summary="Molecular orbitals in the Cartesian Gaussian primitive basis.",
        features=(
            FeatureSupport(
                area="Centers and Gaussian primitives",
                support="partial",
                scope="Reads center coordinates, effective charges, primitive assignments, Cartesian types and exponents.",
                limitations="The Gaussian WFN variant contains primitive columns and no original contraction hierarchy.",
                tests=(
                    "tests/test_wavefunction.py::test_molden_and_wfn_represent_the_same_wavefunction",
                    "tests/test_wavefunction.py::test_pyscf_wfn_missing_metadata_and_adjacent_center_ids",
                ),
            ),
            FeatureSupport(
                area="Orbital coefficients and spin",
                support="partial",
                scope="Reads MO and CANMO coefficients, occupations, energies, optional spin assignments, total energy and virial ratio.",
                limitations="Only stored orbitals are present. Unidentified spin channels remain unresolved.",
                tests=(
                    "tests/test_wavefunction.py::test_wfn_open_shell_and_gaussian_fchk_log_agree",
                    "tests/test_wavefunction.py::test_wfn_multiwfn_spin_and_touching_fields",
                    "tests/test_wavefunction.py::test_pyscf_wfn_missing_metadata_and_adjacent_center_ids",
                ),
            ),
            FeatureSupport(
                area="Wavefunction export",
                support="partial",
                scope="Expands contracted Cartesian and spherical functions through h into fixed-width Gaussian WFN primitive records.",
                limitations="One wavefunction per file. Requires occupations and unit shell scale factors. WFX is unsupported.",
                tests=(
                    "tests/test_wavefunction.py::test_wavefunction_writer_roundtrip",
                    "tests/test_wavefunction.py::test_wavefunction_writer_occupied_gaussian_orbitals",
                    "tests/test_wavefunction_writers.py::test_wfn_fixed_columns",
                ),
            ),
        ),
    ),
    "cml": FormatSupport(
        format_id="cml",
        group="structure",
        title="CML writer",
        extensions=(".cml",),
        read=False,
        write=True,
        registry_role="file writer, frame writer",
        data_level="graph",
        summary="Chemical Markup Language writer backed by RDKit or OpenBabel molecule rendering.",
        features=(
            FeatureSupport(
                area="File and frame writer",
                support="supported",
                scope="Selected-frame file rendering, negative frame index selection, separate selected-frame blocks, and single-frame rendering through the registry.",
                limitations="No CML reader is registered.",
                tests=(
                    "tests/test_cml_codec.py::test_cml_writer_renders_selected_frames_in_one_file",
                    "tests/test_cml_codec.py::test_cml_writer_supports_negative_frame_id",
                    "tests/test_cml_codec.py::test_cml_writer_can_return_selected_frames_as_separate_blocks",
                    "tests/test_cml_codec.py::test_cml_frame_writer_renders_single_frame",
                ),
            ),
            FeatureSupport(
                area="Rendering engines and validation",
                support="supported",
                scope="RDKit-backed default rendering, OpenBabel-backed rendering, frame-less file rejection, and unsupported-engine diagnostics.",
                limitations="Requires a recoverable RDKit or OpenBabel molecule; arbitrary XML/CML source preservation is not covered.",
                tests=(
                    "tests/test_cml_codec.py::test_cml_writer_supports_openbabel_engine",
                    "tests/test_cml_codec.py::test_missing_openbabel_plugin_still_writes_standard_cml",
                    "tests/test_cml_codec.py::test_openbabel_writer_errors_do_not_trigger_a_backend_change",
                    "tests/test_cml_codec.py::test_cml_writer_requires_frames",
                    "tests/test_cml_codec.py::test_cml_frame_writer_rejects_unknown_engine",
                ),
            ),
        ),
    ),
    "openbabel-fallback": FormatSupport(
        format_id="openbabel-fallback",
        group="special",
        title="OpenBabel fallback reader",
        extensions=(),
        read=True,
        write=False,
        registry_role="special fallback reader",
        data_level="coordinates",
        summary="Fallback reader for unknown extensions when OpenBabel can parse the source file.",
        features=(
            FeatureSupport(
                area="Unknown-extension fallback",
                support="partial",
                scope="Unknown extensions can be read through OpenBabel-compatible formats and converted to an XYZFile/XYZFileFrame model with detected format ID persistence and first-molecule coordinate preservation.",
                limitations="Only the first parsed molecule is converted; output is coordinate-level and OpenBabel availability controls format reach.",
                tests=(
                    "tests/test_structure_format_features.py::test_openbabel_unknown_extension_fallback_keeps_first_molecule_coordinates",
                    "tests/test_io_convert_registry_smoke.py::test_unknown_extension_fallback_smoke",
                ),
            ),
        ),
    ),
}

FORMAT_FEATURE_COVERAGE = {
    format_id: report.features for format_id, report in FORMAT_SUPPORT.items()
}
