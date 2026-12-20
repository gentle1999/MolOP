from molop.io.base_models.ChemFile import BaseCalcFile, BaseChemFile
from molop.io.base_models.source import (
    ParseCompleteness,
    ParseDiagnostic,
    ParsePresence,
    SourceSegmentEvidence,
    SourceSpan,
)


def test_file_source_metadata_is_generic_sparse_and_dumpable() -> None:
    source_fields = {
        "artifact_sha256",
        "artifact_size_bytes",
        "source_encoding",
        "source_segments",
        "source_complete",
        "source_diagnostics",
        "parse_completeness",
    }

    assert source_fields <= set(BaseChemFile.model_fields)
    assert source_fields.isdisjoint(BaseChemFile().model_dump())
    assert source_fields.isdisjoint(BaseCalcFile().model_dump())

    artifact_sha256 = "a" * 64
    source_span = SourceSpan(
        start_byte=0,
        end_byte=128,
        start_char=0,
        end_char=128,
        start_line=1,
        end_line=2,
    )
    source_segments = [
        SourceSegmentEvidence(
            segment_index=0,
            source_span=source_span,
            source_block_sha256="b" * 64,
            frame_count=1,
            captured_frame_indices=[0],
            parse_presence={"energy": ParsePresence.PARSE_FAILED},
            parse_completeness=ParseCompleteness.PARTIAL,
        )
    ]
    source_diagnostics = [
        ParseDiagnostic(
            code="MOL.PARSE.PARTIAL",
            severity="warning",
            scope="artifact",
            message="Only part of the requested scientific payload was parsed.",
        )
    ]
    dumped = BaseChemFile(
        artifact_sha256=artifact_sha256,
        artifact_size_bytes=128,
        source_encoding="utf-8",
        source_segments=source_segments,
        source_complete=False,
        source_diagnostics=source_diagnostics,
        parse_completeness=ParseCompleteness.PARTIAL,
    ).model_dump()

    assert {field: dumped[field] for field in source_fields} == {
        "artifact_sha256": artifact_sha256,
        "artifact_size_bytes": 128,
        "source_encoding": "utf-8",
        "source_segments": [segment.model_dump() for segment in source_segments],
        "source_complete": False,
        "source_diagnostics": [diagnostic.model_dump() for diagnostic in source_diagnostics],
        "parse_completeness": ParseCompleteness.PARTIAL,
    }


def test_manual_append_uses_the_first_charge_and_latest_available_calculation_status():
    from molop.io.base_models.ChemFileFrame import BaseCalcFrame
    from molop.io.base_models.DataClasses import GeometryOptimizationStatus, Status
    from molop.unit import atom_ureg

    first = BaseCalcFrame(
        atoms=[8],
        charge=-1,
        multiplicity=2,
        temperature=273 * atom_ureg.K,
        pressure=atom_ureg.Quantity(1, "atm"),
        status=Status(scf_converged=True, normal_terminated=True),
        geometry_optimization_status=GeometryOptimizationStatus(
            max_force=2 * atom_ureg.hartree / atom_ureg.bohr
        ),
    )
    parsed = BaseCalcFile()
    parsed.append(first)
    assert (parsed.charge, parsed.multiplicity) == (-1, 2)
    assert parsed.temperature.m_as("K") == 273
    assert parsed.pressure.m_as("atm") == 1
    assert parsed.status is not first.status and parsed.is_error is False
    assert parsed.geometry_optimization_status is not first.geometry_optimization_status
    assert parsed.geometry_optimization_status.max_force.magnitude == 2
    parsed.append(BaseCalcFrame(temperature=300 * atom_ureg.K, status=Status(scf_converged=False)))
    assert parsed.is_error is True
    assert parsed.status is not parsed[-1].status
    assert (parsed.charge, parsed.multiplicity) == (-1, 2)
    assert parsed.temperature.m_as("K") == 273
    assert parsed.geometry_optimization_status.max_force.magnitude == 2
    explicit = BaseCalcFile(charge=0, multiplicity=1, temperature=298 * atom_ureg.K)
    explicit.append(first)
    assert (explicit.charge, explicit.multiplicity) == (0, 1)
    assert explicit.temperature.m_as("K") == 298
