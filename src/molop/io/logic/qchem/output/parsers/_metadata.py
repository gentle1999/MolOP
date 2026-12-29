"""Map an echoed Q-Chem input and the reported calculation to shared QM fields."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from molop.io.base_models.DataClasses import QMModelChemistry
from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import (
    LocatedSourceSegment,
    normalize_locator_line_endings,
    normalize_parser_line_endings,
)
from molop.io.codec_exceptions import ParseError
from molop.io.logic.qchem.output._shared import ELECTRONS
from molop.io.logic.qchem.output.locators import ORIENTATION, VERSION, principal_output
from molop.io.logic.qchem.output.parsers._paths import reported_path_type
from molop.io.logic.qchem.requests import model_fields, request_fields, settings
from molop.io.logic.qm.molecular_input import charge_spin


_BLOCK = MolOPPattern(
    content_pattern=r"(?is)^[ \t]*\$(?P<name>\w+)\b(?P<body>.*?)^[ \t]*\$end\b",
    content_repeat=0,
)
_BASIS = MolOPPattern(content_pattern=r"(?i)^[ \t]*Requested basis set is +(?P<name>\S+)")
_REFERENCE = MolOPPattern(
    content_pattern=r"(?i)\b(?:An? )?(?P<spin>unrestricted|restricted(?: open.shell)?) (?:Hartree-Fock )?SCF calculation"
)


@dataclass(slots=True)
class QChemMetadataState:
    """Job-local input, reference output and already located source frames."""

    source: str
    layout: LocatedSourceSegment
    first_output: str = ""
    blocks: dict[str, str] = field(default_factory=dict)
    rem: dict[str, str] = field(default_factory=dict)

    def reference(self, index: int) -> str:
        frame = self.layout.frames[index] if self.layout.frames else self.layout.segment
        return principal_output(normalize_parser_line_endings(frame.text(self.source)))

    def path_source(self) -> tuple[str, list[int]]:
        # Preserve CRLF offsets until path reports have been matched to frames.
        segment = self.layout.segment
        text = normalize_locator_line_endings(segment.text(self.source))
        return text, [frame.start_char - segment.start_char for frame in self.layout.frames]


def read_input(state: QChemMetadataState) -> dict[str, Any]:
    first = state.reference(0)
    orientation = ORIENTATION.search(first)
    header = first[: orientation.start()] if orientation else first
    state.first_output = first[len(header) :]
    data: dict[str, Any] = {"qm_software": "Q-Chem"}
    versions = VERSION.find_named_group_values(header, "version")
    if versions:
        data["qm_software_version"] = max(versions, key=len)
    blocks = {
        item.group("name").lower(): item.group("body").strip()
        for item in _BLOCK.find_iter(header) or ()
    }
    state.blocks = blocks
    state.rem = settings(blocks.get("rem", ""))
    # Use the same complete state line as the input reader. A READ with
    # an external path cannot inherit the preceding calculation's state.
    for raw in blocks.get("molecule", "").splitlines():
        line = raw.partition("!")[0].partition("#")[0].strip()
        if not line:
            continue
        if molecule_state := charge_spin(line):
            data["charge"], data["multiplicity"] = molecule_state
        elif line.lower() == "read":
            data["_read_molecule"] = True
        elif line.split(maxsplit=1)[0].lower() != "read" and line != "--":
            raise ParseError("Invalid Q-Chem molecular charge and multiplicity")
        break
    return data


def read_model(state: QChemMetadataState) -> dict[str, Any]:
    blocks, rem, output = state.blocks, state.rem, state.first_output
    basis = None
    if (basis_match := _BASIS.search(output)) and basis_match.group("name") != "non-standard":
        basis = basis_match.group("name")
    spin = None
    ref = _REFERENCE.search(output)
    if ref is None and "SCF" not in output:
        # A setup geometry (e.g. FSM interpolation) can precede the first SCF.
        # Stop at the first evaluation, without borrowing a later job's spin.
        for index in range(1, len(state.layout.frames)):
            evaluation = state.reference(index)
            if (ref := _REFERENCE.search(evaluation)) or "SCF" in evaluation:
                break
    if ref is not None:
        treatment = ref.group("spin").lower()
        spin = "RO" if "open" in treatment else treatment[0].upper()
    return model_fields(blocks, rem, spin=spin, output=output, reported_basis=basis)


def read_requests(
    state: QChemMetadataState, model: QMModelChemistry, multiplicity: int | None
) -> dict[str, Any]:
    rem = state.rem
    request = rem.get("jobtype") or rem.get("job_type")
    if not request:
        request = reported_path_type(state.source, state.layout.segment) or ("sp" if rem else "")
    open_shell = multiplicity not in {None, 1}
    if multiplicity is None and (counts := ELECTRONS.search(state.first_output)):
        open_shell = counts.group("a") != counts.group("b")
    return request_fields(request, rem, state.blocks, model, open_shell=open_shell)
