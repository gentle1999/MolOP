"""Q-Chem molecular and fragment states, coordinate variables and READ references."""

from collections.abc import Mapping
from typing import Any

from molop.io.codec_exceptions import ParseError
from molop.io.logic.qm.input_geometry import (
    ChargeSpin,
    GeometrySyntax,
    InputFragment,
    InputGeometry,
)


class QChemGeometry(GeometrySyntax):
    format_id = "qcheminp"
    new_job_fields = ("sections",)
    # Even an empty product geometry represents a second endpoint supplied for FSM.
    new_job_non_null_fields = ("product_coords",)
    reference_label = "$molecule READ"

    def directive(self, geometry: InputGeometry, part: InputFragment, line: str) -> bool:
        if line.split(maxsplit=1)[0].lower() != "read":
            return False
        if part.centers or geometry.fragments or geometry.state is not None:
            raise ParseError("Cannot mix an inline molecule and READ")
        geometry.read = line[4:].strip()
        geometry.state = part.state
        return True

    def parameter_name(self, token: str) -> str:
        return token.lower()

    def validate_inline(self, geometry: InputGeometry) -> None:
        if geometry.state is None or (
            len(geometry.fragments) > 1 and any(p.state is None for p in geometry.fragments)
        ):
            raise ParseError("Q-Chem requires molecular and fragment charge and multiplicity")

    def effective_state(
        self, geometry: InputGeometry, inherited: ChargeSpin | None
    ) -> ChargeSpin | None:
        return geometry.state or (inherited if geometry.read == "" else None)

    def requires_state(self, geometry: InputGeometry, options: Mapping[str, Any]) -> bool:
        # READ can inherit a state. An override must resolve a complete pair.
        if geometry.read is not None and all(
            options.get(key) is None for key in ("charge", "multiplicity")
        ):
            return False
        return super().requires_state(geometry, options)

    def render_reference(self, path: str, state: ChargeSpin | None) -> str:
        if any(c in path for c in ("\n", "\r", "$")):
            raise ValueError("Invalid Q-Chem READ path")
        prefix = f"{state[0]} {state[1]}\n" if state is not None else ""
        return prefix + ("READ " + path).rstrip()

    def output_unit(self, geometry: InputGeometry, bohr: bool) -> str:
        return "bohr" if bohr else "angstrom"


SOURCE = QChemGeometry()
