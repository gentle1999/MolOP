"""Coordinate directives and implicit fragment states in a Psithon molecule."""

from math import acos, degrees

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.qm.input_geometry import (
    ChargeSpin,
    GeometrySyntax,
    InputFragment,
    InputGeometry,
)


_SYMMETRY = MolOPPattern(content_pattern=r"(?i)symmetry\s+[a-z0-9_]+\Z")
_DIRECTIVE = MolOPPattern(content_pattern=r"(?i)(?:no_?(?:com|reorient)|symmetry +\w+)\Z")


class Psi4Geometry(GeometrySyntax):
    format_id = "psi4inp"
    schema_order = 1  # Keep the published order of the coordinate dialect enum.
    new_job_fields = ("psi4_options", "psi4_blocks")
    implicit_fragment_state = True
    mixed_coordinates = True

    def directive(self, geometry: InputGeometry, part: InputFragment, line: str) -> bool:
        key = line.lower()
        if key.startswith(("units ", "units\t")):
            value = key.split(maxsplit=1)[1]
            if value in {"ang", "angstrom", "angstroms"}:
                geometry.unit = "angstrom"
            elif value in {"au", "a.u.", "bohr"}:
                geometry.unit = "bohr"
            else:
                raise ParseError(f"Unrecognized coordinate unit {value!r}")
        elif _SYMMETRY.match(key) or key in {"no_reorient", "no_com", "noreorient", "nocom"}:
            geometry.directives.append(" ".join(key.split()))
        else:
            return False
        return True

    def builtin_value(self, name: str) -> float | None:
        return degrees(acos(-1 / 3)) if name == "TDA" else None

    def effective_state(self, geometry: InputGeometry, inherited: ChargeSpin | None) -> ChargeSpin:
        if geometry.state is not None:
            return geometry.state
        # Missing fragment spins follow electron parity. Without a total,
        # Psi4 couples the fragments to maximum spin.
        charge = sum(p.state[0] for p in geometry.fragments if p.state)
        spin = sum(
            p.state[1] - 1 if p.state else sum(c.atomic_number for c in p.centers if c.real) % 2
            for p in geometry.fragments
        )
        return charge, 1 + spin

    def trailing_directives(self, geometry: InputGeometry) -> list[str]:
        if not all(_DIRECTIVE.match(d) for d in geometry.directives):
            raise ValueError("Invalid molecule directive")
        units = ["units bohr"] if geometry.unit == "bohr" else []
        return [*units, *geometry.directives]


SOURCE = Psi4Geometry()
