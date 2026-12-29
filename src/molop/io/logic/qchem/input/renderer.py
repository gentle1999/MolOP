"""Render the molecule and job sections of a prepared Q-Chem deck."""

from collections.abc import Sequence

from molop.io.logic.qchem.input.frame_models.QChemInpFileFrame import QChemInpFileFrameMixin
from molop.io.logic.qm.render_geometry import cartesian_rows, position_values, prepare_geometry
from molop.utils.types import PintArrayNx3


# This entry point also accepts the original frame= keyword.
prepare_qchem = QChemInpFileFrameMixin._prepare_job


__all__ = ["prepare_geometry", "prepare_qchem", "render_jobs"]


def _job(geometry: str, rem: dict[str, str], sections: dict[str, str]) -> str:
    directives = "\n".join(f"   {key.upper()}   {value}" for key, value in rem.items())
    bodies = {}
    if "comment" in sections:
        bodies["comment"] = sections["comment"]
    bodies.update(molecule=geometry, rem=directives)
    bodies.update(sections)
    return "\n\n".join(f"${key}\n{value}\n$end" for key, value in bodies.items()) + "\n"


def render_jobs(
    molecule: str,
    settings: dict[str, str],
    blocks: dict[str, str],
    *,
    frequency_followup: bool,
    atoms: Sequence[int],
    points: PintArrayNx3 | None,
    bohr: bool,
    coordinate_decimal_places: int,
) -> str:
    if points is not None:
        rows = cartesian_rows(
            atoms,
            position_values(points, "bohr" if bohr else "angstrom"),
            coordinate_decimal_places,
        )
        molecule += "\n****\n" + "\n".join(rows)
    text = _job(molecule, settings, blocks)
    if frequency_followup:
        text += "\n@@@\n\n" + _job("READ", {**settings, "jobtype": "FREQ"}, blocks)
    return text
