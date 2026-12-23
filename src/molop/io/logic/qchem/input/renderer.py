"""Write a Q-Chem job or an optimization/frequency batch."""

from collections.abc import Mapping
from math import isfinite
from typing import Any

import numpy as np

from molop.io.codec_exceptions import MissingExportData
from molop.io.logic.qm.input import InputTask, input_request
from molop.io.logic.qm.render_geometry import render_geometry
from molop.structure.utils import pt


_JOBS = {"sp": "SP", "gradient": "FORCE", "opt": "OPT", "freq": "FREQ", "opt+freq": "OPT"}
_CONTROL = {"method", "basis", "jobtype", "exchange", "correlation"}


def _values(options: Mapping[str, Any]) -> dict[str, str]:
    if not isinstance(options, Mapping):
        raise ValueError("Q-Chem rem must be a mapping")
    items = {}
    for key, value in options.items():
        if not isinstance(key, str) or not key.isidentifier():
            raise ValueError(f"Invalid Q-Chem $rem key {key!r}")
        name = "jobtype" if key.lower() == "job_type" else key.lower()
        if name in items:
            raise ValueError(f"Duplicate Q-Chem $rem key {key!r}")
        if (
            not isinstance(value, (str, int, float))
            or isinstance(value, float)
            and not isfinite(value)
        ):
            raise ValueError(f"Invalid Q-Chem value for {key!r}")
        token = str(value).upper() if isinstance(value, bool) else str(value)
        if not token or any(c.isspace() or c in "$!#=" for c in token):
            raise ValueError(f"Expected a single Q-Chem value for {key!r}")
        items[name] = token
    return items


def _additional(blocks: Mapping[str, str]) -> dict[str, str]:
    if not isinstance(blocks, Mapping):
        raise ValueError("Q-Chem sections must be a mapping")
    result = {}
    for key, body in blocks.items():
        if not isinstance(key, str):
            raise ValueError(f"Invalid Q-Chem section name {key!r}")
        name = key.lower().removeprefix("$")
        if (
            name in result
            or not name.replace("-", "_").isidentifier()
            or name in {"molecule", "rem", "end"}
        ):
            raise ValueError(f"Invalid additional Q-Chem section {key!r}")
        if not isinstance(body, str) or any(
            line.lstrip().lower().startswith("$end")
            or (
                name != "comment" and line.lstrip().lower().startswith(("$rem", "$molecule", "@@@"))
            )
            for line in body.splitlines()
        ):
            raise ValueError(f"Expected only the body of Q-Chem section {key}")
        result[name] = body.strip()
    return result


def _job(geometry: str, rem: dict[str, str], sections: dict[str, str]) -> str:
    directives = "\n".join(f"   {key.upper()}   {value}" for key, value in rem.items())
    bodies = {}
    if "comment" in sections:
        bodies["comment"] = sections["comment"]
    bodies.update(molecule=geometry, rem=directives)
    bodies.update(sections)
    return "\n\n".join(f"${key}\n{value}\n$end" for key, value in bodies.items()) + "\n"


def render_qchem(
    frame: Any,
    *,
    method: str | None,
    basis_set: str | None,
    task: InputTask | None,
    rem: Mapping[str, Any] | None,
    sections: Mapping[str, str] | None,
    charge: int | None,
    multiplicity: int | None,
    coordinate_decimal_places: int,
    **kwargs: Any,
) -> str:
    request = input_request("qcheminp", method=method, basis_set=basis_set, task=task, **kwargs)
    options = _values(rem) if rem is not None else {}
    blocks = _additional(sections) if sections is not None else {}
    if request:
        if _CONTROL.intersection(options):
            raise ValueError("Do not repeat method, basis or job type in rem")
        name = request.method
        settings = {"jobtype": _JOBS[request.task], "method": name, "basis": request.basis_set}
        if name in {"RHF", "UHF", "ROHF"}:
            settings.update(method="HF", unrestricted="TRUE" if name == "UHF" else "FALSE")
            if "unrestricted" in options:
                raise ValueError("The requested method already specifies the spin treatment")
        if (
            frame.input_geometry
            and frame.input_geometry.dialect == "qcheminp"
            and frame.input_geometry.unit == "bohr"
        ):
            settings["input_bohr"] = "TRUE"
        settings.update(options)
    else:
        settings = {**_values(frame.rem), **options}
        blocks = {**_additional(frame.sections), **blocks}
        if not frame.rem:
            missing = []
            if not ({"method", "exchange", "correlation"} & settings.keys()):
                missing.append("method")
            if "basis" not in settings:
                missing.append("basis_set")
            if missing:
                raise MissingExportData(
                    "Q-Chem input requires a method and a basis",
                    *missing,
                    hint="Supply method and basis_set, or a complete rem mapping.",
                )
    bohr = settings.get("input_bohr", "").lower() in {"true", ".true.", "yes", "1"}
    geometry = render_geometry(
        frame,
        "qcheminp",
        charge=charge,
        multiplicity=multiplicity,
        coordinate_decimal_places=coordinate_decimal_places,
        bohr=bohr,
    )
    if settings.get("jobtype", "sp").lower() == "fsm" and not (
        frame.input_geometry and frame.input_geometry.read is not None
    ):
        if frame.product_coords is None:
            raise MissingExportData("Q-Chem FSM requires a product geometry", "product_coords")
        points = frame.product_coords.m_as("bohr" if bohr else "angstrom")
        if points.shape != (len(frame.atoms), 3) or not np.isfinite(points).all():
            raise ValueError("Invalid Q-Chem FSM product geometry")
        rows = [
            pt.GetElementSymbol(atom)
            + " "
            + " ".join(f"{v:.{coordinate_decimal_places}f}" for v in point)
            for atom, point in zip(frame.atoms, points, strict=True)
        ]
        geometry += "\n****\n" + "\n".join(rows)
    text = _job(geometry, settings, blocks)
    if request and request.task == "opt+freq":
        text += "\n@@@\n\n" + _job("READ", {**settings, "jobtype": "FREQ"}, blocks)
    return text
