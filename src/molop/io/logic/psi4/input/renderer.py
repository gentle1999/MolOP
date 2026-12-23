"""Render declarative Psi4 input, never arbitrary Python from the source."""

from collections.abc import Mapping
from typing import Any

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import MissingExportData
from molop.io.logic.psi4.input.driver import (
    Psi4Driver,
    identifier,
    memory_spec,
    option_token,
    render_literal,
)
from molop.io.logic.qm.input import InputRequest, InputTask, input_request
from molop.io.logic.qm.render_geometry import integer, render_geometry


_DRIVER = {"sp": "energy", "gradient": "gradient", "opt": "optimize", "freq": "frequency"}
_BASIS = MolOPPattern(
    content_pattern=r"(?i)(?:assign\s+(?:\w+\s+)?[-+*():,.\w]+|\[\s*[-+*()\w]+\s*\]|"
    r"spherical|cartesian|\*{4}|(?:(?:[a-z]+|L=\d+)\s+)?[-+.\ded]+(?:\s+[-+.\ded]+)*)\Z"
)
_PCM = MolOPPattern(content_pattern=r"[\w .,+\-=()\[\]{}]+\Z")


def render_block(key: str, body: str) -> str:
    """Allow literal basis assignments, Gaussian shells and balanced PCM data."""
    if key == "pcm":
        depth = 0
        for line in body.splitlines():
            if not line.strip():
                continue
            if not _PCM.match(line) or ("}" in line and (depth == 0 or line.strip() != "}")):
                raise ValueError("Invalid Psi4 PCM data")
            depth += line.count("{") - line.count("}")
        if depth:
            raise ValueError("Unbalanced Psi4 PCM data")
        return "pcm = {\n" + body + "\n}"
    prefix, _, label = key.partition(" ")
    if prefix != "basis" or not all(
        _BASIS.match(x.strip()) for x in body.splitlines() if x.strip()
    ):
        raise ValueError("Expected Psi4 basis assignments or Gaussian shell data")
    title = "basis " + (identifier(label) + " " if label else "")
    return title + "{\n" + body + "\n}"


def _new_job(request: InputRequest, mult: int, options: dict[str, Any]) -> list[Psi4Driver]:
    if "basis" in options:
        raise ValueError("Do not repeat basis_set in Psi4 options")
    options["basis"] = request.basis_set
    method = request.method.lower()
    if method == "df-mp2":
        if str(options.get("mp2_type", "df")).lower() != "df":
            raise ValueError("Psi4 mp2_type conflicts with DF-MP2")
        options["mp2_type"] = "df"
        method = "mp2"
    reference = options.get("scf__reference", options.get("reference"))
    if method in {"uhf", "rhf", "rohf"}:
        if reference is not None and str(reference).lower() != method:
            raise ValueError("Psi4 reference conflicts with method")
        options["reference"] = method
        method = "hf"
    elif mult != 1 and reference is None:
        hf_based = method in {
            "hf",
            "scf",
            "mp2",
            "mp3",
            "scs-mp2",
            "ccsd",
            "ccsd(t)",
            "eom-ccsd",
            "td-hf",
        }
        options["reference"] = "uhf" if hf_based else "uks"
    return [Psi4Driver(name=_DRIVER[task], method=method) for task in request.task.split("+")]


def render_psi4(
    frame: Any,
    declarations: dict[str, tuple[int, str]] | None = None,
    /,
    *,
    method: str | None = None,
    basis_set: str | None = None,
    task: InputTask | None = None,
    options: Mapping[str, Any] | None = None,
    memory: str | None = None,
    nprocs: int | None = None,
    charge: int | None = None,
    multiplicity: int | None = None,
    coordinate_decimal_places: int = 10,
    **kwargs: Any,
) -> str:
    request = input_request("psi4inp", method=method, basis_set=basis_set, task=task, **kwargs)
    if options is not None and not isinstance(options, Mapping):
        raise ValueError("Psi4 options must be a mapping")
    values = {}
    for key, item in (options or {}).items():
        if not isinstance(key, str) or key.lower() in values:
            raise ValueError(f"Invalid or repeated Psi4 option {key!r}")
        values[key.lower()] = item
    geometry = render_geometry(
        frame,
        "psi4inp",
        charge=charge,
        multiplicity=multiplicity,
        coordinate_decimal_places=coordinate_decimal_places,
    )
    name = ""
    blocks = {}
    parts = []
    if request:
        drivers = _new_job(
            request, frame.multiplicity if multiplicity is None else multiplicity, values
        )
    elif frame.input_geometry and frame.input_geometry.dialect == "psi4inp":
        name = frame.molecule_name
        values = {**frame.psi4_options, **values}
        drivers = frame.drivers
        if (
            options
            and any(key.lower() == "basis" for key in options)
            and ("basis" in frame.psi4_blocks or any("/" in call.method for call in drivers))
        ):
            raise ValueError("Cannot override a basis block or inline basis with options")
        blocks = frame.psi4_blocks
        if memory is None:
            if isinstance(frame.memory_spec, int):
                count = integer(frame.memory_spec, "set_memory_bytes", positive=True)
                parts.append(f"psi4.core.set_memory_bytes({count})")
            else:
                memory = frame.memory_spec or None
        if nprocs is None:
            nprocs = frame.resource_request.num_cpu
    else:
        raise MissingExportData(
            "Psi4 input requires a method and a basis",
            "method",
            "basis_set",
            hint="Supply method and basis_set.",
        )
    if memory is not None:
        size, unit = memory_spec(memory)
        parts.append(f"memory {size} {unit}")
    if nprocs is not None:
        parts.append(f"set_num_threads({integer(nprocs, 'nprocs', positive=True)})")
    # Re-declaring a molecule would undo any optimization since its first
    # use. Keep distinct declarations (even of identical atoms) independent.
    reuse = False
    if declarations is not None and frame.molecule_start is not None:
        name = name or f"molop_molecule_{frame.molecule_start}"
        current = (frame.molecule_start, geometry)
        reuse = declarations.get(name) == current
        declarations[name] = current
    if reuse:
        parts.append(f"activate({identifier(name)})")
    else:
        title = "molecule " + (identifier(name) + " " if name else "")
        parts.append(title + "{\n" + geometry + "\n}")
    parts.extend(render_block(key, body) for key, body in blocks.items() if key != "pcm")
    for key, value in values.items():
        module, _, item = key.rpartition("__")
        setting = (identifier(module) + " " if module else "") + identifier(item)
        if isinstance(value, str) and (not value or " " in value):
            parts.append(f"psi4.set_options({render_literal({key: value})})")
        else:
            parts.append(f"set {setting} {option_token(value)}")
    if "pcm" in blocks:
        parts.append(render_block("pcm", blocks["pcm"]))
    parts.extend(call.render() for call in drivers)
    return "\n".join(parts) + "\n"
