"""Render the same examples for the conversion reference and the disk round trips."""

from __future__ import annotations

import csv
import re
from copy import deepcopy
from functools import cache, partial
from io import StringIO
from pathlib import Path
from types import SimpleNamespace

from molop import AutoFileParser, AutoMemoryParser
from molop.io.base_models._format_transform import FormatTransformMixin, FrameFormatTransformMixin


DATA = Path(__file__).parents[1] / "test_files"
SOURCES = {
    "cml": "cml/water.cml",
    "cp2kinp": "cp2kinp/water.inp",
    "cp2kout": "cp2kout/water.out",
    "cube": "pyscf/water_cube.cube",
    "engrad": "xtbaux/open/water.engrad",
    "g16fchk": "g16fchk/water_raman_hf_sto3g.fchk",
    "g16log": "g16log/H2O.log",
    "gjf": "g16gjf/water_raman_hf_sto3g.gjf",
    "gxtbout": "xtbaux/standalone/stdout.out",
    "molden": "wavefunction/water.molden",
    "orcahess": "orca/H2O_hess_orca.hess",
    "orcainp": "orca/single_point_inputs/h2_grad_orca.inp",
    "orcajson": "wavefunction/ion.json",
    "orcaout": "orca/opt_orca.out",
    "poscar": "periodic_polymers/pet/POSCAR",
    "psi4fchk": "psi4/water_hf.fchk",
    "psi4inp": "psi4inp/water.dat",
    "psi4out": "psi4/water_hf.out",
    "pyscfout": "pyscf/water.out",
    "qchemfchk": "qchem/water_hf_solvent_pcm_cpcm.fchk",
    "qcheminp": "qcheminp/solvent.qcin",
    "qchemout": "qchem/water_mp2.out",
    "sdf": "substitution/four_anchor_parent.mol",
    "smi": "molecule.smi",
    "vaspout": "periodic_polymers/pan/OUTCAR",
    "vasprun": "periodic_polymers/pan/vasprun.xml",
    "wfn": "wavefunction/water.wfn",
    "xdatcar": "periodic_polymers/pet/XDATCAR",
    "xtbaux": "xtbaux/optimized/xtbopt.xyz",
    "xtbout": "xtbout/xtb_6_3_2_opt.out",
    "xyz": "xtbaux/open/water.xyz",
}
WRITER_SOURCES = {
    "cml": "sdf",
    "cp2kinp": "cp2kinp",
    "cube": "cube",
    "fakeg": "g16log",
    "gjf": "gjf",
    "incar": "poscar",
    "kpoints": "poscar",
    "vaspinp": "poscar",
    "molden": "g16fchk",
    "orcainp": "orcainp",
    "poscar": "poscar",
    "psi4inp": "psi4inp",
    "qcheminp": "qcheminp",
    "sdf": "sdf",
    "smi": "sdf",
    "wfn": "g16fchk",
    "xdatcar": "xdatcar",
    "xyz": "poscar",
}
MATRIX = DATA.parents[1] / "docs/assets/conversion-matrix.csv"
SMILES = "F[C@H](Cl)Br halide"


FRAME_MATRIX = MATRIX.with_name("frame-conversion-matrix.csv")
# Keys are stable IDs for the example picker and permalinks, never writer inputs.
EXAMPLES = {key: (key, path) for key, path in SOURCES.items()}
EXAMPLES["xyz_lattice"] = ("xyz", "docs/assets/examples/polyacetylene.xyz")
for path in sorted((DATA / "xtbout").glob("*.out")):
    if path.name not in {"xtb_5_8_1_legacy_contract.out", Path(SOURCES["xtbout"]).name}:
        key = "xtbout_" + re.sub(r"\W", "_", path.stem)
        EXAMPLES[key] = ("xtbout", path.relative_to(DATA).as_posix())
# Standalone engrad does not carry these two values. The corresponding invocation
# in xtbaux/open/stdout.out records "-c 1 -u 1".
READ_OPTIONS = {"engrad": {"total_charge": 1, "total_multiplicity": 2}}

G = ("atom_symbols", "coords")
M = (*G, "charge", "multiplicity")
C = (*G, "cell", "pbc")
# Each projection retains exactly these public attributes. More than one
# projection can come from a single frame. Filenames only supply example values.
PROFILES = {
    "geometry": ("几何", "Geometry", "xyz", G),
    "empty": ("仅传参数", "Arguments only", None, ()),
    "state": ("几何 + 电子态", "Geometry + state", "xyz", M),
    "graph": ("有限分子图", "Finite graph", "xyz", ("rdmol",)),
    "bonded": ("分子 + 成键图", "Molecule + graph", "xyz", (*M, "rdmol")),
    "cell": ("几何 + 晶胞", "Geometry + cell", "cp2kinp", C),
    "boxed": ("分子 + 晶胞", "Molecule + cell", "cp2kinp", (*M, "cell", "pbc")),
    "network": (
        "晶胞 + 跨胞键",
        "Cell + image bonds",
        "network",
        (*M, "cell", "pbc", "periodic_bonds"),
    ),
    "energy": ("分子 + 能量", "Molecule + energy", "pyscfout", (*M, "energies")),
    "levels": ("分子 + 轨道能级", "Molecule + levels", "pyscfout", (*M, "molecular_orbitals")),
    "modes": ("分子 + 振动模式", "Molecule + modes", "orcahess", (*M, "vibrations")),
    "coefficients": ("轨道无占据数", "MOs without occupations", "wfn", (*G, "wavefunction")),
    "wavefunction": ("分子 + 波函数", "Molecule + wavefunction", "wfn", (*M, "wavefunction")),
    "grid": ("几何 + 标量网格", "Geometry + grid", "cube", (*G, "grid")),
    "route": ("分子 + 路由段", "Molecule + route", "gjf", (*M, "route_section")),
    "keywords": ("分子 + 关键词行", "Molecule + keywords", "orcainp", (*M, "keyword_lines")),
    "rem": ("分子 + $rem", "Molecule + $rem", "qcheminp", (*M, "rem")),
    "drivers": (
        "分子 + 驱动与选项",
        "Molecule + drivers",
        "psi4inp",
        (*M, "drivers", "psi4_options"),
    ),
    "sections": (
        "晶胞 + 输入段",
        "Cell + input sections",
        "cp2kinp",
        (*M, "cell", "pbc", "cp2k_sections", "kind_labels"),
    ),
}
MO_FIELDS = ("basis", "coefficients", "nuclear_charges", "orientation")


class _Frame(FrameFormatTransformMixin, SimpleNamespace):
    @property
    def source_format(self):
        raise AssertionError("A data profile has no source format")


class _File(FormatTransformMixin, SimpleNamespace):
    pass


def read_source(source, *, sidecars=False):
    kind, path = EXAMPLES[source]
    if kind == "smi":
        return AutoMemoryParser(SMILES + "\n")
    base = DATA.parents[1] if path.startswith("docs/") else DATA
    return AutoFileParser(base / path, sidecars=sidecars, **READ_OPTIONS.get(kind, {}))


def profile_frame(key):
    _, _, example, fields = PROFILES[key]
    if example is None:
        return _Frame()
    if example == "network":
        frame = read_source("xyz_lattice")[0]
        frame.reconstruct_periodic_bonds().require_success()
    else:
        frame = read_source(example)[-1]
    data = {name: getattr(frame, name) for name in fields}
    if any(value is None for value in data.values()):
        raise ValueError(f"Incomplete example for {key}")
    if key == "graph":
        from rdkit import Chem

        data["rdmol"] = Chem.Mol(data["rdmol"])
        data["rdmol"].RemoveAllConformers()
    if key == "coefficients":
        data["wavefunction"] = SimpleNamespace(
            **{name: getattr(frame.wavefunction, name) for name in MO_FIELDS}
        )
    return _Frame(**data)


CONTROL_ARGUMENTS: dict[str, dict[str, object]] = {
    "incar": {"incar": {"SYSTEM": "Example", "NSW": 0}},
    "kpoints": {"kpoints": (3, 3, 3)},
}
WRITER_ARGUMENTS = {
    **CONTROL_ARGUMENTS,
    "vaspinp": {**CONTROL_ARGUMENTS["incar"], **CONTROL_ARGUMENTS["kpoints"]},
}


def options_for(target, default, frame=None):
    """Choose parameters from the requested target and the actual frame."""
    if _status(target, default) == "ok":
        return {}
    if target in WRITER_ARGUMENTS:
        return WRITER_ARGUMENTS[target].copy()
    if target in {"gjf", "orcainp", "psi4inp", "qcheminp"}:
        return {"method": "HF", "basis_set": "sto-3g", "task": "sp"}
    if target == "cp2kinp":
        return {"structure_only": True}
    if target == "cube" and (wf := getattr(frame, "wavefunction", None)) is not None:
        if getattr(wf, "occupations", None) is None:
            return {"field": "orbital", "orbitals": 0, "spacing": 0.5}
        return {"field": "electron_density", "spacing": 0.5}
    return {}


def _status(target, result):
    if not result.ok:
        if result.failure.code != "missing_data":
            raise ValueError((target, result.failure))
        return result.failure.code
    (mode,) = result.writer_modes
    if mode in {"template", "geometry"} and target != "xyz":
        return mode
    if target == "molden" and mode == "modes":
        return "vibrations"
    if target == "cube" and mode != "grid":
        return "sampled"
    return "ok"


def _arguments(options):
    return ", ".join(f"{k}={v!r}" for k, v in options.items())


def _export(job, api, target):
    model = job if api == "file" else job.frames[-1]
    params = {"frame": -1} if api == "file" else {}
    default = model.format_transform(target, return_report=True, **params)
    settings = options_for(target, default, job.frames[-1])
    result = (
        model.format_transform(target, return_report=True, **params, **settings)
        if settings
        else default
    )
    return default, settings, result


def _result(job, api, target, load_more=None):
    default, settings, result = _export(job, api, target)
    status = _status(target, result)
    if result.ok and "infer" in result.writer_modes:
        status = "inferred"
    shown = result
    sidecars = geometry = side_missing = geometry_missing = side_options = ""
    if target == "molden":
        model = job if api == "file" else job.frames[-1]
        geom = model.format_transform(target, return_report=True, structure_only=True)
        geometry = _status(target, geom)
        geometry_missing = " ".join(geom.missing)
        if geom.ok and not shown.ok:
            shown = geom
    if status == "missing_data" and load_more is not None:
        _, extra_settings, extra = _export(deepcopy(load_more()), api, target)
        # Supplemental data change the input. Only record whether it improves
        # this example. It cannot upgrade the base frame or its loss report.
        if extra.ok or extra.missing != result.missing:
            sidecars = _status(target, extra)
            side_options = _arguments(extra_settings)
            side_missing = " ".join(extra.missing)
    return {
        "default": _status(target, default),
        "default_missing": " ".join(default.missing),
        "options": _arguments(settings),
        "configured": status,
        "missing": " ".join(result.missing),
        "sidecars": sidecars,
        "sidecar_options": side_options,
        "sidecars_missing": side_missing,
        "structure_only": geometry,
        "structure_only_missing": geometry_missing,
        "warnings": " ".join(w.code for w in shown.warnings),
        "losses": " ".join(
            field for w in shown.warnings if w.code == "information_loss" for field in w.fields
        ),
        "placeholders": " ".join(
            field for w in shown.warnings if w.code == "zero_placeholder" for field in w.fields
        ),
    }


def _rows(*, profiles=False):
    for key in PROFILES if profiles else EXAMPLES:
        meta: dict[str, str | int]
        if profiles:
            zh, en, example, fields = PROFILES[key]
            if example is None:
                path = ""
            elif example == "network":
                path = EXAMPLES["xyz_lattice"][1]
            else:
                path = "tests/test_files/" + SOURCES[example]
            meta = {
                "label_zh": zh,
                "label_en": en,
                "fields": " ".join(fields),
                "mo_fields": " ".join(MO_FIELDS) if key == "coefficients" else "",
            }
            original = _File(frames=[profile_frame(key)])
        else:
            source, path = EXAMPLES[key]
            if source == "smi":
                path = SMILES
            elif not path.startswith("docs/"):
                path = "tests/test_files/" + path
            original = read_source(key)
            if original.source_format != source:
                raise ValueError((path, source, original.source_format))
            meta = {
                "reader": source,
                "parse_options": _arguments(READ_OPTIONS.get(source, {})),
                "atom_count": len(original[-1].atoms),
            }
        load_more = (
            None if profiles or key == "smi" else cache(partial(read_source, key, sidecars=True))
        )
        for target in WRITER_SOURCES:
            # Isolate lazy graph reconstruction and loss reports between writers.
            job = deepcopy(original)
            for api in ("file", "frame"):
                try:
                    result = _result(job, api, target, load_more)
                except Exception as exc:
                    raise ValueError((key, target, api)) from exc
                yield {
                    "source": key,
                    "target": target,
                    "api": api,
                    "sample": path,
                    "frame": -1,
                    **meta,
                    **result,
                }


def matrix_csv(*, profiles=False):
    stream = StringIO()
    rows = _rows(profiles=profiles)
    first = next(rows)
    writer = csv.DictWriter(stream, fieldnames=first.keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerow(first)
    writer.writerows(rows)
    return stream.getvalue()


if __name__ == "__main__":
    for path in (FRAME_MATRIX, MATRIX):
        path.write_text(matrix_csv(profiles=path == FRAME_MATRIX), encoding="utf-8")
