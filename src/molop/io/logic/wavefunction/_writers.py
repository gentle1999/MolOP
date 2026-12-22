"""Write standalone Molden and Gaussian WFN wavefunctions in atomic units."""

from __future__ import annotations

from dataclasses import dataclass
from io import StringIO

import numpy as np

from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.DataClasses import GaussianBasis
from molop.io.codec_exceptions import MissingExportData
from molop.io.logic.wavefunction._shells import molden_shells, wfn_primitives
from molop.io.logic.wavefunction.parsers._basis import ANGULAR
from molop.io.logic.wavefunction.parsers._common import EXPORT_TITLE


@dataclass(kw_only=True)
class _Orbitals:
    basis: GaussianBasis
    coefficients: np.ndarray
    occupations: np.ndarray
    energies: np.ndarray
    spins: list[str]
    spin_known: bool
    symmetries: list[str | None]
    symbols: list[str]
    atoms: list[int]
    charges: np.ndarray
    coordinates: np.ndarray
    total_energy: float | None
    virial: float | None
    title: str


def _prepare(frame: object, occupied_only: bool) -> _Orbitals:
    wf = frame.wavefunction if isinstance(frame, BaseCalcFrame) else None
    if wf is None or wf.basis is None or not wf.n_orbitals or wf.occupations is None:
        missing = []
        if wf is None or wf.basis is None:
            missing.append("wavefunction.basis")
        if wf is None or not wf.n_orbitals:
            missing.append("wavefunction.coefficients")
        if wf is None or wf.occupations is None:
            missing.append("wavefunction.occupations")
        raise MissingExportData(
            "Wavefunction export requires a Gaussian basis and MO coefficients with occupations. "
            + "Missing: "
            + ", ".join(missing),
            *missing,
            hint="Read a complete FCHK, ORCA JSON, Molden or WFN file, or use sidecars=True with its matching log.",
        )
    assert isinstance(frame, BaseCalcFrame)
    if np.iscomplexobj(wf.coefficients) or not np.isfinite(wf.coefficients).all():
        raise ValueError("Wavefunction export requires finite real MO coefficients")
    if (
        not np.isfinite(wf.occupations).all()
        or (wf.energies is not None and not np.isfinite(wf.energies.magnitude).all())
        or not np.isfinite(wf.basis.contraction_coefficients).all()
        or not np.isfinite(wf.basis.exponents.magnitude).all()
        or np.any(wf.basis.exponents.magnitude <= 0)
    ):
        raise ValueError("Wavefunction data must be finite with positive Gaussian exponents")
    coords = getattr(frame, "standard_coords" if wf.orientation == "standard" else "coords", None)
    if coords is None:
        raise MissingExportData(
            f"Missing {wf.orientation} coordinates for wavefunction export",
            "standard_coords" if wf.orientation == "standard" else "coords",
        )
    xyz = coords.m_as("bohr")
    atoms = frame.atoms
    if (
        xyz.shape != (len(atoms), 3)
        or not np.isfinite(xyz).all()
        or len(wf.nuclear_charges) != len(atoms)
    ):
        raise ValueError("Wavefunction centers must match the frame coordinates")
    if wf.basis.shell_coordinates is not None:
        # A Gaussian log can round the centers relative to its FCHK. Use
        # the checkpoint precision after the same 1e-5 Å geometry check
        # as the sidecar reader. Never move an off-center basis onto an atom.
        atom_ids = [fn.center_index for fn in wf.basis.functions]
        shell_ids = [fn.shell_index for fn in wf.basis.functions]
        centers = wf.basis.shell_coordinates[shell_ids]
        if not np.allclose(
            centers.m_as("angstrom"), coords.m_as("angstrom")[atom_ids], atol=1e-5, rtol=0
        ):
            raise ValueError("Gaussian shell coordinates differ from the frame centers")
        xyz = xyz.copy()
        xyz[atom_ids] = centers.m_as("bohr")

    rows = np.flatnonzero(wf.occupations > 0) if occupied_only else np.arange(wf.n_orbitals)
    if not len(rows):
        raise ValueError("No occupied orbitals to export")
    # Electron counts alone cannot recover the charge of a valence-only
    # wavefunction or the multiplicity of restricted open-shell orbitals.
    title = f"{EXPORT_TITLE} q={frame.charge} mult={frame.multiplicity}"
    if wf.orbital_kind == "natural":
        title += " natural"
    # Numeric energy fields are mandatory for interoperability. Identify
    # absent values in the free title so a round-trip never invents data.
    if wf.energies is None:
        title += " no-mo-energy"
        energies = np.zeros(len(rows))
    else:
        energies = wf.energies.m_as("hartree")[rows]
    spin = [wf.spins[i] if wf.spin_resolved else "alpha_beta" for i in rows]
    spin_known = bool(wf.spins) and all(wf.spins[i] != "unknown" for i in rows)
    if not spin_known:
        title += " no-spin"
    total = frame.energies.total_energy if frame.energies is not None else None
    return _Orbitals(
        basis=wf.basis,
        coefficients=wf.coefficients[rows] if occupied_only else wf.coefficients,
        occupations=wf.occupations[rows],
        energies=energies,
        spins=spin,
        spin_known=spin_known,
        symmetries=[wf.symmetries[i] if wf.symmetries else None for i in rows],
        symbols=frame.atom_symbols,
        atoms=atoms,
        charges=wf.nuclear_charges,
        coordinates=xyz,
        total_energy=float(total.m_as("hartree")) if total is not None else None,
        virial=wf.virial_ratio,
        title=title,
    )


def _molden(data: _Orbitals) -> str:
    shells = molden_shells(data.basis, data.coefficients)
    out = StringIO()
    title = data.title
    if "alpha" in data.spins and "beta" not in data.spins:
        title += " alpha-only"
    out.write(f"[Molden Format]\n[Title]\n{title}\n[Atoms] AU\n")
    cores = []
    for i, symbol in enumerate(data.symbols):
        charge = float(data.charges[i])
        if not charge.is_integer() or not 0 <= charge <= data.atoms[i]:
            raise ValueError("Molden requires integer effective nuclear charges")
        xyz = " ".join(f"{v: .16e}" for v in data.coordinates[i])
        out.write(f"{symbol:<2} {i + 1:5d} {int(charge):3d} {xyz}\n")
        if charge != data.atoms[i]:
            cores.append(f"{i + 1} : {data.atoms[i] - int(charge)}\n")

    out.write("[GTO]\n")
    center = None
    for shell in shells:
        if shell.center != center:
            if center is not None:
                out.write("\n")
            center = shell.center
            out.write(f"{center + 1} 0\n")
        out.write(f" {ANGULAR[shell.degree]} {len(shell.exponents)} {shell.scale:.16g}\n")
        for alpha, weight in zip(shell.exponents, shell.weights, strict=True):
            out.write(f"  {alpha:.16e} {weight: .16e}\n")
    out.write("\n")
    pure = {s.degree for s in shells if s.pure}
    if 2 in pure and not any(s.degree == 3 for s in shells):
        out.write("[5D]\n")
    elif 2 in pure:
        out.write("[5D7F]\n" if 3 in pure else "[5D10F]\n")
    elif 3 in pure:
        out.write("[7F]\n")
    if 4 in pure:
        out.write("[9G]\n")
    if cores:
        out.write("[core]\n")
        out.writelines(cores)
    out.write("[MO]\n")
    matrix = np.hstack([shell.coefficients for shell in shells])
    # Spatial orbitals use Alpha and their full occupation. In a mixed
    # spin expansion a shared orbital contributes equally to both sets.
    resolved = any(spin != "alpha_beta" for spin in data.spins)
    for channel in ("alpha", "beta") if resolved else ("alpha",):
        for i, spin in enumerate(data.spins):
            if spin not in (channel, "alpha_beta"):
                continue
            occ = data.occupations[i] / (2 if resolved and spin == "alpha_beta" else 1)
            symmetry = data.symmetries[i] or "A"
            if any(c in symmetry for c in "\n\r[]="):
                raise ValueError("Invalid Molden orbital symmetry label")
            out.write(f" Sym= {symmetry}\n Ene= {data.energies[i]:.16e}\n")
            out.write(f" Spin= {channel.title()}\n Occup= {occ:.16g}\n")
            for j, coefficient in enumerate(matrix[i], 1):
                out.write(f" {j:5d} {coefficient: .16e}\n")
    return out.getvalue()


def _records(out: StringIO, data: np.ndarray, prefix: str, spec: str, count: int) -> None:
    for start in range(0, len(data), count):
        out.write(prefix)
        out.write("".join(format(v, spec) for v in data[start : start + count]))
        out.write("\n")


def _fixed(value: float, width: int, decimals: int) -> str:
    field = f"{value:{width}.{decimals}f}"
    if len(field) > width or not np.isfinite(value):
        raise ValueError(f"Value {value} does not fit a WFN F{width}.{decimals} field")
    return field


def _wfn(data: _Orbitals) -> str:
    centers, types, alpha, matrix = wfn_primitives(data.basis, data.coefficients)
    nmo, nprim = matrix.shape
    natoms = len(data.atoms)
    if nmo > 99999 or nprim > 9999999 or natoms > 999:
        raise ValueError("Orbital, primitive or nuclear count exceeds the WFN field width")
    if not np.isfinite(matrix).all():
        raise ValueError("Non-finite WFN primitive coefficients")
    title = data.title
    if data.total_energy is None:
        title += " no-total"
    if data.virial is None:
        title += " no-virial"
    out = StringIO()
    out.write(
        f"{title}\nGAUSSIAN        {nmo:7d} MOL ORBITALS{nprim:7d} PRIMITIVES{natoms:9d} NUCLEI\n"
    )
    for i, symbol in enumerate(data.symbols, 1):
        xyz = "".join(_fixed(v, 12, 8) for v in data.coordinates[i - 1])
        charge = _fixed(data.charges[i - 1], 5, 1)
        if float(charge) != data.charges[i - 1]:
            raise ValueError("Nuclear charge loses precision in the WFN charge field")
        out.write(f"  {symbol:<3}{i:3d}    (CENTRE{i:3d}) {xyz}  CHARGE ={charge}\n")
    _records(out, centers, "CENTRE ASSIGNMENTS  ", "3d", 20)
    _records(out, types, "TYPE ASSIGNMENTS    ", "3d", 20)
    _records(out, alpha, "EXPONENTS ", "14.7E", 5)
    for i, row in enumerate(matrix):
        occ = _fixed(data.occupations[i], 13, 7)
        energy = _fixed(data.energies[i], 12, 6)
        out.write(f"MO{i + 1:5d}     MO 0.0        OCC NO ={occ}  ORB. ENERGY ={energy}\n")
        _records(out, row, "", "16.8E", 5)
    total = _fixed(data.total_energy or 0, 20, 12)
    ratio = _fixed(data.virial or 0, 13, 8)
    out.write(f"END DATA\n TOTAL ENERGY =  {total} THE VIRIAL(-V/T)={ratio}\n")
    if data.spin_known:
        spin_codes = {"alpha": 1, "beta": 2, "alpha_beta": 3}
        out.write(" $MOSPIN $END\n")
        _records(out, np.asarray([spin_codes[s] for s in data.spins]), "", "2d", 40)
    return out.getvalue()


def render_wavefunction(frame: object, target: str, occupied_only: bool) -> str:
    writer = {"molden": _molden, "wfn": _wfn}[target]
    return writer(_prepare(frame, occupied_only))
