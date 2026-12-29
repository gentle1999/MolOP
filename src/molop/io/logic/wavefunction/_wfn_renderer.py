"""Gaussian WFN fixed-width records, primitive coefficients and metadata."""

from __future__ import annotations

from functools import cache
from io import StringIO

import numpy as np

from molop.io.base_models.DataClasses import GaussianBasis
from molop.io.codec_types import WriterPlan
from molop.io.logic.wavefunction._gaussian import Powers
from molop.io.logic.wavefunction._orbitals import OrbitalData, prepare_wavefunction
from molop.io.logic.wavefunction._requirements import WFN
from molop.io.logic.wavefunction._shells import BasisLayout, expand_primitives, plan_basis
from molop.io.logic.wavefunction.parsers._common import powers
from molop.io.logic.wavefunction.parsers._wfn_components import WFN_COMPONENTS
from molop.structure.utils import pt
from molop.utils.arrays import all_finite, iter_array_pairs


_TYPES = {powers(label): code for code, label in enumerate(WFN_COMPONENTS, start=1)}


@cache
def _column_order(degree: int) -> tuple[Powers, ...]:
    return tuple(xyz for xyz in _TYPES if sum(xyz) == degree)


def _records(out: StringIO, data: np.ndarray, prefix: str, spec: str, count: int) -> None:
    for start in range(0, len(data), count):
        out.write(prefix)
        out.write("".join(format(v, spec) for v in data[start : start + count]))
        out.write("\n")


def _check_fixed(value: float, width: int, decimals: int) -> None:
    # A rounded value can carry into the next digit. Account for the sign
    # even for small negative numbers which round to negative zero.
    digits = width - decimals - 1 - int(np.signbit(value))
    if not np.isfinite(value) or abs(round(float(value), decimals)) >= 10**digits:
        raise ValueError(f"Value {value} does not fit a WFN F{width}.{decimals} field")


def _check_range(values: np.ndarray, width: int, decimals: int) -> None:
    # On each side of zero the widest field occurs at an endpoint.
    _check_fixed(values.min(), width, decimals)
    _check_fixed(values.max(), width, decimals)


def _layout(basis: GaussianBasis) -> BasisLayout:
    for fn in basis.functions:
        if not _column_order(fn.angular_momentum):
            raise ValueError(f"WFN cannot represent angular momentum {fn.angular_momentum}")
    return plan_basis(basis, component_order=_column_order, expand=True)


def _validate_wfn(data: OrbitalData) -> None:
    if 0 in data.atoms:
        raise ValueError("WFN requires element symbols for all centers, including dummy atoms")
    if data.count > 99999 or data.basis.expanded_count > 9999999 or len(data.atoms) > 999:
        raise ValueError("Orbital, primitive or nuclear count exceeds the WFN field width")
    _check_range(data.centers.bounds, 12, 8)
    for charge in data.charges:
        _check_fixed(charge, 5, 1)
        if round(float(charge), 1) != charge:
            raise ValueError("Nuclear charge loses precision in the WFN charge field")
    _check_range(data.occupations, 13, 7)
    if data.count == len(data.energies):
        _check_range(data.energies, 12, 6)
    else:
        # A virtual energy outside this fixed width is harmless if omitted.
        for energies, occupations in iter_array_pairs(data.energies, data.occupations):
            selected = occupations != 0
            _check_fixed(energies.min(where=selected, initial=0), 12, 6)
            _check_fixed(energies.max(where=selected, initial=0), 12, 6)
    _check_fixed(data.total_energy or 0, 20, 12)
    _check_fixed(data.virial or 0, 13, 8)


def _wfn(data: OrbitalData) -> str:
    centers, monomials, alpha, matrix = expand_primitives(data.basis, data.coefficients)
    types = np.asarray([_TYPES[x, y, z] for x, y, z in monomials])
    nmo, nprim = matrix.shape
    natoms = len(data.atoms)
    if not all_finite(matrix):
        raise ValueError("Non-finite WFN primitive coefficients")
    title = data.title.render()
    if data.total_energy is None:
        title += " no-total"
    if data.virial is None:
        title += " no-virial"
    out = StringIO()
    out.write(
        f"{title}\nGAUSSIAN        {nmo:7d} MOL ORBITALS{nprim:7d} PRIMITIVES{natoms:9d} NUCLEI\n"
    )
    coordinates = data.centers.coordinates()
    for i, atom in enumerate(data.atoms, 1):
        symbol = pt.GetElementSymbol(atom)
        xyz = "".join(f"{v:12.8f}" for v in coordinates[i - 1])
        charge = f"{data.charges[i - 1]:5.1f}"
        out.write(f"  {symbol:<3}{i:3d}    (CENTRE{i:3d}) {xyz}  CHARGE ={charge}\n")
    _records(out, centers + 1, "CENTRE ASSIGNMENTS  ", "3d", 20)
    _records(out, types, "TYPE ASSIGNMENTS    ", "3d", 20)
    _records(out, alpha, "EXPONENTS ", "14.7E", 5)
    for i, row in enumerate(matrix):
        occ = f"{data.occupations[i]:13.7f}"
        energy = f"{data.energies[i]:12.6f}"
        out.write(f"MO{i + 1:5d}     MO 0.0        OCC NO ={occ}  ORB. ENERGY ={energy}\n")
        _records(out, row, "", "16.8E", 5)
    total = f"{data.total_energy or 0:20.12f}"
    ratio = f"{data.virial or 0:13.8f}"
    out.write(f"END DATA\n TOTAL ENERGY =  {total} THE VIRIAL(-V/T)={ratio}\n")
    if data.spin_known:
        spin_codes = {"alpha": 1, "beta": 2, "alpha_beta": 3}
        out.write(" $MOSPIN $END\n")
        codes = (
            np.asarray([spin_codes[s] for s in data.spins])
            if data.spins
            else np.broadcast_to(3, (nmo,))
        )
        _records(out, codes, "", "2d", 40)
    return out.getvalue()


def prepare_wfn(frame: object, *, occupied_only: bool) -> WriterPlan[str]:
    return prepare_wavefunction(
        frame, WFN, occupied_only, layout=_layout, validate=_validate_wfn, writer=_wfn
    )
