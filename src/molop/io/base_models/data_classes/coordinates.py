"""Coordinate and internal-coordinate data classes."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from typing import ClassVar, Generic, TypeVar, overload

import numpy as np
from pint._typing import UnitLike
from pint.facets.numpy.quantity import NumpyQuantity
from pint.facets.plain import PlainQuantity
from pydantic import ConfigDict, Field
from typing_extensions import Self

from molop.io.base_models.Bases import BaseDataClassWithUnit
from molop.unit import atom_ureg
from molop.utils.functions import integer_index
from molop.utils.types import Integer


class AtomInInternalCoords(BaseDataClassWithUnit):
    default_units: ClassVar[dict[str, UnitLike]] = {
        "distance": atom_ureg.angstrom,
        "angle": atom_ureg.degree,
        "dihedral": atom_ureg.degree,
    }
    set_default_units: ClassVar[bool] = True

    symbol: str = Field(description="Atom symbol, also support Dummy Atom")
    distance_to_index: Integer = Field(
        default=0, ge=0, description="Index of atom to define the distance"
    )
    distance: PlainQuantity = Field(
        default=0 * atom_ureg.angstrom, description="Distance between two atoms, unit is `angstrom`"
    )
    angle_to_index: Integer = Field(
        default=0, ge=0, description="Index of atom to define the angle"
    )
    angle: PlainQuantity = Field(
        default=0 * atom_ureg.degree, description="Angle between three atoms, unit is `degree`"
    )
    dihedral_to_index: Integer = Field(
        default=0, ge=0, description="Index of atom to define the dihedral angle"
    )
    dihedral: PlainQuantity = Field(
        default=0 * atom_ureg.degree,
        description="Dihedral angle between four atoms, unit is `degree`",
    )
    zmat_format: Integer = Field(
        default=0,
        ge=0,
        le=1,
        description="Z-matrix row format selector: 0=standard dihedral, 1=alternate two-angle row",
    )

    is_dummy: bool = Field(default=False, description="Whether the atom is a dummy atom")
    is_ghost: bool = Field(default=False, description="Whether the atom is a ghost atom")

    def _validate_row(self, index: int) -> None:
        """Check the references actually used by this row, including dummy centers."""
        refs = (self.distance_to_index, self.angle_to_index, self.dihedral_to_index)[:index]
        if len(set(refs)) != len(refs) or any(
            not 0 <= integer_index(ref, message="Z-matrix references must be integers") < index
            for ref in refs
        ):
            raise ValueError(f"Z-matrix atom {index + 1} must reference distinct preceding atoms")
        if index:
            distance = self.distance.m_as("angstrom")
            if not np.isfinite(distance) or distance <= 0:
                raise ValueError(
                    f"Z-matrix distance must be finite and positive on atom {index + 1}"
                )
        if index >= 2 and not 0 <= self.angle.m_as("degree") <= 180:
            raise ValueError(
                f"Z-matrix angle must be between 0 and 180 degrees on atom {index + 1}"
            )
        if index >= 3:
            value = self.dihedral.m_as("degree")
            if not np.isfinite(value) or (self.zmat_format == 1 and not 0 <= value <= 180):
                raise ValueError(f"Invalid Z-matrix dihedral or second angle on atom {index + 1}")


CoordinateAtomT = TypeVar("CoordinateAtomT")


class CoordinateContainer(BaseDataClassWithUnit, Generic[CoordinateAtomT]):
    """Generic ordered container for coordinate-like rows."""

    model_config = ConfigDict(arbitrary_types_allowed=True, extra="forbid")

    items: list[CoordinateAtomT] = Field(
        default_factory=list, description="Ordered coordinate-like items stored in the container"
    )

    @classmethod
    def from_atoms(cls, atoms: Sequence[CoordinateAtomT]) -> Self:
        return cls(items=list(atoms))

    @property
    def atoms(self) -> list[CoordinateAtomT]:
        return self.items

    @atoms.setter
    def atoms(self, value: Sequence[CoordinateAtomT]) -> None:
        self.items = list(value)

    def __iter__(self) -> Iterator[CoordinateAtomT]:  # type: ignore[override]
        return iter(self.items)

    def __len__(self) -> int:
        return len(self.items)

    @overload
    def __getitem__(self, index: int) -> CoordinateAtomT: ...

    @overload
    def __getitem__(self, index: slice) -> list[CoordinateAtomT]: ...

    def __getitem__(self, index: int | slice) -> CoordinateAtomT | list[CoordinateAtomT]:
        return self.items[index]

    def append(self, atom: CoordinateAtomT) -> None:
        self.items.append(atom)

    def extend(self, atoms: Sequence[CoordinateAtomT]) -> None:
        self.items.extend(atoms)

    def clear(self) -> None:
        self.items.clear()

    def iter_real_atoms(self) -> Iterator[CoordinateAtomT]:
        for atom in self.items:
            if getattr(atom, "is_dummy", False) or getattr(atom, "is_ghost", False):
                continue
            yield atom

    def real_atoms(self) -> list[CoordinateAtomT]:
        return list(self.iter_real_atoms())

    def get_symbols(self) -> list[str]:
        symbols: list[str] = []
        for atom in self.iter_real_atoms():
            symbol = getattr(atom, "symbol", "")
            if symbol:
                symbols.append(symbol)
        return symbols


class CoordinateParameter(BaseDataClassWithUnit):
    name: str = Field(description="Parameter name")
    raw_value: str = Field(default="", description="Original parameter expression")
    start: float | None = Field(default=None, description="Start or representative value")
    stop: float | None = Field(default=None, description="End value for scans")
    steps: int | None = Field(default=None, description="Number of scan points")

    @property
    def is_scan(self) -> bool:
        return self.stop is not None or self.steps is not None


class CoordinateParameters(CoordinateContainer[CoordinateParameter]):
    items: list[CoordinateParameter] = Field(
        default_factory=list,
        description="Structured coordinate parameters or scan variables",
    )

    @property
    def parameters(self) -> list[CoordinateParameter]:
        return self.items

    @parameters.setter
    def parameters(self, value: Sequence[CoordinateParameter]) -> None:
        self.items = list(value)

    def as_value_map(self) -> dict[str, float]:
        values: dict[str, float] = {}
        for parameter in self.items:
            if parameter.start is not None:
                values[parameter.name] = parameter.start
        return values


class InternalCoords(CoordinateContainer[AtomInInternalCoords]):
    items: list[AtomInInternalCoords] = Field(
        default_factory=list, description="Atoms in the internal coordinates"
    )

    @classmethod
    def from_cartesian_coords(cls, symbols: Sequence[str], coords: NumpyQuantity) -> Self:
        """Create internal coordinates from atom symbols and Cartesian coordinates."""

        if coords.ndim != 2 or coords.shape[1] != 3:
            raise ValueError("Cartesian coordinates must have shape (atom, 3)")
        if len(symbols) != coords.shape[0]:
            raise ValueError(
                f"Number of symbols ({len(symbols)}) does not match number of coordinates ({coords.shape[0]})"
            )

        # Subtractions, cross products and dot products must not wrap in the
        # original integer dtype or accumulate single-precision angle errors.
        values = np.asarray(coords.magnitude)
        if values.dtype.kind not in "iuf":
            raise ValueError("Internal coordinates require real numeric Cartesian coordinates")
        xyz = coords.astype(np.float64).m_as("angstrom")
        if not np.isfinite(xyz).all():
            raise ValueError("Internal coordinates require finite Cartesian coordinates")
        if len(xyz) > 1 and np.any(np.linalg.norm(np.diff(xyz, axis=0), axis=1) == 0):
            raise ValueError("Cannot define a Z-matrix bond between coincident atoms")
        atoms: list[AtomInInternalCoords] = []

        for i, symbol in enumerate(symbols):
            atom = AtomInInternalCoords(
                symbol=symbol,
                distance_to_index=max(i - 1, 0),
                angle_to_index=max(i - 2, 0),
                dihedral_to_index=max(i - 3, 0),
            )

            if i > 0:
                atom.distance = np.linalg.norm(xyz[i] - xyz[i - 1]) * atom_ureg.angstrom

            if i > 1:
                v1 = xyz[i - 2] - xyz[i - 1]
                v2 = xyz[i] - xyz[i - 1]
                # atan2 retains precision near zero and 180 degrees.
                angle = np.arctan2(np.linalg.norm(np.cross(v1, v2)), np.dot(v1, v2))
                atom.angle = angle * atom_ureg.radian

            if i > 2:
                p0, p1, p2, p3 = xyz[i - 3], xyz[i - 2], xyz[i - 1], xyz[i]

                # The torsion is measured from the first bond pointing out of p1.
                b0 = p0 - p1
                b1 = p2 - p1
                b2 = p3 - p2

                b1u = b1 / np.linalg.norm(b1)

                v = b0 - np.dot(b0, b1u) * b1u
                w = b2 - np.dot(b2, b1u) * b1u

                # A nearly linear reference triple makes the torsion plane
                # sensitive to roundoff. Use an earlier, better-defined plane
                # even if the new atom is itself very close to the axis.
                if np.linalg.norm(v) <= 1e-5 * np.linalg.norm(b0):
                    for index in range(i - 4, -1, -1):
                        offset = xyz[index] - p1
                        candidate = offset - np.dot(offset, b1u) * b1u
                        if np.linalg.norm(candidate) > 1e-5 * np.linalg.norm(offset):
                            v = candidate
                            atom.dihedral_to_index = index
                            break

                x = np.dot(v, w)
                y = np.dot(np.cross(b1u, v), w)
                atom.dihedral = np.arctan2(y, x) * atom_ureg.radian

            atoms.append(atom)

        return cls.from_atoms(atoms)

    def to_cartesian_coords(self) -> NumpyQuantity:
        """Convert internal coordinates to Cartesian coordinates."""
        return self._cartesian_coords({})

    def _cartesian_coords(self, fixed: dict[int, np.ndarray]) -> NumpyQuantity:
        """Resolve a Z-matrix, retaining any explicit Cartesian rows in mixed inputs."""
        n = len(self.atoms)
        if n == 0:
            return np.zeros((0, 3)) * atom_ureg.angstrom

        for i, atom in enumerate(self.atoms):
            if i not in fixed:
                atom._validate_row(i)

        coords = np.zeros((n, 3), dtype=float)
        for index, position in fixed.items():
            coords[index] = position

        real_atoms = [not (atom.is_dummy or atom.is_ghost) for atom in self.atoms]
        if n >= 2 and 1 not in fixed:
            coords[1] = coords[0]
            coords[1, 0] += self.atoms[1].distance.m_as("angstrom")
        if n <= 2:
            return coords[real_atoms] * atom_ureg.angstrom

        if 2 not in fixed:
            atom = self.atoms[2]
            r = atom.distance.to(atom_ureg.angstrom).magnitude
            theta = atom.angle.to(atom_ureg.radian).magnitude

            j = atom.distance_to_index
            k = atom.angle_to_index

            rj = coords[j]
            rk = coords[k]

            e1 = rj - rk
            e1_norm = np.linalg.norm(e1)
            if e1_norm == 0:
                raise ValueError("Coincident Z-matrix reference atoms on atom 3")
            e1 = e1 / e1_norm

            trial = np.array([0.0, 0.0, 1.0])
            if np.linalg.norm(np.cross(e1, trial)) < 1e-8:
                trial = np.array([0.0, 1.0, 0.0])

            e2 = np.cross(trial, e1)
            e2 = e2 / np.linalg.norm(e2)

            coords[2] = rj + r * (-np.cos(theta) * e1 + np.sin(theta) * e2)

        for i in range(3, n):
            if i in fixed:
                continue
            atom = self.atoms[i]
            r = atom.distance.to(atom_ureg.angstrom).magnitude
            theta = atom.angle.to(atom_ureg.radian).magnitude

            c = atom.distance_to_index
            b = atom.angle_to_index
            a = atom.dihedral_to_index

            rc = coords[c]
            rb = coords[b]
            ra = coords[a]

            e1 = rc - rb
            e1_norm = np.linalg.norm(e1)
            if e1_norm == 0:
                raise ValueError(f"Coincident Z-matrix reference atoms on atom {i + 1}")
            e1 = e1 / e1_norm

            ab = rb - ra
            normal = np.cross(ab, e1)
            normal_norm = np.linalg.norm(normal)
            # Only use an arbitrary perpendicular when the plane is truly
            # undefined. A small first bend still fixes the torsion sign.
            if normal_norm <= 8 * np.finfo(float).eps * np.linalg.norm(ab):
                trial = np.array([0.0, 0.0, 1.0])
                if np.linalg.norm(np.cross(e1, trial)) < 1e-8:
                    trial = np.array([0.0, 1.0, 0.0])
                normal = np.cross(e1, trial)
                normal_norm = np.linalg.norm(normal)
            e3 = normal / normal_norm

            e2 = np.cross(e3, e1)
            e2 = e2 / np.linalg.norm(e2)

            if atom.zmat_format == 1:
                uc = rb - rc
                ua = ra - rc
                uc_norm = np.linalg.norm(uc)
                ua_norm = np.linalg.norm(ua)
                uc = np.array([1.0, 0.0, 0.0]) if np.isclose(uc_norm, 0.0) else uc / uc_norm
                ua = np.array([0.0, 1.0, 0.0]) if np.isclose(ua_norm, 0.0) else ua / ua_norm

                q = ua - np.dot(ua, uc) * uc
                q_norm = np.linalg.norm(q)
                q = e2 if np.isclose(q_norm, 0.0) else q / q_norm
                nvec = np.cross(uc, q)
                nvec_norm = np.linalg.norm(nvec)
                nvec = e3 if np.isclose(nvec_norm, 0.0) else nvec / nvec_norm

                cos_theta = np.cos(theta)
                second_angle = atom.dihedral.to(atom_ureg.radian).magnitude
                cos_alpha = np.cos(second_angle)
                cos_ref = float(np.clip(np.dot(uc, ua), -1.0, 1.0))
                sin_ref = float(np.sqrt(max(0.0, 1.0 - cos_ref**2)))

                # A real direction with both prescribed angles exists only if
                # the second cosine lies in the range swept by the first cone.
                # Allow for rounding angles to six decimals during rendering.
                off_axis = cos_alpha - cos_ref * cos_theta
                if abs(off_axis) > abs(np.sin(theta)) * sin_ref + 1e-7:
                    raise ValueError(f"Incompatible Z-matrix angles on atom {i + 1}")
                if np.isclose(sin_ref, 0.0):
                    y = 0.0
                    z_sq = max(0.0, 1.0 - cos_theta**2)
                else:
                    y = off_axis / sin_ref
                    z_sq = max(0.0, 1.0 - cos_theta**2 - y**2)
                z = float(np.sqrt(z_sq))

                direction = cos_theta * uc + y * q + z * nvec
                dir_norm = np.linalg.norm(direction)
                if np.isclose(dir_norm, 0.0):
                    direction = cos_theta * uc + y * q - z * nvec
                    dir_norm = np.linalg.norm(direction)
                direction = uc if np.isclose(dir_norm, 0.0) else direction / dir_norm
                coords[i] = rc + r * direction
            else:
                phi = atom.dihedral.to(atom_ureg.radian).magnitude
                coords[i] = rc + r * (
                    -np.cos(theta) * e1
                    + np.sin(theta) * np.cos(phi) * e2
                    + np.sin(theta) * np.sin(phi) * e3
                )

        return coords[real_atoms] * atom_ureg.angstrom

    def to_XYZ_block(self) -> str:
        symbols = self.get_symbols()
        coords = self.to_cartesian_coords().magnitude
        return f"{len(symbols)}\n\n" + "\n".join(
            f"{symbol} {x:.6f} {y:.6f} {z:.6f}"
            for symbol, (x, y, z) in zip(symbols, coords, strict=True)
        )


__all__ = [
    "AtomInInternalCoords",
    "CoordinateContainer",
    "CoordinateParameter",
    "CoordinateParameters",
    "InternalCoords",
]
