"""
Including functions related to the three-dimensional structure of molecules
"""

import itertools
from collections.abc import Iterable, Sequence
from copy import deepcopy
from typing import Literal, overload

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms
from rdkit.Geometry import Point3D
from scipy.spatial.transform import Rotation as R

from ..utils.functions import integer_index
from ..utils.types import RdMol, RWMol
from .utils import pt
from .validation import validate_distance_threshold


def _copy_mols_for_merge(mols: list[RdMol | RWMol]) -> list[RdMol | RWMol]:
    # CombineMols matches IDs. Missing matches can silently leave atoms at the origin.
    copies: list[RdMol | RWMol] = []
    first_ids: set[int] = set()
    for index, mol in enumerate(mols):
        ids = {conf.GetId() for conf in mol.GetConformers()}
        if not ids:
            raise ValueError(f"Molecule {index} has no conformer")
        if len(ids) != mol.GetNumConformers():
            raise ValueError(f"Molecule {index} has duplicate conformer IDs")
        if index == 0:
            first_ids = ids
        elif ids != first_ids and not (len(ids) == len(first_ids) == 1):
            raise ValueError(f"Molecule {index} has incompatible conformer IDs")
        # A repeated input object still represents distinct molecules to place.
        copy = deepcopy(mol)
        if len(ids) == 1:
            copy.GetConformer().SetId(mols[0].GetConformer().GetId())
        copies.append(copy)
    return copies


def merge_mols_directly(mols: list[RdMol | RWMol]):
    """
    Merge a list of molecules directly.

    Parameters:
        mols (List[RdMol | RWMol]):
            List of RDkit molecules.
            Each molecule must have one conformer or all must have the same conformer IDs.

    Returns:
        Chem.rdchem.Mol: merged RDkit molecules
    """
    if not mols:
        return Chem.Mol()
    mols_copy = _copy_mols_for_merge(mols)
    merged_mols = mols_copy[0]
    for mol in mols_copy[1:]:
        merged_mols = Chem.CombineMols(merged_mols, mol)
    return merged_mols


def merge_mols(
    mols: list[RdMol | RWMol], scale=3.0, overlap_threshold=0.9, random_state=3407
) -> RdMol:
    """
    Merge a list of molecules.

    Parameters:
        mols (List[RdMol | RWMol]):
            List of RDkit molecules.
            Each molecule must have one conformer or all must have the same conformer IDs.
        scale (float):
            intermolecular scale
        overlap_threshold (float):
            Fraction of the sum of covalent radii below which atoms overlap.
        random_state (int):
            random number generator seed

    Returns:
        Chem.rdchem.Mol: merged RDkit molecules
    """
    if not mols:
        return Chem.Mol()
    validate_distance_threshold(scale, "scale")
    if scale == 0:
        raise ValueError("scale must be finite and positive")
    validate_distance_threshold(overlap_threshold, "overlap_threshold")
    mols_copy = _copy_mols_for_merge(mols)
    for index, mol in enumerate(mols_copy):
        if is_overlap(mol, threshold=overlap_threshold):
            raise ValueError(f"Molecule {index} contains overlapping fragments that move together")

    random_state = integer_index(random_state, message="random_state must be an integer")
    rng = np.random.RandomState(random_state)
    seed = rng.randint(0, min(random_state * 100, 65535) or 65535)
    points = fibonacci_sphere(len(mols_copy), seed)
    # Increase the translation step for very small starting distances. Never
    # scale intramolecular coordinates or loop indefinitely on bad inputs.
    step = float(scale)
    for attempt in range(64):
        for mol, point in zip(mols_copy, points, strict=True):
            for conformer in mol.GetConformers():
                translate_mol(mol, xyz_to_point(point) * step, conformer.GetId())
        merged_mols = mols_copy[0]
        for mol in mols_copy[1:]:
            merged_mols = Chem.CombineMols(merged_mols, mol)
        if not is_overlap(merged_mols, threshold=overlap_threshold):
            return merged_mols
        if attempt:
            step *= 2
    raise ValueError("Could not separate the input molecules with finite translations")


def is_overlap(mol: RdMol | RWMol, threshold=0.9) -> bool:
    """
    Determine whether any conformer contains overlapping fragments.

    Parameters:
        mol (RdMol | RWMol):
            molecule to be determined whether overlap or not
        threshold (float):
            Fraction of the sum of covalent radii below which atoms overlap.

    Returns:
        bool: True if overlap, False otherwise
    """
    validate_distance_threshold(threshold, "threshold")
    frags = Chem.GetMolFrags(mol)
    if len(frags) > 1 and not mol.GetNumConformers():
        raise ValueError("Cannot check overlap without a conformer")
    radii = [pt.GetRcovalent(atom.GetAtomicNum()) for atom in mol.GetAtoms()]
    for conf in mol.GetConformers():
        if not np.isfinite(conf.GetPositions()).all():
            raise ValueError("Conformer coordinates must be finite")
        for frag1, frag2 in itertools.combinations(frags, 2):
            for i, j in itertools.product(frag1, frag2):
                distance = Point3D.Distance(conf.GetAtomPosition(i), conf.GetAtomPosition(j))
                if distance < threshold * (radii[i] + radii[j]):
                    return True
    return False


def xyz_to_point(xyz: Sequence | np.ndarray) -> Point3D:
    """
    Convert a sequence of three numbers representing an XYZ coordinate to a Point3D object.

    Parameters:
        xyz (Sequence): A sequence of three numbers representing an XYZ coordinate.

    Returns:
        rdkit.Geometry.Point3D: A Point3D object representing the given XYZ coordinate.
    """
    if np.shape(xyz) != (3,):
        raise AssertionError("xyz must have length 3")
    return Point3D(*map(float, _xyz_vector(xyz)))


def _xyz_vector(value: Point3D | Sequence | np.ndarray) -> np.ndarray:
    vector = np.asarray(value)
    if vector.shape != (3,) or vector.dtype.kind not in "iuf" or not np.isfinite(vector).all():
        raise ValueError("Expected a finite real xyz vector of length 3")
    return vector


def _conformer_id(value: object) -> int:
    index = integer_index(value, message="Conformer ID must be an integer")
    if not -1 <= index <= 2**31 - 1:
        raise ValueError("Conformer ID must be -1 or a non-negative RDKit index")
    return index


def _conformer(mol: RdMol, conformer_id: int) -> Chem.Conformer:
    index = _conformer_id(conformer_id)
    if (
        index >= 0
        and mol.GetNumConformers() > 1
        and sum(c.GetId() == index for c in mol.GetConformers()) > 1
    ):
        raise ValueError(f"Cannot select a duplicate conformer ID: {index}")
    return mol.GetConformer(index)


def _checked_positions(positions: np.ndarray, num_atoms: int) -> np.ndarray:
    array = np.asarray(positions)
    if array.dtype.kind not in "iuf":
        raise ValueError("positions must contain real xyz coordinates")
    array = np.asarray(array, dtype=float)
    if array.shape != (num_atoms, 3) or not np.isfinite(array).all():
        raise ValueError("positions must contain one finite xyz vector per atom")
    return array


def _write_positions(conformer: Chem.Conformer, positions: np.ndarray) -> None:
    for index, position in enumerate(positions):
        conformer.SetAtomPosition(index, Point3D(*map(float, position)))


def set_conformer_position(mol: RdMol, positions: np.ndarray, conformer_id=0):
    """
    Set conformer position of a molecule.

    Parameters:
        mol (RdMol):
            molecule to be set conformer position
        positions (np.ndarray):
            conformer position
        conformer_id (int):
            conformer id
    """
    positions = _checked_positions(positions, mol.GetNumAtoms())
    conformer_id = _conformer_id(conformer_id)
    if not mol.GetNumConformers():
        conformer = Chem.Conformer(mol.GetNumAtoms())
        conformer.SetId(max(0, conformer_id))
        mol.AddConformer(conformer)
    _write_positions(_conformer(mol, conformer_id), positions)


def get_random_vector(scale=5.0, random_state=3407) -> Point3D:
    """
    Generate a random vector with a given scale and random state.

    Parameters:
        scale (float): The scale factor for the vector. Default is 5.0.
        random_state (int): The random seed for reproducibility. Default is 3407.

    Returns:
        rdkit.Geometry.Point3D: A Point3D object representing the scaled random vector.
    """
    validate_distance_threshold(scale, "scale")
    rng = np.random.RandomState(
        integer_index(random_state, message="random_state must be an integer")
    )
    vec = rng.rand(3) - 0.5
    unit_vec = vec / np.linalg.norm(vec)
    return xyz_to_point(unit_vec) * float(scale)


def fibonacci_sphere(samples=1, random_state=3407) -> list[tuple[float, float, float]]:
    """
    Generate points on a Fibonacci sphere surface.

    Parameters:
        samples (int):
            number of sample points to generate
        random_state (int):
            random number generator seed

    Returns:
        List[Tuple[float, float, float]]:
            list of points in format (x, y, z)
    """
    samples = integer_index(samples, message="samples must be an integer")
    if samples < 0:
        raise ValueError("samples must be non-negative")
    if samples == 0:
        return []
    rng = np.random.RandomState(
        integer_index(random_state, message="random_state must be an integer")
    )
    rnd = rng.random() * samples

    points = []
    offset = 2.0 / samples
    increment = np.pi * (3.0 - np.sqrt(5.0))
    for i in range(samples):
        y = ((i * offset) - 1) + (offset / 2)
        r = np.sqrt(1 - pow(y, 2))
        phi = ((i + rnd) % samples) * increment
        x = np.cos(phi) * r
        z = np.sin(phi) * r
        points.append((x, y, z))
    return points


def translate_mol(mol: RdMol, vector: Point3D, conformer_id=0):
    """
    Translates the coordinates of a molecule by a given vector.

    Parameters:
        mol (RdMol):
            The molecule to translate.
        vector (Point3D):
            The vector by which to translate the molecule.
        conformer_id (int):
            The conformer ID to translate. Defaults to 0.
    """
    target = _conformer(mol, conformer_id)
    with np.errstate(over="ignore", invalid="ignore"):
        translated = target.GetPositions() + _xyz_vector(vector)
    _write_positions(target, _checked_positions(translated, target.GetNumAtoms()))


def translate_sub_mol(mol: RdMol, vector: Point3D, idx: Iterable[int], conformer_id=0) -> RdMol:
    """
    Translates a subset of atoms in a molecule by a given vector.

    Parameters:
        mol (RdMol):
            The molecule to translate.
        vector (Point3D):
            The vector by which to translate the atoms.
        idx (Iterable[int]):
            The indices of the atoms to translate.
        conformer_id (int):
            The conformer ID to use for translation. Defaults to 0.

    Returns:
        Chem.rdchem.Mol: A copy of the molecule with the specified atoms translated.
    """
    mol_copy = deepcopy(mol)
    conformer = _conformer(mol_copy, conformer_id)
    indices = [integer_index(i, message="Atom indices must be integers") for i in idx]
    if any(i < 0 or i >= conformer.GetNumAtoms() for i in indices):
        raise IndexError("Atom index is out of range.")
    positions = conformer.GetPositions()
    # Translate a selected atom once, even if several groups include it.
    with np.errstate(over="ignore", invalid="ignore"):
        positions[indices] += _xyz_vector(vector)
    _write_positions(conformer, _checked_positions(positions, conformer.GetNumAtoms()))
    return mol_copy


def _anchor_point(pos: np.ndarray, idx: int | Sequence[int]) -> np.ndarray:
    if pos.ndim != 2 or pos.shape[1] != 3:
        raise ValueError("pos must have shape (atom, 3)")
    pos = _checked_positions(pos, len(pos))
    if isinstance(idx, (int, np.integer)) and not isinstance(idx, bool):
        return pos[int(idx)]
    message = "idx must be int or sequence of int"
    if not isinstance(idx, (Sequence, np.ndarray)) or isinstance(idx, (str, bytes, bytearray)):
        raise TypeError(message)
    if not len(idx):
        raise ValueError("The anchor must contain at least one atom")
    if any(isinstance(i, bool) or not isinstance(i, (int, np.integer)) for i in idx):
        raise AssertionError(message)
    # A tuple indexes multiple array dimensions unless converted to a list.
    return np.mean(pos[list(idx)], axis=0)


@overload
def translate_anchor(pos: np.ndarray, idx: int) -> np.ndarray: ...
@overload
def translate_anchor(pos: np.ndarray, idx: Sequence[int]) -> np.ndarray: ...
def translate_anchor(pos: np.ndarray, idx: int | Sequence[int]) -> np.ndarray:
    return pos - _anchor_point(pos, idx)


def translate_mol_anchor(mol: RdMol, idx: int | Sequence[int], conformer_id=0):
    """
    Translate the entire molecule such that the atomic coordinates of the specified index are the origin

    Parameters:
        mol (RdMol):
            Molecule to be translated
        idx (int | Sequence[int]):
            The index of the anchor atom
        conformer_id (int):
            The conformer of id to be translated
    """
    target = _conformer(mol, conformer_id)
    positions = translate_anchor(target.GetPositions(), idx)
    _write_positions(target, _checked_positions(positions, target.GetNumAtoms()))


@overload
def rotate_anchor_to_axis(
    pos: np.ndarray, idx: int, axis: Literal["x", "y", "z"]
) -> np.ndarray: ...
@overload
def rotate_anchor_to_axis(
    pos: np.ndarray, idx: Sequence[int], axis: Literal["x", "y", "z"]
) -> np.ndarray: ...
def rotate_anchor_to_axis(
    pos: np.ndarray, idx: int | Sequence[int], axis: Literal["x", "y", "z"]
) -> np.ndarray:
    point = _anchor_point(pos, idx)
    if axis == "x":
        r1 = R.from_euler("z", -np.arctan2(point[1], point[0]))
        r2 = R.from_euler("y", np.arctan2(point[2], np.hypot(point[0], point[1])))
    elif axis == "y":
        r1 = R.from_euler("x", -np.arctan2(point[2], point[1]))
        r2 = R.from_euler("z", np.arctan2(point[0], np.hypot(point[1], point[2])))
    elif axis == "z":
        r1 = R.from_euler("x", np.arctan2(point[1], point[2]))
        r2 = R.from_euler("y", -np.arctan2(point[0], np.hypot(point[1], point[2])))
    else:
        raise ValueError("axis must be one of 'x', 'y', or 'z'")
    return (r2 * r1).apply(pos)


def rotate_mol_anchor_to_axis(
    mol: RdMol,
    idx: int | Sequence[int],
    axis: Literal["x", "y", "z"] = "x",
    conformer_id=0,
):
    """
    Suppose the specified atom is A, and by rotating along two axes, point A is rotated to the positive half of the other axis.

    Parameters:
        mol (RdMol):
            Molecule to be rotated
        idx (int | Sequence[int]):
            The index of the anchor atom
        axis (Literal["x", "y", "z"]):
            The axis to rotate along
        conformer_id (int):
            The conformer of id to be rotated
    """
    target = _conformer(mol, conformer_id)
    positions = rotate_anchor_to_axis(target.GetPositions(), idx, axis)
    _write_positions(target, _checked_positions(positions, target.GetNumAtoms()))


@overload
def rotate_anchor_to_plane(
    pos: np.ndarray, idx: int, plane: Literal["xy", "yz", "zx", "yx", "zy", "xz"]
) -> np.ndarray: ...
@overload
def rotate_anchor_to_plane(
    pos: np.ndarray,
    idx: Sequence[int],
    plane: Literal["xy", "yz", "zx", "yx", "zy", "xz"],
) -> np.ndarray: ...
def rotate_anchor_to_plane(
    pos: np.ndarray,
    idx: int | Sequence[int],
    plane: Literal["xy", "yz", "zx", "yx", "zy", "xz"],
):
    point = _anchor_point(pos, idx)
    if plane == "xy":
        r = R.from_euler("x", -np.arctan2(point[2], point[1]))
    elif plane == "yx":
        r = R.from_euler("y", np.arctan2(point[2], point[0]))
    elif plane == "yz":
        r = R.from_euler("y", -np.arctan2(point[0], point[2]))
    elif plane == "zy":
        r = R.from_euler("z", np.arctan2(point[0], point[1]))
    elif plane == "zx":
        r = R.from_euler("z", -np.arctan2(point[1], point[0]))
    elif plane == "xz":
        r = R.from_euler("x", np.arctan2(point[1], point[2]))
    else:
        raise ValueError("plane must be one of 'xy', 'yz', 'zx', 'yx', 'zy', or 'xz'")
    positions = r.apply(pos)
    return positions


def rotate_mol_anchor_to_plane(
    mol: RdMol,
    idx: int | Sequence[int],
    plane: Literal["xy", "yz", "zx", "yx", "zy", "xz"] = "xy",
    conformer_id=0,
):
    """
    Suppose the specified atom is A and rotates along the X-axis, rotating point A to the XY plane.
    And the other two axes are rotated to the positive half of the X-axis and Y-axis, respectively.

    Parameters:
        mol (RdMol):
            Molecule to be rotated
        idx (int | Sequence[int]):
            The index of the anchor atom
        plane (Literal["xy", "yz", "zx", "yx", "zy", "xz"]):
            The plane to rotate along
        conformer_id (int):
            The conformer of id to be rotated
    """
    target = _conformer(mol, conformer_id)
    positions = rotate_anchor_to_plane(target.GetPositions(), idx, plane)
    _write_positions(target, _checked_positions(positions, target.GetNumAtoms()))


def _oriented_positions(conformer: Chem.Conformer, anchors: Sequence[int]) -> np.ndarray:
    positions = _checked_positions(conformer.GetPositions(), conformer.GetNumAtoms())
    positions = translate_anchor(positions, anchors[0])
    if len(anchors) > 1:
        positions = rotate_anchor_to_axis(positions, anchors[1], "x")
    if len(anchors) > 2:
        positions = rotate_anchor_to_plane(positions, anchors[2], "xy")
    return _checked_positions(positions, conformer.GetNumAtoms())


def standard_orient(mol: RdMol, idx_list: Sequence[int], conformer_id=0):
    """
    Depending on the input `idx_list`, `translate_anchor`, `rotate_anchor_to_axis`, and `rotate_anchor_to_plane` are executed in order to obtain the normalized oriented molecule.\n
    If the length of the input `idx_list` is greater than 3, subsequent atomic numbers are not considered.

    Parameters:
        mol (RdMol):
            Molecule to be oriented
        idx_list (Sequence[int]):
            A Sequence of indices of the atoms to be translated, rotated, and rotated again
        conformer_id (int):
            The conformer of id to be oriented
    """

    if len(idx_list):
        target = _conformer(mol, conformer_id)
        _write_positions(target, _oriented_positions(target, idx_list))


def standard_orient_all_conformer(mol: RdMol, idx_list: Sequence[int]):
    """
    All the conformers of the molecule will be oriented.\n
    Depending on the input `idx_list`, `translate_anchor`, `rotate_anchor_to_axis`, and `rotate_anchor_to_plane` are executed in order to obtain the normalized oriented molecule.\n
    If the length of the input `idx_list` is greater than 3, subsequent atomic numbers are not considered.

    Parameters:
        mol (RdMol):
            Molecule to be oriented
        idx_list (Sequence[int]):
            A list of indices of the atoms to be translated, rotated, and rotated again
    """
    conformers = list(mol.GetConformers())
    if not conformers:
        raise ValueError("Molecule must have at least one conformer")
    if not len(idx_list):
        return
    # IDs need not be unique. Validate every transformation before editing
    # the first conformer, and write through the actual conformer objects.
    transformed = [_oriented_positions(conf, idx_list) for conf in conformers]
    for conformer, positions in zip(conformers, transformed, strict=True):
        _write_positions(conformer, positions)


def unique_conformer(mol: RdMol, idx: int) -> RdMol:
    """Copy one conformer by ID, using -1 for the first, and reset its ID to zero."""
    selected = Chem.Conformer(_conformer(mol, idx))
    selected.SetId(0)
    result = deepcopy(mol)
    result.RemoveAllConformers()
    result.AddConformer(selected)
    return result


def get_geometry_info(mol: RdMol | Chem.Conformer, atom_idxs: Sequence[int]) -> float:
    """
    Get the geometry infos among the atoms

    Parameters:
        mol: Molecule or coordinate-only conformer to measure.
        atom_idxs (Sequence[int]):
            A Sequence of index of the atoms, starts from 0

    Returns:
        float:
            - If the length of atom_idxs is 2, the bond length with unit Angstrom between the two atoms will be returned.
            - If the length of atom_idxs is 3, the angle with unit degree between  the three atoms will be returned.
            - If the length of atom_idxs is 4, the dihedral angle with unit degree between the four atoms will be returned.
    """
    conformer = mol if isinstance(mol, Chem.Conformer) else mol.GetConformer()
    atom_idxs = [integer_index(i, message="Atom indices must be integers") for i in atom_idxs]
    if any(i < 0 or i >= conformer.GetNumAtoms() for i in atom_idxs):
        raise IndexError("Geometry atom index is out of range.")
    if len(atom_idxs) == 2:
        return rdMolTransforms.GetBondLength(conformer, *atom_idxs)
    elif len(atom_idxs) == 3:
        return rdMolTransforms.GetAngleRad(conformer, *atom_idxs) / np.pi * 180
    elif len(atom_idxs) == 4:
        return rdMolTransforms.GetDihedralRad(conformer, *atom_idxs) / np.pi * 180
    else:
        raise ValueError("The length of atom_idxs must be 2, 3, or 4")
