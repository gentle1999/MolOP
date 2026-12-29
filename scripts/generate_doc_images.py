"""Generate the checked-in SVGs used by the bilingual documentation."""

from __future__ import annotations

from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdDetermineBonds
from rdkit_dof import MolsToGridDofImage
from scipy.spatial.transform import Rotation

from molop import AutoParser


ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "docs" / "assets" / "examples"
METAL_COMPLEX_LOG = ASSETS / "mn_complex_sp.log"
TS_LOG = ASSETS / "ts_endpoint_additional_sampling.log"
TS_VIEW = (55, -20)


def write_grid(
    path: Path,
    molecules: list[Chem.Mol],
    legends: list[str],
    *,
    view: tuple[int, int],
    numbered_atoms: set[int] | None = None,
    highlight_atoms: list[list[int]] | None = None,
    highlight_bonds: list[list[int]] | None = None,
    mols_per_row: int = 3,
    sub_image_size: tuple[int, int] = (280, 240),
) -> None:
    """Render RDKit molecules as SVG and write the generated result."""

    # Use the same camera for every panel without moving the source conformers.
    rotation = Rotation.from_euler("xy", view, degrees=True)
    drawings = [Chem.Mol(mol) for mol in molecules]
    for drawing in drawings:
        conf = drawing.GetConformer()
        conf.SetPositions(rotation.apply(conf.GetPositions()))
        for idx in numbered_atoms or ():
            drawing.GetAtomWithIdx(idx).SetProp("atomNote", str(idx + 1))

    svg = MolsToGridDofImage(
        drawings,
        render_mode="publication",
        hydrogen_mode="compact",
        padding=0.09,
        molsPerRow=mols_per_row,
        subImgSize=sub_image_size,
        legends=legends,
        highlightAtomLists=highlight_atoms,
        highlightBondLists=highlight_bonds,
        use_svg=True,
        return_image=False,
    )
    if not isinstance(svg, str) or "<svg" not in svg:
        raise RuntimeError(f"RDKit did not return SVG output for {path}")
    path.write_text(svg, encoding="utf-8")


def generate_reconstruction_image() -> None:
    frame = AutoParser(METAL_COMPLEX_LOG, n_jobs=1)[0][-1]
    molecule = frame.rdmol
    if molecule is None:
        raise RuntimeError("The documentation metal complex did not reconstruct a graph")

    raw_xyz = Chem.MolFromXYZBlock(frame.to_XYZ())
    if raw_xyz is None or raw_xyz.GetNumBonds() != 0:
        raise RuntimeError("The raw XYZ baseline is unavailable or already contains bonds")

    distance_connectivity = Chem.Mol(raw_xyz)
    rdDetermineBonds.DetermineConnectivity(distance_connectivity)
    # XYZ has no bonds. Do not infer implicit H or display isolated C as CH4.
    for atom in raw_xyz.GetAtoms():
        atom.SetNoImplicit(True)
        atom.SetProp("atomLabel", atom.GetSymbol())
    raw_xyz.UpdatePropertyCache(strict=False)

    mn_indices = [atom.GetIdx() for atom in molecule.GetAtoms() if atom.GetSymbol() == "Mn"]
    if len(mn_indices) != 1:
        raise RuntimeError("The documentation metal complex must contain exactly one Mn atom")
    mn_index = mn_indices[0]
    mn_bonds = [
        bond
        for bond in molecule.GetBonds()
        if mn_index in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    ]
    if not mn_bonds or any(bond.GetBondType() != Chem.BondType.DATIVE for bond in mn_bonds):
        raise RuntimeError("MolGR did not assign the expected Mn dative bonds")

    write_grid(
        ASSETS / "mn_complex_graph_reconstruction.svg",
        [raw_xyz, distance_connectivity, molecule],
        [
            f"raw XYZ | {raw_xyz.GetNumAtoms()} atoms, 0 bonds",
            f"RDKit connectivity | {distance_connectivity.GetNumBonds()} single bonds",
            f"MolGR | {molecule.GetNumBonds()} bonds, {len(mn_bonds)} Mn-C dative",
        ],
        view=(55, -45),
        highlight_atoms=[[mn_index], [mn_index], [mn_index]],
        sub_image_size=(380, 320),
    )

    # Match the workflow's one-site and all-site edits on the original parent.
    ethyl = frame.replace_substituent("[CH3]", "[*]CC", start_idx=19, end_idx=20)
    triethyl = frame.replace_substituent("[CH3]", "[*]CC", replace_all=True)
    panels = [molecule, ethyl.rdmol, triethyl.rdmol]
    ethyl_group = Chem.MolFromSmarts("[P]-[CH2]-[CH3]")
    sites = [mol.GetSubstructMatches(ethyl_group) for mol in panels]
    if [len(matches) for matches in sites] != [0, 1, 3]:
        raise ValueError("Expected zero, one and three P-bound ethyl groups")
    write_grid(
        ASSETS / "mn_substituents.svg",
        panels,
        ["3 methyl groups", "1 ethyl group", "3 ethyl groups"],
        view=(-22, -14),
        highlight_bonds=[[molecule.GetBondBetweenAtoms(19, 20).GetIdx()]]
        + [
            [
                mol.GetBondBetweenAtoms(a, b).GetIdx()
                for p, c1, c2 in matches
                for a, b in ((p, c1), (c1, c2))
            ]
            for mol, matches in zip(panels[1:], sites[1:], strict=True)
        ],
        sub_image_size=(380, 320),
    )


def generate_transition_state_images() -> None:
    parsed = AutoParser(TS_LOG, n_jobs=1)
    frame = next((candidate for candidate in parsed[0] if candidate.is_TS), None)
    if frame is None:
        raise RuntimeError("The documentation TS fixture has no TS frame")

    vibration_molecules = [candidate.rdmol for candidate in frame.ts_vibration(ratio=1.75, steps=7)]
    vibration_molecules = [molecule for molecule in vibration_molecules if molecule is not None]
    if len(vibration_molecules) < 2:
        raise RuntimeError("The documentation TS fixture produced too few vibration candidates")
    write_grid(
        ASSETS / "ts_imaginary_mode.svg",
        vibration_molecules,
        [f"imaginary-mode candidate {index}" for index in range(1, len(vibration_molecules) + 1)],
        view=(-15, -15),
    )

    reactant, product = frame.possible_pre_post_ts(show_3D=True)
    difference = frame.to_diff_rdmol()
    if difference is None:
        raise RuntimeError("The documentation TS fixture did not produce a difference graph")

    changed_pairs = [
        (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
        for bond in difference.GetBonds()
        if bond.GetBondType() == Chem.BondType.ZERO
    ]
    panels = [reactant, difference, product]
    highlights = [
        [
            bond.GetIdx()
            for i, j in changed_pairs
            if (bond := molecule.GetBondBetweenAtoms(i, j)) is not None
        ]
        for molecule in panels
    ]
    write_grid(
        ASSETS / "ts_endpoints_difference.svg",
        panels,
        ["reactant candidate", "virtual-bond difference graph", "product candidate"],
        view=TS_VIEW,
        numbered_atoms={idx for pair in changed_pairs for idx in pair},
        sub_image_size=(446, 374),
        highlight_bonds=highlights,
    )

    # The extra scan can confirm the original graph. Both pairs must retain
    # the original atom order and the 3D conformers shown in the tutorial.
    additional_pre, additional_post = frame.additional_pre_post_ts(reactant, product)
    endpoints = [reactant, product, additional_pre, additional_post]
    for endpoint in endpoints:
        if [atom.GetAtomicNum() for atom in endpoint.GetAtoms()] != frame.atoms:
            raise RuntimeError("A TS endpoint no longer matches the source atoms")
        if not endpoint.GetNumConformers() or not endpoint.GetConformer().Is3D():
            raise RuntimeError("A TS endpoint is missing its 3D coordinates")
    legends = [
        f"standard pre | {len(Chem.GetMolFrags(reactant))} fragments",
        f"standard post | {len(Chem.GetMolFrags(product))} fragments",
        f"additional-sampling pre | {len(Chem.GetMolFrags(additional_pre))} fragments",
        f"additional-sampling post | {len(Chem.GetMolFrags(additional_post))} fragments",
    ]
    write_grid(
        ASSETS / "ts_endpoints_additional_sampling.svg",
        endpoints,
        legends,
        view=TS_VIEW,
        mols_per_row=2,
        sub_image_size=(380, 320),
    )


def main() -> None:
    ASSETS.mkdir(parents=True, exist_ok=True)
    generate_reconstruction_image()
    generate_transition_state_images()


if __name__ == "__main__":
    main()
