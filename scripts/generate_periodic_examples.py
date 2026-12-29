"""Draw bilingual documentation figures from the reconstructed periodic graphs."""

from __future__ import annotations

from itertools import product
from pathlib import Path

import numpy as np

from molop import AutoFileParser, PeriodicCell, PeriodicStructure


ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "docs" / "assets" / "examples"
CTF = ROOT / "tests" / "test_files" / "periodic_polymers" / "ctf-fum" / "initial.inp"


def polyacetylene() -> PeriodicStructure:
    return PeriodicStructure(
        cell=PeriodicCell(vectors=np.diag([2.425613, 12, 12]), pbc=(True, False, False)),
        atoms=["C", "C", "H", "H"],
        coords=[
            [0.25, 6, 6],
            [1.393546, 6.698500, 6],
            [0.276839, 4.915332, 6],
            [1.366707, 7.783169, 6],
        ],
    )


def biphenyl_network() -> PeriodicStructure:
    """Decorate each edge of a diamond net with a para-linked biphenyl."""
    radius, connector, terminal = 1.40, 1.48, 1.53
    length = 2 * terminal + 4 * radius + connector
    cell = PeriodicCell(vectors=2 * length / np.sqrt(3) * (1 - np.eye(3)))
    vectors = cell.vectors.m_as("angstrom")
    nodes = np.array([[0.375] * 3, [0.625] * 3]) @ vectors
    atoms, coords = ["C", "C"], list(nodes)
    for shift in np.vstack([np.zeros(3), -np.eye(3)]):
        axis = (nodes[1] + shift @ vectors - nodes[0]) / length
        tangent = np.cross(axis, [0, 0, 1])
        tangent /= np.linalg.norm(tangent)
        # Keep each ring in the same cell as its tetrahedral carbon.
        for node, sign in zip(nodes, (1, -1), strict=True):
            center = node + sign * (terminal + radius) * axis
            angle = np.radians(30 + sign * 20)
            side = np.cos(angle) * tangent + np.sin(angle) * np.cross(axis, tangent)
            for k in range(6):
                direction = np.cos(k * np.pi / 3) * axis + np.sin(k * np.pi / 3) * side
                coords.append(center + radius * direction)
                atoms.append("C")
                if k % 3:
                    coords.append(center + (radius + 1.09) * direction)
                    atoms.append("H")
    return PeriodicStructure(atoms=atoms, coords=coords, cell=cell)


# Use one light drawing surface in either docs theme. Bonds, lattice edges and
# atoms also differ by width, dashing, fill and radius when printed in grayscale.
INK, BOND, FAINT = "#193a50", "#45677c", "#b2c2cf"
CELL, CROSS = "#00796f", "#c54c0c"
ZERO = (0, 0, 0)


def xy(point):
    return f"{point[0]:.2f},{point[1]:.2f}"


def line(p, q, color, width=3, extra=""):
    return f'<path d="M{xy(p)} L{xy(q)}" stroke="{color}" stroke-width="{width}" {extra}/>'


def label(p, text, color=INK, size=20):
    return (
        f'<text x="{p[0]:.2f}" y="{p[1]:.2f}" fill="{color}" font-size="{size}"'
        f' dy=".34em">{text}</text>'
    )


def dot(p, radius, fill, stroke="white", width=1.5):
    return (
        f'<circle cx="{p[0]:.2f}" cy="{p[1]:.2f}" r="{radius}" fill="{fill}"'
        f' stroke="{stroke}" stroke-width="{width}"/>'
    )


def svg(title, description, height, items):
    return "\n".join(
        [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="960" height="{height}"'
            f' viewBox="0 0 960 {height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{title}</title>',
            f'<desc id="desc">{description}</desc>',
            '<rect width="100%" height="100%" fill="#f8fbfc" rx="16"/>',
            '<g font-family="system-ui,sans-serif" text-anchor="middle" font-weight="600"'
            ' stroke-linecap="round" stroke-linejoin="round">',
            *items,
            "</g>",
            "</svg>",
            "",
        ]
    )


def cell_frame(o, a, b):
    points = " ".join(map(xy, (o, o + a, o + a + b, o + b)))
    return (
        f'<polygon points="{points}" fill="#e0f4f0" stroke="{CELL}"'
        ' stroke-width="2.5" stroke-dasharray="7 7"/>'
    )


def bonds(positions, edges, shifts, lattice, *, width, offset):
    """Draw each physical bond once. Highlight both ends of each cut."""
    for shift in shifts:
        for bond in edges:
            end = tuple(np.add(shift, bond.image_shift))
            inside = shift == ZERO or end == ZERO
            cut = shift != end and inside
            start_p = positions[bond.i] + shift @ lattice
            end_p = positions[bond.j] + end @ lattice
            color = CROSS if cut else BOND if inside else FAINT
            weight = width * (1.45 if cut else 1 if inside else 0.82)
            if bond.bond_order == 2:
                dx, dy = end_p - start_p
                d = offset * np.array([-dy, dx]) / np.hypot(dx, dy)
                for sign in (1, -1):
                    yield line(start_p + sign * d, end_p + sign * d, color, weight)
            else:
                yield line(start_p, end_p, color, weight)


def chain_svg(s):
    lattice = np.array([[306.0, 0], [0, 0], [0, 0]])
    coords = s.coords.m_as("angstrom")[:, :2]
    points = (coords - [0, 6.34925]) * [306 / 2.425613, -306 / 2.425613] + [327, 252]
    shifts = [(k, 0, 0) for k in (-1, 0, 1)]
    items = [cell_frame(np.array([327, 46]), [306, 0], [0, 412])]
    items.extend(
        bonds(points, s.periodic_bonds, [*shifts, (2, 0, 0)], lattice, width=5, offset=5.5)
    )
    for shift in shifts:
        delta = shift @ lattice
        items.append(label([480 + delta[0], 25], ("−a", "0", "+a")[shift[0] + 1], CELL, 22))
        for i, p in enumerate(points + delta):
            carbon = i < 2
            color = INK if shift == ZERO else "#687f91"
            items.append(dot(p, 22 if carbon else 16, color if carbon else "white", color, 1.5))
            items.append(
                label(
                    p, ("C₀", "C₁", "H", "H")[i], "white" if carbon else color, 20 if carbon else 17
                )
            )
    items.extend(
        [
            label([276, 181], "1.46 Å", CROSS, 21),
            label([276, 153], "−a", CROSS, 21),
            label([479, 292], "1.34 Å", INK, 21),
            label([479, 321], "0", INK, 21),
        ]
    )
    return svg(
        "Polyacetylene · C₂H₂",
        "A double bond in the central repeat and single bonds to the adjacent images along a.",
        476,
        items,
    )


def layer_svg(s):
    transform = np.array([[42.0, 0], [0, -42], [0, 0]])
    lattice = s.cell.vectors.m_as("angstrom") @ transform
    a, b, _ = lattice
    o = [480, 276] - (a + b) / 2
    points = s.coords.m_as("angstrom")[:24] @ transform + o
    edges = [bond for bond in s.periodic_bonds if bond.i < 24]
    shifts = [(i, j, 0) for i, j in product(range(-1, 2), repeat=2)]
    items = [cell_frame(o, a, b)]
    items.extend(bonds(points, edges, shifts, lattice, width=3.7, offset=4.0))
    for shift in shifts:
        ps = points + shift @ lattice
        for idx in (0, 3):
            center = ps[idx : idx + 3].mean(axis=0)
            items.append(dot(center, 32, "none", BOND if shift == ZERO else FAINT, 3.0))
        for p, symbol in zip(ps, s.atom_symbols[:24], strict=True):
            if not (-12 < p[0] < 972 and -12 < p[1] < 564):
                continue
            color = (INK if symbol == "C" else "#235bc2") if shift == ZERO else FAINT
            if symbol == "H":
                items.append(dot(p, 5.5, "white", BOND if shift == ZERO else FAINT, 1.6))
            elif symbol == "N":
                items.extend([dot(p, 13, color), label(p, "N", "white", 15)])
            else:
                items.append(dot(p, 8, color))
    for x, y, text, color in [
        (545, 427, "−b", CROSS),
        (665, 250, "+a", CROSS),
        (474, 313, "0", INK),
        (788, 509, "a", CELL),
        (119, 118, "b", CELL),
    ]:
        items.extend([dot([x, y], 20, "white", color, 1.5), label([x, y], text, color, 20)])
    return svg(
        "CTF-FUM · C₁₂H₆N₆",
        "One of two independent layers in the CP2K cell. The two orange vinylene double bonds reach images at +a and −b. Carbon is dark, nitrogen blue, hydrogen white.",
        552,
        items,
    )


def network_svg(s):
    # Project along a slightly tilted z axis, keeping the central bridge horizontal.
    eye = np.array([-0.06, -0.264, 1])
    eye /= np.linalg.norm(eye)
    up = np.cross(eye, [1, 1, 1])
    up /= np.linalg.norm(up)
    plane = np.stack([np.cross(up, eye), -up], axis=1) * 24.5
    lattice = s.cell.vectors.m_as("angstrom") @ plane
    o = [480, 280] - lattice.sum(axis=0) / 2
    points = s.coords.m_as("angstrom") @ plane + o
    items = []
    for corner in product((0, 1), repeat=3):
        p = corner @ lattice + o
        for k, v in enumerate(lattice):
            if corner[k] == 0:
                items.append(line(p, p + v, CELL, 1.9, 'stroke-dasharray="6 6" opacity=".6"'))

    # A bridge consists of two rings. Keep the six neighbouring half-bridges
    # pale, so the primitive cell can be traced even at projected crossings.
    symbols = s.atom_symbols
    images = [ZERO]
    for k in range(3):
        for sign in (-1, 1):
            images.append(tuple(sign * np.eye(3, dtype=int)[k]))
    for k, shift in reversed(list(enumerate(images))):
        indices = range(len(symbols))
        if k:
            start = 22 + 20 * ((k - 1) // 2) + 10 * (k % 2)
            indices = [i for i in indices if i == k % 2 or start <= i < start + 10]
        ps = points + shift @ lattice
        for bond in s.periodic_bonds:
            i, j = bond.i, bond.j
            if any(bond.image_shift) or i not in indices or j not in indices:
                continue
            width = 1.8 if "H" in (symbols[i], symbols[j]) else 3.5
            items.append(line(ps[i], ps[j], FAINT if k else BOND, width))
        for start in range(2, 82, 10):
            if start not in indices:
                continue
            ring = ps[[i for i in range(start, start + 10) if symbols[i] == "C"]]
            center = ring.mean(axis=0)
            inner = " ".join(xy(p) for p in center + 0.58 * (ring - center))
            items.append(
                f'<polygon points="{inner}" fill="none" stroke="{FAINT if k else BOND}" stroke-width="1.9"/>'
            )
        for i in indices:
            if i < 2:
                items.extend(
                    [dot(ps[i], 15, "#788fa1" if k else CELL), label(ps[i], i, "white", 17)]
                )
            elif symbols[i] == "H":
                items.append(dot(ps[i], 3.8, "white", FAINT if k else BOND, 1.5))
            else:
                items.append(dot(ps[i], 5, FAINT if k else INK, width=1))
        if k:
            text = ("−" if k % 2 else "+") + "abc"[(k - 1) // 2]
            direction = ps[k % 2] - points[1 - k % 2]
            at = ps[k % 2] + 38 * direction / np.linalg.norm(direction)
            items.extend([dot(at, 18, "#f8fbfc", "none"), label(at, text, CROSS, 22)])
    for bond in s.periodic_bonds:
        if any(bond.image_shift):
            delta = bond.image_shift @ lattice
            for p, q in [
                (points[bond.i], points[bond.j] + delta),
                (points[bond.j], points[bond.i] - delta),
            ]:
                items.append(line(p, q, CROSS, 6.5))
                items.extend([dot(p, 6, CROSS), dot(q, 6, CROSS)])
    return svg(
        "3D · C₅₀H₃₂",
        "Two tetrahedral carbons, eight phenylene rings and 32 hydrogens (white dots) per primitive cell. Orange inter-ring bonds extend the network along three independent translations.",
        560,
        items,
    )


def xyz(s):
    vectors = " ".join(f"{x:.12g}" for x in s.cell.vectors.m_as("angstrom").flat)
    pbc = " ".join("T" if x else "F" for x in s.cell.pbc)
    text = s.format_transform(
        "xyz", comment=f'Lattice="{vectors}" Properties=species:S:1:pos:R:3 pbc="{pbc}"'
    )
    return text + "\n"


def generate():
    for name, structure, draw in [
        ("polyacetylene", polyacetylene(), chain_svg),
        ("ctf-fum", AutoFileParser(CTF)[0].periodic_structure, layer_svg),
        ("biphenyl-network", biphenyl_network(), network_svg),
    ]:
        graph = structure.reconstruct_periodic_bonds().require_success()
        yield f"{name}.svg", draw(graph)
        yield f"{name}.xyz", xyz(structure)


if __name__ == "__main__":
    for filename, content in generate():
        (ASSETS / filename).write_text(content, encoding="utf-8")
