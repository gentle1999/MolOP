"""Fortran scalars and matrices printed in indexed column blocks."""

import numpy as np


NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"


def number(token: str) -> float:
    return float(token.replace("D", "E").replace("d", "e"))


def parse_rotational_constant(token: str) -> float:
    """An overflowing principal axis is printed as stars, for example in a linear molecule."""
    value = token.strip()
    return float("inf") if value and set(value) == {"*"} else number(value)


def matrix_rows(lines: list[str], start: int, rows: int, columns: int) -> np.ndarray | None:
    if start + rows > len(lines):
        return None
    block = []
    for index in range(rows):
        row = lines[start + index].split()
        if len(row) != columns + 1 or row[0] != str(index + 1):
            return None
        try:
            block.append([number(token) for token in row[1:]])
        except ValueError:
            return None
    matrix = np.asarray(block)
    return matrix if np.isfinite(matrix).all() else None


def blocked_matrix(lines: list[str], start: int, rows: int, columns: int) -> np.ndarray | None:
    """Require complete consecutive column blocks, each with one-based row labels."""
    blocks = []
    offset = 0
    while offset < columns:
        if start >= len(lines):
            return None
        labels = lines[start].split()
        end = offset + len(labels)
        if not labels or end > columns or labels != [str(i + 1) for i in range(offset, end)]:
            return None
        block = matrix_rows(lines, start + 1, rows, len(labels))
        if block is None:
            return None
        blocks.append(block)
        offset = end
        start += rows + 1
    return np.hstack(blocks)
