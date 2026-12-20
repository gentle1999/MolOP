"""
Author: TMJ
Date: 2025-07-30 16:44:54
LastEditors: TMJ
LastEditTime: 2025-10-30 18:43:56
Description: 请填写简介
"""

from molop.io.base_models.SearchPattern import MolOPPattern


_NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"


class XYZPatterns:
    META = MolOPPattern(
        start_pattern=r"^\d+\s*\n",
        end_pattern=r"^[A-Za-z]+(\s*-?\d+\.\d+){3}",
    )
    ATOMS = MolOPPattern(
        content_pattern=rf"^[ \t]*(?P<symbol>[A-Za-z]{{1,2}}|[0-9]{{1,3}}|\*)[ \t]+(?P<x>{_NUMBER})"
        rf"[ \t]+(?P<y>{_NUMBER})[ \t]+(?P<z>{_NUMBER})(?!\S)",
        content_repeat=0,
    )


xyz_patterns = XYZPatterns()
