"""Interpret the Q-Chem coordinate unit flag for both import and export."""

from collections.abc import Mapping

from molop.io.codec_exceptions import ParseError


def input_bohr(settings: Mapping[str, str]) -> bool:
    flag = settings.get("input_bohr", "false").lower()
    if flag in {"true", ".true.", "yes", "1", "t"}:
        return True
    if flag in {"false", ".false.", "no", "0", "f"}:
        return False
    raise ParseError(f"Invalid Q-Chem INPUT_BOHR value {flag!r}")
