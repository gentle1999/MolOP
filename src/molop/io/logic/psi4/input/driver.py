"""The literal subset of the Psi4 driver interface understood by MolOP."""

from __future__ import annotations

from keyword import iskeyword
from math import isfinite
from typing import Any, Literal

from pydantic import BaseModel, Field

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.codec_types import WriterPlan
from molop.io.logic.qm.numeric import NUMBER


DRIVERS = {
    "energy": "sp",
    "gradient": "gradient",
    "optimize": "opt",
    "frequency": "freq",
    "hessian": "freq",
    "properties": "sp",
}
ALIASES = {"opt": "optimize", "freq": "frequency", "frequencies": "frequency", "prop": "properties"}
CLEANUP = {"clean", "clean_variables", "print_variables"}
_NAME = MolOPPattern(content_pattern=r"[-+*(),.\w]+(?:/[-+*(),.\w\[\]]+)?\Z")
_SCALAR = MolOPPattern(content_pattern=r"[-+:*(),.\w]+\Z")
_NUMERIC = MolOPPattern(content_pattern=NUMBER + r"\Z")
_MEMORY = MolOPPattern(content_pattern=r"(?i)(?P<n>(?:\d+\.?\d*|\.\d+))\s*(?P<unit>[kmgtpe]i?b)\Z")


def memory_spec(text: object) -> tuple[str, str]:
    if (
        not isinstance(text, str)
        or not (m := _MEMORY.match(text.strip()))
        or not 0 < float(m["n"]) < float("inf")
    ):
        raise ValueError("Psi4 memory requires a positive size and unit, such as '2 GB'")
    return m["n"], m["unit"].upper().replace("I", "i")


def identifier(name: str) -> str:
    if not name.isascii() or not name.isidentifier() or iskeyword(name) or name.startswith("__"):
        raise ParseError(f"Invalid Psi4 name {name!r}")
    return name


def option_token(value: Any) -> str | None:
    """Return a SET token only if reading it back will preserve its type."""
    if isinstance(value, (list, tuple, dict)) or value is None:
        return None
    if isinstance(value, bool):
        return str(value).lower()
    if isinstance(value, float):
        if not isfinite(value):
            raise ValueError("Non-finite Psi4 option")
        return str(value).replace("e+", "e")
    if isinstance(value, int):
        return str(value)
    if isinstance(value, str):
        if (
            not _SCALAR.match(value)
            or value.lower() in {"true", "false"}
            or _NUMERIC.match(value)
            or "(" in value
            or ")" in value
        ):
            return None
        return value
    raise ValueError(f"Expected a literal Psi4 option instead of {value!r}")


def render_literal(value: Any) -> str:
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(render_literal(x) for x in value) + "]"
    if isinstance(value, dict):
        if not all(isinstance(key, str) for key in value):
            raise ValueError("Expected literal string keys in Psi4 settings")
        return (
            "{"
            + ", ".join(f"{render_literal(k)}: {render_literal(v)}" for k, v in value.items())
            + "}"
        )
    if value is None:
        return "None"
    if isinstance(value, str):
        if not value.isprintable() or any(c in value for c in "#'\"\\{};"):
            raise ValueError("Invalid Psi4 driver string")
    elif not isinstance(value, (int, float)) or not isfinite(value):
        raise ValueError("Expected a literal Psi4 driver argument")
    return repr(value)


class Psi4Analysis(BaseModel):
    name: Literal[
        "oeprop",
        "molden",
        "fchk",
        "cubeprop",
        "gdma",
        "clean",
        "clean_variables",
        "print_variables",
    ]
    wavefunction: str = ""
    arguments: list[Any] = Field(default_factory=list)
    keywords: dict[str, Any] = Field(default_factory=dict)

    def render(self) -> str:
        return self.prepare().render()

    def prepare(self) -> WriterPlan[str]:
        if self.name in CLEANUP:
            return WriterPlan(lambda: f"psi4.core.{self.name}()")
        if self.name not in {"oeprop", "molden", "fchk", "cubeprop", "gdma"}:
            raise ValueError("Unsupported Psi4 analysis")
        args = [identifier(self.wavefunction), *(render_literal(x) for x in self.arguments)]
        args.extend(f"{identifier(k)}={render_literal(v)}" for k, v in self.keywords.items())
        method = "psi4.driver.gdma" if self.name == "gdma" else self.name
        return WriterPlan(lambda: f"{method}({', '.join(args)})")


class Psi4Driver(BaseModel):
    name: str
    method: str
    targets: tuple[str, ...] = ()
    keywords: dict[str, Any] = Field(default_factory=dict)
    analyses: list[Psi4Analysis] = Field(default_factory=list)

    def render(self) -> str:
        return self.prepare().render()

    def prepare(self) -> WriterPlan[str]:
        if self.name not in DRIVERS or not _NAME.match(self.method):
            raise ValueError("Invalid Psi4 driver name or method")
        prefix = ", ".join(identifier(s) for s in self.targets) + " = " if self.targets else ""
        args = [repr(self.method)]
        args.extend(f"{identifier(k)}={render_literal(v)}" for k, v in self.keywords.items())
        analyses = [item.prepare() for item in self.analyses]

        def render() -> str:
            call = f"{prefix}{self.name}({', '.join(args)})"
            return "\n".join([call, *(item.render() for item in analyses)])

        return WriterPlan(render)
