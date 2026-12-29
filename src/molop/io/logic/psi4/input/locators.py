"""Locate static Psithon calculations and bind each to the active molecule."""

from __future__ import annotations

import ast
from dataclasses import dataclass, field, replace
from typing import Any

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import FormatMismatchError, ParseError
from molop.io.logic.psi4.input._syntax import (
    Statement,
    call,
    literal,
    named_block,
    set_options,
    statements,
)
from molop.io.logic.psi4.input.driver import (
    ALIASES,
    CLEANUP,
    DRIVERS,
    Psi4Analysis,
    Psi4Driver,
    identifier,
    memory_spec,
)
from molop.io.logic.qm.render_geometry import integer


_MOLECULE = MolOPPattern(
    content_pattern=r"(?i)^[ \t]*(?:molecule\b[\s=]*\w*\s*\{|(?:\w+\s*=\s*)?(?:psi4\.)?geometry\s*\()"
)
_IMPORTS = {"import psi4", "from psi4 import *", "from psi4.core import *"}


def check_input(text: str) -> None:
    if ("{" not in text and "geometry" not in text) or not _MOLECULE.search(text):
        raise FormatMismatchError("Missing Psithon molecule")
    if "Psi4: An Open-Source" in text or "Psi4 started on:" in text or "==> Geometry <==" in text:
        raise FormatMismatchError("Psi4 output contains an input echo")


@dataclass(frozen=True, slots=True)
class Molecule:
    name: str
    body: str
    start: int


@dataclass(slots=True)
class Request:
    molecule: Molecule
    options: dict[str, Any]
    blocks: dict[str, str]
    memory: str | int
    threads: int | None
    drivers: list[Psi4Driver] = field(default_factory=list)
    stop: int = 0


@dataclass(frozen=True, slots=True)
class Psi4InputJob(LocatedSourceSegment):
    request: Request


def _molecule_name(arg: ast.expr) -> str:
    if isinstance(arg, ast.Name):
        return arg.id
    raise ParseError("Expected a named Psi4 molecule")


@dataclass(slots=True)
class _Program:
    active: str = ""
    molecules: dict[str, Molecule] = field(default_factory=dict)
    declarations: list[Molecule] = field(default_factory=list)
    options: dict[str, Any] = field(default_factory=dict)
    blocks: dict[str, str] = field(default_factory=dict)
    memory: str | int = ""
    threads: int | None = None
    requests: list[Request] = field(default_factory=list)

    def _lookup(self, name: str) -> Molecule:
        if name not in self.molecules:
            raise ParseError(f"Undefined or missing Psi4 molecule {name!r}")
        return self.molecules[name]

    def _declare(self, name: str, body: str, start: int) -> None:
        if name:
            identifier(name)
        self.active = name
        self.molecules[name] = Molecule(name, body, start)
        self.declarations.append(self.molecules[name])

    def _snapshot(self, molecule: Molecule, stop: int) -> Request:
        return Request(
            molecule, self.options.copy(), self.blocks.copy(), self.memory, self.threads, stop=stop
        )

    def _driver(self, stmt: Statement, targets: tuple[str, ...], name: str, node: ast.Call) -> None:
        molecule = self.active
        kwargs = {}
        for kw in node.keywords:
            if kw.arg == "molecule":
                molecule = _molecule_name(kw.value)
            elif kw.arg:
                kwargs[kw.arg] = literal(kw.value)
        if len(node.args) > 1:
            raise ParseError("Use keyword arguments after the Psi4 method")
        if node.args and "name" in kwargs:
            raise ParseError("Duplicate Psi4 driver method")
        method = literal(node.args[0]) if node.args else kwargs.pop("name", None)
        if not isinstance(method, str) or not method.strip():
            raise ParseError("Missing literal Psi4 driver method")
        job = self._snapshot(self._lookup(molecule), stmt.stop)
        driver = Psi4Driver(name=name, method=method, targets=targets, keywords=kwargs)
        if self.requests:
            prior = self.requests[-1]
            # A frequency calculation reuses the molecule changed by optimize().
            # Preserve that dependency without creating fictional final coordinates.
            if (
                name == "frequency"
                and prior.drivers[-1].name == "optimize"
                and method.lower() == prior.drivers[-1].method.lower()
                and replace(prior, drivers=[], stop=job.stop) == job
            ):
                prior.drivers.append(driver)
                prior.stop = stmt.stop
                return
        job.drivers.append(driver)
        self.requests.append(job)

    def _analysis(self, stmt: Statement, name: str, node: ast.Call) -> None:
        if not self.requests or not node.args:
            raise ParseError("Missing Psi4 wavefunction for analysis")
        prior = self.requests[-1]
        driver = prior.drivers[-1]
        wfn = _molecule_name(node.args[0])
        if wfn not in driver.targets:
            raise ParseError("Analysis does not reference the preceding driver")
        item = Psi4Analysis.model_validate(
            {
                "name": name,
                "wavefunction": wfn,
                "arguments": [literal(arg) for arg in node.args[1:]],
                "keywords": {kw.arg: literal(kw.value) for kw in node.keywords},
            }
        )
        driver.analyses.append(item)
        prior.stop = stmt.stop

    def _call(self, stmt: Statement) -> None:
        targets, name, node = call(stmt.text)
        name = ALIASES.get(name, name)
        if name in DRIVERS:
            self._driver(stmt, targets, name, node)
            return
        if name in CLEANUP and not (targets or node.args or node.keywords) and self.requests:
            prior = self.requests[-1]
            prior.drivers[-1].analyses.append(Psi4Analysis.model_validate({"name": name}))
            prior.stop = stmt.stop
            return
        if name in {"oeprop", "molden", "fchk", "cubeprop", "gdma"}:
            self._analysis(stmt, name, node)
            return
        if (
            name in {"activate", "set_active_molecule"}
            and len(node.args) == 1
            and not node.keywords
            and not targets
        ):
            self.active = self._lookup(_molecule_name(node.args[0])).name
            return
        args = [literal(x) for x in node.args]
        if node.keywords:
            raise ParseError(f"Unsupported arguments to Psi4 {name}")
        if name == "geometry" and len(targets) <= 1 and len(args) == 1 and isinstance(args[0], str):
            self._declare(targets[0] if targets else "", args[0], stmt.start)
        elif name == "set_memory_bytes" and len(args) == 1:
            self.memory = integer(args[0], "set_memory_bytes", positive=True)
        elif name == "set_memory" and len(args) == 1:
            size = args[0]
            if isinstance(size, int) and not isinstance(size, bool):
                size = f"{size / 1_000_000:.6f} MB"
            self.memory = " ".join(memory_spec(size))
        elif (
            name in {"print", "print_out", "banner"}
            and not targets
            and all(isinstance(s, str) for s in args)
        ):
            # Literal headings, like comments, carry no calculation settings.
            return
        elif name == "set_num_threads" and len(args) == 1:
            self.threads = integer(args[0], "nprocs", positive=True)
        elif name == "clean_options" and not args:
            self.options.clear()
            self.blocks.clear()
        elif name == "set_options" and len(args) == 1 and isinstance(args[0], dict):
            self.options.update({key.lower(): value for key, value in args[0].items()})
        elif (
            name == "set_module_options"
            and len(args) == 2
            and isinstance(args[0], str)
            and isinstance(args[1], dict)
        ):
            self.options.update(
                {f"{args[0]}__{key}".lower(): value for key, value in args[1].items()}
            )
        else:
            raise ParseError(f"Unsupported static Psi4 call {name!r}")

    def consume(self, stmt: Statement) -> None:
        text = stmt.text
        if text in _IMPORTS:
            return
        if block := named_block(text):
            kind, name, body = block
            if kind == "molecule":
                self._declare(name, body, stmt.start)
            elif kind == "set":
                set_options(self.options, body, name)
            else:
                if kind == "basis":
                    # A basis block selects the new orbital basis. A subsequent
                    # SET BASIS can select a different one by name.
                    self.options.pop("basis", None)
                    if name:
                        kind = "basis " + identifier(name)
                    self.blocks.pop(kind, None)
                elif name:
                    raise ParseError(f"Named {kind} blocks are unsupported")
                self.blocks[kind] = "\n".join(
                    line.partition("#")[0].rstrip() for line in body.splitlines()
                )
            return
        command = text.split(maxsplit=1)[0].lower()
        if command == "memory":
            self.memory = " ".join(memory_spec(text[len(command) :]))
        elif command == "set":
            set_options(self.options, text)
        else:
            self._call(stmt)


def locate_jobs(text: str) -> tuple[Psi4InputJob, ...]:
    state = _Program()
    for statement in statements(text):
        state.consume(statement)
    if not state.requests:
        # Geometry-only inputs can repeat a name or omit names altogether.
        # The active-name lookup keeps only the latest declaration.
        molecules = state.declarations
        for i, molecule in enumerate(molecules):
            stop = molecules[i + 1].start if i + 1 < len(molecules) else len(text)
            state.requests.append(state._snapshot(molecule, stop))
    jobs = []
    start = 0
    for i, job in enumerate(state.requests):
        stop = job.stop if i + 1 < len(state.requests) else len(text)
        span = LocatedTextBlock(start, stop)
        jobs.append(Psi4InputJob(span, (span,), job))
        start = stop
    return tuple(jobs)
