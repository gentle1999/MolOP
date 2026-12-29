"""Lex Psithon statements without invoking Psi4 or evaluating Python."""

from __future__ import annotations

import ast
from collections.abc import Iterator
from dataclasses import dataclass
from math import isfinite
from typing import Any

from molop.io.base_models.SearchPattern import MolOPPattern
from molop.io.codec_exceptions import ParseError
from molop.io.logic.psi4.input.driver import identifier
from molop.io.logic.qm.numeric import NUMBER, number


# Look for line endings only at depth zero. A large molecule body needs
# just its opening and closing brace in the file-level index.
_TOKEN = (
    r"(?P<string>\"{3}(?s:.*?)\"{3}|'{3}(?s:.*?)'{3}|"
    r"\"(?:\\.|[^\"\\\n])*+\"|'(?:\\.|[^'\\\n])*+')"
    r"|(?P<comment>\#[^\n]*)|(?P<open>[\[({])|(?P<close>[\])}])"
)
_OUTER = MolOPPattern(content_pattern=_TOKEN + r"|(?P<end>[\n;])")
_INNER = MolOPPattern(content_pattern=_TOKEN)
_PAIRS = {"(": ")", "{": "}", "[": "]"}
_BLOCK = MolOPPattern(
    content_pattern=r"(?is)(?P<kind>molecule|set|pcm|basis)\b[\s=]*(?P<name>[\w,-]*)\s*\{(?P<body>.*)\}\Z"
)
_KEY = MolOPPattern(content_pattern=r"(?s)(?P<key>\w+)(?:\s*=\s*|\s+)(?P<value>.+)\Z")
_SINGLE = MolOPPattern(
    content_pattern=r"(?is)set\s+(?:(?P<module>[-,\w]+)\s+)?(?P<key>\w+)(?:\s*=\s*|\s+)(?P<value>.+)\Z"
)
_NUM = MolOPPattern(content_pattern=NUMBER + r"\Z")


@dataclass(frozen=True, slots=True)
class Statement:
    start: int
    stop: int
    text: str


def statements(text: str) -> Iterator[Statement]:
    start = cursor = 0
    stack: list[str] = []
    while tok := (_INNER if stack else _OUTER).search(text, cursor):
        cursor = tok.end()
        if char := tok["open"]:
            stack.append(_PAIRS[char])
        elif char := tok["close"]:
            if not stack or stack.pop() != char:
                raise ParseError("Unmatched Psithon closing delimiter")
        elif not stack and not tok["string"]:
            if content := text[start : tok.start()].strip():
                yield Statement(start, cursor, content)
            start = cursor
    if stack:
        raise ParseError("Unterminated Psithon block or call")
    if content := text[start:].strip():
        yield Statement(start, len(text), content)


def named_block(text: str) -> tuple[str, str, str] | None:
    match = _BLOCK.match(text)
    if not match:
        return None
    return match["kind"].lower(), match["name"], match["body"].strip()


def literal(node: ast.expr, *, symbols: bool = False) -> Any:
    """Only literal values are allowed. Do not resolve attributes or callables."""
    if isinstance(node, ast.Constant) and isinstance(node.value, (type(None), str, int, float)):
        if isinstance(node.value, float) and not isfinite(node.value):
            raise ParseError("Non-finite Psi4 literal")
        return node.value
    if (
        isinstance(node, ast.UnaryOp)
        and isinstance(node.op, (ast.UAdd, ast.USub))
        and isinstance(node.operand, ast.Constant)
    ):
        value = literal(node.operand)
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            return -value if isinstance(node.op, ast.USub) else value
    if isinstance(node, (ast.Tuple, ast.List)):
        return [literal(x, symbols=symbols) for x in node.elts]
    if isinstance(node, ast.Dict):
        data = {}
        for key, val in zip(node.keys, node.values, strict=True):
            if not isinstance(key, ast.Constant) or not isinstance(key.value, str):
                raise ParseError("Expected literal string keys in Psi4 settings")
            data[key.value] = literal(val, symbols=symbols)
        return data
    if symbols and isinstance(node, ast.Name):
        return identifier(node.id)
    raise ParseError("Dynamic Psi4 expressions are unsupported. Supply literal settings.")


def _value(raw: str) -> Any:
    raw = raw.strip()
    # Incomplete assignments may backtrack to the whitespace-only separator
    # (or reinterpret the module as the key) in the single-line SET grammar.
    if not raw or raw.startswith("=") or raw.endswith("="):
        raise ParseError("Invalid Psi4 SET assignment")
    if raw.lower() in {"true", "false"}:
        return raw.lower() == "true"
    if _NUM.match(raw):
        if raw.lstrip("+-").isdecimal():
            return int(raw)
        value = number(raw)
        if not isfinite(value):
            raise ParseError("Non-finite Psi4 option")
        return value
    # In an OptKing SET block, ("...") may span several rows of atom IDs.
    if raw.startswith('("') and raw.endswith('")') and "\n" in raw:
        return " ".join(raw[2:-2].split())
    if raw.startswith(("[", "(", "'", '"')):
        try:
            return literal(ast.parse(raw, mode="eval").body, symbols=True)
        except (SyntaxError, ValueError) as exc:
            raise ParseError(f"Invalid Psi4 option value {raw!r}") from exc
    if "$" in raw:
        raise ParseError("Variable substitution in Psithon settings is unsupported")
    return raw


def _set(target: dict[str, Any], module: str, key: str, value: str) -> None:
    for item in module.lower().split(","):
        prefix = "" if item in {"", "global", "globals"} else identifier(item) + "__"
        target[prefix + identifier(key.lower())] = _value(value)


def set_options(options: dict[str, Any], text: str, scope: str | None = None) -> None:
    if scope is None:
        if single := _SINGLE.match(text):
            _set(options, single["module"] or "", single["key"], single["value"])
            return
        raise ParseError("Invalid Psi4 SET command")
    for line in statements(text):
        if not (option := _KEY.match(line.text)):
            raise ParseError(f"Invalid Psi4 setting {line.text!r}")
        _set(options, scope, option["key"], option["value"])


def _target(node: ast.expr) -> str:
    if isinstance(node, ast.Name):
        return identifier(node.id)
    raise ParseError("Expected a literal Psi4 variable name")


def call(text: str) -> tuple[tuple[str, ...], str, ast.Call]:
    try:
        (node,) = ast.parse(text).body
    except (SyntaxError, ValueError, RecursionError) as exc:
        raise ParseError("Expected a static Psi4 driver call") from exc
    targets: tuple[str, ...] = ()
    if isinstance(node, ast.Assign) and len(node.targets) == 1:
        name = node.targets[0]
        targets = (
            tuple(_target(arg) for arg in name.elts)
            if isinstance(name, ast.Tuple)
            else (_target(name),)
        )
        expr = node.value
    elif isinstance(node, ast.Expr):
        expr = node.value
    else:
        raise ParseError("Only static Psi4 input statements can be read")
    if not isinstance(expr, ast.Call):
        raise ParseError("Dynamic Psi4 assignment is unsupported")
    func = expr.func
    components = []
    while isinstance(func, ast.Attribute):
        components.append(func.attr)
        func = func.value
    components.append(_target(func))
    method = ".".join(reversed(components)).removeprefix("psi4.").removeprefix("core.")
    if method == "driver.gdma":
        method = "gdma"
    keys = [kw.arg for kw in expr.keywords]
    if "." in method or None in keys or len(set(keys)) != len(keys):
        raise ParseError("Expected a static Psi4 call")
    return targets, method, expr
