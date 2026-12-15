"""ORCA requested resources and print settings.

Basis: ORCA-RESOURCE, ORCA-OUTPUT. See
``docs/en/reference/formats/orcainp.md`` for verified
official manuals and tutorials. For field mappings and MolOP conventions, see
``docs/en/reference/data_model.md``.
"""

from __future__ import annotations

from collections.abc import Sequence
from math import isfinite

from pint.facets.plain import PlainQuantity

from molop.io.base_models.DataClasses import QMResourceRequest
from molop.io.logic.orca.common import ORCABlock, ORCAOutputPrintSetting
from molop.io.logic.orca.input._orca_inp_tokens import (
    parse_orca_float,
    parse_orca_int,
    parse_percent_header,
    strip_orca_inline_comment,
)
from molop.io.logic.orca.input.frame_parsers._orca_inp_patterns import orca_inp_patterns
from molop.unit import atom_ureg


def render_resource_blocks(blocks: Sequence[ORCABlock]) -> str:
    resources: list[str] = []
    for block in blocks:
        if block.raw_text:
            resources.append(block.raw_text)
            continue
        header = block.raw_header or f"%{block.name}"
        body = block.body_text()
        resources.append(header if not body else f"{header}\n{body}")
    return "\n".join(resources)


def parse_pal_keyword(keywords: str) -> int | None:
    """Read the last standalone PALn token from comment-free simple input."""
    if matches := orca_inp_patterns.PAL_PROCESS_COUNT.find_matches(keywords):
        return parse_orca_int(matches[-1].group("count"))
    return None


def remove_pal_keywords(line: str) -> str:
    """Remove simple process counts without altering commented keywords."""
    code = strip_orca_inline_comment(line, preserve_width=True)
    for match in reversed(orca_inp_patterns.PAL_PROCESS_COUNT.find_matches(code)):
        line = line[: match.start()] + line[match.end() :].lstrip()
    return line.strip()


def pal_process_count_token(blocks: Sequence[ORCABlock]) -> str | None:
    """Distinguish a missing nprocs directive from an invalid value."""
    for block in blocks:
        if block.name.lower() != "pal":
            continue
        for line in block.lines:
            code = strip_orca_inline_comment(line.text)
            if match := orca_inp_patterns.PAL_NPROCS.search(code):
                return match.group("count")
    return None


def parse_request_num_cpu(blocks: Sequence[ORCABlock], keywords: str = "") -> int | None:
    """Use ORCA's serial default only when the input omits a process count."""
    token = pal_process_count_token(blocks)
    if token is not None:
        parsed = parse_orca_int(token)
        return parsed if parsed is not None and parsed > 0 else None
    count = parse_pal_keyword(keywords)
    if count is None:
        return 1
    return count if count > 0 else None


def parse_request_memory_per_process(blocks: Sequence[ORCABlock]) -> PlainQuantity | None:
    """Read the ORCA %MaxCore budget in MB per process."""
    for block in blocks:
        if block.name.lower() != "maxcore":
            continue
        body = strip_orca_inline_comment(block.body_text()).strip()
        if not body and (header := parse_percent_header(block.raw_header)):
            body = header[1]
        values = body.removeprefix("=").split()
        if values:
            parsed = parse_orca_float(values[0].removesuffix(";"))
            if parsed is not None and isfinite(parsed) and parsed >= 0:
                return parsed * atom_ureg.megabyte
    return None


def build_orca_resource_request(
    *, num_cpu: int | None, memory_per_process: PlainQuantity | None, raw: str
) -> QMResourceRequest:
    """Scale %MaxCore by the requested process count, including the serial default."""
    total = None
    if memory_per_process is not None and num_cpu is not None:
        total = memory_per_process * num_cpu
    return QMResourceRequest(
        num_cpu=num_cpu, memory=total, memory_per_process=memory_per_process, raw=raw
    )


def parse_output_print_settings(blocks: Sequence[ORCABlock]) -> list[ORCAOutputPrintSetting]:
    settings: list[ORCAOutputPrintSetting] = []
    for block in blocks:
        if block.name.lower() != "output":
            continue
        for line in block.lines:
            matched = orca_inp_patterns.OUTPUT_PRINT_SETTING.match(
                strip_orca_inline_comment(line.text).strip()
            )
            if matched is None:
                continue
            settings.append(
                ORCAOutputPrintSetting(
                    target=matched.group("target").strip(),
                    value=matched.group("value").strip(),
                )
            )
    return settings
