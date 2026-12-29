"""Exact source locators for concatenated xTB command-line runs."""

from bisect import bisect_left

from molop.io.base_models.source import LocatedSourceSegment, LocatedTextBlock
from molop.io.codec_exceptions import ParseError
from molop.io.logic.xtb.output.parsers._xtb_output_extractors import (
    ensure_supported_xtb_version,
    iter_xtb_version_matches,
)
from molop.io.logic.xtb.output.parsers._xtb_output_patterns import xtb_output_patterns


def locate_xtb_runs(file_content: str) -> tuple[LocatedSourceSegment, ...]:
    if not file_content:
        return ()

    version_matches = tuple(iter_xtb_version_matches(file_content))
    if not version_matches:
        return ()
    # The initial format probe sees only a bounded prefix. Each subsequent
    # run must also satisfy the version contract before frame selection.
    for match in version_matches:
        ensure_supported_xtb_version(int(match.group("version").split(".", 1)[0]))

    # Count independent program banners as well. A damaged version line in a
    # second run must not let its results replace those of the first.
    versions = [marker.start() for marker in version_matches]
    headers = [
        (m.start(), True)
        for m in xtb_output_patterns.VERSION_DECLARATION.find_matches(file_content)
    ]
    headers.extend(
        (m.start(), False) for m in xtb_output_patterns.RUN_TITLE.find_matches(file_content)
    )
    previous_title = -1
    for position, declaration in sorted(headers):
        index = bisect_left(versions, position)
        if declaration:
            if index == len(versions) or versions[index] != position:
                raise ParseError("Invalid xTB version declaration")
            continue
        if index == len(versions) or index == previous_title:
            raise ParseError("Missing or invalid xTB version after a run banner")
        previous_title = index

    starts = [0]
    starts.extend(file_content.rfind("\n", 0, position) + 1 for position in versions[1:])
    starts = list(dict.fromkeys(starts))
    return tuple(
        LocatedSourceSegment(
            segment=(
                block := LocatedTextBlock(
                    start,
                    starts[index + 1] if index + 1 < len(starts) else len(file_content),
                )
            ),
            frames=(block,),
        )
        for index, start in enumerate(starts)
    )


__all__ = ["locate_xtb_runs"]
