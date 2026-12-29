"""Legacy import paths for the Open Babel parser and its registration helper."""

from molop.io.logic.coords.parsers.OpenBabelFileParser import (
    OpenBabelParsePhase as OpenBabelParsePhase,
)
from molop.io.logic.coords.parsers.OpenBabelFileParser import (
    _candidate_formats as _candidate_formats,
)
from molop.io.logic.coords.parsers.OpenBabelFileParser import (
    _OpenBabelFallbackReader as _OpenBabelFallbackReader,
)
from molop.io.logic.coords.parsers.OpenBabelFileParser import (
    register,
    register_openbabel_fallback_reader,
)
from molop.io.logic.coords.parsers.OpenBabelFileParser import (
    set_fallback as set_fallback,
)


__all__ = ["register", "register_openbabel_fallback_reader"]
