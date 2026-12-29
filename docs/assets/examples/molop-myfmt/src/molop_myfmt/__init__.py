"""Example plugin for the MolOP developer guide."""

from typing import TYPE_CHECKING


if TYPE_CHECKING:
    from molop.io.codec_registry import Registry


def register(registry: "Registry") -> None:
    from .models import MyFmtFile
    from .parsers import MyFmtFileParser

    MyFmtFileParser.register(registry)
    MyFmtFile.register(registry)
