"""Minimal attribute-based sources for testing writers without a reader."""

from types import SimpleNamespace
from unittest.mock import patch

from molop.io import codec_registry
from molop.io.base_models._format_transform import FormatTransformMixin, FrameFormatTransformMixin


class Frame(FrameFormatTransformMixin, SimpleNamespace):
    """A mutable source with only the fields a test supplies."""


class File(FormatTransformMixin, SimpleNamespace):
    """A collection of frames without parser metadata."""


def watch_preparations():
    """Count actual preflights while letting the selected writer run."""
    return patch.object(codec_registry, "prepare_writer", wraps=codec_registry.prepare_writer)
