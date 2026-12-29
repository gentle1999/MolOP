"""Minimal attribute-based sources for testing writers without a reader."""

from types import SimpleNamespace
from typing import get_args
from unittest.mock import patch

import pytest

from molop.io import codec_registry
from molop.io.base_models._format_transform import FormatTransformMixin, FrameFormatTransformMixin
from molop.io.logic.coords._requirements import CMLEngine


CML_ENGINES = get_args(CMLEngine)
CML_WRITERS = tuple(("cml", {"engine": engine}) for engine in CML_ENGINES)
SDF_CML_ENGINES = (("sdf", "rdkit"), ("sdf", "openbabel"), *(("cml", e) for e in CML_ENGINES))
requires_openbabel_cml = pytest.mark.skipif(
    "openbabel" not in CML_ENGINES, reason="CML on Windows supports RDKit only"
)


class Frame(FrameFormatTransformMixin, SimpleNamespace):
    """A mutable source with only the fields a test supplies."""


class File(FormatTransformMixin, SimpleNamespace):
    """A collection of frames without parser metadata."""


def watch_preparations():
    """Count actual preflights while letting the selected writer run."""
    return patch.object(codec_registry, "prepare_writer", wraps=codec_registry.prepare_writer)
