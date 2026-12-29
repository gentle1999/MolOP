"""Compatibility imports for the historical CML codec."""

from molop.io.logic.coords._diagnostics import cml_export_warning
from molop.io.logic.coords.models.CMLFile import CMLFrameWriter, CMLWriter, register


__all__ = ["CMLFrameWriter", "CMLWriter", "cml_export_warning", "register"]
