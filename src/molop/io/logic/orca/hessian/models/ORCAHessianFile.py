"""Standalone Hessian documents retain the ORCA calculation file interface."""

from molop.io.logic.orca.log.models.ORCALogFile import ORCALogFileDisk, ORCALogFileMemory


class ORCAHessianFileMemory(ORCALogFileMemory):
    """An ORCA Hessian document parsed from text or bytes."""


class ORCAHessianFileDisk(ORCALogFileDisk):
    """An ORCA Hessian document parsed from disk."""
