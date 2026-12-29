"""Standalone Hessian frames share the data and units of ORCA calculation frames."""

from molop.io.logic.orca.log.frame_models.ORCALogFileFrame import (
    ORCALogFileFrameDisk,
    ORCALogFileFrameMemory,
)


class ORCAHessianFileFrameMemory(ORCALogFileFrameMemory):
    """A frame from an in-memory ORCA Hessian document."""


class ORCAHessianFileFrameDisk(ORCALogFileFrameDisk):
    """A frame from an ORCA Hessian file on disk."""
