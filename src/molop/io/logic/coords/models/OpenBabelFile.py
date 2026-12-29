"""Single-record containers for the Open Babel input plugins."""

from molop.io.logic.coords.models.XYZFile import XYZFileDisk, XYZFileMemory


class OpenBabelFileDisk(XYZFileDisk):
    """Retain the historical XYZ interface and the detected plugin identifier."""


class OpenBabelFileMemory(XYZFileMemory):
    """The selected record from a decoded plugin document."""
