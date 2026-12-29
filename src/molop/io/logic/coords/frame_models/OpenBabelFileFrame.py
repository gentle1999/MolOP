"""A coordinate projection of a molecule returned by an Open Babel input plugin."""

from molop.io.logic.coords.frame_models.XYZFileFrame import XYZFileFrameDisk, XYZFileFrameMemory


class OpenBabelFileFrameDisk(XYZFileFrameDisk):
    """Keep the XYZ coordinate interface of previously returned disk records."""


class OpenBabelFileFrameMemory(XYZFileFrameMemory):
    """Coordinate record decoded from a loaded plugin document."""
