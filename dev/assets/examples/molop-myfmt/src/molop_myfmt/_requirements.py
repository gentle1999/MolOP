from molop.io.codecs._shared.frame_data import atom_paths
from molop.io.codecs.writer_requirements import ATOMS, COORDS, WriterMode


def position_inputs(source, options, paths):
    return atom_paths(source, paths)


MYFMT_MODES = (WriterMode("positions", (ATOMS, COORDS), dependencies=position_inputs),)
