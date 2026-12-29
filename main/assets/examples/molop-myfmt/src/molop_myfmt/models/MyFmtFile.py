from molop.io.base_models.ChemFile import BaseCoordsFile
from molop.io.base_models.Mixins import DiskStorageMixin, FileMixin, MemoryStorageMixin
from molop.io.codec_registry import Registry
from molop.io.codecs._shared.writer_helpers import register_writer

from ..frame_models.MyFmtFileFrame import MyFmtFileFrameDisk, MyFmtFileFrameMemory


class MyFmtFileMixin(FileMixin):
    file_frame_separator = "\n"


class MyFmtFileDisk(DiskStorageMixin, MyFmtFileMixin, BaseCoordsFile[MyFmtFileFrameDisk]): ...


class MyFmtFileMemory(MemoryStorageMixin, MyFmtFileMixin, BaseCoordsFile[MyFmtFileFrameMemory]): ...


def register(registry: Registry) -> None:
    register_writer(registry, "myfmt", file_cls=MyFmtFileDisk, frame_cls=MyFmtFileFrameDisk)
