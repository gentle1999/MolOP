from molop.io.base_models.ChemFileFrame import BaseCalcFrame
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.logic.gaussian._connectivity import GaussianConnectivityFields
from molop.io.logic.qm.common import CommonQMFields


class Psi4FileFrameMemory(
    MemoryStorageMixin,
    GaussianConnectivityFields,
    CommonQMFields,
    BaseCalcFrame["Psi4FileFrameMemory"],
): ...


class Psi4FileFrameDisk(
    DiskStorageMixin, GaussianConnectivityFields, CommonQMFields, BaseCalcFrame["Psi4FileFrameDisk"]
): ...


Psi4FileFrameMemory.model_rebuild()
Psi4FileFrameDisk.model_rebuild()
