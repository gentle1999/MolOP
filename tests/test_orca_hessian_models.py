"""Standalone ORCA Hessians have their own models and retain the calculation interface."""

import pickle
from pathlib import Path

import numpy as np
import pytest

from molop import AutoFileParser, AutoMemoryParser
from molop.io.logic.orca.hessian.frame_models.ORCAHessianFileFrame import (
    ORCAHessianFileFrameDisk,
    ORCAHessianFileFrameMemory,
)
from molop.io.logic.orca.hessian.models.ORCAHessianFile import (
    ORCAHessianFileDisk,
    ORCAHessianFileMemory,
)
from molop.io.logic.orca.log.frame_models.ORCALogFileFrame import (
    ORCALogFileFrameDisk,
    ORCALogFileFrameMemory,
)
from molop.io.logic.orca.log.models.ORCALogFile import ORCALogFileDisk, ORCALogFileMemory


HESSIAN = Path(__file__).parent / "test_files/orca/H2O_hess_orca.hess"


@pytest.mark.parametrize("structure_only", [False, True])
def test_hessian_models_retain_orca_calculation_fields_and_types(structure_only):
    disk = AutoFileParser(HESSIAN, only_extract_structure=structure_only)
    memory = AutoMemoryParser(HESSIAN.read_bytes(), only_extract_structure=structure_only)
    assert type(disk) is ORCAHessianFileDisk and isinstance(disk, ORCALogFileDisk)
    assert type(memory) is ORCAHessianFileMemory and isinstance(memory, ORCALogFileMemory)
    assert type(disk[0]) is ORCAHessianFileFrameDisk
    assert type(memory[0]) is ORCAHessianFileFrameMemory
    assert isinstance(disk[0], ORCALogFileFrameDisk)
    assert isinstance(memory[0], ORCALogFileFrameMemory)
    assert disk.format_transform("xyz") == memory.format_transform("xyz")

    for parsed in (disk, memory):
        restored = pickle.loads(pickle.dumps(parsed))
        assert type(restored) is type(parsed)
        assert type(restored[0]) is type(parsed[0])
        assert restored.source_format == "orcahess"
        assert restored[0].atoms == [8, 1, 1]
        if structure_only:
            assert restored[0].hessian is None
        else:
            np.testing.assert_array_equal(restored[0].hessian.m, parsed[0].hessian.m)
