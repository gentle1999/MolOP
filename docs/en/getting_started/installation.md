# Installation

MolOP requires Python 3.10 or newer. Activate your Python environment, then install
the published package with pip.

```bash
pip install molop
```

## Verify

```bash
python -c "import molop; print(molop.__version__)"
molop --version
molop --help
```

Check that `molop --help` lists the `parse` command. Both version commands should
report the same version. If they differ, check which environment provides `python`
and `molop`.

??? example "Verification output"

    ```text
    <version>
    molop, version <version>
    Usage: molop [OPTIONS] COMMAND [ARGS]...
    ...
      parse       Parse files into a FileBatchModelDisk state, then run...
    ```

Help text and available options vary by version. Match the
[documentation version](../developer/release/versioning.md) to your installation.

## Troubleshooting

???+ note "Install from a source checkout"
    Contributors who need an editable checkout should use the [development environment and quality
    gates](../developer/contributing/quality.md). End-user examples assume the `molop` command
    is on `PATH`.

### Native crash when importing RDKit and Open Babel

Importing Open Babel before RDKit can cause a native segmentation fault. When using MolOP, import it
first. If you import the native packages directly, load RDKit before Open Babel:

```python
import molop
from rdkit import Chem
from openbabel import pybel
```

MolOP initializes RDKit before Open Babel to avoid this native-library conflict.

## Development environment

Source checkout, `uv sync`, and test commands belong to the contributor workflow. See
[Development environment and quality gates](../developer/contributing/quality.md).

## Next step

Use the [5-minute start](quickstart.md) to process a batch of calculation outputs.
