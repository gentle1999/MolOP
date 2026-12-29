# Substituent replacement

Select the manganese complex from the [quickstart archive](../../assets/examples/quickstart.zip).
Replace one methyl group on phosphorus with ethyl, then start again from the parent to replace all three.
In the directory containing `jobs/`, run `python substitution.py` or execute these blocks in order.

## Locate the attachment bonds

The SMARTS pattern `[CH3]` matches a methyl carbon. `find_sites` identifies pendant groups
with a single non-ring attachment bond. Each pair gives the retained scaffold atom followed by
the substituent atom to replace. Both indices start at zero.

```python
from pathlib import Path

from rdkit import Chem

from molop import AutoFileParser, AutoParser
from molop.structure.substitution_sites import find_sites, normalize_query

batch = AutoParser("jobs/*", n_jobs=1)
parent = batch["jobs/mn_complex_sp.log"][-1]
query = "[CH3]"
sites = find_sites(parent.rdmol, normalize_query(query))
print(parent.formula)
print([(site.scaffold_atom, site.substituent_atom) for site in sites])
```

??? example "Parent formula and three sites"

    ```text
    C12H15MnO3P+
    [(19, 20), (19, 24), (19, 28)]
    ```

All three methyl groups share phosphorus atom 19, so `bind_idx=19` still leaves three matches.
Use `start_idx` for the phosphorus to retain and `end_idx` for the methyl carbon to replace.
Find the sites again after changing molecules or reordering atoms.

## Replace one site or all sites

Use one `[*]` attachment marker in the replacement SMILES. In `[*]CC` the first carbon attaches to the
scaffold. When both indices are given, the specified bond determines which side to replace and
MolOP skips query matching. `replace_all=True` uses the sites present in the original parent.

```python
single = parent.replace_substituent(query, "[*]CC", start_idx=19, end_idx=20)
triple = parent.replace_substituent(query, "[*]CC", replace_all=True)

for molecule in (parent, single, triple):
    print(molecule.formula, molecule.coords.shape, molecule.atoms.count(1))
```

??? example "Structure comparison, formula, coordinate shape and explicit hydrogen count"

    ```text
    C12H15MnO3P+ (32, 3) 15
    C13H17MnO3P+ (35, 3) 17
    C15H21MnO3P+ (41, 3) 21
    ```

    ![Parent manganese complex and the products after one and three ethyl substitutions](../../assets/examples/mn_substituents.svg)

    Red marks the selected P–C bond in the parent and the new ethyl groups in the two products.
    All three panels use the same viewing direction and retain every explicit hydrogen.
    Each substitution adds one CH₂ to the formula.
    [View full-size SVG](../../assets/examples/mn_substituents.svg)

Each call returns a new `Molecule` and leaves the parent intact. The derivatives are initial 3D
geometries. The original energies, vibrations and populations belong to the parent. Optimize and
evaluate the derivatives separately.

## Export and check the dative bonds

```python
for name, molecule in (("monoethyl", single), ("triethyl", triple)):
    path = f"{name}.sdf"
    molecule.format_transform("sdf", file_path=path, write_to_disk=True)
    restored = AutoFileParser(path)[0]
    bonds = restored.rdmol.GetBonds()
    dative = sum(b.GetBondType() == Chem.BondType.DATIVE for b in bonds)
    print(path, restored.formula, restored.charge, restored.multiplicity, dative)
```

??? example "SDF results with formula, charge, multiplicity and dative bond count"

    ```text
    monoethyl.sdf C13H17MnO3P+ 1 1 8
    triethyl.sdf C15H21MnO3P+ 1 1 8
    ```

Both SDF files retain eight Mn–C dative bonds. Check the attachment site, close contacts and
stereochemistry before preparing the next calculation. If a match includes part of a ring or has
multiple external bonds, review the query. [Notebook 05](../examples/05-substituent-replacement.ipynb)
covers more complex sites, double-bond stereochemistry and experimental two-anchor replacement.

## Prepare optimization inputs for the derivatives

Read the two SDF files as a new batch and prepare ORCA geometry optimizations.
The example uses `PBE0/def2-SVP`. Review the method, basis and electronic state for your system before running the jobs.

```python
derivatives = AutoParser(["monoethyl.sdf", "triethyl.sdf"], n_jobs=1)
directory = Path("substitution-inputs")
directory.mkdir(exist_ok=True)
derivatives.format_transform(
    "orcainp",
    method="PBE0",
    basis_set="def2-SVP",
    task="opt",
    output_dir=directory,
    write_to_disk=True,
    n_jobs=1,
)
for job in derivatives:
    path = directory / Path(job.filename).with_suffix(".inp")
    frame = AutoFileParser(path)[0]
    print(path.as_posix(), len(frame.atoms), frame.charge, frame.multiplicity)
```

??? example "Atom count, charge and multiplicity read back from each input"

    ```text
    substitution-inputs/monoethyl.inp 35 1 1
    substitution-inputs/triethyl.inp 41 1 1
    ```

Keep the SDF files for their molecular graphs. The ORCA inputs contain the geometry and calculation settings.
This step writes and reads the files without running ORCA.

## Next steps

- [Structure recovery](structure-recovery.md)
- [Convert and export](conversion.md)
