# Periodic polymer regression structures

The coordinates come from the deposited calculations below. The accompanying
`bonds.csv` files are chemical reference models built independently of MolOP and
MolGR. The deposits supply geometry. They do not supply experimental bond orders.

Each row describes a bond from zero-based site `i` to site `j` translated by
`image_a * a + image_b * b + image_c * c` in the original file's lattice.
Each undirected edge occurs once, with `i < j`. Aromatic bonds have order 1.5.
Hydrogens in the source are indexed. Temporary cap atoms are excluded.

## VASP crystal structures from NOMAD

Huan Tran, Arun Mannodi-Kanakkithodi, Chiho Kim, Vinit Sharma, Ghanshyam Pilania
and Rampi Ramprasad, [Polymers](https://doi.org/10.17172/NOMAD/2016.01.27-1),
upload `sVk3TkxfTSehkgXu6QF_hg`, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
See the [dataset paper](https://doi.org/10.1038/sdata.2016.12) for the list of polymers.
The `POSCAR` files retain the lattice, coordinates, atom order and velocity blocks.
Trailing whitespace was removed.

| Fixture | Original relaxation input | Repeat unit with connection points |
| --- | --- | --- |
| `pet`, poly(ethylene terephthalate) | [0027](https://nomad-lab.eu/backend/api/v1/entries/w9Zgbm6L71_ggrVPtVPAgFHzslw2/raw/POSCAR) | `*OCCOC(=O)c1ccc(C(=O)*)cc1` |
| `pan`, polyacrylonitrile | [0030](https://nomad-lab.eu/backend/api/v1/entries/b--APdVAnKeW346yUWBm-zQsOMwA/raw/POSCAR) | `*CC(C#N)*` |
| `pbo`, poly(p-phenylene benzobisoxazole) | [0034](https://nomad-lab.eu/backend/api/v1/entries/i97Fh8p1cyBlbRsSP8hWA-sDpbtP/raw/POSCAR) | `*c1nc2cc3nc(-c4ccc(*)cc4)oc3cc2o1` |

ASE supplied periodic contacts and image shifts. The reference generation matched
the element and attached-hydrogen labels on three chain periods to the repeat
templates above with NetworkX. RDKit supplied the orders in the templates.
Joining the two connection points on successive units adds a single bond.
PET and PBO propagate obliquely. Both PAN nitriles cross a cell face.

The conversion examples use the same NOMAD deposit and attribution above.
`pan/OUTCAR` and `pan/vasprun.xml` contain the output of the 0030 relaxation.
Only trailing spaces were removed. `pet/XDATCAR` is a derived trajectory.
It was generated from all twelve steps of the 0027 relaxation with
`AutoFileParser("vasprun.xml").format_transform("xdatcar", frame="all")`.
The atom order and the cell at each step were retained.

## Polythiophene from TU Graz

Lukas Reicht, Lukas Legenstein, Sandro Wieser and Egbert Zojer,
[Analyzing Heat Transport in Crystalline Polymers in Real and Reciprocal Space](https://doi.org/10.3217/0qwnq-sg154),
[Apache License 2.0](pt-chain/LICENSE). The original archive is
[VASP_validation_runs.zip](https://repository.tugraz.at/api/records/0qwnq-sg154/files/VASP_validation_runs.zip/content).

`pt-chain/POSCAR` selects one periodic chain from `VASP_validation_runs/PT/CONTCAR`.
The title and atom counts were updated. Other chains, velocities, restart data and
trailing whitespace were removed. The cell and selected fractional coordinates are
unchanged. The zero-based source indices in file order are
`5, 11, 17, 23, 53, 59, 65, 71, 77, 83, 89, 95, 101, 107, 113, 119, 125, 131, 137, 143, 245, 251, 255, 261, 269, 275, 279, 285`.

Four 2,5-linked thiophene rings give 20 aromatic bonds, four inter-ring single
bonds and eight C–H bonds. Image shifts were chosen by enumerating the nearest
images of those prescribed pairs. The link between sites 16 and 18 is only
1.37384 Å long. It connects separate rings and has order one.

## CP2K CTF-FUM framework from Materials Cloud

Daniele Ongari, Aliaksandr V. Yakutovich, Leopold Talirz and Berend Smit,
[Building a consistent and reproducible database for adsorption evaluation in Covalent-Organic Frameworks](https://doi.org/10.24435/materialscloud:5q-jt),
structure `16370N2`, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

- `ctf-fum/initial.inp` combines the [original input](https://aiida.materialscloud.org/curated-cofs/api/v4/nodes/52abcc1d-071b-4c53-a148-0b6084e89680/repo/contents?filename=%22aiida.inp%22)
  and [XYZ positions](https://aiida.materialscloud.org/curated-cofs/api/v4/nodes/52abcc1d-071b-4c53-a148-0b6084e89680/repo/contents?filename=%22aiida.coords.xyz%22).
  The external XYZ reference was replaced with inline `&COORD`.
- `ctf-fum/aiida-1.restart` retains the [restart](https://aiida.materialscloud.org/curated-cofs/api/v4/nodes/72ae2c8e-5673-441e-a560-c1b186289a47/repo/contents?filename=%22aiida-1.restart%22)
  geometry and initial XYZ metadata. The machine-specific comment header was removed.
  Trailing whitespace was removed from both files.

Each layer contains two aromatic 1,3,5-triazine rings and three vinylene bridges.
In the first layer the double bonds connect sites 12–15, 13–16 and 14–17 with
shifts `(0,-1,0)`, `(1,0,0)` and `(0,0,0)`. The second layer has the same graph
with a site offset of 24. ASE independently verified the contacts in both geometries.

## Source checksums

SHA-256 values refer to the original files before the edits described above.

| Source | SHA-256 |
| --- | --- |
| NOMAD 0027 | `3112c263c3ca5f9d52671a0e58e998001f83a8d6b019ad9d7bb7770695da7fbd` |
| NOMAD 0030 | `eb8055e3b89c6b899352210836793ed82351b04cb49ee9b8b03970f0ce642466` |
| NOMAD 0034 | `512ba9119000b2bbd871fa7e896e045178dd62c940423808557a737c17457c80` |
| [NOMAD 0030 OUTCAR](https://nomad-lab.eu/backend/api/v1/entries/b--APdVAnKeW346yUWBm-zQsOMwA/raw/OUTCAR) | `f2428659529de260b7961936960e3046552f701f6c571d1b5a2d39c4113951e6` |
| [NOMAD 0030 vasprun.xml](https://nomad-lab.eu/backend/api/v1/entries/b--APdVAnKeW346yUWBm-zQsOMwA/raw/vasprun.xml) | `18a57da631801d02ab4947b9e6295568b0a7ab11039ba1b3aca5d33457a7028d` |
| [NOMAD 0027 vasprun.xml](https://nomad-lab.eu/backend/api/v1/entries/w9Zgbm6L71_ggrVPtVPAgFHzslw2/raw/vasprun.xml) | `f637a355ebc3997d1056dae0c2b0abea97b4b5e5d2f1f333ec33f2c9fedaae53` |
| TU Graz PT CONTCAR | `bdf56b9b4b1b08f1ff7b4d1713031a7ed4036c065190716243084bdfeb57a1b4` |
| CTF-FUM input | `7d242413c28712a3836e308284ef228ae5eecc4d6827049ef34f05c8ad585f9c` |
| CTF-FUM coordinates | `feb205a9a8f398bc13fbd3dcb8503f4780bc4f8bb698ad44a4e9ad9868f87793` |
| CTF-FUM restart | `3723834dc6943ba40bb1aa01c838354ccea9fccdecaad81a8c57195137dff09f` |
