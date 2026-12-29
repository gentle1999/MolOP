"""Package the shared workflow examples and the format reference inputs."""

import re
from collections.abc import Mapping
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "docs/assets/examples"
SAMPLES = ROOT / "tests/test_files"


def page_script(topic: str, language: str = "python") -> bytes:
    """Use the same ordered examples in the download and on the page."""
    page = ROOT / "docs/en" / f"{topic}.md"
    blocks = re.findall(
        rf"^```{language}\n(.*?)^```$", page.read_text(encoding="utf-8"), re.MULTILINE | re.DOTALL
    )
    if not blocks:
        raise ValueError(f"No {language} examples in {page}")
    return "\n".join(blocks).encode("utf-8")


def quickstart_files() -> dict[str, Path | bytes]:
    return {
        "quickstart.py": page_script("getting_started/quickstart"),
        "python_api.py": page_script("getting_started/python-api"),
        "concepts.py": page_script("getting_started/concepts"),
        "substitution.py": page_script("guides/substituent-replacement"),
        "cli.sh": b"set -e\n\n" + page_script("getting_started/cli", "bash"),
        "SOURCE.txt": EXAMPLES / "SOURCE.txt",
        "LICENSE.cclib": EXAMPLES / "LICENSE.cclib",
        "jobs/OUTCAR": SAMPLES / "vasp_output/OUTCAR",
        "jobs/cp2k_water.out": SAMPLES / "cp2kout/water.out",
        "jobs/cu_ts.log": EXAMPLES / "ts_endpoint_additional_sampling.log",
        "jobs/mn_complex_sp.log": EXAMPLES / "mn_complex_sp.log",
        "jobs/psi4_water.out": EXAMPLES / "psi4/water_optfreq.out",
        "jobs/pyscf_water.out": EXAMPLES / "pyscf/water_opt_freq.out",
        "jobs/water_mp2.out": EXAMPLES / "water_mp2.out",
        "jobs/xtb_opt.out": SAMPLES / "xtbout/dsgdb9nsd_130336-5_opt.out",
        # Auxiliary examples must not alter the eight-file jobs/* batch.
        "extras/polyacetylene.xyz": EXAMPLES / "polyacetylene.xyz",
        "extras/ion.fchk": SAMPLES / "wavefunction/ion.fchk",
        "extras/geo.out": SAMPLES / "cp2kout/geo.out",
        "extras/geo-pos-1.xyz": SAMPLES / "cp2kout/geo-pos-1.xyz",
    }


def reference_files() -> dict[str, Path]:
    # Only publish the files named here. Keep separate calculations in separate
    # directories so automatic companion discovery cannot pick up unrelated data.
    paths = {
        "cp2k/water.out": SAMPLES / "cp2kout/water.out",
        "gaussian/molecule.fchk": SAMPLES / "g16fchk/molecule.fchk",
        "orca/ion.json": SAMPLES / "wavefunction/ion.json",
        "orca/water.hess": SAMPLES / "orca/H2O_hess_orca.hess",
        "vasp/POSCAR": SAMPLES / "vasp_structure/POSCAR",
        "vasp/OUTCAR": SAMPLES / "vasp_output/OUTCAR",
        "vasp/vasprun.xml": SAMPLES / "vasp_output/vasprun.xml",
        "xtb/xtb.out": SAMPLES / "xtbout/water_raman_ptb_6_7_1.out",
        "xtb/radical.engrad": SAMPLES / "xtbaux/open/water.engrad",
        "xtb/calc/xtb.out": SAMPLES / "xtbaux/optimized/stdout.out",
        "wavefunction/water.molden": EXAMPLES / "pyscf/water.molden",
    }
    for folder, source, names in (
        (
            "",
            EXAMPLES,
            "SOURCE.txt LICENSE.cclib water_mp2.out water_opt_freq.log polyacetylene.xyz",
        ),
        (
            "psi4",
            EXAMPLES / "psi4",
            "water.dat water_cp_dft.out water_cp_dft.fchk water_optfreq.out",
        ),
        ("pyscf", EXAMPLES / "pyscf", "water.out water.molden water.wfn water_opt_freq.out"),
        ("qchem", EXAMPLES / "qchem", "water.in"),
        (
            "qchem",
            SAMPLES / "qchem",
            "water_mp2.out ts_30_irc.out pes_scan_single_variable.qout qchem_tddft_rpa.out "
            "water_hf_solvent_pcm_cpcm.out water_hf_solvent_pcm_cpcm.fchk "
            "README.md LICENSE.cclib LICENSE.pymatgen",
        ),
        ("wavefunction", SAMPLES / "wavefunction", "ion.fchk ion.wfn"),
        ("gxtb", SAMPLES / "xtbaux/standalone", "stdout.out water.xyz energy g98.out vibspec"),
        (
            "xtb/calc",
            SAMPLES / "xtbaux/optimized",
            "charges g98.out hessian molden.input vibspectrum wbo xtbopt.log xtbopt.xyz",
        ),
    ):
        for name in names.split():
            paths[(Path(folder) / name).as_posix()] = source / name

    return paths


def write_archive(filename: str, files: Mapping[str, Path | bytes]) -> None:
    with ZipFile(EXAMPLES / filename, "w") as archive:
        for name, source in sorted(files.items()):
            # A fixed date and platform make rebuilds independent of checkout metadata.
            info = ZipInfo(name)
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            data = source.read_bytes() if isinstance(source, Path) else source
            archive.writestr(info, data.replace(b"\r\n", b"\n"), compress_type=ZIP_DEFLATED)


def main() -> None:
    write_archive("quickstart.zip", quickstart_files())
    write_archive("format-examples.zip", reference_files())


if __name__ == "__main__":
    main()
