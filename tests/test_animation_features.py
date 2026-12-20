from __future__ import annotations

from io import BytesIO
from pathlib import Path
from types import SimpleNamespace
from typing import Any, cast

import numpy as np
import pytest
from PIL import Image
from rdkit import Chem

from molop import AutoParser
from molop.config import molopconfig
from molop.io.base_models.ChemFile import BaseCalcFile, BaseCoordsFile
from molop.io.base_models.ChemFileFrame import BaseCalcFrame, BaseCoordsFrame
from molop.io.base_models.DataClasses import Energies, Status, Vibrations
from molop.unit import atom_ureg


TS_LOG = (
    Path(__file__).parent
    / "test_files"
    / "g16log"
    / "000000000000_000016928457_00_conf_01_ts.107c60f3cfcb.log"
)


@pytest.fixture(scope="module")
def ts_file() -> BaseCalcFile[BaseCalcFrame]:
    return cast(BaseCalcFile[BaseCalcFrame], AutoParser(TS_LOG, n_jobs=1)[0])


@pytest.fixture(scope="module")
def ts_frame(ts_file: BaseCalcFile[BaseCalcFrame]) -> BaseCalcFrame:
    frame = next((candidate for candidate in ts_file if candidate.is_TS), None)
    assert frame is not None
    return frame


def _water_frame(z_shift: float) -> BaseCoordsFrame:
    return BaseCoordsFrame(
        atoms=[8, 1, 1],
        coords=np.array(
            [
                [0.0, 0.0, z_shift],
                [0.0, 0.76, z_shift + 0.59],
                [0.0, -0.76, z_shift + 0.59],
            ]
        )
        * atom_ureg.angstrom,
        bonds=[(0, 1, 1, 0), (0, 2, 1, 0)],
        formal_charges=[0, 0, 0],
        formal_num_radicals=[0, 0, 0],
    )


def test_chem_file_draw_animation_renders_all_frames(tmp_path: Path) -> None:
    trajectory = BaseCoordsFile()
    trajectory.append(_water_frame(0.0))
    trajectory.append(BaseCoordsFrame())
    trajectory.append(_water_frame(0.2))

    gif_path = tmp_path / "trajectory.gif"
    gif_data = trajectory.draw_animation(
        file_path=gif_path,
        size=(180, 140),
        duration=80,
        return_image=False,
    )
    assert isinstance(gif_data, bytes)
    assert gif_data.startswith(b"GIF8")
    assert gif_path.read_bytes() == gif_data
    with Image.open(BytesIO(gif_data)) as image:
        assert image.n_frames == 2

    svg_text = trajectory.draw_animation(
        image_format="svg",
        size=(180, 140),
        return_image=False,
    )
    assert isinstance(svg_text, str)
    assert "<animate" in svg_text


def test_chem_file_animation_default_legends_follow_renderable_frames(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import rdkit_dof

    trajectory = BaseCoordsFile()
    trajectory.append(_water_frame(0.0))
    trajectory.append(BaseCoordsFrame())
    trajectory.append(_water_frame(0.2))
    captured: dict[str, object] = {}

    def fake_drawer(mols: object, **kwargs: object) -> bytes:
        captured["mols"] = mols
        captured["legends"] = kwargs["legends"]
        return b"GIF89a"

    monkeypatch.setattr(rdkit_dof, "MolsToDofGif", fake_drawer)

    assert trajectory.draw_animation(return_image=False) == b"GIF89a"
    rendered_mols = captured["mols"]
    assert isinstance(rendered_mols, list)
    assert len(rendered_mols) == 2
    assert captured["legends"] == ["Frame 0", "Frame 2"]


def test_chem_file_animation_filters_all_frame_aligned_options(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import rdkit_dof

    trajectory = BaseCoordsFile()
    trajectory.append(_water_frame(0.0))
    trajectory.append(BaseCoordsFrame())
    trajectory.append(_water_frame(0.2))
    captured: dict[str, object] = {}

    def fake_drawer(mols: object, **kwargs: object) -> bytes:
        captured["mols"] = mols
        captured.update(kwargs)
        return b"GIF89a"

    monkeypatch.setattr(rdkit_dof, "MolsToDofGif", fake_drawer)

    result = trajectory.draw_animation(
        duration=[60, 70, 80],
        legends=["first", "skipped", "last"],
        highlightAtomLists=[[0], [1], [2]],
        highlightBondLists=[[0], [1], []],
        return_image=False,
    )

    assert result == b"GIF89a"
    assert captured["duration"] == [60, 80]
    assert captured["legends"] == ["first", "last"]
    assert captured["highlightAtomLists"] == [[0], [2]]
    assert captured["highlightBondLists"] == [[0], []]


def test_ts_vibration_uses_the_unique_imaginary_mode(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    frame = BaseCalcFrame(
        atoms=[8, 1, 1],
        coords=np.array([[0.0, 0.0, 0.0], [0.0, 0.76, 0.59], [0.0, -0.76, 0.59]])
        * atom_ureg.angstrom,
        energies=Energies(electronic_energy=-1.0 * atom_ureg.hartree),
        status=Status(normal_terminated=True),
        vibrations=Vibrations(
            frequencies=np.array([100.0, -50.0, 200.0]) * atom_ureg.cm**-1,
            vibration_modes=[
                np.zeros((3, 3)) * atom_ureg.angstrom,
                np.ones((3, 3)) * atom_ureg.angstrom,
                np.zeros((3, 3)) * atom_ureg.angstrom,
            ],
        ),
    )
    captured: dict[str, int] = {}

    def fake_vibrate(
        self: BaseCalcFrame,
        vibration_id: int | None = None,
        **_kwargs: object,
    ) -> list[object]:
        captured["vibration_id"] = vibration_id if vibration_id is not None else -1
        return []

    monkeypatch.setattr(BaseCalcFrame, "vibrate", fake_vibrate)

    assert frame.is_TS is True
    assert frame.ts_vibration() == []
    assert captured["vibration_id"] == 1


def _marked_topology(smiles: str, marker: float) -> Chem.Mol:
    molecule = Chem.MolFromSmiles(smiles)
    assert molecule is not None
    conformer = Chem.Conformer(molecule.GetNumAtoms())
    for atom_index in range(molecule.GetNumAtoms()):
        conformer.SetAtomPosition(atom_index, (marker, float(atom_index), 0.0))
    molecule.AddConformer(conformer)
    return molecule


def test_possible_pre_post_ts_votes_on_each_displacement_side(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    frame = BaseCalcFrame()
    topology_by_ratio = {
        -0.75: "CC",
        -1.0: "CC",
        -1.25: "C=C",
        -1.5: "CC",
        -1.75: "C=C",
        0.75: "C.C",
        1.0: "CC",
        1.25: "C.C",
        1.5: "CC",
        1.75: "C.C",
    }
    sampled_ratios: list[float] = []

    def fake_ts_vibration(
        self: BaseCalcFrame, ratio: float = 1.75, steps: int = 7
    ) -> list[SimpleNamespace]:
        assert self is frame
        assert steps == 1
        sampled_ratios.append(ratio)
        return [SimpleNamespace(rdmol=_marked_topology(topology_by_ratio[ratio], ratio))]

    monkeypatch.setattr(BaseCalcFrame, "ts_vibration", fake_ts_vibration)

    pre, post = frame.possible_pre_post_ts(
        show_3D=True,
        min_ratio=0.75,
        max_ratio=1.75,
        steps=5,
        sampling_method="amplitude",
    )

    assert sampled_ratios == [
        -0.75,
        -1.0,
        -1.25,
        -1.5,
        -1.75,
        0.75,
        1.0,
        1.25,
        1.5,
        1.75,
    ]
    assert Chem.MolToSmiles(pre) == "C.C"
    assert Chem.MolToSmiles(post) == "CC"
    assert pre.GetConformer().GetAtomPosition(0).x == pytest.approx(1.75)
    assert post.GetConformer().GetAtomPosition(0).x == pytest.approx(-1.5)


def test_possible_pre_post_ts_can_sample_equal_harmonic_potential_intervals(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    frame = BaseCalcFrame()
    sampled_ratios: list[float] = []

    def fake_ts_vibration(
        self: BaseCalcFrame, ratio: float = 1.75, steps: int = 7
    ) -> list[SimpleNamespace]:
        assert self is frame
        assert steps == 1
        sampled_ratios.append(ratio)
        return [SimpleNamespace(rdmol=_marked_topology("CC", ratio))]

    monkeypatch.setattr(BaseCalcFrame, "ts_vibration", fake_ts_vibration)

    frame.possible_pre_post_ts(
        show_3D=True,
        min_ratio=0.2,
        max_ratio=1.8,
        steps=5,
        sampling_method="harmonic_potential",
    )

    amplitudes = np.sqrt(np.linspace(0.2**2, 1.8**2, num=5, endpoint=True))
    np.testing.assert_allclose(sampled_ratios, np.concatenate((-amplitudes, amplitudes)))


def test_possible_pre_post_ts_ignores_suspicious_reconstructions(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    frame = BaseCalcFrame()
    topology_by_ratio = {
        -0.75: ("CC", "succeeded"),
        -1.0: ("CC", "succeeded"),
        -1.25: ("C.C", "suspicious_fallback"),
        -1.5: ("C.C", "suspicious_fallback"),
        -1.75: ("C.C", "suspicious_fallback"),
        0.75: ("C=C", "succeeded"),
        1.0: ("C=C", "succeeded"),
        1.25: ("CC", "suspicious_fallback"),
        1.5: ("CC", "suspicious_fallback"),
        1.75: ("CC", "suspicious_fallback"),
    }

    def fake_ts_vibration(
        self: BaseCalcFrame, ratio: float = 1.75, steps: int = 7
    ) -> list[SimpleNamespace]:
        assert self is frame
        assert steps == 1
        smiles, status = topology_by_ratio[ratio]
        return [
            SimpleNamespace(
                rdmol=_marked_topology(smiles, ratio),
                topology_reconstruction_status=status,
            )
        ]

    monkeypatch.setattr(BaseCalcFrame, "ts_vibration", fake_ts_vibration)

    pre, post = frame.possible_pre_post_ts(
        show_3D=True,
        min_ratio=0.75,
        max_ratio=1.75,
        steps=5,
        sampling_method="amplitude",
    )

    assert Chem.MolToSmiles(pre) == "CC"
    assert Chem.MolToSmiles(post) == "C=C"
    assert pre.GetConformer().GetAtomPosition(0).x == pytest.approx(-1.0)
    assert post.GetConformer().GetAtomPosition(0).x == pytest.approx(1.0)


def test_additional_pre_post_ts_returns_endpoints_without_bond_changes() -> None:
    frame = BaseCalcFrame(
        atoms=[6, 6],
        coords=np.zeros((2, 3)) * atom_ureg.angstrom,
    )
    pre = Chem.MolFromSmiles("CC")
    post = Chem.MolFromSmiles("CC")
    assert pre is not None
    assert post is not None

    additional_pre, additional_post = frame.additional_pre_post_ts(
        pre,
        post,
        min_ratio=0.2,
        max_ratio=1.8,
        steps=9,
        sampling_method="amplitude",
    )

    assert additional_pre is pre
    assert additional_post is post


@pytest.mark.parametrize("sampling_method", ["amplitude", "harmonic_potential"])
def test_additional_pre_post_ts_fixes_bond_change_atoms_during_resampling(
    monkeypatch: pytest.MonkeyPatch,
    sampling_method: str,
) -> None:
    import importlib

    frame = BaseCalcFrame(
        atoms=[6, 6, 6],
        coords=np.array(
            [
                [0.0, 0.0, 0.0],
                [0.0, 3.0, 0.0],
                [0.0, 6.0, 0.0],
            ]
        )
        * atom_ureg.angstrom,
        vibrations=Vibrations(
            frequencies=np.array([-100.0, 100.0, 200.0]) * atom_ureg.cm**-1,
            vibration_modes=[
                np.array(
                    [
                        [1.0, 0.0, 0.0],
                        [1.0, 0.0, 0.0],
                        [1.0, 0.0, 0.0],
                    ]
                )
                * atom_ureg.angstrom,
                np.zeros((3, 3)) * atom_ureg.angstrom,
                np.zeros((3, 3)) * atom_ureg.angstrom,
            ],
        ),
    )
    pre = _marked_topology("C.C.C", -1.8)
    post = _marked_topology("CC.C", 1.8)
    captured_coords: list[np.ndarray] = []
    frame_module = importlib.import_module("molop.io.base_models.ChemFileFrame")

    def fake_from_coords(*, coords: np.ndarray, **_kwargs: object) -> SimpleNamespace:
        captured_coords.append(np.array(coords, copy=True))
        return SimpleNamespace(rdmol=_marked_topology("C.C.C", float(coords[0, 0])))

    monkeypatch.setattr(frame_module, "check_crowding", lambda _rdmol: True)
    monkeypatch.setattr(frame_module.Molecule, "from_coords", staticmethod(fake_from_coords))
    monkeypatch.setattr(BaseCalcFrame, "_ts_vibration_id", lambda _self: 0)

    frame.additional_pre_post_ts(pre, post, sampling_method=sampling_method)  # type: ignore[arg-type]

    assert len(captured_coords) == 16
    amplitudes = np.linspace(0.6, 1.4, num=8, endpoint=True)
    if sampling_method == "harmonic_potential":
        amplitudes = np.sqrt(np.linspace(0.6**2, 1.4**2, num=8, endpoint=True))
    for direction, endpoint, side_coords in (
        (-1.0, pre, captured_coords[:8]),
        (1.0, post, captured_coords[8:]),
    ):
        endpoint_coords = endpoint.GetConformer().GetPositions()
        for coords, amplitude in zip(side_coords, amplitudes, strict=True):
            np.testing.assert_allclose(coords[:2], endpoint_coords[:2])
            np.testing.assert_allclose(coords[2], [direction * amplitude, 6.0, 0.0])


def test_additional_pre_post_ts_ignores_suspicious_reconstructions(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import importlib

    frame = BaseCalcFrame(
        atoms=[6, 6, 6],
        coords=np.array(
            [
                [0.0, 0.0, 0.0],
                [0.0, 3.0, 0.0],
                [0.0, 6.0, 0.0],
            ]
        )
        * atom_ureg.angstrom,
        vibrations=Vibrations(
            frequencies=np.array([-100.0, 100.0, 200.0]) * atom_ureg.cm**-1,
            vibration_modes=[
                np.array(
                    [
                        [1.0, 0.0, 0.0],
                        [1.0, 0.0, 0.0],
                        [1.0, 0.0, 0.0],
                    ]
                )
                * atom_ureg.angstrom,
                np.zeros((3, 3)) * atom_ureg.angstrom,
                np.zeros((3, 3)) * atom_ureg.angstrom,
            ],
        ),
    )
    pre = _marked_topology("C.C.C", -1.8)
    post = _marked_topology("CC.C", 1.8)
    frame_module = importlib.import_module("molop.io.base_models.ChemFileFrame")

    def fake_from_coords(*, coords: np.ndarray, **_kwargs: object) -> SimpleNamespace:
        amplitude = abs(float(coords[2, 0]))
        if amplitude <= 0.41:
            smiles = "CCC" if coords[2, 0] < 0 else "C=CC"
            status = "succeeded"
        else:
            smiles = "C.C.C" if coords[2, 0] < 0 else "CC.C"
            status = "suspicious_fallback"
        return SimpleNamespace(
            rdmol=_marked_topology(smiles, float(coords[2, 0])),
            topology_reconstruction_status=status,
        )

    monkeypatch.setattr(frame_module, "check_crowding", lambda _rdmol: True)
    monkeypatch.setattr(frame_module.Molecule, "from_coords", staticmethod(fake_from_coords))
    monkeypatch.setattr(BaseCalcFrame, "_ts_vibration_id", lambda _self: 0)

    additional_pre, additional_post = frame.additional_pre_post_ts(
        pre,
        post,
        min_ratio=0.2,
        max_ratio=1.8,
        steps=9,
        sampling_method="amplitude",
    )

    assert Chem.MolToSmiles(additional_pre) == "CCC"
    assert Chem.MolToSmiles(additional_post) == "C=CC"
    assert additional_pre.GetConformer().GetAtomPosition(0).x == pytest.approx(-0.4)
    assert additional_post.GetConformer().GetAtomPosition(0).x == pytest.approx(0.4)


def test_possible_pre_post_ts_removes_conformers_by_default(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    frame = BaseCalcFrame()

    def fake_ts_vibration(
        _self: BaseCalcFrame, ratio: float = 1.75, steps: int = 7
    ) -> list[SimpleNamespace]:
        assert steps == 1
        return [SimpleNamespace(rdmol=_marked_topology("CC", ratio))]

    monkeypatch.setattr(BaseCalcFrame, "ts_vibration", fake_ts_vibration)

    pre, post = frame.possible_pre_post_ts(steps=1)

    assert pre.GetNumConformers() == 0
    assert post.GetNumConformers() == 0


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"min_ratio": 0.0}, "min_ratio"),
        ({"min_ratio": float("nan")}, "min_ratio"),
        ({"max_ratio": 0.1}, "max_ratio"),
        ({"max_ratio": float("inf")}, "max_ratio"),
        ({"steps": 0}, "steps"),
        ({"sampling_method": "invalid"}, "sampling_method"),
    ],
)
def test_possible_pre_post_ts_rejects_invalid_sampling_ranges(
    kwargs: dict[str, object], message: str
) -> None:
    with pytest.raises(ValueError, match=message):
        BaseCalcFrame().possible_pre_post_ts(**kwargs)  # type: ignore[arg-type]


def _assert_sdf_endpoint(path: Path, atom_count: int) -> None:
    supplier = Chem.SDMolSupplier(str(path), removeHs=False)
    molecules = [molecule for molecule in supplier if molecule is not None]
    assert len(molecules) == 1
    assert molecules[0].GetNumAtoms() == atom_count
    assert molecules[0].GetNumConformers() == 1


def test_ts_animation_and_endpoint_export(ts_frame: BaseCalcFrame, tmp_path: Path) -> None:
    vibration_gif = ts_frame.draw_vibration_animation(
        vibration_id=0,
        steps=3,
        size=(180, 140),
        return_image=False,
    )
    ts_gif = ts_frame.draw_ts_vibration_animation(
        steps=3,
        size=(180, 140),
        return_image=False,
    )

    assert isinstance(vibration_gif, bytes)
    assert vibration_gif.startswith(b"GIF8")
    assert isinstance(ts_gif, bytes)
    assert ts_gif.startswith(b"GIF8")

    pre_path, post_path = ts_frame.save_pre_post_ts(tmp_path, prefix="candidate")
    assert pre_path.name == "candidate_pre.xyz"
    assert post_path.name == "candidate_post.xyz"
    for path in (pre_path, post_path):
        lines = path.read_text(encoding="utf-8").splitlines()
        assert int(lines[0]) == ts_frame.rdmol.GetNumAtoms()  # type: ignore[union-attr]
        assert len(lines) == int(lines[0]) + 2

    default_pre, default_post = ts_frame.save_pre_post_ts(tmp_path / "source-named")
    source_prefix = Path(ts_frame.filename).stem  # type: ignore[attr-defined]
    assert default_pre.name == f"{source_prefix}_frame_{ts_frame.frame_id:03d}_pre.xyz"
    assert default_post.name == f"{source_prefix}_frame_{ts_frame.frame_id:03d}_post.xyz"

    pre_sdf, post_sdf = ts_frame.save_pre_post_ts(tmp_path, prefix="candidate", format="sdf")
    assert pre_sdf.name == "candidate_pre.sdf"
    assert post_sdf.name == "candidate_post.sdf"
    for path in (pre_sdf, post_sdf):
        _assert_sdf_endpoint(path, ts_frame.rdmol.GetNumAtoms())  # type: ignore[union-attr]


def test_file_and_batch_endpoint_export(
    ts_file: BaseCalcFile[BaseCalcFrame], tmp_path: Path
) -> None:
    atom_counts = {frame.frame_id: len(frame.atoms) for frame in ts_file if frame.is_TS}
    file_exports = ts_file.save_pre_post_ts(tmp_path / "single-file", format="sdf")
    assert file_exports.keys() == atom_counts.keys()
    for frame_id, paths in file_exports.items():
        for path in paths:
            _assert_sdf_endpoint(path, atom_counts[frame_id])

    first_copy = tmp_path / "first" / "source.ts.log"
    second_copy = tmp_path / "second" / "source.ts.log"
    first_copy.parent.mkdir()
    second_copy.parent.mkdir()
    first_copy.write_bytes(TS_LOG.read_bytes())
    second_copy.write_bytes(TS_LOG.read_bytes())
    batch = AutoParser([first_copy, second_copy], n_jobs=1)
    batch_exports = batch.save_pre_post_ts(tmp_path / "batch", format="sdf", n_jobs=1)

    assert set(batch_exports) == {str(first_copy), str(second_copy)}
    output_directories = {
        paths[0].parent for exports in batch_exports.values() for paths in exports.values()
    }
    assert len(output_directories) == 2
    for source_path, exports in batch_exports.items():
        assert exports.keys() == atom_counts.keys()
        source_directories = {paths[0].parent for paths in exports.values()}
        assert len(source_directories) == 1
        source_directory = source_directories.pop()
        assert source_directory.parent == tmp_path / "batch"
        assert source_directory.name.startswith(f"{Path(source_path).stem}-")
        for frame_id, paths in exports.items():
            for path in paths:
                assert path.parent == source_directory
                _assert_sdf_endpoint(path, atom_counts[frame_id])


def test_batch_endpoint_export_reconstructs_dynamic_candidates_in_task(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import importlib

    first_copy = tmp_path / "first" / "source.ts.log"
    second_copy = tmp_path / "second" / "source.ts.log"
    first_copy.parent.mkdir()
    second_copy.parent.mkdir()
    first_copy.write_bytes(TS_LOG.read_bytes())
    second_copy.write_bytes(TS_LOG.read_bytes())
    batch = AutoParser([first_copy, second_copy], n_jobs=1)

    molecule_module = importlib.import_module("molop.io.base_models.Molecule")
    original_iterator = molecule_module.iter_xyz_to_rdmol_batch
    calls: list[int] = []

    def counting_iterator(requests: Any, **kwargs: Any) -> Any:
        request_list = list(requests)
        calls.append(len(request_list))
        return original_iterator(request_list, **kwargs)

    monkeypatch.setattr(molecule_module, "iter_xyz_to_rdmol_batch", counting_iterator)

    exports = batch.save_pre_post_ts(tmp_path / "batch", format="sdf", n_jobs=1)

    assert set(exports) == {str(first_copy), str(second_copy)}
    # TS endpoint candidates are generated inside each file task.  They are
    # intentionally not collected and sent through the native batch helper.
    assert calls == []


def test_batch_summary_reconstructs_dynamic_ts_candidates_in_workers(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(molopconfig, "prewarm_topologies", True)
    import importlib

    first_copy = tmp_path / "first" / "source.ts.log"
    second_copy = tmp_path / "second" / "source.ts.log"
    first_copy.parent.mkdir()
    second_copy.parent.mkdir()
    first_copy.write_bytes(TS_LOG.read_bytes())
    second_copy.write_bytes(TS_LOG.read_bytes())
    batch = AutoParser([first_copy, second_copy], n_jobs=1)

    molecule_module = importlib.import_module("molop.io.base_models.Molecule")
    original_iterator = molecule_module.iter_xyz_to_rdmol_batch
    calls: list[int] = []

    def counting_iterator(requests: Any, **kwargs: Any) -> Any:
        request_list = list(requests)
        calls.append(len(request_list))
        return original_iterator(request_list, **kwargs)

    monkeypatch.setattr(molecule_module, "iter_xyz_to_rdmol_batch", counting_iterator)

    summary = batch.to_summary_df(frame="all", n_jobs=2)

    assert len(summary) > 0
    # The parent only batches the selected source frames.  Temporary TS
    # candidates are generated and reconstructed in the fresh loky workers.
    assert calls == [68]
    ts_rows = summary[summary[("Status", "IsTS", "")].eq(True)]
    assert len(ts_rows) == 2
    assert ts_rows[("General", "PreCanonicalSMILES", "")].notna().all()
    assert ts_rows[("General", "PostCanonicalSMILES", "")].notna().all()


def test_batch_endpoint_export_skips_unsupported_files(tmp_path: Path) -> None:
    ts_copy = tmp_path / "candidate.log"
    xyz_path = tmp_path / "water.xyz"
    ts_copy.write_bytes(TS_LOG.read_bytes())
    xyz_path.write_text(
        "3\nwater\nO 0.0 0.0 0.0\nH 0.0 0.76 0.59\nH 0.0 -0.76 0.59\n",
        encoding="utf-8",
    )

    batch = AutoParser([ts_copy, xyz_path], n_jobs=1)
    exports = batch.save_pre_post_ts(tmp_path / "mixed", format="sdf", n_jobs=1)

    assert set(exports) == {str(ts_copy)}
    assert exports[str(ts_copy)]


def test_vibration_uses_common_distance_units_and_preserves_source_coordinates() -> None:
    frame = BaseCalcFrame.model_validate(
        {
            "atoms": [1, 1],
            "coords": np.array([[0.0, 0, 0], [2, 0, 0]]) * atom_ureg.bohr,
            "vibrations": Vibrations(
                frequencies=np.array([-50.0]) / atom_ureg.cm,
                vibration_modes=[np.array([[0.0, 0, 0], [0.1, 0, 0]]) * atom_ureg.angstrom],
            ),
        },
        context={"force_unit_transform": False},
    )
    same = frame.model_copy(deep=True)
    same.coords = same.coords.to("angstrom")
    displaced = frame.vibrate(ratio=1, steps=3)
    expected = same.vibrate(ratio=1, steps=3)
    assert len(displaced) == len(expected) == 3
    for actual, reference in zip(displaced, expected, strict=True):
        np.testing.assert_allclose(
            actual.coords.m_as("angstrom"), reference.coords.m_as("angstrom")
        )
    assert displaced[1].coords.m_as("bohr")[1, 0] == pytest.approx(2.0)
    assert frame.coords.units == atom_ureg.bohr
    assert frame.coords.magnitude[1, 0] == 2.0
    with pytest.raises(ValueError, match="steps"):
        frame.vibrate(steps=0)
    with pytest.raises(ValueError, match="finite"):
        frame.vibrate(ratio=float("inf"))


def test_unobserved_modes_and_reordered_endpoints_fail_before_sampling() -> None:
    frame = BaseCalcFrame(
        atoms=[6, 8],
        coords=np.array([[0.0, 0, 0], [1.4, 0, 0]]) * atom_ureg.angstrom,
        vibrations=Vibrations(frequencies=np.array([50.0]) / atom_ureg.cm),
    )
    with pytest.raises(ValueError, match="matching"):
        frame.vibrate()
    with pytest.raises(ValueError, match="imaginary"):
        frame.get_QRC()
    with pytest.raises(ValueError, match="source order"):
        frame.additional_pre_post_ts(Chem.MolFromSmiles("CO"), Chem.MolFromSmiles("OC"))


def test_alternate_exports_protect_input_aliases_before_rendering(tmp_path: Path) -> None:
    source = tmp_path / "sample.log"
    original = TS_LOG.read_bytes()
    source.write_bytes(original)
    parsed = AutoParser(source, n_jobs=1)[0]
    frame = parsed[-1]
    linked = tmp_path / "linked.sdf"
    linked.hardlink_to(source)
    with pytest.raises(FileExistsError, match="overwrite input"):
        frame.to_population_embedded_SDF_file(linked)
    with pytest.raises(FileExistsError, match="overwrite input"):
        parsed.draw_animation(file_path=source)
    with pytest.raises(FileExistsError, match="overwrite input"):
        frame.draw_vibration_animation(file_path=source)
    (tmp_path / "candidate_post.xyz").symlink_to(source)
    with pytest.raises(FileExistsError, match="overwrite input"):
        frame.save_pre_post_ts(tmp_path, prefix="candidate")
    assert not (tmp_path / "candidate_pre.xyz").exists()
    assert source.read_bytes() == original
    with pytest.raises(ValueError, match="prefix"):
        frame.save_pre_post_ts(tmp_path, prefix="../outside")


def test_batch_endpoint_export_checks_other_inputs_before_writing(tmp_path):
    source = tmp_path / "sample.log"
    source.write_bytes(TS_LOG.read_bytes())
    other = tmp_path / "other.xyz"
    other.write_text("1\noriginal\nHe 0 0 0\n", encoding="utf-8")
    batch = AutoParser([source, other], n_jobs=1)
    ts_frame = next(frame for frame in batch[source] if frame.is_TS)
    subdirectory = tmp_path / "sample"
    subdirectory.mkdir()
    post = subdirectory / f"sample_frame_{ts_frame.frame_id:03d}_post.xyz"
    post.hardlink_to(other)
    with pytest.raises(FileExistsError, match="overwrite input"):
        batch.save_pre_post_ts(tmp_path, n_jobs=2)
    assert list(subdirectory.iterdir()) == [post]
    assert other.read_text(encoding="utf-8") == "1\noriginal\nHe 0 0 0\n"


def test_endpoint_pair_is_serialized_before_either_file_is_opened(tmp_path):
    from molop.structure.ts_export import export_ts_endpoints

    original = tmp_path / "example_pre.xyz"
    original.write_text("existing", encoding="utf-8")
    molecule = Chem.MolFromSmiles("C")
    blocks = iter(["first", ""])
    with pytest.raises(ValueError, match="empty post"):
        export_ts_endpoints(
            tmp_path, molecule, molecule, prefix="example", xyz_serializer=lambda mol: next(blocks)
        )
    assert original.read_text(encoding="utf-8") == "existing"
    assert not (tmp_path / "example_post.xyz").exists()


@pytest.mark.parametrize("fmt", ["gif", "svg"])
def test_failed_animation_encode_leaves_existing_file_intact(tmp_path, monkeypatch, fmt):
    import rdkit_dof

    def fail_after_partial_write(mols, **kwargs):
        Path(kwargs["filename"]).write_bytes(b"partial")
        raise OSError("encoder failed")

    renderer = "MolsToDofGif" if fmt == "gif" else "MolsToDofSvgAnimation"
    monkeypatch.setattr(rdkit_dof, renderer, fail_after_partial_write)
    path = tmp_path / f"render.{fmt}"
    path.write_bytes(b"original")
    movie = BaseCoordsFile()
    movie.append(_water_frame(0.0))
    with pytest.raises(OSError, match="encoder failed"):
        movie.draw_animation(image_format=fmt, file_path=path)
    assert path.read_bytes() == b"original"
    assert list(tmp_path.iterdir()) == [path]


@pytest.mark.parametrize(
    "field,value",
    [
        ("duration", True),
        ("duration", [20.5]),
        ("duration", [False]),
        ("loop", -1),
        ("loop", True),
        ("loop", 1.5),
    ],
)
def test_invalid_animation_options_are_rejected_before_rendering(field, value):
    movie = BaseCoordsFile()
    movie.append(_water_frame(0.0))
    with pytest.raises((TypeError, ValueError), match=field):
        movie.draw_animation(image_format="svg", **{field: value})


def test_animation_accepts_numpy_timing_and_keeps_exact_gif_delays(tmp_path):
    movie = BaseCoordsFile()
    for shift in [0.0, 0.1]:
        movie.append(_water_frame(shift))
    path = tmp_path / "images" / "traj.gif"
    data = movie.draw_animation(
        file_path=path, duration=np.int64(80), loop=np.int32(3), return_image=False
    )
    assert path.read_bytes() == data
    with Image.open(path) as image:
        assert image.n_frames == 2 and image.info["loop"] == 3
        for index in range(2):
            image.seek(index)
            assert image.info["duration"] == 80


def test_animation_skips_untrusted_topologies():
    movie = BaseCoordsFile()
    frame = _water_frame(0)
    assert frame.rdmol is not None
    frame.topology_reconstruction_status = "suspicious_fallback"
    assert frame.rdmol is not None
    movie.append(frame)
    with pytest.raises(ValueError, match="No animation frames"):
        movie.draw_animation()


def test_gif_duration_resolution_and_svg_milliseconds(tmp_path):
    from xml.etree import ElementTree

    movie = BaseCoordsFile()
    for shift in [0.0, 0.1]:
        movie.append(_water_frame(shift))
    gif = tmp_path / "short.gif"
    movie.draw_animation(file_path=gif, duration=[1, 27])
    with Image.open(gif) as image:
        assert image.n_frames == 2
        for i, delay in enumerate([10, 20]):
            image.seek(i)
            assert image.info["duration"] == delay
    svg = movie.draw_animation(image_format="svg", duration=[1, 27], return_image=False)
    assert {node.get("dur") for node in ElementTree.fromstring(svg).findall(".//{*}animate")} == {
        "0.028s"
    }


@pytest.mark.parametrize("duration", [0, 655351, [40, 655360], 10**100])
def test_gif_invalid_duration_preserves_existing_file(tmp_path, duration):
    movie = BaseCoordsFile()
    for shift in [0.0, 0.1]:
        movie.append(_water_frame(shift))
    gif = tmp_path / "output.gif"
    gif.write_bytes(b"original")
    with pytest.raises(ValueError, match="duration"):
        movie.draw_animation(file_path=gif, duration=duration)
    assert gif.read_bytes() == b"original"


def test_gif_coalesced_identical_frames_cannot_overflow_the_delay():
    from molop.visualization import render_molecule_animation

    frame = _water_frame(0)
    with pytest.raises(ValueError, match="duration"):
        render_molecule_animation([frame, frame], duration=400000)


def test_both_vibration_sampling_entry_points_require_integer_step_counts(ts_frame):
    from molop.structure.ts_analysis import sample_vibration_amplitudes

    for steps in (True, 1.5):
        with pytest.raises(TypeError, match="steps"):
            ts_frame.ts_vibration(steps=steps)
        with pytest.raises(TypeError, match="steps"):
            sample_vibration_amplitudes(0.6, 1.4, steps, "amplitude")


@pytest.mark.parametrize(
    "kwargs,message",
    [
        ({"format": "png"}, "format"),
        ({"steps": 0}, "steps"),
        ({"steps": 1.5}, "steps"),
        ({"min_ratio": np.nan}, "min_ratio"),
        ({"min_ratio": True}, "min_ratio"),
        ({"max_ratio": np.bool_(True)}, "max_ratio"),
        ({"max_ratio": 0.01}, "max_ratio"),
        ({"sampling_method": "other"}, "sampling_method"),
    ],
)
def test_endpoint_export_validates_even_without_ts_frames(tmp_path, kwargs, message):
    from molop.io.FileBatchModelDisk import FileBatchModelDisk

    destination = tmp_path / "unused"
    for target in (BaseCalcFile(), FileBatchModelDisk()):
        with pytest.raises((ValueError, TypeError), match=message):
            target.save_pre_post_ts(destination, **kwargs)
        assert not destination.exists()


@pytest.mark.parametrize("scale", [1e-200, 1e200])
def test_harmonic_sampling_is_stable_for_finite_ranges(scale):
    from molop.structure.ts_analysis import sample_vibration_amplitudes

    actual = sample_vibration_amplitudes(scale, 2 * scale, 3, "harmonic_potential")
    np.testing.assert_allclose(actual / scale, [1, np.sqrt(2.5), 2])


@pytest.mark.parametrize("bad", [True, np.bool_(True), 1j, np.nan])
def test_displacement_rejects_invalid_amplitudes(ts_frame, bad):
    with pytest.raises(ValueError, match="ratio"):
        ts_frame.ts_vibration(ratio=bad, steps=1)


@pytest.mark.parametrize("post_x,message", [(np.nan, "finite"), (0.8, "opposite")])
def test_additional_sampling_requires_two_finite_sides(post_x, message):
    frame = BaseCalcFrame(
        atoms=[6, 6],
        coords=np.zeros((2, 3)) * atom_ureg.angstrom,
        vibrations=Vibrations(
            frequencies=np.array([-20.0]) / atom_ureg.cm,
            vibration_modes=[np.array([[1.0, 0, 0], [0, 0, 0]]) * atom_ureg.angstrom],
        ),
    )
    pre = _marked_topology("C.C", 0.9)
    post = _marked_topology("CC", post_x)
    with pytest.raises(ValueError, match=message):
        frame.additional_pre_post_ts(pre, post, steps=1)


@pytest.mark.parametrize(
    "unit,factor",
    [("hartree", 1.0), ("eV", 27.211386), ("kJ/mol", 2625.49964), ("kcal / mole", 627.509474)],
)
def test_energy_curve_keeps_zero_and_converts_per_molecule_or_mole(monkeypatch, unit, factor):
    import sys

    def lineplot(*, x, y, data):
        assert x == "frame_id"
        assert y == f"total_energy ({unit})"
        assert list(data[x]) == [0, 2]
        np.testing.assert_allclose(data[y], [0.0, -factor], rtol=1e-7)
        return axes

    axes = object()
    monkeypatch.setitem(sys.modules, "seaborn", SimpleNamespace(lineplot=lineplot))
    job = BaseCalcFile()
    for value in (0.0, None, -1.0, float("inf"), float("nan")):
        job.append(
            BaseCalcFrame(
                energies=Energies()
                if value is None
                else Energies(electronic_energy=value * atom_ureg.hartree)
            )
        )
    assert job.draw_energy_curve(unit=unit) is axes
    assert job[2].energies.total_energy.m_as("hartree") == -1.0


def test_energy_curve_handles_optional_dependency_and_empty_data(monkeypatch):
    import sys

    job = BaseCalcFile()
    monkeypatch.setitem(sys.modules, "seaborn", None)
    with pytest.raises(ImportError, match="seaborn"):
        job.draw_energy_curve()
    monkeypatch.setitem(sys.modules, "seaborn", SimpleNamespace())
    with pytest.raises(ValueError, match="No valid energy"):
        job.draw_energy_curve()


@pytest.mark.parametrize("alias", ["source", "symlink", "hardlink"])
def test_public_animation_helpers_protect_original_inputs(tmp_path, alias):
    from molop.visualization import render_molecule_animation, render_vibration_animation

    source = tmp_path / "molecules.smi"
    payload = b"CC\nCO\n"
    source.write_bytes(payload)
    frames = list(AutoParser(source, n_jobs=1)[0])
    output = tmp_path / "result.gif"
    if alias == "source":
        output = source
    elif alias == "symlink":
        output.symlink_to(source)
    else:
        output.hardlink_to(source)
    with pytest.raises(FileExistsError, match="overwrite input"):
        render_molecule_animation(frames, file_path=output)
    assert source.read_bytes() == payload

    class VibrationSource:
        file_path = str(source)

        def vibrate(self, **kwargs):
            raise AssertionError("output paths should be checked before computing geometries")

    with pytest.raises(FileExistsError, match="overwrite input"):
        render_vibration_animation(VibrationSource().vibrate, file_path=output)
    assert source.read_bytes() == payload


@pytest.mark.parametrize(
    "option", [{"duration": b"ab"}, {"legends": "ab"}, {"highlightAtomLists": "ab"}]
)
def test_animation_sequences_reject_accidental_text_or_binary_options(option):
    from molop.visualization import render_molecule_animation

    with pytest.raises(TypeError, match=next(iter(option))):
        render_molecule_animation([_water_frame(0.0), _water_frame(0.3)], **option)


def _qrc_frame(frequencies):
    return BaseCalcFrame(
        atoms=[1, 8, 1],
        coords=np.array([[0.0, 0, 0], [1.0, 0, 0], [1.0, 1.0, 0]]) * atom_ureg.angstrom,
        vibrations=Vibrations(
            frequencies=np.array(frequencies) / atom_ureg.cm,
            vibration_modes=[
                np.array([[0.1 * (i + 1), 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
                * atom_ureg.angstrom
                for i in range(len(frequencies))
            ],
        ),
    )


@pytest.mark.parametrize(
    "frequencies,index", [([-120, 95, 130], 0), ([120, -95, 130], 1), ([120, 95, -130], 2)]
)
def test_qrc_selects_the_unique_imaginary_mode_and_handles_unsigned_scale(frequencies, index):
    frame = _qrc_frame(frequencies)
    original = frame.coords.m.copy()
    with np.errstate(over="raise"):
        negative, positive = frame.get_QRC(ratio=np.uint8(1))
    mode = frame.vibrations.vibration_modes[index].m
    np.testing.assert_allclose(negative.coords.m, original - mode)
    np.testing.assert_allclose(positive.coords.m, original + mode)
    np.testing.assert_array_equal(frame.coords.m, original)


def test_qrc_requires_explicit_choice_between_multiple_imaginary_modes():
    frame = _qrc_frame([-120, -95, 130])
    with pytest.raises(ValueError, match="vibration_id"):
        frame.get_QRC()
    a, b = frame.get_QRC(vibration_id=np.int32(1), ratio=1)
    assert a.coords.m[0, 0] == pytest.approx(-0.2)
    assert b.coords.m[0, 0] == pytest.approx(0.2)
    with pytest.raises(ValueError, match="imaginary"):
        frame.get_QRC(vibration_id=2)


@pytest.mark.parametrize("ratio", [0, 10])
def test_qrc_never_returns_coincident_or_one_sided_endpoints(ratio):
    frame = _qrc_frame([-120, 95, 130])
    with pytest.raises(ValueError, match="two distinct"):
        frame.get_QRC(ratio=ratio)
