"""Regression tests: vectorised axon allocation vs. the reference implementation."""

import json

import h5py
import numpy as np
import pytest

pytest.importorskip("neuron")

from ossdbs.axon_processing.allocation import (
    compartment_coordinates,
    seed_axon_nodes,
    split_fibers,
)
from ossdbs.axon_processing.axon_models import (
    AxonModels,
    AxonMorphologyMcNeal1976,
    AxonMorphologyMRG2002,
)
from ossdbs.axon_processing.utilities import (
    convert_fibers_to_streamlines,
    normalized,
    place_axons_on_streamlines,
    resample_fibers_to_Ranviers,
)

CENTERS = [[1.0, 0.5, -0.5], [-2.0, 1.0, 0.0], [0.0, -1.5, 2.0]]
# coordinates in mm
TOLERANCE_MM = 1e-12


def make_fibers(seed=0, n_fibers=120):
    """Lead-DBS fiber table (5 x N) with random, partly irregular streamlines."""
    rng = np.random.default_rng(seed)
    blocks = []
    for i in range(n_fibers):
        kind = i % 6
        n_points = int(rng.integers(20, 250))
        direction = rng.normal(size=3)
        direction /= np.linalg.norm(direction)
        steps = rng.uniform(0.2, 1.2, size=(n_points - 1, 1)) * (
            direction + 0.3 * rng.normal(size=(n_points - 1, 3))
        )
        if kind == 1:
            # duplicate points (zero-length segments)
            # (not near the end: a zero-length segment right after the
            # truncation point gives a NaN direction in the reference)
            steps[rng.integers(0, n_points // 2, size=5)] = 0.0
        start = rng.normal(scale=2.0, size=3) - direction * rng.uniform(0, 1) * np.sum(
            np.linalg.norm(steps, axis=1)
        )
        pts = np.vstack([start, start + np.cumsum(steps, axis=0)])
        if kind == 3:
            # two long segments only (handled by the reference code)
            pts = np.vstack([start, start + 14 * direction, start + 30 * direction])
        if kind == 2:
            # too short for an axon
            pts = start + np.linspace(0, 6, 30)[:, None] * direction
        if kind == 4:
            # three points, axon length close to the fiber length
            pts = np.vstack([start, start + 12 * direction, start + 24.5 * direction])
        blocks.append(pts)
    ids = np.concatenate([np.full(len(b), i + 1.0) for i, b in enumerate(blocks)])
    xyz = np.vstack(blocks)
    fibers = np.zeros((5, len(ids)))
    fibers[:3] = xyz.T
    fibers[3] = ids
    fibers[4] = ids + 1000
    return fibers


def reference_allocation(fibers, morphology, centers):
    """Allocation as implemented before vectorisation (per streamline loops)."""
    streamlines, inx_orig = convert_fibers_to_streamlines(fibers)
    resampled, _, inx_kept = resample_fibers_to_Ranviers(
        streamlines, morphology.node_step, morphology.n_Ranvier, inx_orig
    )
    axons = place_axons_on_streamlines(resampled, morphology.n_Ranvier, centers)
    local = morphology.get_local_compartment_coords()
    out = np.zeros((len(axons), morphology.n_segments, 3))
    for inx_axn in range(len(axons)):
        inx_comp = 0
        for inx in range(morphology.n_Ranvier - 1):
            vec = normalized(axons[inx_axn][inx + 1] - axons[inx_axn][inx])
            out[inx_axn, inx_comp] = axons[inx_axn][inx]
            for loc in range(1, morphology.n_comp):
                out[inx_axn, inx_comp + loc] = (
                    out[inx_axn, inx_comp] + local[loc - 1] * vec[0][:]
                )
            inx_comp += morphology.n_comp
        out[inx_axn, -1] = axons[inx_axn][-1]
    return out, inx_kept


def morphologies():
    mcneal = AxonMorphologyMcNeal1976()
    mcneal.update_axon_morphology(3.0, axon_length=20.0)
    mrg = AxonMorphologyMRG2002()
    mrg.update_axon_morphology(5.7, axon_length=15.0)
    mrg_ds = AxonMorphologyMRG2002(downsampled=True)
    mrg_ds.update_axon_morphology(2.0, axon_length=10.0)
    return [mcneal, mrg, mrg_ds]


@pytest.mark.parametrize("morphology", morphologies(), ids=["McNeal", "MRG", "MRG_DS"])
@pytest.mark.parametrize("seed", [0, 1])
def test_vectorised_allocation_matches_reference(morphology, seed):
    fibers = make_fibers(seed)
    ref, ref_inx = reference_allocation(fibers, morphology, CENTERS)

    xyz, offsets, inx_orig = split_fibers(fibers)
    nodes, inx_kept = seed_axon_nodes(
        xyz,
        offsets,
        inx_orig,
        morphology.node_step,
        morphology.n_Ranvier,
        CENTERS,
        chunk_size=16,
    )
    new = compartment_coordinates(nodes, morphology.get_local_compartment_coords())

    assert 0 < len(inx_kept) < offsets.size - 1
    assert inx_kept == ref_inx
    assert new.shape == ref.shape
    # bitwise identical on Linux x86-64; on macOS and Windows the compiled code
    # of dipy and NumPy rounds differently in the last bit
    np.testing.assert_allclose(new, ref, rtol=0, atol=TOLERANCE_MM)


def test_split_fibers_rejects_non_consecutive_ids():
    fibers = make_fibers(n_fibers=5)
    fibers[3][fibers[3] == 3] = 7
    assert split_fibers(fibers) is None


def test_no_streamline_long_enough():
    fibers = make_fibers(n_fibers=4)
    xyz, offsets, inx_orig = split_fibers(fibers)
    nodes, inx_kept = seed_axon_nodes(xyz, offsets, inx_orig, 0.6, 10001, CENTERS)
    assert nodes.shape == (0, 10001, 3)
    assert inx_kept == []


def _write_pathway_file(path, fibers):
    with h5py.File(path, "w") as f:
        f.create_dataset("fibers", data=fibers)
        f.create_dataset("idx", data=np.bincount(fibers[3].astype(int))[1:][None, :])


@pytest.mark.parametrize("non_consecutive", [False, True])
def test_axon_models_writes_reference_axons(tmp_path, non_consecutive):
    fibers = make_fibers(3, n_fibers=60)
    if non_consecutive:
        # fiber indices that are not consecutive blocks 1, 2, ..., n take
        # the reference code path (here: trailing points of fiber 1, which
        # the reference implementation ignores)
        fibers = np.hstack([fibers, fibers[:, fibers[3] == 1]])
        assert split_fibers(fibers) is None
    _write_pathway_file(tmp_path / "tract_a.mat", fibers)
    _write_pathway_file(tmp_path / "tract_b.mat", make_fibers(4, n_fibers=30))
    config = {
        "pathway_mat_file": [
            str(tmp_path / "tract_a.mat"),
            str(tmp_path / "tract_b.mat"),
        ],
        "axon_diams_all": [3.0, 3.0],
        "axon_lengths_all": [20.0, 10.0],
        "centering_coordinates": CENTERS,
        "axon_model": "McNeal1976",
        "combined_h5_file": str(tmp_path / "out" / "axons"),
    }
    (tmp_path / "out").mkdir()
    with open(tmp_path / "config.json", "w") as f:
        json.dump(config, f)

    AxonModels(
        str(tmp_path), 0, str(tmp_path / "config.json")
    ).convert_fibers_to_axons()

    with open(tmp_path / "out" / "Allocated_axons_parameters.json") as f:
        params = json.load(f)
    with h5py.File(tmp_path / "out" / "axons.h5", "r") as f:
        assert sorted(f.keys()) == ["tract_a", "tract_b"]
        for name, data, length, n_seeded in zip(
            ["tract_a", "tract_b"],
            [fibers, make_fibers(4, n_fibers=30)],
            [20.0, 10.0],
            params["N_seeded_neurons"],
            strict=True,
        ):
            morphology = AxonMorphologyMcNeal1976()
            morphology.update_axon_morphology(3.0, axon_length=length)
            ref, ref_inx = reference_allocation(data, morphology, CENTERS)
            group = f[name]
            assert len(group) == len(ref_inx) == n_seeded
            for i in range(len(ref_inx)):
                dset = group[f"axon{i}"]
                assert dset.dtype == np.float64
                assert dset.attrs["inx"] == ref_inx[i]
                assert dset.attrs["inx"].dtype == np.int64
                np.testing.assert_allclose(dset[()], ref[i], rtol=0, atol=TOLERANCE_MM)
