import h5py
import numpy as np
import pytest

from ossdbs.point_analysis.pathway import Pathway
from ossdbs.point_analysis.time_results import TimeResult


def create_one_pop_dummy_h5(filepath):
    with h5py.File(filepath, "w") as f:
        grp1 = f.create_group("pop1")
        ax0 = grp1.create_dataset("axon0", data=np.array([[0, 0, 0], [1, 1, 1]]))
        ax0.attrs["inx"] = 0
        ax1 = grp1.create_dataset("axon1", data=np.array([[2, 2, 2], [300, 3, 3]]))
        ax1.attrs["inx"] = 1


def create_two_pop_dummy_h5(filepath):
    with h5py.File(filepath, "w") as f:
        # First population: 2 axons
        grp1 = f.create_group("pop1")
        ax0_grp1 = grp1.create_dataset("axon0", data=np.array([[0, 0, 0], [1, 1, 1]]))
        ax0_grp1.attrs["inx"] = 0
        ax1_grp1 = grp1.create_dataset("axon1", data=np.array([[2, 2, 2], [3, 3, 3]]))
        ax1_grp1.attrs["inx"] = 1

        # Second population: 3 axons
        grp2 = f.create_group("pop2")
        ax0_grp2 = grp2.create_dataset("axon0", data=np.array([[4, 4, 4], [5, 5, 5]]))
        ax0_grp2.attrs["inx"] = 0
        ax1_grp2 = grp2.create_dataset("axon1", data=np.array([[6, 6, 6], [7, 7, 7]]))
        ax1_grp2.attrs["inx"] = 1
        ax2_grp2 = grp2.create_dataset("axon2", data=np.array([[8, 8, 8], [9, 9, 9]]))
        ax2_grp2.attrs["inx"] = 2


@pytest.fixture
def h5_file_1_pathway(tmp_path_factory):
    base_dir = tmp_path_factory.mktemp("h5data1")
    h5_file_1_pathway = base_dir / "h5_file_1_pathway.h5"
    create_one_pop_dummy_h5(h5_file_1_pathway)
    return h5_file_1_pathway


@pytest.fixture
def h5_file_2_pathway(tmp_path_factory):
    base_dir = tmp_path_factory.mktemp("h5data2")
    h5_file_2_pathway = base_dir / "h5_file_2_pathway.h5"
    create_two_pop_dummy_h5(h5_file_2_pathway)
    return h5_file_2_pathway


def test_pathway_init_and_population_names(h5_file_1_pathway):
    pathway = Pathway(h5_file_1_pathway)
    assert pathway.get_population_names() == ["pop1"]
    axon_names = pathway.get_axon_names()
    assert axon_names == [["axon0", "axon1"]]
    axon_numbers = pathway.get_axon_numbers()
    assert axon_numbers == [2]


def test_create_index_and_axon_length(h5_file_1_pathway):
    pathway = Pathway(h5_file_1_pathway)
    lattice = np.array([[0, 0, 0], [1, 1, 1], [2, 2, 2], [3, 3, 3]])
    index = pathway.create_index(lattice)
    assert index.shape == (4, 1)
    assert np.all(index[:2] == 0)
    assert np.all(index[2:] == 1)
    assert pathway.get_axon_length() == 2


def test_filter_for_geometry(h5_file_1_pathway):
    pathway = Pathway(h5_file_1_pathway)
    # Simulate a masked array: first axon inside, second axon outside
    data = np.array([[0, 0, 0], [1, 1, 1], [2, 2, 2], [3, 3, 3]])
    mask = np.array([[False], [False], [True], [True]])
    grid_pts = np.ma.MaskedArray(data, mask=np.broadcast_to(mask, data.shape))
    filtered = pathway.filter_for_geometry(grid_pts)
    # Only first axon should remain
    assert filtered.shape == (2, 3)
    assert np.allclose(filtered, np.array([[0, 0, 0], [1, 1, 1]]))
    # outside the domain is -3, not the encapsulation layer's -1
    assert [axon.status for axon in pathway._populations[0].axons] == [0, -3]


@pytest.mark.parametrize(
    "simulate_axons_in_encap, encap_status", [(True, 0), (False, -1)]
)
def test_filter_csf_encap(h5_file_1_pathway, simulate_axons_in_encap, encap_status):
    pathway = Pathway(
        h5_file_1_pathway, simulate_axons_in_encap=simulate_axons_in_encap
    )
    # 4 points, first two are axon0, last two axon1
    inside_csf = np.array([0, 1, 0, 0])
    inside_encap = np.array([0, 0, 1, 0])
    pathway.filter_csf_encap(inside_csf, inside_encap)
    pop = pathway._populations[0]
    assert pop.axons[0].status == -2  # axon0: one point in csf
    assert pop.axons[1].status == encap_status  # axon1: one point in encap


@pytest.mark.parametrize("simulate_axons_in_encap, status", [(True, -2), (False, -1)])
def test_filter_csf_encap_both_regions_ignores_point_order(
    h5_file_1_pathway, simulate_axons_in_encap, status
):
    pathway = Pathway(
        h5_file_1_pathway, simulate_axons_in_encap=simulate_axons_in_encap
    )
    # each axon touches both; axon0 reaches CSF first, axon1 the encapsulation layer
    inside_csf = np.array([1, 0, 0, 1])
    inside_encap = np.array([0, 1, 1, 0])
    pathway.filter_csf_encap(inside_csf, inside_encap)
    assert [axon.status for axon in pathway._populations[0].axons] == [status] * 2


@pytest.fixture
def h5_file_3_axons(tmp_path):
    path = tmp_path / "h5_file_3_axons.h5"
    with h5py.File(path, "w") as f:
        grp = f.create_group("pop1")
        for i in range(3):
            axon = grp.create_dataset(
                f"axon{i}", data=np.array([[i, 0, 0], [i, 1, 1]], dtype=float)
            )
            axon.attrs["inx"] = i
    return path


def export_potentials(pathway, potential, out_file):
    """Run _write_file; return each axon's Potential[V], or None if not exported."""
    n = len(potential)
    data = TimeResult(
        time_steps=np.array([0.0]),
        points=np.zeros((n, 3)),
        inside_csf=np.zeros(n, dtype=int),
        inside_encap=np.zeros(n, dtype=int),
        potential=potential,
    )
    with h5py.File(out_file, "w") as f:
        pathway._write_file(data, f)
    with h5py.File(out_file, "r") as f:
        return [
            float(axon["Potential[V]"][0, 0]) if "Potential[V]" in axon else None
            for axon in (f["pop1"][f"axon{i}"] for i in range(3))
        ]


def test_encap_axon_does_not_shift_potential_export(h5_file_3_axons, tmp_path):
    """An encapsulation axon keeps its rows, so later axons get their own potential."""
    pathway = Pathway(h5_file_3_axons, simulate_axons_in_encap=False)
    inside_encap = np.zeros(6, dtype=int)
    inside_encap[0] = 1  # axon0 touches the encapsulation layer
    pathway.filter_csf_encap(np.zeros(6, dtype=int), inside_encap)

    # axon k owns rows 2k and 2k+1, which hold 10*k
    potential = np.repeat([0.0, 10.0, 20.0], 2).reshape(6, 1)
    exported = export_potentials(pathway, potential, tmp_path / "out.h5")

    assert [a.status for a in pathway._populations[0].axons] == [-1, 0, 0]
    assert exported == [0.0, 10.0, 20.0]


def test_outside_and_encap_axons_export(h5_file_3_axons, tmp_path):
    """Outside the domain (-3) owns no rows; encapsulation (-1) does."""
    pathway = Pathway(h5_file_3_axons, simulate_axons_in_encap=False)
    points = np.array([[i, j, j] for i in range(3) for j in range(2)], dtype=float)
    mask = np.zeros_like(points, dtype=bool)
    mask[0:2] = True  # axon0 lies outside the domain
    lattice = pathway.filter_for_geometry(np.ma.MaskedArray(points, mask=mask))
    assert lattice.shape == (4, 3)

    inside_encap = np.zeros(4, dtype=int)
    inside_encap[0] = 1  # axon1's first point
    pathway.filter_csf_encap(np.zeros(4, dtype=int), inside_encap)

    # the lattice holds axon1's two rows, then axon2's
    potential = np.repeat([10.0, 20.0], 2).reshape(4, 1)
    exported = export_potentials(pathway, potential, tmp_path / "out.h5")

    assert [a.status for a in pathway._populations[0].axons] == [-3, -1, 0]
    assert exported == [None, 10.0, 20.0]


def test_encap_axon_does_not_shift_next_population(h5_file_2_pathway, tmp_path):
    """The export cursor runs across populations, so a shift would reach pop2."""
    pathway = Pathway(h5_file_2_pathway, simulate_axons_in_encap=False)
    inside_encap = np.zeros(10, dtype=int)
    inside_encap[0] = 1  # pop1/axon0
    pathway.filter_csf_encap(np.zeros(10, dtype=int), inside_encap)

    # axon k overall (pop1: 0-1, pop2: 2-4) holds 10*k
    potential = np.repeat(np.arange(5) * 10.0, 2).reshape(10, 1)
    n = len(potential)
    data = TimeResult(
        time_steps=np.array([0.0]),
        points=np.zeros((n, 3)),
        inside_csf=np.zeros(n, dtype=int),
        inside_encap=np.zeros(n, dtype=int),
        potential=potential,
    )
    with h5py.File(tmp_path / "out.h5", "w") as f:
        pathway._write_file(data, f)
    with h5py.File(tmp_path / "out.h5", "r") as f:
        assert [
            float(f["pop2"][f"axon{i}"]["Potential[V]"][0, 0]) for i in range(3)
        ] == [
            20.0,
            30.0,
            40.0,
        ]


def test_filter_for_geometry_resets_status(h5_file_1_pathway):
    """StimSets prepare the same axons again; an earlier mark must not stick."""
    pathway = Pathway(h5_file_1_pathway, simulate_axons_in_encap=False)
    data = np.array([[0, 0, 0], [1, 1, 1], [2, 2, 2], [3, 3, 3]])
    outside = np.ma.MaskedArray(data, mask=np.zeros_like(data, dtype=bool))
    outside.mask[2:] = True
    pathway.filter_for_geometry(outside)
    pathway.filter_csf_encap(np.zeros(2, dtype=int), np.array([1, 0]))
    assert [axon.status for axon in pathway._populations[0].axons] == [-1, -3]

    pathway.filter_for_geometry(np.ma.MaskedArray(data, mask=np.zeros_like(data)))
    assert [axon.status for axon in pathway._populations[0].axons] == [0, 0]


def test_save_as_nifti(h5_file_1_pathway):
    pathway = Pathway(h5_file_1_pathway)
    with pytest.raises(NotImplementedError):
        pathway.save_as_nifti(np.array([1, 2, 3]), "dummy.nii")


def test_two_populations(h5_file_2_pathway):
    pathway = Pathway(h5_file_2_pathway)
    # Check two populations with correct number of axons exist
    assert pathway.get_population_names() == ["pop1", "pop2"]
    axon_names = pathway.get_axon_names()
    assert axon_names == [["axon0", "axon1"], ["axon0", "axon1", "axon2"]]
    axon_numbers = pathway.get_axon_numbers()
    assert axon_numbers == [2, 3]
