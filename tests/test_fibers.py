"""Tests for ossdbs.axon_processing.fibers.

MAT-files are created in the tests. MATLAB v7.3 files are written with h5py
using the same layout as MATLAB (reversed dimensions, char arrays as uint16,
empty arrays marked by the ``MATLAB_empty`` attribute, structs as groups).
Older MAT-files are written with scipy.
"""

import h5py
import numpy as np
import pytest
import scipy.io

pytest.importorskip("neuron")

from ossdbs.axon_processing.fibers import (
    AxonInputError,
    FiberBundle,
    read_leaddbs_fibers,
)
from ossdbs.axon_processing.utilities import convert_fibers_to_streamlines

# --------------------------------------------------------------------------
# helpers


def _write_v73(path, variables):
    """Write variables like MATLAB's save(..., '-v7.3')."""
    with h5py.File(path, "w", userblock_size=512) as file:
        for name, value in variables.items():
            _write_v73_node(file, name, value)


def _write_v73_node(parent, name, value):
    if isinstance(value, dict):
        group = parent.create_group(name)
        group.attrs["MATLAB_class"] = np.bytes_("struct")
        for key, item in value.items():
            _write_v73_node(group, key, item)
    elif isinstance(value, str):
        codes = np.array([[ord(c)] for c in value], dtype=np.uint16)
        dataset = parent.create_dataset(name, data=codes)
        dataset.attrs["MATLAB_class"] = np.bytes_("char")
    else:
        array = np.asarray(value, dtype=float)
        if array.size == 0:
            dataset = parent.create_dataset(name, data=np.zeros(2, dtype=np.uint64))
            dataset.attrs["MATLAB_empty"] = np.uint8(1)
        else:
            dataset = parent.create_dataset(name, data=np.atleast_2d(array).T)
        dataset.attrs["MATLAB_class"] = np.bytes_("double")


def _write_v5(path, variables):
    scipy.io.savemat(path, variables)


WRITERS = {"v73": _write_v73, "v5": _write_v5}


def _make_pathway(lengths, ids=None, fifth_column=True, orig_num=None, seed=0):
    """Pathway fields as written by Lead-DBS (ea_prepare_fibers)."""
    rng = np.random.default_rng(seed)
    lengths = np.asarray(lengths)
    if ids is None:
        ids = np.arange(1, len(lengths) + 1)
    points = rng.uniform(-20.0, 20.0, size=(lengths.sum(), 3))
    columns = [points, np.repeat(ids, lengths)[:, None]]
    if fifth_column:
        columns.append(np.repeat(np.asarray(ids) * 10, lengths)[:, None])
    fields = {"fibers": np.hstack(columns), "idx": lengths[:, None].astype(float)}
    if orig_num is not None:
        fields["origNum"] = orig_num
    return fields


def _streamline(n=2):
    return np.column_stack([np.zeros(n), np.zeros(n), np.arange(n, dtype=float)])


# --------------------------------------------------------------------------
# FiberBundle


class TestFiberBundle:
    def test_valid_bundle(self):
        bundle = FiberBundle("tract", [_streamline(2), _streamline(5)], [3, 7], 10)
        assert bundle.n_streamlines == 2
        assert bundle.orig_count == 10
        np.testing.assert_array_equal(bundle.ids, [3, 7])

    def test_empty_bundle_is_valid(self):
        bundle = FiberBundle("tract", [], np.empty(0, dtype=int), 0)
        assert bundle.n_streamlines == 0

    def test_coordinate_dtype_is_kept(self):
        streamline = _streamline(3).astype(np.float32)
        bundle = FiberBundle("tract", [streamline], [1], 1)
        assert bundle.streamlines[0].dtype == np.float32

    def test_whole_float_ids_become_integers(self):
        bundle = FiberBundle("tract", [_streamline(), _streamline()], [1.0, 2.0], 2)
        assert bundle.ids.dtype.kind == "i"
        np.testing.assert_array_equal(bundle.ids, [1, 2])

    def test_is_value_error(self):
        assert issubclass(AxonInputError, ValueError)

    @pytest.mark.parametrize("name", ["", None, "a/b"])
    def test_invalid_name(self, name):
        with pytest.raises(AxonInputError):
            FiberBundle(name, [_streamline()], [1], 1)

    @pytest.mark.parametrize(
        "streamline",
        [
            np.zeros((4, 2)),  # wrong number of columns
            np.zeros(6),  # not two-dimensional
            np.zeros((1, 3)),  # single point
            np.array([[0.0, 0.0, 0.0], [np.nan, 0.0, 1.0]]),  # not finite
            np.array([["a", "b", "c"], ["d", "e", "f"]]),  # not numeric
        ],
    )
    def test_invalid_streamline(self, streamline):
        with pytest.raises(AxonInputError, match="position 0"):
            FiberBundle("tract", [streamline], [1], 1)

    def test_number_of_ids_must_match(self):
        with pytest.raises(AxonInputError, match="one id per fiber"):
            FiberBundle("tract", [_streamline(), _streamline()], [1], 2)

    def test_ids_must_be_unique(self):
        with pytest.raises(AxonInputError, match="unique, duplicated: 4"):
            FiberBundle("tract", [_streamline(), _streamline()], [4, 4], 2)

    def test_fractional_ids_rejected(self):
        with pytest.raises(AxonInputError, match="whole numbers"):
            FiberBundle("tract", [_streamline()], [1.5], 1)

    def test_non_numeric_ids_rejected(self):
        with pytest.raises(AxonInputError, match="integers"):
            FiberBundle("tract", [_streamline()], ["1"], 1)

    def test_orig_count_smaller_than_fibers(self):
        with pytest.raises(AxonInputError, match="orig_count"):
            FiberBundle("tract", [_streamline(), _streamline()], [1, 2], 1)

    @pytest.mark.parametrize("orig_count", [2.0, True, "2"])
    def test_orig_count_must_be_integer(self, orig_count):
        with pytest.raises(AxonInputError, match="orig_count"):
            FiberBundle("tract", [_streamline()], [1], orig_count)


# --------------------------------------------------------------------------
# read_leaddbs_fibers


@pytest.fixture(params=["v73", "v5"])
def write_mat(request):
    return WRITERS[request.param]


class TestReadSinglePathway:
    def test_lead_dbs_layout(self, tmp_path, write_mat):
        fields = _make_pathway([3, 4, 2], orig_num=50)
        write_mat(tmp_path / "data1.mat", fields)

        (bundle,) = read_leaddbs_fibers(tmp_path / "data1.mat")

        assert bundle.name == "data1"
        assert bundle.orig_count == 50
        np.testing.assert_array_equal(bundle.ids, [1, 2, 3])
        assert [len(s) for s in bundle.streamlines] == [3, 4, 2]
        np.testing.assert_allclose(
            np.vstack(bundle.streamlines), fields["fibers"][:, :3]
        )

    def test_four_columns(self, tmp_path, write_mat):
        write_mat(tmp_path / "f.mat", _make_pathway([2, 3], fifth_column=False))
        (bundle,) = read_leaddbs_fibers(tmp_path / "f.mat")
        np.testing.assert_array_equal(bundle.ids, [1, 2])

    def test_name_given(self, tmp_path, write_mat):
        write_mat(tmp_path / "f.mat", _make_pathway([2]))
        (bundle,) = read_leaddbs_fibers(tmp_path / "f.mat", names="default")
        assert bundle.name == "default"

    def test_too_many_names(self, tmp_path, write_mat):
        write_mat(tmp_path / "f.mat", _make_pathway([2]))
        with pytest.raises(AxonInputError, match="single pathway"):
            read_leaddbs_fibers(tmp_path / "f.mat", names=["a", "b"])

    def test_ids_with_gaps_are_kept(self, tmp_path, write_mat):
        write_mat(tmp_path / "f.mat", _make_pathway([2, 3, 2], ids=[2, 5, 9]))
        (bundle,) = read_leaddbs_fibers(tmp_path / "f.mat")
        np.testing.assert_array_equal(bundle.ids, [2, 5, 9])
        assert [len(s) for s in bundle.streamlines] == [2, 3, 2]

    @pytest.mark.parametrize("n_points", [4, 5])
    def test_fiber_with_four_or_five_points(self, tmp_path, write_mat, n_points):
        # a single fiber with 4 or 5 points gives a square fibers array
        write_mat(tmp_path / "f.mat", _make_pathway([n_points], fifth_column=False))
        (bundle,) = read_leaddbs_fibers(tmp_path / "f.mat")
        assert bundle.streamlines[0].shape == (n_points, 3)

    def test_idx_as_row_vector(self, tmp_path, write_mat):
        fields = _make_pathway([2, 3])
        fields["idx"] = fields["idx"].T
        write_mat(tmp_path / "f.mat", fields)
        (bundle,) = read_leaddbs_fibers(tmp_path / "f.mat")
        assert [len(s) for s in bundle.streamlines] == [2, 3]

    def test_missing_orig_num_falls_back(self, tmp_path, write_mat, caplog):
        write_mat(tmp_path / "f.mat", _make_pathway([2, 3]))
        (bundle,) = read_leaddbs_fibers(tmp_path / "f.mat")
        assert bundle.orig_count == 2
        assert "'origNum' is missing" in caplog.text

    def test_voxmm_mm_accepted(self, tmp_path, write_mat):
        fields = _make_pathway([2])
        fields["voxmm"] = "mm"
        write_mat(tmp_path / "f.mat", fields)
        assert read_leaddbs_fibers(tmp_path / "f.mat")[0].n_streamlines == 1

    def test_voxmm_vox_rejected(self, tmp_path, write_mat):
        fields = _make_pathway([2])
        fields["voxmm"] = "vox"
        write_mat(tmp_path / "f.mat", fields)
        with pytest.raises(AxonInputError, match="'voxmm' is 'vox'"):
            read_leaddbs_fibers(tmp_path / "f.mat")

    def test_missing_idx_rejected(self, tmp_path, write_mat):
        fields = _make_pathway([2, 3])
        del fields["idx"]
        write_mat(tmp_path / "f.mat", fields)
        with pytest.raises(AxonInputError, match=r"'idx'.*missing"):
            read_leaddbs_fibers(tmp_path / "f.mat")

    def test_idx_sum_mismatch(self, tmp_path, write_mat):
        fields = _make_pathway([2, 3])
        fields["idx"] = np.array([[2.0], [2.0]])
        write_mat(tmp_path / "f.mat", fields)
        with pytest.raises(AxonInputError, match=r"sum of 'idx' \(4\).*\(5\)"):
            read_leaddbs_fibers(tmp_path / "f.mat")

    @pytest.mark.parametrize("idx", [[[2.5], [2.5]], [[0.0], [5.0]]])
    def test_idx_invalid_values(self, tmp_path, write_mat, idx):
        fields = _make_pathway([2, 3])
        fields["idx"] = np.array(idx)
        write_mat(tmp_path / "f.mat", fields)
        with pytest.raises(AxonInputError, match="positive whole numbers"):
            read_leaddbs_fibers(tmp_path / "f.mat")

    def test_id_changes_within_fiber(self, tmp_path, write_mat):
        fields = _make_pathway([2, 3])
        fields["fibers"][3, 3] = 7.0  # second point of the second fiber
        write_mat(tmp_path / "f.mat", fields)
        with pytest.raises(AxonInputError, match="changes within fiber at position 1"):
            read_leaddbs_fibers(tmp_path / "f.mat")

    def test_duplicate_ids_rejected(self, tmp_path, write_mat):
        write_mat(tmp_path / "f.mat", _make_pathway([2, 3], ids=[4, 4]))
        with pytest.raises(AxonInputError, match=r"f\.mat.*unique"):
            read_leaddbs_fibers(tmp_path / "f.mat")

    def test_single_point_fiber_rejected(self, tmp_path, write_mat):
        write_mat(tmp_path / "f.mat", _make_pathway([2, 1]))
        with pytest.raises(AxonInputError, match="position 1 has 1 point"):
            read_leaddbs_fibers(tmp_path / "f.mat")

    def test_wrong_number_of_columns(self, tmp_path, write_mat):
        fields = _make_pathway([2, 3])
        fields["fibers"] = fields["fibers"][:, :3]
        write_mat(tmp_path / "f.mat", fields)
        with pytest.raises(AxonInputError, match="'fibers' must have shape"):
            read_leaddbs_fibers(tmp_path / "f.mat")

    def test_python_orientation_in_hdf5_gets_hint(self, tmp_path):
        fields = _make_pathway([3, 4])
        with h5py.File(tmp_path / "f.mat", "w") as file:
            file["fibers"] = fields["fibers"]  # (n_points, 5), not transposed
            file["idx"] = fields["idx"].T
        with pytest.raises(AxonInputError, match="seems to be transposed"):
            read_leaddbs_fibers(tmp_path / "f.mat")

    def test_empty_pathway(self, tmp_path, write_mat):
        write_mat(tmp_path / "f.mat", {"fibers": np.empty((0, 0)), "idx": []})
        (bundle,) = read_leaddbs_fibers(tmp_path / "f.mat")
        assert bundle.n_streamlines == 0
        assert bundle.orig_count == 0

    def test_only_fibers_empty(self, tmp_path, write_mat):
        write_mat(tmp_path / "f.mat", {"fibers": np.empty((0, 0)), "idx": [[2.0]]})
        with pytest.raises(AxonInputError, match="both be empty"):
            read_leaddbs_fibers(tmp_path / "f.mat")


class TestReadMultiplePathways:
    def _write(self, path, write_mat):
        data = {
            "DRTT": _make_pathway([3, 2], orig_num=100, seed=1),
            "BA6": _make_pathway([2, 2, 4], orig_num=30, seed=2),
            # empty hemisphere as written by Lead-DBS: no origNum
            "BA8": {"fibers": np.empty((0, 0)), "idx": np.empty((0, 0))},
        }
        write_mat(path, data)
        return data

    def test_all_pathways(self, tmp_path, write_mat):
        data = self._write(tmp_path / "data2.mat", write_mat)
        bundles = {b.name: b for b in read_leaddbs_fibers(tmp_path / "data2.mat")}

        assert set(bundles) == {"DRTT", "BA6", "BA8"}
        assert bundles["DRTT"].orig_count == 100
        assert bundles["BA6"].n_streamlines == 3
        assert bundles["BA8"].n_streamlines == 0
        np.testing.assert_allclose(
            np.vstack(bundles["BA6"].streamlines), data["BA6"]["fibers"][:, :3]
        )

    def test_selected_pathways_in_given_order(self, tmp_path, write_mat):
        self._write(tmp_path / "data2.mat", write_mat)
        bundles = read_leaddbs_fibers(tmp_path / "data2.mat", names=["DRTT", "BA6"])
        assert [b.name for b in bundles] == ["DRTT", "BA6"]

    def test_missing_pathway(self, tmp_path, write_mat):
        self._write(tmp_path / "data2.mat", write_mat)
        with pytest.raises(AxonInputError, match=r"\['GPe'\] not found.*Available"):
            read_leaddbs_fibers(tmp_path / "data2.mat", names=["DRTT", "GPe"])

    def test_error_names_pathway(self, tmp_path, write_mat):
        data = {"DRTT": _make_pathway([3, 2])}
        del data["DRTT"]["idx"]
        write_mat(tmp_path / "data1.mat", data)
        with pytest.raises(AxonInputError, match=r"data1\.mat \[DRTT\]"):
            read_leaddbs_fibers(tmp_path / "data1.mat")


class TestReadFileErrors:
    def test_file_not_found(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            read_leaddbs_fibers(tmp_path / "missing.mat")

    def test_not_a_mat_file(self, tmp_path):
        (tmp_path / "f.mat").write_text("not a MAT-file")
        with pytest.raises(AxonInputError, match="cannot be read"):
            read_leaddbs_fibers(tmp_path / "f.mat")

    def test_no_fibers(self, tmp_path, write_mat):
        write_mat(tmp_path / "f.mat", {"something": [[1.0]]})
        with pytest.raises(AxonInputError, match="no fibers found"):
            read_leaddbs_fibers(tmp_path / "f.mat")


class TestDocumentedExample:
    def test_python_example_from_docs(self, tmp_path):
        """The example in docs/axon_models.rst must produce a valid file."""
        streamlines = [
            np.array([[0.0, 0.0, 0.0], [0.0, 0.5, 1.0], [0.0, 1.0, 2.0]]),
            np.array([[1.0, 0.0, 0.0], [1.0, 0.0, 1.5]]),
        ]
        idx = np.array([len(s) for s in streamlines])
        ids = np.repeat(np.arange(1, len(streamlines) + 1), idx)
        fibers = np.column_stack([np.vstack(streamlines), ids])
        scipy.io.savemat(
            tmp_path / "my_tract.mat",
            {"fibers": fibers, "idx": idx[:, None], "origNum": 2, "voxmm": "mm"},
        )

        (bundle,) = read_leaddbs_fibers(tmp_path / "my_tract.mat")
        assert bundle.name == "my_tract"
        for read, written in zip(bundle.streamlines, streamlines, strict=True):
            np.testing.assert_allclose(read, written)


class TestRegressionAgainstCurrentReader:
    def test_same_result_as_convert_fibers_to_streamlines(self, tmp_path):
        """Lead-DBS files give the same fibers and ids as the existing code."""
        fields = _make_pathway([5, 3, 8, 2], orig_num=10)
        _write_v73(tmp_path / "data1.mat", fields)

        with h5py.File(tmp_path / "data1.mat", "r") as file:
            old_streamlines, old_ids = convert_fibers_to_streamlines(file["fibers"][:])
        (bundle,) = read_leaddbs_fibers(tmp_path / "data1.mat")

        np.testing.assert_array_equal(bundle.ids, old_ids)
        assert len(bundle.streamlines) == len(old_streamlines)
        for new, old in zip(bundle.streamlines, old_streamlines, strict=True):
            np.testing.assert_allclose(new, old)
