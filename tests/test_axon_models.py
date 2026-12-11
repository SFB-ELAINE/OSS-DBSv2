"""Tests for ossdbs.axon_processing.axon_models module.

Tests cover the AxonMorphology classes and AxonModels class.
"""

import json

import h5py
import numpy as np
import pytest
import scipy.io

# do not test if neuron is not installed
pytest.importorskip("neuron")

from ossdbs.axon_processing.axon_models import (
    AxonModels,
    AxonMorphologyMcNeal1976,
    AxonMorphologyMRG2002,
)
from ossdbs.axon_processing.fibers import AxonInputError


class TestAxonMorphologyMRG2002:
    """Tests for AxonMorphologyMRG2002 class."""

    def test_init_default_not_downsampled(self):
        """Test default initialization is not downsampled."""
        morph = AxonMorphologyMRG2002()
        assert morph.downsampled is False

    def test_init_downsampled(self):
        """Test initialization with downsampled=True."""
        morph = AxonMorphologyMRG2002(downsampled=True)
        assert morph.downsampled is True

    def test_fiber_diam_positive_validation(self):
        """Test that negative fiber diameter raises ValueError."""
        morph = AxonMorphologyMRG2002()
        with pytest.raises(ValueError, match="greater than zero"):
            morph.fiber_diam = -1.0

    def test_fiber_diam_setter_positive(self):
        """Test that positive fiber diameter is accepted."""
        morph = AxonMorphologyMRG2002()
        morph.fiber_diam = 5.7
        assert morph.fiber_diam == 5.7

    def test_n_ranvier_must_be_odd(self):
        """Test that n_Ranvier is adjusted to be odd."""
        morph = AxonMorphologyMRG2002()
        morph.update_axon_morphology(5.7, n_Ranvier=22)
        # 22 is even, should become 21
        assert morph.n_Ranvier == 21

    def test_n_ranvier_odd_stays_same(self):
        """Test that odd n_Ranvier stays the same."""
        morph = AxonMorphologyMRG2002()
        morph.update_axon_morphology(5.7, n_Ranvier=21)
        assert morph.n_Ranvier == 21

    def test_update_axon_morphology_large_fiber(self):
        """Test morphology update for large fiber (>= 5.7 um)."""
        morph = AxonMorphologyMRG2002()
        morph.update_axon_morphology(5.7, n_Ranvier=21)

        assert morph.fiber_diam == 5.7
        assert morph.n_Ranvier == 21
        # Large fiber has 11 compartments per internode
        assert morph.n_comp == 11
        # n_segments = (n_Ranvier - 1) * n_comp + 1
        assert morph.n_segments == (21 - 1) * 11 + 1  # 221

    def test_update_axon_morphology_small_fiber(self):
        """Test morphology update for small fiber (< 5.7 um)."""
        morph = AxonMorphologyMRG2002()
        morph.update_axon_morphology(2.0, n_Ranvier=21)

        assert morph.fiber_diam == 2.0
        assert morph.n_Ranvier == 21
        # Small fiber has 8 compartments per internode
        assert morph.n_comp == 8
        # n_segments = (n_Ranvier - 1) * n_comp + 1
        assert morph.n_segments == (21 - 1) * 8 + 1  # 161

    def test_update_axon_morphology_downsampled_large(self):
        """Test downsampled morphology for large fiber."""
        morph = AxonMorphologyMRG2002(downsampled=True)
        morph.update_axon_morphology(5.7, n_Ranvier=21)

        # Downsampled large fiber has 3 compartments per internode
        assert morph.n_comp == 3
        assert morph.n_segments == (21 - 1) * 3 + 1  # 61

    def test_update_axon_morphology_downsampled_small(self):
        """Test downsampled morphology for small fiber."""
        morph = AxonMorphologyMRG2002(downsampled=True)
        morph.update_axon_morphology(2.0, n_Ranvier=21)

        # Downsampled small fiber has 2 compartments per internode
        assert morph.n_comp == 2
        assert morph.n_segments == (21 - 1) * 2 + 1  # 41

    def test_get_n_comp_large_downsampled(self):
        """Test get_n_comp for large fiber downsampled."""
        morph = AxonMorphologyMRG2002()
        morph.update_axon_morphology(5.7, n_Ranvier=21)
        assert morph.get_n_comp(downsampled=True) == 3
        assert morph.get_n_comp(downsampled=False) == 11

    def test_get_n_comp_small_downsampled(self):
        """Test get_n_comp for small fiber downsampled."""
        morph = AxonMorphologyMRG2002()
        morph.update_axon_morphology(2.0, n_Ranvier=21)
        assert morph.get_n_comp(downsampled=True) == 2
        assert morph.get_n_comp(downsampled=False) == 8

    def test_get_n_segments_downsampled_vs_full(self):
        """Test get_n_segments returns different values for downsampled."""
        morph = AxonMorphologyMRG2002()
        morph.update_axon_morphology(5.7, n_Ranvier=21)

        n_seg_full = morph.get_n_segments(downsampled=False)
        n_seg_ds = morph.get_n_segments(downsampled=True)

        assert n_seg_full == 221
        assert n_seg_ds == 61
        assert n_seg_full > n_seg_ds


class TestGetLocalCompartmentCoords:
    """Tests for get_local_compartment_coords method."""

    def test_large_fiber_full_resolution(self):
        """Test local coords for large fiber at full resolution."""
        morph = AxonMorphologyMRG2002(downsampled=False)
        morph.update_axon_morphology(5.7, n_Ranvier=21)

        loc_coords = morph.get_local_compartment_coords()

        # Should have n_comp - 1 coordinates (10 for large fiber)
        assert loc_coords.shape == (10,)
        # All coordinates should be non-negative (distance from node)
        assert np.all(loc_coords >= 0)
        # Last coordinate should be the largest (farthest from node)
        assert loc_coords[-1] >= loc_coords[0]

    def test_large_fiber_downsampled(self):
        """Test local coords for large fiber downsampled."""
        morph = AxonMorphologyMRG2002(downsampled=True)
        morph.update_axon_morphology(5.7, n_Ranvier=21)

        loc_coords = morph.get_local_compartment_coords()

        # Should have n_comp - 1 = 2 coordinates
        assert loc_coords.shape == (2,)
        # At least the last coordinate should be positive
        assert loc_coords[-1] > 0
        assert loc_coords[1] > loc_coords[0]

    def test_small_fiber_full_resolution(self):
        """Test local coords for small fiber at full resolution."""
        morph = AxonMorphologyMRG2002(downsampled=False)
        morph.update_axon_morphology(2.0, n_Ranvier=21)

        loc_coords = morph.get_local_compartment_coords()

        # Should have n_comp - 1 = 7 coordinates
        assert loc_coords.shape == (7,)
        assert np.all(loc_coords >= 0)

    def test_small_fiber_downsampled(self):
        """Test local coords for small fiber downsampled."""
        morph = AxonMorphologyMRG2002(downsampled=True)
        morph.update_axon_morphology(2.0, n_Ranvier=21)

        loc_coords = morph.get_local_compartment_coords()

        # Should have n_comp - 1 = 1 coordinate
        assert loc_coords.shape == (1,)
        assert loc_coords[0] > 0


class TestAxonMorphologyMcNeal1976:
    """Tests for AxonMorphologyMcNeal1976 class."""

    def test_init_default_not_downsampled(self):
        """Test default initialization is not downsampled."""
        morph = AxonMorphologyMcNeal1976()
        assert morph.downsampled is False

    def test_downsampled_raises_not_implemented(self):
        """Test that setting downsampled=True raises NotImplementedError."""
        with pytest.raises(NotImplementedError, match="Downsampled McNeal1976"):
            AxonMorphologyMcNeal1976(downsampled=True)

    def test_n_comp_is_fixed_at_2(self):
        """Test that n_comp is always 2 for McNeal1976."""
        morph = AxonMorphologyMcNeal1976()
        assert morph.n_comp == 2

    def test_node_step_depends_on_fiber_diam(self):
        """Test that node_step is 0.2 * fiber_diam."""
        morph = AxonMorphologyMcNeal1976()
        morph.update_axon_morphology(10.0, n_Ranvier=21)
        # node_step = fiber_diam * 0.2
        assert morph.node_step == 10.0 * 0.2  # 2.0

    def test_update_axon_morphology(self):
        """Test morphology update for McNeal1976."""
        morph = AxonMorphologyMcNeal1976()
        morph.update_axon_morphology(10.0, n_Ranvier=21)

        assert morph.fiber_diam == 10.0
        assert morph.n_Ranvier == 21
        assert morph.n_comp == 2
        # n_segments = (n_Ranvier - 1) * n_comp + 1
        assert morph.n_segments == (21 - 1) * 2 + 1  # 41

    def test_get_local_compartment_coords(self):
        """Test local coords for McNeal1976."""
        morph = AxonMorphologyMcNeal1976()
        morph.update_axon_morphology(10.0, n_Ranvier=21)

        loc_coords = morph.get_local_compartment_coords()

        # Should have n_comp - 1 = 1 coordinate
        assert loc_coords.shape == (1,)
        # loc_coords[0] = node_step * 0.5 = 2.0 * 0.5 = 1.0
        assert loc_coords[0] == morph.node_step * 0.5

    def test_get_local_compartment_coords_downsampled_raises(self):
        """Test that get_local_compartment_coords with downsampled raises."""
        morph = AxonMorphologyMcNeal1976()
        morph.update_axon_morphology(10.0, n_Ranvier=21)
        # Manually set downsampled to trigger error
        morph._downsampled = True

        with pytest.raises(NotImplementedError, match="Downsampled McNeal1976"):
            morph.get_local_compartment_coords()


class TestAxonModelSetter:
    """Tests for AxonModels.axon_model property setter."""

    def test_axon_model_setter_valid_mrg2002(self, tmp_path):
        """Test that valid MRG2002 model is accepted."""
        # Create minimal json file - pathway_mat_file needs full path with separator
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "MRG2002",
            "combined_h5_file": str(tmp_path / "test.h5"),
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        model = AxonModels(str(tmp_path), 0, str(config_file))
        assert model.axon_model == "MRG2002"

    def test_axon_model_setter_valid_mrg2002_ds(self, tmp_path):
        """Test that valid MRG2002_DS model is accepted."""
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "MRG2002_DS",
            "combined_h5_file": str(tmp_path / "test.h5"),
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        model = AxonModels(str(tmp_path), 0, str(config_file))
        assert model.axon_model == "MRG2002_DS"

    def test_axon_model_setter_valid_mcneal1976(self, tmp_path):
        """Test that valid McNeal1976 model is accepted."""
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "McNeal1976",
            "combined_h5_file": str(tmp_path / "test.h5"),
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        model = AxonModels(str(tmp_path), 0, str(config_file))
        assert model.axon_model == "McNeal1976"

    def test_axon_model_setter_invalid_model_raises(self, tmp_path):
        """Test that invalid model raises ValueError."""
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "InvalidModel",
            "combined_h5_file": str(tmp_path / "test.h5"),
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        with pytest.raises(ValueError, match="NEURON model is not valid"):
            AxonModels(str(tmp_path), 0, str(config_file))


class TestAxonModelsInit:
    """Tests for AxonModels initialization."""

    def test_stim_dir_must_exist(self, tmp_path):
        """Test that stim_dir must be an existing directory."""
        with pytest.raises(ValueError, match="does not exist"):
            AxonModels("/nonexistent/path", 0, "config.json")

    def test_hemis_idx_must_be_0_or_1(self, tmp_path):
        """Test that hemis_idx must be 0 or 1."""
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "MRG2002",
            "combined_h5_file": str(tmp_path / "test.h5"),
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        with pytest.raises(ValueError, match="0 or 1"):
            AxonModels(str(tmp_path), 2, str(config_file))

    def test_hemis_idx_0_sets_rh_folder(self, tmp_path):
        """Test that hemis_idx=0 sets right hemisphere folder."""
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "MRG2002",
            "combined_h5_file": str(tmp_path / "test.h5"),
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        model = AxonModels(str(tmp_path), 0, str(config_file))
        assert model.oss_sim_folder == "OSS_sim_files_rh"

    def test_hemis_idx_1_sets_lh_folder(self, tmp_path):
        """Test that hemis_idx=1 sets left hemisphere folder."""
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "MRG2002",
            "combined_h5_file": str(tmp_path / "test.h5"),
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        model = AxonModels(str(tmp_path), 1, str(config_file))
        assert model.oss_sim_folder == "OSS_sim_files_lh"

    def test_unsupported_file_format_raises(self, tmp_path):
        """Test that unsupported file format raises NotImplementedError."""
        txt_file = tmp_path / "config.txt"
        txt_file.write_text("invalid content")

        with pytest.raises(NotImplementedError, match="Unsupported input format"):
            AxonModels(str(tmp_path), 0, str(txt_file))


class TestCombinedH5File:
    """Tests for combined_h5_file property."""

    def test_h5_extension_added_if_missing(self, tmp_path):
        """Test that .h5 extension is added if missing."""
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "MRG2002",
            "combined_h5_file": str(tmp_path / "test"),  # No .h5
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        model = AxonModels(str(tmp_path), 0, str(config_file))
        assert model.combined_h5_file.endswith(".h5")

    def test_h5_extension_not_duplicated(self, tmp_path):
        """Test that .h5 extension is not duplicated if present."""
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "MRG2002",
            "combined_h5_file": str(tmp_path / "test.h5"),
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        model = AxonModels(str(tmp_path), 0, str(config_file))
        assert model.combined_h5_file == str(tmp_path / "test.h5")
        assert not model.combined_h5_file.endswith(".h5.h5")


class TestSelectAxonMorphologyModel:
    """Tests for _select_axon_morphology_model method."""

    def test_selects_mrg2002_for_mrg2002(self, tmp_path):
        """Test that MRG2002 model type selects AxonMorphologyMRG2002."""
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "MRG2002",
            "combined_h5_file": str(tmp_path / "test.h5"),
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        model = AxonModels(str(tmp_path), 0, str(config_file))
        morph = model._select_axon_morphology_model()

        assert isinstance(morph, AxonMorphologyMRG2002)
        assert morph.downsampled is False

    def test_selects_mrg2002_ds_for_mrg2002_ds(self, tmp_path):
        """Test that MRG2002_DS model type selects downsampled MRG2002."""
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "MRG2002_DS",
            "combined_h5_file": str(tmp_path / "test.h5"),
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        model = AxonModels(str(tmp_path), 0, str(config_file))
        morph = model._select_axon_morphology_model()

        assert isinstance(morph, AxonMorphologyMRG2002)
        assert morph.downsampled is True

    def test_selects_mcneal1976_for_mcneal1976(self, tmp_path):
        """Test that McNeal1976 model type selects AxonMorphologyMcNeal1976."""
        config = {
            "pathway_mat_file": [str(tmp_path / "test.mat")],
            "axon_diams_all": [5.7],
            "axon_lengths_all": [20.0],
            "centering_coordinates": [[0, 0, 0]],
            "axon_model": "McNeal1976",
            "combined_h5_file": str(tmp_path / "test.h5"),
        }
        config_file = tmp_path / "config.json"
        with open(config_file, "w") as f:
            json.dump(config, f)

        model = AxonModels(str(tmp_path), 0, str(config_file))
        morph = model._select_axon_morphology_model()

        assert isinstance(morph, AxonMorphologyMcNeal1976)


def _straight_fibers(x_offsets, length=30.0, step=0.5, ids=None):
    """Lead-DBS fields for straight fibers along z, centered at z=0."""
    n_points = int(length / step) + 1
    z = np.linspace(-length / 2, length / 2, n_points)
    if ids is None:
        ids = np.arange(1, len(x_offsets) + 1)
    points = [
        np.column_stack([np.full(n_points, x), np.zeros(n_points), z])
        for x in x_offsets
    ]
    idx = np.full(len(x_offsets), n_points)
    fibers = np.column_stack([np.vstack(points), np.repeat(ids, idx)])
    return {"fibers": fibers, "idx": idx[:, None], "origNum": 10 * len(x_offsets)}


class TestConvertFibersToAxons:
    """End-to-end tests for AxonModels.convert_fibers_to_axons."""

    def _run(self, tmp_path, **config):
        settings = {
            "axon_diams_all": [3.0],
            "axon_lengths_all": [10.0],
            "centering_coordinates": [[0.0, 0.0, 0.0]],
            "axon_model": "McNeal1976",
            "combined_h5_file": str(tmp_path / "Allocated_axons.h5"),
        }
        settings.update(config)
        config_file = tmp_path / "config.json"
        config_file.write_text(json.dumps(settings))
        model = AxonModels(str(tmp_path), 0, str(config_file))
        model.convert_fibers_to_axons()
        return json.loads((tmp_path / "Allocated_axons_parameters.json").read_text())

    def test_single_pathway(self, tmp_path):
        scipy.io.savemat(tmp_path / "tract.mat", _straight_fibers([0.0, 1.0, 2.0]))

        params = self._run(tmp_path, pathway_mat_file=[str(tmp_path / "tract.mat")])

        assert params["N_seeded_neurons"] == [3]
        assert params["N_orig_neurons"] == [30]
        with h5py.File(tmp_path / "Allocated_axons.h5") as file:
            assert list(file) == ["tract"]
            assert sorted(file["tract"]) == ["axon0", "axon1", "axon2"]
            assert [file["tract"][f"axon{i}"].attrs["inx"] for i in range(3)] == [
                1,
                2,
                3,
            ]

    def test_multiple_pathways_in_one_file(self, tmp_path):
        scipy.io.savemat(
            tmp_path / "tracts.mat",
            {
                "DRTT": _straight_fibers([0.0, 1.0]),
                "BA6": _straight_fibers([2.0]),
                "empty": {"fibers": np.empty((0, 0)), "idx": np.empty((0, 0))},
            },
        )

        params = self._run(
            tmp_path,
            pathway_mat_file=[str(tmp_path / "tracts.mat")],
            projection_names=["DRTT", "empty", "BA6"],
            axon_diams_all=[3.0, 3.0, 5.7],
            axon_lengths_all=[10.0, 10.0, 15.0],
            connectome_name="Multi-Tract: Test",
        )

        # the empty pathway is left out
        assert params["N_seeded_neurons"] == [2, 1]
        assert params["axon_diams"] == [3.0, 5.7]
        with h5py.File(tmp_path / "Allocated_axons.h5") as file:
            assert sorted(file) == ["BA6", "DRTT"]

    def test_one_file_per_pathway(self, tmp_path):
        scipy.io.savemat(tmp_path / "a.mat", _straight_fibers([0.0, 1.0]))
        scipy.io.savemat(tmp_path / "b.mat", _straight_fibers([2.0]))

        params = self._run(
            tmp_path,
            pathway_mat_file=[str(tmp_path / "a.mat"), str(tmp_path / "b.mat")],
            axon_diams_all=[3.0, 3.0],
            axon_lengths_all=[10.0, 10.0],
        )

        assert params["N_seeded_neurons"] == [2, 1]
        with h5py.File(tmp_path / "Allocated_axons.h5") as file:
            assert sorted(file) == ["a", "b"]

    def test_short_fibers_skipped_and_ids_kept(self, tmp_path):
        fields = _straight_fibers([0.0, 1.0, 2.0], ids=[4, 7, 9])
        # shorten the middle fiber to 5 mm, shorter than the 10 mm axon
        n_points = int(fields["idx"][0, 0])
        keep = np.ones(len(fields["fibers"]), dtype=bool)
        keep[n_points + 11 : 2 * n_points] = False
        fields["fibers"] = fields["fibers"][keep]
        fields["idx"][1, 0] = 11
        scipy.io.savemat(tmp_path / "tract.mat", fields)

        params = self._run(tmp_path, pathway_mat_file=[str(tmp_path / "tract.mat")])

        assert params["N_seeded_neurons"] == [2]
        with h5py.File(tmp_path / "Allocated_axons.h5") as file:
            assert [file["tract"][f"axon{i}"].attrs["inx"] for i in range(2)] == [
                4,
                9,
            ]

    def test_rerun_overwrites_output(self, tmp_path):
        scipy.io.savemat(tmp_path / "tract.mat", _straight_fibers([0.0, 1.0]))

        self._run(tmp_path, pathway_mat_file=[str(tmp_path / "tract.mat")])
        params = self._run(tmp_path, pathway_mat_file=[str(tmp_path / "tract.mat")])

        assert params["N_seeded_neurons"] == [2]
        with h5py.File(tmp_path / "Allocated_axons.h5") as file:
            assert sorted(file["tract"]) == ["axon0", "axon1"]

    def test_invalid_fiber_file_writes_nothing(self, tmp_path):
        fields = _straight_fibers([0.0])
        del fields["idx"]
        scipy.io.savemat(tmp_path / "tract.mat", fields)

        with pytest.raises(AxonInputError, match="'idx'"):
            self._run(tmp_path, pathway_mat_file=[str(tmp_path / "tract.mat")])
        assert not (tmp_path / "Allocated_axons.h5").exists()

    def test_number_of_files_must_match_pathways(self, tmp_path):
        for name in ("a", "b"):
            scipy.io.savemat(tmp_path / f"{name}.mat", _straight_fibers([0.0]))

        with pytest.raises(AxonInputError, match="one file per pathway"):
            self._run(
                tmp_path,
                pathway_mat_file=[str(tmp_path / "a.mat"), str(tmp_path / "b.mat")],
                projection_names=["a", "b", "c"],
                axon_diams_all=[3.0, 3.0, 3.0],
                axon_lengths_all=[10.0, 10.0, 10.0],
            )

    def test_one_diameter_per_pathway_required(self, tmp_path):
        scipy.io.savemat(tmp_path / "tract.mat", _straight_fibers([0.0]))

        with pytest.raises(AxonInputError, match="One diameter and one length"):
            self._run(
                tmp_path,
                pathway_mat_file=[str(tmp_path / "tract.mat")],
                axon_diams_all=[3.0, 5.7],
            )


def _matlab_char(parent, name, text):
    """Character array as stored by MATLAB in v7.3 files."""
    dataset = parent.create_dataset(
        name, data=np.array([[ord(c)] for c in text], dtype=np.uint16)
    )
    dataset.attrs["MATLAB_class"] = np.bytes_("char")
    return dataset


def _write_leaddbs_parameters(
    path, connectome, tract_names=(), stimsets=False, n_tracts=None
):
    """Write a minimal oss-dbs_parameters.mat (v7.3) as Lead-DBS does.

    Only the fields read by AxonModels are written: the settings struct with
    neuronModel, connectome, connectomeTractNames (cell), stimSetMode,
    Phi_vector (2 x n_contacts, right hemisphere first), contactLocation
    (cell with one n_contacts x 3 array per hemisphere), axonLength and
    fiberDiameter (one entry per pathway).
    MATLAB stores arrays column-major, so all arrays are transposed.

    Returns the contact coordinates of the right hemisphere.
    """
    n_tracts = n_tracts if n_tracts is not None else max(len(tract_names), 1)
    contacts = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 2.0], [0.0, 0.0, 4.0]])
    with h5py.File(path, "w", userblock_size=512) as file:
        refs = file.create_group("#refs#")
        settings = file.create_group("settings")
        settings.attrs["MATLAB_class"] = np.bytes_("struct")
        _matlab_char(settings, "neuronModel", "McNeal1976")
        _matlab_char(settings, "connectome", connectome)

        name_refs = [
            _matlab_char(refs, f"tract{i}", name).ref
            for i, name in enumerate(tract_names)
        ]
        dataset = settings.create_dataset(
            "connectomeTractNames",
            data=np.array([name_refs], dtype=h5py.ref_dtype).reshape(1, -1),
        )
        dataset.attrs["MATLAB_class"] = np.bytes_("cell")

        location_refs = []
        for hemi, sign in (("rh", 1.0), ("lh", -1.0)):
            refs.create_dataset(f"loc_{hemi}", data=(sign * contacts).T)
            location_refs.append([refs[f"loc_{hemi}"].ref])
        dataset = settings.create_dataset(
            "contactLocation", data=np.array(location_refs, dtype=h5py.ref_dtype)
        )
        dataset.attrs["MATLAB_class"] = np.bytes_("cell")

        settings.create_dataset("stimSetMode", data=np.array([[float(stimsets)]]))
        # right hemisphere: contact 1 active; left hemisphere: no stimulation
        phi_vector = np.array([[np.nan, -1.0, 0.0], [np.nan, np.nan, np.nan]])
        settings.create_dataset("Phi_vector", data=phi_vector.T)
        settings.create_dataset("axonLength", data=np.full((1, n_tracts), 10.0))
        settings.create_dataset("fiberDiameter", data=np.full((1, n_tracts), 3.0))
    return contacts


class TestImportLeadDBS:
    """Tests for reading oss-dbs_parameters.mat written by Lead-DBS."""

    @pytest.mark.parametrize(
        "connectome_folder",
        ["PetersenLUIC", "DBS Tractography Atlas v2.1 (Rajamani 2024)"],
    )
    def test_multitract_connectome_folder(self, tmp_path, connectome_folder):
        _write_leaddbs_parameters(
            tmp_path / "oss-dbs_parameters.mat",
            f"Multi-Tract: {connectome_folder}",
            ["DRTT", "BA6"],
        )

        model = AxonModels(str(tmp_path), 0, str(tmp_path / "oss-dbs_parameters.mat"))

        assert model.pathway_mat_file == [
            str(tmp_path / connectome_folder / "data1.mat")
        ]
        assert model.projection_names == ["DRTT", "BA6"]

    def test_connectome_folder_with_spaces(self, tmp_path):
        name = "HCP 32 MGH (Horn 2017)"
        _write_leaddbs_parameters(tmp_path / "oss-dbs_parameters.mat", name)

        model = AxonModels(str(tmp_path), 1, str(tmp_path / "oss-dbs_parameters.mat"))

        assert model.pathway_mat_file == [str(tmp_path / name / "data2.mat")]
        assert model.projection_names == ["default"]

    def test_active_contacts_center_axons(self, tmp_path):
        contacts = _write_leaddbs_parameters(
            tmp_path / "oss-dbs_parameters.mat", "MyConnectome"
        )

        model = AxonModels(str(tmp_path), 0, str(tmp_path / "oss-dbs_parameters.mat"))

        np.testing.assert_array_equal(model.centering_coordinates, [contacts[1]])

    @pytest.mark.parametrize(
        ("rows", "active_contacts"),
        [
            (["nan,-1.0,0.0"], [1]),
            (["nan,-1.0,0.0", "0.0,0.0,2.0"], [1, 2]),
        ],
    )
    def test_stimsets_protocols(self, tmp_path, rows, active_contacts):
        contacts = _write_leaddbs_parameters(
            tmp_path / "oss-dbs_parameters.mat", "MyConnectome", stimsets=True
        )
        (tmp_path / "OSS_sim_files_rh").mkdir()
        (tmp_path / "OSS_sim_files_rh" / "Current_protocols_0.csv").write_text(
            "Contact_0,Contact_1,Contact_2\n" + "\n".join(rows) + "\n"
        )

        model = AxonModels(str(tmp_path), 0, str(tmp_path / "oss-dbs_parameters.mat"))

        np.testing.assert_array_equal(
            model.centering_coordinates, contacts[active_contacts]
        )

    def test_allocation_from_leaddbs_multitract(self, tmp_path):
        """Lead-DBS route end to end, with a connectome name containing spaces."""
        connectome_folder = "DBS Tractography Atlas v2.1 (Rajamani 2024)"
        _write_leaddbs_parameters(
            tmp_path / "oss-dbs_parameters.mat",
            f"Multi-Tract: {connectome_folder}",
            ["DRTT", "BA6"],
        )
        (tmp_path / connectome_folder).mkdir()
        (tmp_path / "OSS_sim_files_rh").mkdir()
        scipy.io.savemat(
            tmp_path / connectome_folder / "data1.mat",
            {"DRTT": _straight_fibers([0.0, 1.0]), "BA6": _straight_fibers([2.0])},
        )

        model = AxonModels(str(tmp_path), 0, str(tmp_path / "oss-dbs_parameters.mat"))
        model.convert_fibers_to_axons()

        output = tmp_path / "OSS_sim_files_rh"
        params = json.loads((output / "Allocated_axons_parameters.json").read_text())
        assert params["N_seeded_neurons"] == [2, 1]
        assert params["connectome_name"] == f"Multi-Tract: {connectome_folder}"
        with h5py.File(output / "Allocated_axons.h5") as file:
            assert sorted(file) == ["BA6", "DRTT"]
