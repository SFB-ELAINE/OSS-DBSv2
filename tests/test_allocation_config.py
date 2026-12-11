"""Tests for ossdbs.axon_processing.allocation_config."""

import json
import logging

import h5py
import numpy as np
import pytest
import scipy.io

pytest.importorskip("neuron")

from ossdbs.axon_processing.allocation_config import (
    AxonAllocationConfig,
    PathwaySettings,
    read_allocation_config,
    read_custom_config,
    read_leaddbs_config,
)
from ossdbs.axon_processing.axon_default_MRG2002 import MRG2002_FIBER_DIAMETERS
from ossdbs.axon_processing.fibers import AxonInputError
from tests.matlab_files import (
    CONTACTS,
    PHI_VECTOR,
    write_leaddbs_parameters,
    write_stim_protocols,
)


def _config(**changes):
    """Valid settings with the given changes."""
    settings = {
        "fiber_files": ["tract.mat"],
        "pathways": [PathwaySettings("tract", 5.7, 10.0)],
        "axon_model": "MRG2002",
        "centering_coordinates": [[0.0, 0.0, 0.0]],
        "output_file": "out/Allocated_axons.h5",
    }
    settings.update(changes)
    return AxonAllocationConfig(**settings)


class TestAxonAllocationConfig:
    """Validation in AxonAllocationConfig."""

    def test_valid(self):
        config = _config()
        assert config.fiber_files == ["tract.mat"]
        assert config.pathways == [PathwaySettings("tract", 5.7, 10.0)]
        assert config.connectome_name == "MyTracts"
        assert config.output_directory == "out"
        np.testing.assert_array_equal(config.centering_coordinates, [[0, 0, 0]])
        assert config.centering_coordinates.dtype == float

    @pytest.mark.parametrize("model", ["MRG2002", "MRG2002_DS", "McNeal1976"])
    def test_axon_models(self, model):
        assert _config(axon_model=model).axon_model == model

    @pytest.mark.parametrize("model", ["mrg2002", "Hodgkin", "", None])
    def test_invalid_axon_model(self, model):
        with pytest.raises(AxonInputError, match="NEURON model is not valid"):
            _config(axon_model=model)

    def test_axon_input_error_is_value_error(self):
        with pytest.raises(ValueError):
            _config(axon_model="Hodgkin")

    def test_no_pathways(self):
        with pytest.raises(AxonInputError, match="At least one pathway"):
            _config(pathways=[])

    @pytest.mark.parametrize("name", ["", "a/b", None, 3])
    def test_invalid_pathway_name(self, name):
        with pytest.raises(AxonInputError, match="Pathway names"):
            _config(pathways=[PathwaySettings(name, 5.7, 10.0)])

    def test_duplicate_pathway_names(self):
        pathways = [PathwaySettings("a", 5.7, 10.0), PathwaySettings("a", 5.7, 10.0)]
        with pytest.raises(AxonInputError, match=r"must be unique, got \['a', 'a'\]"):
            _config(pathways=pathways)

    @pytest.mark.parametrize("value", [0.0, -1.0, float("nan"), float("inf")])
    def test_axon_length_positive(self, value):
        with pytest.raises(AxonInputError, match="axon length of pathway 'tract'"):
            _config(pathways=[PathwaySettings("tract", 5.7, value)])

    @pytest.mark.parametrize("value", ["5.7", True, None])
    def test_axon_diameter_number(self, value):
        with pytest.raises(AxonInputError, match="must be a positive number"):
            _config(pathways=[PathwaySettings("tract", value, 10.0)])

    def test_numbers_converted_to_float(self):
        config = _config(
            axon_model="McNeal1976",
            pathways=[PathwaySettings("tract", np.int64(3), 10)],
        )
        assert config.pathways[0].axon_diameter == 3.0
        assert isinstance(config.pathways[0].axon_diameter, float)
        assert isinstance(config.pathways[0].axon_length, float)

    @pytest.mark.parametrize("model", ["MRG2002", "MRG2002_DS"])
    def test_mrg_diameter_not_available(self, model):
        with pytest.raises(AxonInputError, match="Available diameters"):
            _config(axon_model=model, pathways=[PathwaySettings("tract", 4.0, 10.0)])

    @pytest.mark.parametrize("diameter", MRG2002_FIBER_DIAMETERS)
    def test_mrg_diameters_available(self, diameter):
        _config(pathways=[PathwaySettings("tract", diameter, 10.0)])

    def test_mcneal_any_diameter(self):
        config = _config(
            axon_model="McNeal1976", pathways=[PathwaySettings("tract", 4.0, 10.0)]
        )
        assert config.pathways[0].axon_diameter == 4.0

    def test_one_file_for_several_pathways(self):
        pathways = [PathwaySettings("a", 5.7, 10.0), PathwaySettings("b", 5.7, 10.0)]
        assert _config(pathways=pathways).fiber_files == ["tract.mat"]

    def test_one_file_per_pathway(self):
        pathways = [PathwaySettings("a", 5.7, 10.0), PathwaySettings("b", 5.7, 10.0)]
        config = _config(pathways=pathways, fiber_files=["a.mat", "b.mat"])
        assert config.fiber_files == ["a.mat", "b.mat"]

    def test_number_of_fiber_files(self):
        with pytest.raises(AxonInputError, match="one file per pathway"):
            _config(fiber_files=["a.mat", "b.mat"])

    @pytest.mark.parametrize("files", [[], [""], [None]])
    def test_invalid_fiber_files(self, files):
        with pytest.raises(AxonInputError, match="Fiber files"):
            _config(fiber_files=files)

    @pytest.mark.parametrize(
        "coordinates", [[0.0, 0.0, 0.0], [[0.0, 0.0]], [[[0.0, 0.0, 0.0]]]]
    )
    def test_centering_coordinates_shape(self, coordinates):
        with pytest.raises(AxonInputError, match=r"\[x, y, z\] points"):
            _config(centering_coordinates=coordinates)

    def test_centering_coordinates_not_numeric(self):
        with pytest.raises(AxonInputError, match=r"\[x, y, z\] points"):
            _config(centering_coordinates=[["a", "b", "c"]])

    def test_centering_coordinates_empty(self):
        with pytest.raises(AxonInputError, match="non-empty list of finite"):
            _config(centering_coordinates=np.empty((0, 3)))

    def test_centering_coordinates_finite(self):
        with pytest.raises(AxonInputError, match="finite"):
            _config(centering_coordinates=[[0.0, np.nan, 0.0]])

    def test_h5_extension_added(self):
        assert _config(output_file="out/axons").output_file == "out/axons.h5"

    def test_h5_extension_kept(self):
        assert _config(output_file="axons.h5").output_file == "axons.h5"

    def test_output_directory_without_folder(self):
        assert _config(output_file="axons.h5").output_directory == "."

    @pytest.mark.parametrize("output_file", ["", None])
    def test_invalid_output_file(self, output_file):
        with pytest.raises(AxonInputError, match="output file"):
            _config(output_file=output_file)


def _write_json(tmp_path, **changes):
    settings = {
        "pathway_mat_file": ["fibers/tract.mat"],
        "axon_diams_all": [5.7],
        "axon_lengths_all": [10.0],
        "centering_coordinates": [[1.0, 2.0, 3.0]],
        "axon_model": "MRG2002",
        "combined_h5_file": "results/Allocated_axons",
    }
    for key, value in changes.items():
        if value is None:
            settings.pop(key)
        else:
            settings[key] = value
    path = tmp_path / "settings.json"
    path.write_text(json.dumps(settings))
    return path


class TestReadCustomConfig:
    """Reader for the custom JSON format."""

    def test_minimal(self, tmp_path):
        config = read_custom_config(_write_json(tmp_path))
        assert config.fiber_files == ["fibers/tract.mat"]
        assert config.pathways == [PathwaySettings("tract", 5.7, 10.0)]
        assert config.axon_model == "MRG2002"
        assert config.output_file == "results/Allocated_axons.h5"
        assert config.connectome_name == "MyTracts"
        np.testing.assert_array_equal(config.centering_coordinates, [[1, 2, 3]])

    def test_string_path(self, tmp_path):
        config = read_custom_config(str(_write_json(tmp_path)))
        assert config.axon_model == "MRG2002"

    def test_optional_keys(self, tmp_path):
        path = _write_json(
            tmp_path,
            pathway_mat_file=["tracts.mat"],
            projection_names=["DRTT", "BA6"],
            axon_diams_all=[5.7, 3.0],
            axon_lengths_all=[10.0, 15.0],
            connectome_name="Multi-Tract: Test",
        )
        config = read_custom_config(path)
        assert config.pathways == [
            PathwaySettings("DRTT", 5.7, 10.0),
            PathwaySettings("BA6", 3.0, 15.0),
        ]
        assert config.connectome_name == "Multi-Tract: Test"

    def test_default_names_from_files(self, tmp_path):
        path = _write_json(
            tmp_path,
            pathway_mat_file=["a/SMA_left.mat", "b/gpe2stn.MAT"],
            axon_diams_all=[5.7, 3.0],
            axon_lengths_all=[10.0, 15.0],
        )
        config = read_custom_config(path)
        assert [p.name for p in config.pathways] == ["SMA_left", "gpe2stn"]

    def test_file_not_found(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            read_custom_config(tmp_path / "missing.json")

    def test_invalid_json(self, tmp_path):
        path = tmp_path / "settings.json"
        path.write_text("{'axon_model': 'MRG2002'}")
        with pytest.raises(AxonInputError, match="not a valid JSON file"):
            read_custom_config(path)

    def test_not_an_object(self, tmp_path):
        path = tmp_path / "settings.json"
        path.write_text("[1, 2]")
        with pytest.raises(AxonInputError, match="JSON object"):
            read_custom_config(path)

    @pytest.mark.parametrize(
        "key",
        [
            "pathway_mat_file",
            "axon_diams_all",
            "axon_lengths_all",
            "centering_coordinates",
            "axon_model",
            "combined_h5_file",
        ],
    )
    def test_required_key_missing(self, tmp_path, key):
        with pytest.raises(AxonInputError, match=f"required key.*'{key}'"):
            read_custom_config(_write_json(tmp_path, **{key: None}))

    def test_unknown_key_warned(self, tmp_path, caplog):
        path = _write_json(tmp_path, axon_diameter=[5.7])
        with caplog.at_level(logging.WARNING):
            read_custom_config(path)
        assert "unknown key(s) ['axon_diameter']" in caplog.text

    @pytest.mark.parametrize(
        ("key", "value"),
        [
            ("pathway_mat_file", "tract.mat"),
            ("pathway_mat_file", []),
            ("pathway_mat_file", [1]),
            ("axon_diams_all", 5.7),
            ("axon_diams_all", ["5.7"]),
            ("axon_diams_all", [True]),
            ("axon_lengths_all", [None]),
            ("projection_names", "tract"),
            ("projection_names", [1]),
        ],
    )
    def test_invalid_types(self, tmp_path, key, value):
        with pytest.raises(AxonInputError, match=f"'{key}' must"):
            read_custom_config(_write_json(tmp_path, **{key: value}))

    def test_projection_names_required(self, tmp_path):
        path = _write_json(
            tmp_path, axon_diams_all=[5.7, 5.7], axon_lengths_all=[10.0, 10.0]
        )
        with pytest.raises(AxonInputError, match="'projection_names' is required"):
            read_custom_config(path)

    def test_count_mismatch(self, tmp_path):
        path = _write_json(
            tmp_path, projection_names=["a", "b"], axon_lengths_all=[10.0, 10.0]
        )
        with pytest.raises(AxonInputError, match="One diameter and one length"):
            read_custom_config(path)

    def test_error_names_file(self, tmp_path):
        path = _write_json(tmp_path, axon_model="Hodgkin")
        with pytest.raises(AxonInputError, match=r"settings\.json: The NEURON model"):
            read_custom_config(path)


class TestReadLeadDBSConfig:
    """Reader for oss-dbs_parameters.mat written by Lead-DBS."""

    def test_single_connectome(self, tmp_path):
        name = "HCP 32 MGH (Horn 2017)"
        write_leaddbs_parameters(tmp_path / "params.mat", name)

        config = read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

        assert config.fiber_files == [str(tmp_path / name / "data1.mat")]
        assert config.pathways == [PathwaySettings("default", 3.0, 10.0)]
        assert config.axon_model == "McNeal1976"
        assert config.connectome_name == name
        assert config.output_file == str(
            tmp_path / "OSS_sim_files_rh" / "Allocated_axons.h5"
        )

    def test_left_hemisphere(self, tmp_path):
        write_leaddbs_parameters(tmp_path / "params.mat", "Conn")

        config = read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 1)

        assert config.fiber_files == [str(tmp_path / "Conn" / "data2.mat")]
        assert config.output_directory == str(tmp_path / "OSS_sim_files_lh")
        # left hemisphere: contact 2 active, mirrored coordinates
        np.testing.assert_array_equal(config.centering_coordinates, [-CONTACTS[2]])

    def test_multitract(self, tmp_path):
        write_leaddbs_parameters(
            tmp_path / "params.mat",
            "Multi-Tract: DBS Tractography Atlas v2.1 (Rajamani 2024)",
            ["DRTT", "BA6"],
            neuron_model="MRG2002",
            axon_lengths=[10.0, 15.0],
            fiber_diameters=[5.7, 2.0],
        )

        config = read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

        assert config.fiber_files == [
            str(tmp_path / "DBS Tractography Atlas v2.1 (Rajamani 2024)" / "data1.mat")
        ]
        assert config.pathways == [
            PathwaySettings("DRTT", 5.7, 10.0),
            PathwaySettings("BA6", 2.0, 15.0),
        ]
        assert config.axon_model == "MRG2002"

    def test_default_neuron_model(self, tmp_path):
        write_leaddbs_parameters(
            tmp_path / "params.mat",
            "Conn",
            neuron_model="MRG2002",
            omit=["neuronModel"],
        )
        config = read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)
        assert config.axon_model == "McNeal1976"

    def test_active_contacts(self, tmp_path):
        write_leaddbs_parameters(tmp_path / "params.mat", "Conn")
        config = read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)
        np.testing.assert_array_equal(config.centering_coordinates, [CONTACTS[1]])

    def test_several_active_contacts(self, tmp_path):
        write_leaddbs_parameters(
            tmp_path / "params.mat",
            "Conn",
            phi_vector=[[1.0, np.nan, -1.0], [np.nan, np.nan, -2.0]],
        )
        config = read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)
        np.testing.assert_array_equal(config.centering_coordinates, CONTACTS[[0, 2]])

    def test_no_active_contact(self, tmp_path):
        write_leaddbs_parameters(
            tmp_path / "params.mat",
            "Conn",
            phi_vector=[[np.nan, 0.0, np.nan], [np.nan, np.nan, -2.0]],
        )
        with pytest.raises(AxonInputError, match="hemisphere 0: no active contact"):
            read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

    def test_amplitudes_and_contacts_mismatch(self, tmp_path):
        write_leaddbs_parameters(
            tmp_path / "params.mat",
            "Conn",
            phi_vector=[[np.nan, -1.0], [np.nan, -2.0]],
        )
        with pytest.raises(AxonInputError, match="amplitudes for 2 contacts"):
            read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

    @pytest.mark.parametrize(
        ("rows", "active_contacts"),
        [
            (["nan,-1.0,0.0"], [1]),
            (["nan,-1.0,0.0", "0.0,0.0,2.0"], [1, 2]),
            (["1.0,nan,nan", "nan,nan,nan"], [0]),
        ],
    )
    def test_stimsets(self, tmp_path, rows, active_contacts):
        write_leaddbs_parameters(tmp_path / "params.mat", "Conn", stimsets=True)
        write_stim_protocols(
            tmp_path / "OSS_sim_files_rh" / "Current_protocols_0.csv", rows
        )

        config = read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

        np.testing.assert_array_equal(
            config.centering_coordinates, CONTACTS[active_contacts]
        )

    def test_stimsets_left_hemisphere(self, tmp_path):
        write_leaddbs_parameters(tmp_path / "params.mat", "Conn", stimsets=True)
        write_stim_protocols(
            tmp_path / "OSS_sim_files_lh" / "Current_protocols_1.csv",
            ["2.0,nan,nan"],
        )
        config = read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 1)
        np.testing.assert_array_equal(config.centering_coordinates, [-CONTACTS[0]])

    def test_stimsets_file_missing(self, tmp_path):
        write_leaddbs_parameters(tmp_path / "params.mat", "Conn", stimsets=True)
        with pytest.raises(FileNotFoundError, match=r"Current_protocols_0\.csv"):
            read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

    def test_stimsets_no_protocols(self, tmp_path):
        write_leaddbs_parameters(tmp_path / "params.mat", "Conn", stimsets=True)
        write_stim_protocols(
            tmp_path / "OSS_sim_files_rh" / "Current_protocols_0.csv", []
        )
        with pytest.raises(AxonInputError, match="no stimulation protocols"):
            read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

    @pytest.mark.parametrize(
        ("field", "lengths", "diameters"),
        [("axonLength", [10.0], [3.0, 3.0]), ("fiberDiameter", [10.0, 10.0], [3.0])],
    )
    def test_one_value_per_pathway(self, tmp_path, field, lengths, diameters):
        write_leaddbs_parameters(
            tmp_path / "params.mat",
            "Multi-Tract: Test",
            ["DRTT", "BA6"],
            axon_lengths=lengths,
            fiber_diameters=diameters,
        )
        with pytest.raises(AxonInputError, match=rf"1 value.*'{field}'"):
            read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

    @pytest.mark.parametrize(
        "field",
        [
            "connectome",
            "connectomeTractNames",
            "axonLength",
            "fiberDiameter",
            "contactLocation",
            "stimSetMode",
            "Phi_vector",
        ],
    )
    def test_missing_field(self, tmp_path, field):
        write_leaddbs_parameters(
            tmp_path / "params.mat", "Multi-Tract: Test", ["DRTT"], omit=[field]
        )
        with pytest.raises(AxonInputError, match=f"'settings.{field}' is missing"):
            read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

    def test_settings_missing(self, tmp_path):
        with h5py.File(tmp_path / "params.mat", "w", userblock_size=512) as file:
            file.create_group("other")
        with pytest.raises(AxonInputError, match="struct 'settings' is missing"):
            read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

    def test_v5_file(self, tmp_path):
        """Older MAT-files give the same settings as MATLAB v7.3 files."""
        names = ["DRTT", "BA6"]
        write_leaddbs_parameters(
            tmp_path / "v73.mat",
            "Multi-Tract: Test",
            names,
            axon_lengths=[10.0, 15.0],
            fiber_diameters=[3.0, 2.0],
        )
        cells = {
            "names": np.empty(2, dtype=object),
            "contacts": np.empty(2, dtype=object),
        }
        cells["names"][:] = names
        cells["contacts"][0], cells["contacts"][1] = CONTACTS, -CONTACTS
        scipy.io.savemat(
            tmp_path / "v5.mat",
            {
                "settings": {
                    "neuronModel": "McNeal1976",
                    "connectome": "Multi-Tract: Test",
                    "connectomeTractNames": cells["names"],
                    "stimSetMode": 0,
                    "Phi_vector": PHI_VECTOR,
                    "contactLocation": cells["contacts"],
                    "axonLength": np.array([[10.0], [15.0]]),
                    "fiberDiameter": np.array([[3.0], [2.0]]),
                }
            },
        )

        for hemis_idx in (0, 1):
            v5 = read_leaddbs_config(tmp_path / "v5.mat", str(tmp_path), hemis_idx)
            v73 = read_leaddbs_config(tmp_path / "v73.mat", str(tmp_path), hemis_idx)
            assert v5.pathways == v73.pathways
            assert v5.fiber_files == v73.fiber_files
            np.testing.assert_array_equal(
                v5.centering_coordinates, v73.centering_coordinates
            )

    def test_not_a_mat_file(self, tmp_path):
        (tmp_path / "params.mat").write_text("settings")
        with pytest.raises(AxonInputError, match="cannot be read as MAT-file"):
            read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

    def test_file_not_found(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)

    def test_invalid_model_names_file(self, tmp_path):
        write_leaddbs_parameters(tmp_path / "params.mat", "Conn", neuron_model="X")
        with pytest.raises(AxonInputError, match=r"params\.mat: The NEURON model"):
            read_leaddbs_config(tmp_path / "params.mat", str(tmp_path), 0)


class TestReadAllocationConfig:
    """Selection of the reader by file extension."""

    def test_json(self, tmp_path):
        config = read_allocation_config(str(_write_json(tmp_path)), str(tmp_path), 0)
        assert config.axon_model == "MRG2002"

    def test_mat(self, tmp_path):
        write_leaddbs_parameters(tmp_path / "params.mat", "Conn")
        config = read_allocation_config(str(tmp_path / "params.mat"), str(tmp_path), 1)
        assert config.fiber_files == [str(tmp_path / "Conn" / "data2.mat")]

    @pytest.mark.parametrize("name", ["settings.txt", "settings", "settings.JSON5"])
    def test_unsupported(self, tmp_path, name):
        with pytest.raises(AxonInputError, match="Unsupported input format"):
            read_allocation_config(str(tmp_path / name), str(tmp_path), 0)
