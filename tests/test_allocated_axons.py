"""Tests for ossdbs.axon_processing.allocated_axons."""

import json
import logging

import pytest

pytest.importorskip("neuron")

from ossdbs.axon_processing.allocated_axons import (
    pathway_index,
    read_axon_parameters,
    write_axon_parameters,
)
from ossdbs.axon_processing.fibers import AxonInputError

PATHWAYS = [
    {"name": "DRTT", "axon_diameter": 5.7, "n_ranvier": 29, "n_axons": 2, "n_orig": 20},
    {"name": "BA6", "axon_diameter": 3, "n_ranvier": 53, "n_axons": 1, "n_orig": 10},
]


def _parameters(**changes):
    parameters = {
        "Axon_Model_Type": "MRG2002",
        "connectome_name": "Multi-Tract: Test",
        "pathway_names": ["DRTT", "BA6"],
        "axon_diams": [5.7, 3.0],
        "n_Ranvier": [29, 53],
        "N_seeded_neurons": [2, 1],
        "N_orig_neurons": [20, 10],
    }
    for key, value in changes.items():
        if value is None:
            parameters.pop(key)
        else:
            parameters[key] = value
    return parameters


def _write(tmp_path, parameters):
    path = tmp_path / "Allocated_axons_parameters.json"
    path.write_text(json.dumps(parameters))
    return path


def test_write_and_read(tmp_path):
    path = tmp_path / "Allocated_axons_parameters.json"
    write_axon_parameters(path, "MRG2002", "Multi-Tract: Test", "axons.h5", PATHWAYS)

    parameters = read_axon_parameters(path)

    assert parameters == _parameters(
        Name_prepared_neuron_array="axons.h5", Neuron_model_array_prepared=True
    )


def test_write_no_pathways(tmp_path):
    path = tmp_path / "parameters.json"
    write_axon_parameters(path, "McNeal1976", "Conn", "axons.h5", [])
    assert read_axon_parameters(path)["pathway_names"] == []


def test_write_invalid(tmp_path):
    path = tmp_path / "parameters.json"
    with pytest.raises(AxonInputError, match="unique strings"):
        write_axon_parameters(path, "MRG2002", "Conn", "axons.h5", PATHWAYS[:1] * 2)
    assert not path.exists()


@pytest.mark.parametrize(
    "key",
    [
        "Axon_Model_Type",
        "connectome_name",
        "axon_diams",
        "n_Ranvier",
        "N_seeded_neurons",
        "N_orig_neurons",
    ],
)
def test_required_key_missing(tmp_path, key):
    with pytest.raises(AxonInputError, match=f"'{key}'"):
        read_axon_parameters(_write(tmp_path, _parameters(**{key: None})))


def test_invalid_model(tmp_path):
    with pytest.raises(AxonInputError, match="'Axon_Model_Type' must be one of"):
        read_axon_parameters(_write(tmp_path, _parameters(Axon_Model_Type="X")))


def test_lists_of_different_length(tmp_path):
    with pytest.raises(AxonInputError, match="same length"):
        read_axon_parameters(_write(tmp_path, _parameters(n_Ranvier=[29])))


def test_list_required(tmp_path):
    with pytest.raises(AxonInputError, match="'axon_diams' must be a list"):
        read_axon_parameters(_write(tmp_path, _parameters(axon_diams=5.7)))


@pytest.mark.parametrize(
    ("key", "values"),
    [
        ("n_Ranvier", [29, 5.5]),
        ("N_seeded_neurons", [2, -1]),
        ("N_orig_neurons", [20, "10"]),
        ("axon_diams", [5.7, True]),
    ],
)
def test_invalid_numbers(tmp_path, key, values):
    with pytest.raises(AxonInputError, match=f"'{key}' must contain non-negative"):
        read_axon_parameters(_write(tmp_path, _parameters(**{key: values})))


def test_not_json(tmp_path):
    path = tmp_path / "parameters.json"
    path.write_text("n_Ranvier: 21")
    with pytest.raises(AxonInputError, match="not a valid JSON file"):
        read_axon_parameters(path)


def test_file_without_names_warns(tmp_path, caplog):
    path = _write(tmp_path, _parameters(pathway_names=None))
    with caplog.at_level(logging.WARNING):
        parameters = read_axon_parameters(path)
    assert "matched by position" in caplog.text
    # matched by position
    assert pathway_index(parameters, "BA6", 0) == 0


def test_pathway_index_by_name():
    # HDF5 lists groups alphabetically: BA6 comes first
    assert pathway_index(_parameters(), "BA6", 0) == 1
    assert pathway_index(_parameters(), "DRTT", 1) == 0


def test_pathway_index_unknown_name():
    with pytest.raises(AxonInputError, match="Pathway 'SMA' is not in"):
        pathway_index(_parameters(), "SMA", 0)
