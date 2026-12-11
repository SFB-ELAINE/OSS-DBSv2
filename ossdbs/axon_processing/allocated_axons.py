# Copyright 2026 Julius Zimmermann
# SPDX-License-Identifier: GPL-3.0-or-later

"""Files handed from the axon allocation to the pathway activation step.

The allocation writes two files into the same folder:

- the axons, usually ``Allocated_axons.h5``: one group per pathway with one
  dataset ``axon<i>`` (``n_points x 3``, in mm) per axon. The attribute
  ``inx`` holds the id of the fiber the axon was placed on.
- :data:`PARAMETER_FILE`: the description of the pathways, written by
  :func:`write_axon_parameters` and read by :func:`read_axon_parameters`.

The per-pathway lists in the parameter file are matched to the pathways in
the HDF5 files by ``pathway_names``. HDF5 files list their groups
alphabetically, so the position in the lists must not be used. Files written
before ``pathway_names`` was introduced are matched by position.
"""

import json
import logging
import numbers
from pathlib import Path

from .allocation_config import AXON_MODELS
from .fibers import AxonInputError

_logger = logging.getLogger(__name__)

#: Name of the parameter file, next to the file of allocated axons.
PARAMETER_FILE = "Allocated_axons_parameters.json"

# lists with one entry per pathway, in the same order
_PER_PATHWAY_KEYS = ("axon_diams", "n_Ranvier", "N_seeded_neurons", "N_orig_neurons")
_REQUIRED_KEYS = ("Axon_Model_Type", "connectome_name", *_PER_PATHWAY_KEYS)


def write_axon_parameters(
    path: str | Path,
    axon_model: str,
    connectome_name: str,
    axon_file: str,
    pathways: list[dict],
) -> None:
    """Write the parameter file of an axon allocation.

    Parameters
    ----------
    path : str or pathlib.Path
        Parameter file to write.
    axon_model : str
        Axon model, one of
        :data:`~ossdbs.axon_processing.allocation_config.AXON_MODELS`.
    connectome_name : str
        Name of the connectome.
    axon_file : str
        HDF5 file with the allocated axons.
    pathways : list of dict
        One entry per pathway with axons, with the keys ``name``,
        ``axon_diameter`` (micrometers), ``n_ranvier`` (nodes of Ranvier per
        axon), ``n_axons`` (allocated axons) and ``n_orig`` (fibers before
        pre-filtering).
    """
    parameters = {
        "Axon_Model_Type": axon_model,
        "connectome_name": connectome_name,
        "Name_prepared_neuron_array": axon_file,
        "Neuron_model_array_prepared": True,
        "pathway_names": [p["name"] for p in pathways],
        "axon_diams": [float(p["axon_diameter"]) for p in pathways],
        "n_Ranvier": [int(p["n_ranvier"]) for p in pathways],
        "N_seeded_neurons": [int(p["n_axons"]) for p in pathways],
        "N_orig_neurons": [int(p["n_orig"]) for p in pathways],
    }
    _validate(parameters, path)
    with open(path, "w") as fp:
        json.dump(parameters, fp, indent=2)


def read_axon_parameters(path: str | Path) -> dict:
    """Read and validate the parameter file of an axon allocation.

    Parameters
    ----------
    path : str or pathlib.Path
        Parameter file, usually ``Allocated_axons_parameters.json``.

    Returns
    -------
    dict
        The parameters as stored in the file.

    Raises
    ------
    FileNotFoundError
        If the file does not exist.
    AxonInputError
        If a key is missing or a value is invalid.
    """
    with open(path) as fp:
        try:
            parameters = json.load(fp)
        except json.JSONDecodeError as err:
            raise AxonInputError(f"{path}: not a valid JSON file ({err}).") from err
    _validate(parameters, path)
    if "pathway_names" not in parameters:
        _logger.warning(
            f"{path} has no 'pathway_names'. The pathways are matched by "
            "position, assuming they were allocated in alphabetical order. "
            "Allocate the axons again to store the names."
        )
    return parameters


def pathway_index(parameters: dict, pathway_name: str, position: int) -> int:
    """Index of a pathway in the per-pathway lists of the parameter file.

    Parameters
    ----------
    parameters : dict
        Parameters from :func:`read_axon_parameters`.
    pathway_name : str
        Name of the pathway (HDF5 group).
    position : int
        Position of the pathway among the HDF5 groups. Only used for
        parameter files without ``pathway_names``.

    Raises
    ------
    AxonInputError
        If the pathway is not in the parameter file.
    """
    names = parameters.get("pathway_names")
    if names is None:
        return position
    if pathway_name not in names:
        raise AxonInputError(
            f"Pathway '{pathway_name}' is not in the parameter file, which "
            f"describes {names}. Were the axons allocated again after the "
            "simulation?"
        )
    return names.index(pathway_name)


def _validate(parameters, path) -> None:
    if not isinstance(parameters, dict):
        raise AxonInputError(f"{path}: the file must contain a JSON object.")
    missing = [key for key in _REQUIRED_KEYS if key not in parameters]
    if missing:
        raise AxonInputError(f"{path}: required key(s) {missing} missing.")
    if parameters["Axon_Model_Type"] not in AXON_MODELS:
        raise AxonInputError(
            f"{path}: 'Axon_Model_Type' must be one of {list(AXON_MODELS)}, "
            f"got {parameters['Axon_Model_Type']!r}."
        )
    keys = [key for key in ("pathway_names", *_PER_PATHWAY_KEYS) if key in parameters]
    for key in keys:
        if not isinstance(parameters[key], list):
            raise AxonInputError(f"{path}: '{key}' must be a list.")
    lengths = {key: len(parameters[key]) for key in keys}
    if len(set(lengths.values())) > 1:
        raise AxonInputError(
            f"{path}: the per-pathway lists must have the same length, got {lengths}."
        )
    names = parameters.get("pathway_names", [])
    if not all(isinstance(name, str) for name in names) or len(set(names)) < len(names):
        raise AxonInputError(
            f"{path}: 'pathway_names' must be unique strings, got {names}."
        )
    for key in _PER_PATHWAY_KEYS:
        integers = key != "axon_diams"
        if not all(_is_valid_number(value, integers) for value in parameters[key]):
            kind = "integers" if integers else "numbers"
            raise AxonInputError(
                f"{path}: '{key}' must contain non-negative {kind}, "
                f"got {parameters[key]}."
            )


def _is_valid_number(value, integer: bool) -> bool:
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        return False
    return value >= 0 and (not integer or value == int(value))
