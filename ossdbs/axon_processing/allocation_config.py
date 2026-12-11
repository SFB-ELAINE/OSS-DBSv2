# Copyright 2026 Julius Zimmermann
# SPDX-License-Identifier: GPL-3.0-or-later

"""Settings for axon allocation.

This module defines :class:`AxonAllocationConfig`, the validated description
of an axon allocation: which fiber files to read, which pathways they contain,
the axon model and morphology per pathway, where to center the axons and
where to store them. Two readers create it:

- :func:`read_custom_config` reads the JSON format for standalone use.
- :func:`read_leaddbs_config` reads ``oss-dbs_parameters.mat`` written by
  Lead-DBS.

:func:`read_allocation_config` selects the reader by file extension.
Both formats are described in the documentation page *Axon models*,
section *Allocation settings*.
"""

import json
import logging
import math
import numbers
import os
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np

from .axon_default_MRG2002 import MRG2002_FIBER_DIAMETERS
from .fibers import AxonInputError

_logger = logging.getLogger(__name__)

__all__ = (
    "AXON_MODELS",
    "AxonAllocationConfig",
    "PathwaySettings",
    "read_allocation_config",
    "read_custom_config",
    "read_leaddbs_config",
)

#: Names of the supported axon models.
AXON_MODELS = ("MRG2002", "MRG2002_DS", "McNeal1976")

# prefix Lead-DBS puts in front of the names of Multi-Tract connectomes
MULTI_TRACT_PREFIX = "Multi-Tract: "

# keys of the custom JSON format
_REQUIRED_KEYS = (
    "pathway_mat_file",
    "axon_diams_all",
    "axon_lengths_all",
    "centering_coordinates",
    "axon_model",
    "combined_h5_file",
)
_OPTIONAL_KEYS = ("projection_names", "connectome_name")


@dataclass
class PathwaySettings:
    """Axon morphology of one pathway.

    Attributes
    ----------
    name : str
        Name of the pathway. It selects the pathway in a fiber file with
        several pathways and becomes the group name in the HDF5 file of
        allocated axons.
    axon_diameter : float
        Fiber diameter in micrometers, the same for all axons of the
        pathway.
    axon_length : float
        Axon length in mm, the same for all axons of the pathway.
    """

    name: str
    axon_diameter: float
    axon_length: float


@dataclass
class AxonAllocationConfig:
    """Validated settings for an axon allocation.

    All fields are validated when the object is created. Invalid settings
    raise :class:`~ossdbs.axon_processing.fibers.AxonInputError`. The fiber
    files themselves are only read during the allocation.

    Attributes
    ----------
    fiber_files : list of str
        Fiber files in the Lead-DBS format, either one file for all
        pathways or one file per pathway (in the order of ``pathways``).
    pathways : list of PathwaySettings
        Pathways to allocate axons on, with unique names.
    axon_model : str
        Axon model, one of :data:`AXON_MODELS`. For ``MRG2002`` and
        ``MRG2002_DS``, parameters exist only for the fiber diameters in
        :data:`~ossdbs.axon_processing.axon_default_MRG2002.MRG2002_FIBER_DIAMETERS`.
    centering_coordinates : numpy.ndarray
        Array of shape ``(n, 3)``, ``n >= 1``, with points in mm (e.g. the
        active contacts). Each axon is centered on the point of its fiber
        that is closest to any of these points.
    output_file : str
        HDF5 file the allocated axons are written to. The extension ``.h5``
        is added if missing.
    connectome_name : str
        Name of the connectome, stored with the allocated axons.
    """

    fiber_files: list[str]
    pathways: list[PathwaySettings]
    axon_model: str
    centering_coordinates: np.ndarray
    output_file: str
    connectome_name: str = "MyTracts"

    def __post_init__(self) -> None:
        """Validate all fields."""
        self._validate_axon_model()
        self._validate_pathways()
        self._validate_fiber_files()
        self._validate_centering_coordinates()
        self._validate_output_file()
        if not isinstance(self.connectome_name, str):
            raise AxonInputError(
                f"connectome_name must be a string, got {self.connectome_name!r}."
            )

    @property
    def output_directory(self) -> str:
        """Folder of the output file, where the parameter file is written."""
        return os.path.dirname(self.output_file) or "."

    def _validate_axon_model(self) -> None:
        if self.axon_model not in AXON_MODELS:
            raise AxonInputError(
                f"The NEURON model is not valid, use one of {list(AXON_MODELS)}, "
                f"got {self.axon_model!r}."
            )

    def _validate_pathways(self) -> None:
        if not self.pathways:
            raise AxonInputError("At least one pathway is required.")
        names = [pathway.name for pathway in self.pathways]
        for pathway in self.pathways:
            _check_pathway_name(pathway.name)
            pathway.axon_diameter = _positive_number(
                pathway.axon_diameter, f"axon diameter of pathway '{pathway.name}'"
            )
            pathway.axon_length = _positive_number(
                pathway.axon_length, f"axon length of pathway '{pathway.name}'"
            )
            if "MRG2002" in self.axon_model and not any(
                math.isclose(pathway.axon_diameter, d) for d in MRG2002_FIBER_DIAMETERS
            ):
                raise AxonInputError(
                    f"Axon diameter {pathway.axon_diameter} um of pathway "
                    f"'{pathway.name}' is not available for {self.axon_model}. "
                    f"Available diameters: {list(MRG2002_FIBER_DIAMETERS)} um."
                )
        duplicates = sorted({name for name in names if names.count(name) > 1})
        if duplicates:
            raise AxonInputError(f"Pathway names must be unique, got {duplicates}.")

    def _validate_fiber_files(self) -> None:
        files = self.fiber_files
        if not files or not all(isinstance(f, str) and f for f in files):
            raise AxonInputError(
                f"Fiber files must be a non-empty list of paths, got {files!r}."
            )
        if len(files) not in (1, len(self.pathways)):
            raise AxonInputError(
                f"Got {len(files)} fiber files for {len(self.pathways)} "
                f"pathway(s) {[p.name for p in self.pathways]}. "
                "Provide either one file for all pathways or one file per pathway."
            )
        self.fiber_files = list(files)

    def _validate_centering_coordinates(self) -> None:
        try:
            coordinates = np.asarray(self.centering_coordinates, dtype=float)
        except (TypeError, ValueError) as err:
            raise AxonInputError(
                "Centering coordinates must be a list of [x, y, z] points."
            ) from err
        if coordinates.ndim != 2 or coordinates.shape[1] != 3:
            raise AxonInputError(
                "Centering coordinates must be a list of [x, y, z] points, "
                f"got shape {coordinates.shape}."
            )
        if coordinates.shape[0] == 0:
            raise AxonInputError(
                "At least one centering coordinate is required to place the axons."
            )
        if not np.all(np.isfinite(coordinates)):
            raise AxonInputError("Centering coordinates must be finite numbers.")
        self.centering_coordinates = coordinates

    def _validate_output_file(self) -> None:
        if not isinstance(self.output_file, str) or not self.output_file:
            raise AxonInputError(
                f"The output file must be a path, got {self.output_file!r}."
            )
        if not self.output_file.endswith(".h5"):
            self.output_file = self.output_file + ".h5"


def read_allocation_config(
    description_file: str, stim_dir: str, hemis_idx: int
) -> AxonAllocationConfig:
    """Read allocation settings, selecting the reader by file extension.

    Parameters
    ----------
    description_file : str
        ``.mat`` file written by Lead-DBS (``oss-dbs_parameters.mat``) or
        ``.json`` file in the custom format.
    stim_dir : str
        Stimulation folder of Lead-DBS. Only used for ``.mat`` files.
    hemis_idx : int
        Hemisphere (0: right, 1: left). Only used for ``.mat`` files.

    Returns
    -------
    AxonAllocationConfig

    Raises
    ------
    FileNotFoundError
        If the file does not exist.
    AxonInputError
        If the file type is not supported or the settings are invalid.
    """
    extension = os.path.splitext(description_file)[1]
    if extension == ".mat":
        _logger.info("Read Lead-DBS file.")
        return read_leaddbs_config(description_file, stim_dir, hemis_idx)
    if extension == ".json":
        _logger.info("Read custom neuron json file.")
        return read_custom_config(description_file)
    raise AxonInputError(
        f"Unsupported input format {extension!r} of {description_file}, "
        "provide either a json or a mat-file."
    )


def read_custom_config(path: str | Path) -> AxonAllocationConfig:
    """Read allocation settings from a JSON file in the custom format.

    The format is described in the documentation page *Axon models*,
    section *Allocation settings*.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to the JSON file.

    Returns
    -------
    AxonAllocationConfig

    Raises
    ------
    FileNotFoundError
        If the file does not exist.
    AxonInputError
        If the file is not valid JSON, a required key is missing or a
        value is invalid. The message names the file and the key.

    Examples
    --------
    A file with two pathways from two fiber files::

        {
            "pathway_mat_file": ["fibers/SMA_left.mat", "fibers/SMA_right.mat"],
            "projection_names": ["SMA_left", "SMA_right"],
            "axon_diams_all": [5.7, 5.7],
            "axon_lengths_all": [20.0, 20.0],
            "centering_coordinates": [[12.0, -13.0, -8.0]],
            "axon_model": "MRG2002",
            "combined_h5_file": "results/Allocated_axons.h5"
        }
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Settings file not found: {path}")
    try:
        with open(path) as fp:
            settings = json.load(fp)
    except json.JSONDecodeError as err:
        raise AxonInputError(f"{path}: not a valid JSON file ({err}).") from err
    if not isinstance(settings, dict):
        raise AxonInputError(f"{path}: the file must contain a JSON object.")

    missing = [key for key in _REQUIRED_KEYS if key not in settings]
    if missing:
        raise AxonInputError(f"{path}: required key(s) {missing} missing.")
    unknown = sorted(set(settings) - set(_REQUIRED_KEYS) - set(_OPTIONAL_KEYS))
    if unknown:
        _logger.warning(f"{path}: unknown key(s) {unknown} are ignored.")

    fiber_files = _list_of(settings, "pathway_mat_file", str, path)
    diameters = _list_of(settings, "axon_diams_all", numbers.Real, path)
    lengths = _list_of(settings, "axon_lengths_all", numbers.Real, path)

    if "projection_names" in settings:
        names = _list_of(settings, "projection_names", str, path)
    elif len(fiber_files) == 1 and len(diameters) > 1:
        raise AxonInputError(
            f"{path}: 'projection_names' is required when one fiber file holds "
            "several pathways. It selects the pathways in the file."
        )
    else:
        # default: one pathway per file, named after the file
        names = [Path(fiber_file).stem for fiber_file in fiber_files]

    if not len(names) == len(diameters) == len(lengths):
        raise AxonInputError(
            f"{path}: got {len(names)} pathway(s) {names}, "
            f"{len(diameters)} value(s) in 'axon_diams_all' and "
            f"{len(lengths)} value(s) in 'axon_lengths_all'. "
            "One diameter and one length per pathway are required."
        )

    try:
        return AxonAllocationConfig(
            fiber_files=fiber_files,
            pathways=[
                PathwaySettings(name, diameter, length)
                for name, diameter, length in zip(
                    names, diameters, lengths, strict=True
                )
            ],
            axon_model=settings["axon_model"],
            centering_coordinates=settings["centering_coordinates"],
            output_file=settings["combined_h5_file"],
            connectome_name=settings.get("connectome_name", "MyTracts"),
        )
    except AxonInputError as err:
        raise AxonInputError(f"{path}: {err}") from err


def read_leaddbs_config(
    path: str | Path, stim_dir: str, hemis_idx: int
) -> AxonAllocationConfig:
    """Read allocation settings from ``oss-dbs_parameters.mat`` of Lead-DBS.

    Lead-DBS writes the file (MATLAB v7.3) into the stimulation folder.
    The fibers are expected where Lead-DBS stores the pre-filtered
    connectome, ``<stim_dir>/<connectome folder>/data<hemisphere>.mat``,
    and the axons are written to
    ``<stim_dir>/OSS_sim_files_<rh|lh>/Allocated_axons.h5``.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``oss-dbs_parameters.mat``.
    stim_dir : str
        Stimulation folder of Lead-DBS.
    hemis_idx : int
        Hemisphere (0: right, 1: left).

    Returns
    -------
    AxonAllocationConfig

    Raises
    ------
    FileNotFoundError
        If the file or a StimSets protocol file does not exist.
    AxonInputError
        If the file is not a MATLAB v7.3 file, a field is missing or the
        settings are invalid. The message names the file and the field.

    Notes
    -----
    The following fields of the struct ``settings`` are read:

    - ``neuronModel``: axon model (default: McNeal1976)
    - ``connectome``: connectome name; Multi-Tract connectomes start with
      ``'Multi-Tract: '``
    - ``connectomeTractNames``: pathway names (Multi-Tract connectomes only)
    - ``axonLength``, ``fiberDiameter``: one value per pathway
    - ``contactLocation``: contact coordinates per hemisphere
    - ``stimSetMode``: if true, the active contacts are taken from
      ``OSS_sim_files_<rh|lh>/Current_protocols_<hemis_idx>.csv``,
      otherwise from ``Phi_vector``

    Axons are centered on the contacts that are active in the stimulation
    (in any protocol for StimSets).
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Settings file not found: {path}")
    if not h5py.is_hdf5(path):
        raise AxonInputError(
            f"{path}: not a MATLAB v7.3 file. Save it with "
            "save(oss-dbs_parameters_path, 'settings', '-v7.3')."
        )
    hemis_idx = int(hemis_idx)
    sim_folder = "OSS_sim_files_rh" if hemis_idx == 0 else "OSS_sim_files_lh"

    with h5py.File(path, "r") as file:
        if "settings" not in file:
            raise AxonInputError(f"{path}: struct 'settings' is missing.")
        settings = _MatlabStruct(file, file["settings"], path)

        if "neuronModel" in settings:
            axon_model = settings.string("neuronModel")
        else:
            _logger.debug("Use McNeal1976 model by default")
            axon_model = "McNeal1976"

        # connectome name within Lead-DBS (e.g. 'Multi-Tract: PetersenLUIC')
        connectome_name = settings.string("connectome")
        if connectome_name.startswith(MULTI_TRACT_PREFIX):
            # Lead-DBS assembles the pre-filtered pathways in one file per
            # hemisphere, in a folder named as the connectome without the
            # prefix. The name may contain spaces (see ea_prepare_fibers.m).
            connectome_folder = connectome_name.removeprefix(MULTI_TRACT_PREFIX)
            names = settings.strings("connectomeTractNames")
        else:
            connectome_folder = connectome_name
            names = ["default"]
        fiber_file = os.path.join(
            stim_dir, connectome_folder, f"data{hemis_idx + 1}.mat"
        )

        lengths = settings.numbers("axonLength")
        diameters = settings.numbers("fiberDiameter")
        if not len(names) == len(diameters) == len(lengths):
            raise AxonInputError(
                f"{path}: got {len(names)} pathway(s) {names}, "
                f"{len(diameters)} value(s) in 'fiberDiameter' and "
                f"{len(lengths)} value(s) in 'axonLength'. "
                "One diameter and one length per pathway are required."
            )

        contacts = settings.cell_array("contactLocation", hemis_idx)
        if bool(settings.numbers("stimSetMode")[0]):
            _logger.info("Use stimSets")
            protocol_file = os.path.join(
                stim_dir, sim_folder, f"Current_protocols_{hemis_idx}.csv"
            )
            amplitudes = _read_stim_protocols(protocol_file)
        else:
            phi_vector = settings.array("Phi_vector")
            amplitudes = phi_vector[hemis_idx : hemis_idx + 1, :]
    active_contacts = _active_contacts(amplitudes, contacts, path, hemis_idx)

    try:
        return AxonAllocationConfig(
            fiber_files=[fiber_file],
            pathways=[
                PathwaySettings(name, diameter, length)
                for name, diameter, length in zip(
                    names, diameters, lengths, strict=True
                )
            ],
            axon_model=axon_model,
            centering_coordinates=active_contacts,
            output_file=os.path.join(stim_dir, sim_folder, "Allocated_axons.h5"),
            connectome_name=connectome_name,
        )
    except AxonInputError as err:
        raise AxonInputError(f"{path}: {err}") from err


def _active_contacts(
    amplitudes: np.ndarray, contacts: np.ndarray, path: Path, hemis_idx: int
) -> np.ndarray:
    """Coordinates of the contacts with a non-zero amplitude in any protocol.

    Parameters
    ----------
    amplitudes : numpy.ndarray
        Amplitudes, protocols x contacts. NaN marks unused contacts.
    contacts : numpy.ndarray
        Contact coordinates, contacts x 3.
    path : pathlib.Path
        Settings file, for error messages.
    hemis_idx : int
        Hemisphere, for error messages.
    """
    if amplitudes.shape[1] != contacts.shape[0]:
        raise AxonInputError(
            f"{path}: got stimulation amplitudes for {amplitudes.shape[1]} "
            f"contacts, but {contacts.shape[0]} contact locations."
        )
    active = np.any(~np.isnan(amplitudes) & ~np.isclose(amplitudes, 0.0), axis=0)
    if not np.any(active):
        raise AxonInputError(
            f"{path}: no active contact on hemisphere {hemis_idx}, "
            "so there is no point to center the axons on."
        )
    return contacts[active]


def _read_stim_protocols(protocol_file: str) -> np.ndarray:
    """Read a StimSets protocol file into an array (protocols x contacts)."""
    if not os.path.isfile(protocol_file):
        raise FileNotFoundError(f"StimSets protocol file not found: {protocol_file}")
    # atleast_1d: for a single protocol, genfromtxt returns a 0-d array
    protocols = np.atleast_1d(
        np.genfromtxt(protocol_file, dtype=float, delimiter=",", names=True)
    )
    if protocols.size == 0:
        raise AxonInputError(f"{protocol_file}: no stimulation protocols found.")
    return np.array([list(protocol) for protocol in protocols], dtype=float)


class _MatlabStruct:
    """Access fields of a struct in a MATLAB v7.3 file with clear errors."""

    def __init__(self, file: h5py.File, group: h5py.Group, path: Path):
        self._file = file
        self._group = group
        self._path = path

    def __contains__(self, field: str) -> bool:
        return field in self._group

    def _dataset(self, field: str) -> h5py.Dataset:
        if field not in self._group:
            raise AxonInputError(f"{self._path}: field 'settings.{field}' is missing.")
        return self._group[field]

    def array(self, field: str) -> np.ndarray:
        """Numeric array in MATLAB orientation (rows, columns)."""
        dataset = self._dataset(field)
        if dataset.attrs.get("MATLAB_empty", 0):
            return np.empty((0, 0))
        data = np.asarray(dataset[()])
        if data.dtype.kind not in "iuf":
            raise AxonInputError(
                f"{self._path}: field 'settings.{field}' must be numeric."
            )
        return data.T

    def numbers(self, field: str) -> list[float]:
        """Numeric array as flat list."""
        return [float(value) for value in self.array(field).ravel()]

    def string(self, field: str) -> str:
        """Character array."""
        return _decode_matlab_string(self._dataset(field)[()])

    def strings(self, field: str) -> list[str]:
        """Cell array of character arrays."""
        dataset = self._dataset(field)
        if dataset.attrs.get("MATLAB_empty", 0):
            return []
        return [
            _decode_matlab_string(self._file[ref][()])
            for ref in np.asarray(dataset[()]).ravel()
        ]

    def cell_array(self, field: str, index: int) -> np.ndarray:
        """Numeric array stored at position index of a cell array."""
        refs = np.asarray(self._dataset(field)[()]).ravel()
        if index >= len(refs):
            raise AxonInputError(
                f"{self._path}: field 'settings.{field}' has no entry {index + 1}."
            )
        dataset = self._file[refs[index]]
        if dataset.attrs.get("MATLAB_empty", 0):
            return np.empty((0, 3))
        return np.asarray(dataset[()], dtype=float).T


def _decode_matlab_string(array: np.ndarray) -> str:
    """Decode a MATLAB character array (stored as character codes)."""
    return "".join(chr(int(code)) for code in np.asarray(array).T.ravel())


def _check_pathway_name(name) -> None:
    if not isinstance(name, str) or not name or "/" in name:
        raise AxonInputError(
            f"Pathway names must be non-empty strings without '/', got {name!r}."
        )


def _positive_number(value, description: str) -> float:
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise AxonInputError(f"The {description} must be a number, got {value!r}.")
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise AxonInputError(f"The {description} must be positive, got {value}.")
    return value


def _list_of(settings: dict, key: str, item_type, path: Path) -> list:
    value = settings[key]
    if not isinstance(value, list) or not value:
        raise AxonInputError(f"{path}: '{key}' must be a non-empty list.")
    for item in value:
        if isinstance(item, bool) or not isinstance(item, item_type):
            kind = "strings" if item_type is str else "numbers"
            raise AxonInputError(f"{path}: '{key}' must contain {kind}, got {item!r}.")
    return value
