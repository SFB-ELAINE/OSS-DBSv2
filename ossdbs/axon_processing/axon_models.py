# Copyright 2024 Konstantin Butenko, Julius Zimmermann
# Copyright 2017 Christian Schmidt
# SPDX-License-Identifier: GPL-3.0-or-later

import json
import logging
import os
from abc import ABC, abstractmethod

import h5py
import numpy as np

from .allocation_config import read_allocation_config
from .axon_default_MRG2002 import get_axon_parameters_template
from .fibers import FiberBundle, read_leaddbs_fibers
from .utilities import (
    normalized,
    place_axons_on_streamlines,
    resample_fibers_to_Ranviers,
)

_logger = logging.getLogger(__name__)


class AxonMorphology(ABC):
    """Axon morphology class."""

    def __init__(self, downsampled=False):
        self.downsampled = downsampled

        # defaults
        self._n_Ranvier = None

    @property
    def n_segments(self):
        """Number of segments."""
        return (self.n_Ranvier - 1) * self.n_comp + 1

    @property
    def fiber_diam(self):
        """Fiber diameter."""
        return self._fiber_diam

    @fiber_diam.setter
    def fiber_diam(self, value):
        if value < 0:
            raise ValueError("Fiber diameter has to be greater than zero")
        self._fiber_diam = value

    @property
    def axon_length(self):
        """Length of axon."""
        return self._axon_length

    @axon_length.setter
    def axon_length(self, value):
        self._axon_length = value
        expected_n_Ranvier = int(value / self.node_step)
        if not self.n_Ranvier == expected_n_Ranvier:
            # Updating number of Ranviers to match axon length
            self.n_Ranvier = expected_n_Ranvier

    @property
    def n_Ranvier(self):
        """Number of nodes of Ranvier compartments."""
        return self._n_Ranvier

    @n_Ranvier.setter
    def n_Ranvier(self, value: int):
        # must be an odd number!
        if value % 2 == 0:
            value -= 1
            # update axon length
            self.axon_length = value * self.node_step
        self._n_Ranvier = value

    @property
    def downsampled(self):
        """Full or downsampled model."""
        return self._downsampled

    @downsampled.setter
    def downsampled(self, value):
        self._downsampled = value

    @abstractmethod
    def update_axon_morphology(self, axon_diam, axon_length=None, n_Ranvier=None):
        """Axon morphology for specific model."""

    @abstractmethod
    def get_local_compartment_coords(self, axon_morphology):
        """Get 1-D coordinates of internodal compartments relative to the node at 0.0.

        Returns
        -------
        numpy.ndarray

        """

    @property
    def n_comp(self):
        """Number of compartments."""
        return self._n_comp

    @property
    @abstractmethod
    def node_step(self):
        """Node step."""


class AxonMorphologyMRG2002(AxonMorphology):
    """Axon morphology for MRG2002 model."""

    @AxonMorphology.n_comp.setter
    def n_comp(self, value):
        """Number of compartments."""
        self._n_comp = value

    @property
    def node_step(self):
        """Node step."""
        return self._node_step

    @node_step.setter
    def node_step(self, value):
        self._node_step = value

    @property
    def ranvier_length(self):
        """Length of Ranvier compartment."""
        return self._ranvier_length

    @ranvier_length.setter
    def ranvier_length(self, value):
        self._ranvier_length = value

    @property
    def para1_length(self):
        """Length of the 1st paranodal compartments."""
        return self._para1_length

    @para1_length.setter
    def para1_length(self, value):
        self._para1_length = value

    @property
    def para2_length(self):
        """Length of the 2nd paranodal compartments."""
        return self._para2_length

    @para2_length.setter
    def para2_length(self, value):
        self._para2_length = value

    @property
    def ranvier_nodes(self):
        """Number of node of Ranvier compartments."""
        return self._ranvier_nodes

    @ranvier_nodes.setter
    def ranvier_nodes(self, value):
        self._ranvier_nodes = int(value)

    @property
    def inter_nodes(self):
        """Number of internodal compartments."""
        return self._inter_nodes

    @inter_nodes.setter
    def inter_nodes(self, value):
        self._inter_nodes = int(value)

    @property
    def para1_nodes(self):
        """Number of first paranodal compartments."""
        return self._para1_nodes

    @para1_nodes.setter
    def para1_nodes(self, value):
        self._para1_nodes = int(value)

    @property
    def para2_nodes(self):
        """Number of 2nd paranodal compartments."""
        return self._para2_nodes

    @para2_nodes.setter
    def para2_nodes(self, value):
        self._para2_nodes = int(value)

    # TODO same as para1_nodes ?
    @property
    def n_para1(self):
        """Number of all 1st paranodal compartments."""
        return self._n_para1

    @n_para1.setter
    def n_para1(self, value):
        self._n_para1 = value

    @property
    def n_para2(self):
        """Number of all 2nd paranodal compartments."""
        return self._n_para2

    @n_para2.setter
    def n_para2(self, value):
        self._n_para2 = value

    @AxonMorphology.n_Ranvier.setter
    def n_Ranvier(self, value):
        """Nodes of Ranvier."""
        # must be an odd number!
        if value % 2 == 0:
            value -= 1
            # update axon length
            self.axon_length = value * self.node_step
        self._n_Ranvier = value
        # MRG2002 specific code
        self.n_para1 = (self.para1_nodes * self.n_Ranvier - 1) / (21 - 1)
        self.n_para2 = (self.para2_nodes * self.n_Ranvier - 1) / (21 - 1)

    def get_n_comp(self, downsampled):
        """Get number of compartments depending on sampling."""
        if downsampled:
            if self.fiber_diam >= 5.7:
                # node -- -- internodal -- -- -- -- internodal -- -- node
                n_comp = 3
            else:
                # node -- -- -- internodal -- -- -- node
                n_comp = 2
        else:
            n_comp = int(
                (
                    self.ranvier_nodes
                    - 1
                    + self.inter_nodes
                    + self.para1_nodes
                    + self.para2_nodes
                )
                / (self.ranvier_nodes - 1)
            )
        return n_comp

    def get_n_segments(self, downsampled):
        """Get number of segments depending on sampling."""
        n_comp = self.get_n_comp(downsampled)
        return (self.n_Ranvier - 1) * n_comp + 1

    def update_axon_morphology(
        self,
        fiber_diam: float,
        axon_length: float | None = None,
        n_Ranvier: int | None = None,
    ) -> dict:
        """Get geometric description of a single axon.

        Parameters
        ----------
        fiber_diam: float
           diameter in micrometers for all fibers in the pathway
        axon_length: float, optional
           axon lengths in mm for all fibers in the pathway
        n_Ranvier: int, optional
           number of nodes of Ranvier per axon.

        Returns
        -------
        dict

        Notes
        -----
        Either axon_length or n_Ranvier needs to be specified.
        """
        self.fiber_diam = fiber_diam
        template = get_axon_parameters_template(fiber_diam)

        # copy from template
        # scaling from mm
        self.ranvier_length = 1e-3 * template["ranvier_length"]
        self.para1_length = 1e-3 * template["para1_length"]
        self.para2_length = 1e-3 * template["para2_length"]
        self.node_step = 1e-3 * template["deltax"]

        # copy without scaling
        self.ranvier_nodes = template["ranvier_nodes"]
        self.inter_nodes = template["inter_nodes"]
        self.para1_nodes = template["para1_nodes"]
        self.para2_nodes = template["para2_nodes"]

        self.n_comp = self.get_n_comp(self.downsampled)

        tmp_inter_length = (
            self.node_step - 2 * self.para1_length - 2 * self.para2_length * 2
        )
        if self.fiber_diam >= 5.7:
            self.inter_length = tmp_inter_length / 6
        else:
            self.inter_length = tmp_inter_length / 3
        # check what was provided, axon_length takes precedence
        if axon_length is not None:
            self.axon_length = axon_length
        else:
            self.n_Ranvier = n_Ranvier

        # additional params for NEURON model, see axon.py
        # TODO make properties
        self.axon_d = template["axon_diameter"]
        self.node_d = template["node_diameter"]
        self.para1_d = template["para1_diameter"]
        self.para2_d = template["para2_diameter"]
        self.lamellas = template["lamellas"]

    # ruff: noqa: C901
    def get_local_compartment_coords(self) -> np.ndarray:
        """Get 1-D coordinates of internodal compartments relative to the node at 0.0.

        Parameters
        ----------
        axon_morphology: dict
            geometric description of a single axon

        Returns
        -------
        Nx1 numpy.ndarray

        """
        loc_coords = np.zeros(self.n_comp - 1, dtype=float)
        loc_pos = 0.0  # just for clarity

        if self.fiber_diam >= 5.7:
            if not self.downsampled:
                # only internodal compartments.
                # The distances will be computed from the node of Ranvier using loc_pos
                for inx_loc in np.arange(1, self.n_comp):
                    inx_loc = int(inx_loc)
                    if inx_loc == 1:
                        loc_pos = (self.ranvier_length + self.para1_length) / 2

                    if inx_loc == 2 or inx_loc == 10:
                        loc_pos = loc_pos + (self.para1_length + self.para2_length) / 2
                    if inx_loc == 3 or inx_loc == 9:
                        loc_pos = loc_pos + (self.para2_length + self.inter_length) / 2
                    if inx_loc in [4, 5, 6, 7, 8]:
                        loc_pos = loc_pos + self.inter_length / 1
                    loc_coords[inx_loc - 1] = loc_pos
            else:
                # node -- -- internodal -- -- -- -- internodal -- -- node
                for inx_loc in np.arange(1, self.n_comp):
                    # only internodal compartments.
                    # The distances will be computed from the
                    # node of Ranvier using loc_pos
                    if inx_loc == 1:
                        loc_pos = (
                            (self.ranvier_length + self.inter_length) / 2
                            + self.para1_length
                            + self.para2_length
                        )
                    elif inx_loc == 2:
                        loc_pos = loc_pos + 5 * self.inter_length
                    else:
                        raise RuntimeError("Wrong number of compartments")
                    loc_coords[inx_loc - 1] = loc_pos

        elif self.fiber_diam < 5.7:
            if not self.downsampled:
                for inx_loc in np.arange(1, self.n_comp):
                    if inx_loc == 1:
                        loc_pos = (self.ranvier_length + self.para1_length) / 2
                    if inx_loc == 2 or inx_loc == 7:
                        loc_pos = loc_pos + (self.para1_length + self.para2_length) / 2
                    if inx_loc == 3 or inx_loc == 6:
                        loc_pos = loc_pos + (self.para2_length + self.inter_length) / 2
                    if inx_loc == 4 or inx_loc == 5:
                        loc_pos = loc_pos + self.inter_length  # switch to mm from µm
                    loc_coords[inx_loc - 1] = loc_pos
            else:
                # mode -- -- -- internodal -- -- -- node
                loc_coords[0] = (
                    0.5 * self.ranvier_length
                    + 1.5 * self.inter_length
                    + self.para1_length
                    + self.para2_length
                )
        return loc_coords


class AxonMorphologyMcNeal1976(AxonMorphology):
    """Axon morphology class for the McNeal1976 model."""

    @property
    def n_comp(self):
        """Only nodes and one internodal per segment."""
        # node -- -- -- internodal -- -- -- node
        return 2

    @property
    def node_step(self):
        """Node step."""
        return self.fiber_diam * 0.2

    @node_step.setter
    def node_step(self, value):
        """Node step."""
        _logger.warning(
            "The node step in the McNeal1976 model is fixed."
            "The value remains unchanged."
        )

    @AxonMorphology.downsampled.setter
    def downsampled(self, value):
        """Downsampled never works for McNeal1976."""
        if value is True:
            raise NotImplementedError("Downsampled McNeal1976 not implemented.")
        self._downsampled = value

    def update_axon_morphology(
        self,
        fiber_diam: float,
        axon_length: float | None = None,
        n_Ranvier: int | None = None,
    ) -> dict:
        """Get geometric description of a single axon.

        Parameters
        ----------
        fiber_diam: float
           diameter in micrometers for all fibers in the pathway
        axon_length: float, optional
           axon lengths in mm for all fibers in the pathway
        n_Ranvier: int, optional
           number of nodes of Ranvier per axon.

        Returns
        -------
        dict

        Notes
        -----
        Either axon_length or n_Ranvier needs to be specified.
        """
        self.fiber_diam = fiber_diam

        # check what was provided, axon_length takes precedence
        if axon_length is not None:
            self.axon_length = axon_length
        else:
            self.n_Ranvier = n_Ranvier

    def get_local_compartment_coords(self):
        """Get 1-D coordinates of internodal compartments relative to the node at 0.0.

        Returns
        -------
        Nx1 numpy.ndarray

        """
        if self.downsampled is True:
            raise NotImplementedError("Downsampled McNeal1976 not implemented.")
        loc_coords = np.zeros(self.n_comp - 1, dtype=float)
        # mode -- -- -- internodal -- -- -- node
        loc_coords[0] = self.node_step * 0.5
        return loc_coords


class AxonModels:
    """Model to represent axons for simulation in OSS-DBS."""

    def __init__(self, stim_dir: str, hemis_idx: int, description_file: str):
        """Model to represent axons for simulation in OSS-DBS.

        Fiber trajectories are used to allocate axon models.

        Parameters
        ----------
        stim_dir: str
            Stimulation folder. Lead-DBS settings refer to files in it.
        hemis_idx: int
            hemisphere ID (0 - right, 1 - left)
        description_file: str
            ``oss-dbs_parameters.mat`` written by Lead-DBS or a ``.json``
            file in the custom format, see
            :func:`~ossdbs.axon_processing.allocation_config.read_allocation_config`.
            The settings are validated when the object is created.

        Raises
        ------
        ValueError
            If ``stim_dir`` does not exist or ``hemis_idx`` is invalid.
        AxonInputError
            If the settings are invalid.
        """
        # To find files
        self.stim_dir = stim_dir

        # better safe than sorry because of MATLAB
        hemis_idx = int(hemis_idx)
        if hemis_idx not in [0, 1]:
            raise ValueError("hemis_idx has to be either 0 or 1")

        if hemis_idx == 0:
            self.oss_sim_folder = "OSS_sim_files_rh"
        else:
            self.oss_sim_folder = "OSS_sim_files_lh"

        #: Validated allocation settings
        self.config = read_allocation_config(description_file, stim_dir, hemis_idx)

    @property
    def stim_dir(self):
        """Stimulation directory, where all files are to be found."""
        return self._stim_dir

    @stim_dir.setter
    def stim_dir(self, value: str):
        if not os.path.isdir(value):
            raise ValueError("The provided stimulation directory does not exist.")
        self._stim_dir = value

    @property
    def axon_model(self) -> str:
        """Name of the axon model."""
        return self.config.axon_model

    @property
    def combined_h5_file(self) -> str:
        """HDF5 file the allocated axons are written to."""
        return self.config.output_file

    @property
    def output_directory(self) -> str:
        """Folder of the HDF5 file, where the parameter file is written."""
        return self.config.output_directory

    @property
    def pathway_mat_file(self) -> list[str]:
        """Fiber files, one for all pathways or one per pathway."""
        return self.config.fiber_files

    @property
    def projection_names(self) -> list[str]:
        """Names of the pathways."""
        return [pathway.name for pathway in self.config.pathways]

    @property
    def axon_diams_all(self) -> list[float]:
        """Axon diameter in micrometers per pathway."""
        return [pathway.axon_diameter for pathway in self.config.pathways]

    @property
    def axon_lengths_all(self) -> list[float]:
        """Axon length in mm per pathway."""
        return [pathway.axon_length for pathway in self.config.pathways]

    @property
    def centering_coordinates(self) -> np.ndarray:
        """Points (n x 3) in mm the axons are centered on."""
        return self.config.centering_coordinates

    @property
    def connectome_name(self) -> str:
        """Name of the connectome."""
        return self.config.connectome_name

    def _select_axon_morphology_model(self):
        if "MRG2002" in self.axon_model:
            if "MRG2002_DS" == self.axon_model:
                ax_morph_model = AxonMorphologyMRG2002(downsampled=True)
            else:
                ax_morph_model = AxonMorphologyMRG2002()
        else:
            ax_morph_model = AxonMorphologyMcNeal1976()
        return ax_morph_model

    def _read_fiber_bundles(self) -> list[FiberBundle]:
        """Read the fibers of all pathways, in the order of projection_names.

        Either one file holds all pathways (a single pathway, or one struct
        per pathway as in Lead-DBS Multi-Tract connectomes), or there is one
        file per pathway. See
        :func:`~ossdbs.axon_processing.fibers.read_leaddbs_fibers` for the format.

        Raises
        ------
        AxonInputError
            If a fiber file is invalid.
        """
        if len(self.pathway_mat_file) == 1:
            return read_leaddbs_fibers(
                self.pathway_mat_file[0], names=self.projection_names
            )
        return [
            read_leaddbs_fibers(pathway_file, names=[name])[0]
            for pathway_file, name in zip(
                self.pathway_mat_file, self.projection_names, strict=True
            )
        ]

    def convert_fibers_to_axons(self):
        """Seed axons on the fibers of all pathways.

        All fiber files are read and validated first. The allocated axons
        are then written to ``combined_h5_file``, which is overwritten if
        it exists, and their description to
        ``Allocated_axons_parameters.json`` in the same folder.

        Raises
        ------
        AxonInputError
            If the input is inconsistent or a fiber file is invalid.
            Nothing is written in this case.
        """
        bundles = self._read_fiber_bundles()

        # within a projection (pathway), number of nodes of Ranvier per axon is fixed
        n_Ranvier_per_projection_all = np.zeros(shape=len(bundles), dtype=int)
        n_Neurons_all = np.zeros(shape=len(bundles), dtype=int)
        orig_n_Neurons_all = np.zeros(shape=len(bundles), dtype=int)

        axon_morphology = self._select_axon_morphology_model()

        if os.path.isfile(self.combined_h5_file):
            _logger.info(f"Overwriting {self.combined_h5_file}")
        with h5py.File(self.combined_h5_file, "w") as h5_file:
            # iterate over projections (fibers) and seed axons
            for i, bundle in enumerate(bundles):
                # various geometric parameters for a single axon
                axon_morphology.update_axon_morphology(
                    self.axon_diams_all[i], self.axon_lengths_all[i]
                )

                (
                    n_Ranvier_per_projection_all[i],
                    n_Neurons_all[i],
                    orig_n_Neurons_all[i],
                ) = self._deploy_axons_fibers(bundle, axon_morphology, h5_file)

                _logger.info(
                    f"{n_Neurons_all[i]} axons seeded for "
                    f"{bundle.name} with "
                    f"{n_Ranvier_per_projection_all[i]}"
                    " nodes of Ranvier"
                )

        # only add axon diameters for seeded axons
        self.axon_diams = []
        n_Ranvier_per_projection = []
        n_Neurons = []
        orig_n_Neurons = []
        for i in range(len(self.axon_diams_all)):
            if n_Ranvier_per_projection_all[i] != 0:
                self.axon_diams.append(float(self.axon_diams_all[i]))
                n_Ranvier_per_projection.append(int(n_Ranvier_per_projection_all[i]))
                n_Neurons.append(int(n_Neurons_all[i]))
                orig_n_Neurons.append(int(orig_n_Neurons_all[i]))

        self._save_axon_parameters_in_json(
            n_Ranvier_per_projection, n_Neurons, orig_n_Neurons
        )

    def _save_axon_parameters_in_json(
        self, n_Ranvier_per_projection, n_Neurons, orig_n_Neurons
    ):
        """Save minimally required axon description in a .json file.

        Parameters
        ----------
        n_Ranvier_per_projection: list
            number of nodes of Ranvier for axons of each pathway (one entry per pathway)
        n_Neurons: list
            number of neurons seeded per pathway
        orig_n_Neurons: list
            number of neurons per pathway as defined
            in the connectome (before Kuncel pre-filtering)
        """
        # dictionary to store axon parameters
        axon_dict = {
            "n_Ranvier": n_Ranvier_per_projection,
            "axon_diams": self.axon_diams,
            "Axon_Model_Type": self.axon_model,
            "Name_prepared_neuron_array": self.combined_h5_file,
            "Neuron_model_array_prepared": True,
            "N_seeded_neurons": n_Neurons,
            "N_orig_neurons": orig_n_Neurons,
            "connectome_name": self.connectome_name,
        }

        parameter_file = os.path.join(
            self.output_directory, "Allocated_axons_parameters.json"
        )
        with open(parameter_file, "w") as save_as_dict:
            json.dump(axon_dict, save_as_dict)

    def _deploy_axons_fibers(
        self,
        bundle: FiberBundle,
        axon_morphology: AxonMorphology,
        h5_file: h5py.File,
    ):
        """Convert the fibers of one pathway to axons and store them.

        Parameters
        ----------
        bundle: FiberBundle
            validated fibers of the pathway
        axon_morphology: AxonMorphology
            geometric description of a single axon
        h5_file: h5py.File
            open file in which the axons are stored

        Returns
        -------
        int
            number of nodes of Ranvier for axons in this pathway.
            0 if the pathway has no fibers.
        int
            number of axons seeded for the pathway
        int
            number of fibers of the pathway before pre-filtering
            (see :attr:`~ossdbs.axon_processing.fibers.FiberBundle.orig_count`)

        Notes
        -----
        Each pathway is stored as a group named after the pathway, with one
        2-D dataset ``axon<i>`` per axon. The attribute ``inx`` of a dataset
        holds the id of the fiber the axon was placed on.
        No group is created for a pathway without fibers.

        """
        if bundle.n_streamlines == 0:
            _logger.warning(
                f"{bundle.name}: pathway contains no fibers. No axons were seeded."
            )
            return 0, 0, 0

        # resample streamlines to nodes of Ranvier
        streamlines_resampled, _, inx_orig_resampled = resample_fibers_to_Ranviers(
            bundle.streamlines,
            axon_morphology.node_step,
            axon_morphology.n_Ranvier,
            bundle.ids.tolist(),
        )

        # truncate streamlines to match selected axon length
        # axons are seeded on the segment closest to active contacts
        # or other ROI, see self.centering_coordinates
        streamlines_axons = place_axons_on_streamlines(
            streamlines_resampled, axon_morphology.n_Ranvier, self.centering_coordinates
        )

        # streamlines_axons already contain the position of Ranvier nodes.
        # Now we get internodal compartments
        # and store all coordinates in a 3D array:
        # compartment index, spatial axis, axon index
        axon_array = np.zeros(
            (axon_morphology.n_segments, 3, len(streamlines_axons)), dtype=float
        )

        # 2-D version for Paraview visualization
        axon_array_2D = np.zeros(
            (axon_morphology.n_segments * len(streamlines_axons), 4), dtype=float
        )

        # save axons as separate datasets within groups that correspond to pathways
        g = h5_file.create_group(bundle.name)

        # get local coordinates for internodal compartments
        local_comp_coords = axon_morphology.get_local_compartment_coords()
        glob_ind = 0
        for inx_axn in range(len(streamlines_axons)):
            inx_comp = 0
            for inx in range(axon_morphology.n_Ranvier - 1):
                # compartments are seeded along the internodal vector
                internodal_vector_normalized = normalized(
                    streamlines_axons[inx_axn][inx + 1]
                    - streamlines_axons[inx_axn][inx]
                )

                # positions for nodes of Ranvier are known
                axon_array[inx_comp, :, inx_axn] = streamlines_axons[inx_axn][inx]

                # now place the compartments until the next node
                for loc_comp_inx in range(1, axon_morphology.n_comp):
                    axon_array[inx_comp + loc_comp_inx, :, inx_axn] = (
                        axon_array[inx_comp, :, inx_axn]
                        + local_comp_coords[loc_comp_inx - 1]
                        * internodal_vector_normalized[0][:]
                    )

                inx_comp = inx_comp + axon_morphology.n_comp

            # last node of Ranvier
            axon_array[-1, :, inx_axn] = streamlines_axons[inx_axn][-1]

            axon_array_2D[glob_ind : glob_ind + axon_morphology.n_segments, :3] = (
                axon_array[:, :, inx_axn]
            )
            axon_array_2D[glob_ind : glob_ind + axon_morphology.n_segments, 3] = (
                inx_axn + 1
            )  # because in Matlab they start from 1

            dst = g.create_dataset(
                "axon" + str(inx_axn), data=axon_array[:, :, inx_axn]
            )

            # store "the original" index of the axon
            dst.attrs["inx"] = inx_orig_resampled[inx_axn]

            glob_ind = glob_ind + axon_morphology.n_segments

        return axon_morphology.n_Ranvier, len(streamlines_axons), bundle.orig_count
