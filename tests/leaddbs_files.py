"""Minimal input files as written by Lead-DBS for the pathway activation.

``oss-dbs_parameters.mat`` is a MATLAB v7.3 file, i.e. HDF5 with transposed
arrays, characters stored as uint16 and cell arrays as references into
``#refs#``. ``AxonModels`` reads these fields of its ``settings`` struct:

- ``neuronModel``: ``MRG2002`` or ``McNeal1976`` (optional).
- ``connectome``: name of the connectome. For ``Multi-Tract: <name>``, the
  pathways prefiltered by Lead-DBS are in ``<stim_dir>/<name>/data1.mat``
  (right) and ``data2.mat`` (left), one per name in ``connectomeTractNames``.
- ``stimSetMode``: 1 if StimSets are used. The protocols are then read from
  ``OSS_sim_files_rh/Current_protocols_0.csv`` (``_lh``, ``_1`` for the left
  hemisphere): a header ``Contact_0,Contact_1,...`` and one row of currents
  per protocol, NaN for inactive contacts.
- ``Phi_vector``: amplitude per contact and hemisphere, NaN for inactive
  contacts (used without StimSets).
- ``contactLocation``: one cell per hemisphere with the contact coordinates.
- ``axonLength``, ``fiberDiameter``: one value per pathway.
"""

import h5py
import numpy as np


def _char(group, name, text):
    group.create_dataset(name, data=np.array([[ord(c)] for c in text], np.uint16))


def write_oss_dbs_parameters(path, connectome, tract_names, stimsets=False):
    """Write oss-dbs_parameters.mat for three contacts and return their locations.

    Without StimSets, contact 1 of the right hemisphere is active.
    """
    contacts = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 2.0], [0.0, 0.0, 4.0]])
    with h5py.File(path, "w") as f:
        s = f.create_group("settings")
        _char(s, "neuronModel", "McNeal1976")
        _char(s, "connectome", connectome)
        refs = f.create_group("#refs#")
        names = []
        for i, name in enumerate(tract_names):
            _char(refs, f"name{i}", name)
            names.append(refs[f"name{i}"].ref)
        s.create_dataset(
            "connectomeTractNames", data=np.array([names], dtype=h5py.ref_dtype)
        )
        refs.create_dataset("loc_rh", data=contacts.T)
        refs.create_dataset("loc_lh", data=-contacts.T)
        s.create_dataset(
            "contactLocation",
            data=np.array([[refs["loc_rh"].ref], [refs["loc_lh"].ref]]),
            dtype=h5py.ref_dtype,
        )
        s.create_dataset("stimSetMode", data=np.array([[float(stimsets)]]))
        phi = np.array([[np.nan, -1.0, 0.0], [np.nan, np.nan, np.nan]]).T
        s.create_dataset("Phi_vector", data=phi)
        s.create_dataset("axonLength", data=np.full((1, len(tract_names)), 20.0))
        s.create_dataset("fiberDiameter", data=np.full((1, len(tract_names)), 3.0))
    return contacts
