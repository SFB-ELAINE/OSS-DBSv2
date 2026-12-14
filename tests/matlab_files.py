"""Writers for the MATLAB files that Lead-DBS hands to OSS-DBS.

MATLAB v7.3 files are written with h5py using the same layout as MATLAB:
an HDF5 file with a 512-byte userblock, arrays stored with reversed
dimensions (column-major), char arrays as uint16 character codes, empty
arrays marked by the ``MATLAB_empty`` attribute, structs as groups and cell
arrays as object references into ``#refs#``.
"""

import h5py
import numpy as np

#: Contact coordinates (mm) of the right hemisphere; the left one is mirrored.
CONTACTS = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 2.0], [0.0, 0.0, 4.0]])

#: Amplitudes per hemisphere (rows: right, left) and contact. NaN marks
#: unused contacts. Right: contact 1 active; left: contact 2 active.
PHI_VECTOR = np.array([[np.nan, -1.0, 0.0], [np.nan, np.nan, -2.0]])


def write_v73(path, variables):
    """Write variables like MATLAB's save(..., '-v7.3').

    Dictionaries become structs, strings char arrays and everything else
    double arrays.
    """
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
        matlab_char(parent, name, value)
    else:
        array = np.asarray(value, dtype=float)
        if array.size == 0:
            dataset = parent.create_dataset(name, data=np.zeros(2, dtype=np.uint64))
            dataset.attrs["MATLAB_empty"] = np.uint8(1)
        else:
            dataset = parent.create_dataset(name, data=np.atleast_2d(array).T)
        dataset.attrs["MATLAB_class"] = np.bytes_("double")


def matlab_char(parent, name, text):
    """Character array as stored by MATLAB in v7.3 files."""
    dataset = parent.create_dataset(
        name, data=np.array([[ord(c)] for c in text], dtype=np.uint16)
    )
    dataset.attrs["MATLAB_class"] = np.bytes_("char")
    return dataset


def straight_fibers(x_offsets, length=30.0, step=0.5, ids=None):
    """Lead-DBS fields for straight fibers along z, centered at z=0.

    ``origNum`` is set to ten times the number of fibers.
    """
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


def write_leaddbs_parameters(
    path,
    connectome,
    tract_names=(),
    stimsets=False,
    neuron_model="McNeal1976",
    axon_lengths=None,
    fiber_diameters=None,
    phi_vector=PHI_VECTOR,
    omit=(),
):
    """Write a minimal oss-dbs_parameters.mat (v7.3) as Lead-DBS does.

    Only the fields read for the axon allocation are written: the struct
    ``settings`` with neuronModel, connectome, connectomeTractNames (cell),
    stimSetMode, Phi_vector (2 x n_contacts, right hemisphere first),
    contactLocation (cell with one n_contacts x 3 array per hemisphere),
    axonLength and fiberDiameter (column vectors, one entry per pathway).
    Fields named in ``omit`` are left out.
    """
    n_tracts = max(len(tract_names), 1)
    if axon_lengths is None:
        axon_lengths = [10.0] * n_tracts
    if fiber_diameters is None:
        fiber_diameters = [3.0] * n_tracts
    with h5py.File(path, "w", userblock_size=512) as file:
        refs = file.create_group("#refs#")
        settings = file.create_group("settings")
        settings.attrs["MATLAB_class"] = np.bytes_("struct")
        matlab_char(settings, "neuronModel", neuron_model)
        matlab_char(settings, "connectome", connectome)

        name_refs = [
            matlab_char(refs, f"tract{i}", name).ref
            for i, name in enumerate(tract_names)
        ]
        if name_refs:
            dataset = settings.create_dataset(
                "connectomeTractNames",
                data=np.array([name_refs], dtype=h5py.ref_dtype),
            )
        else:
            dataset = settings.create_dataset(
                "connectomeTractNames", data=np.zeros(2, dtype=np.uint64)
            )
            dataset.attrs["MATLAB_empty"] = np.uint8(1)
        dataset.attrs["MATLAB_class"] = np.bytes_("cell")

        location_refs = []
        for hemi, sign in (("rh", 1.0), ("lh", -1.0)):
            refs.create_dataset(f"loc_{hemi}", data=(sign * CONTACTS).T)
            location_refs.append([refs[f"loc_{hemi}"].ref])
        dataset = settings.create_dataset(
            "contactLocation", data=np.array(location_refs, dtype=h5py.ref_dtype)
        )
        dataset.attrs["MATLAB_class"] = np.bytes_("cell")

        settings.create_dataset("stimSetMode", data=np.array([[float(stimsets)]]))
        settings.create_dataset("Phi_vector", data=np.asarray(phi_vector).T)
        # MATLAB column vectors (n x 1) are stored as 1 x n
        settings.create_dataset("axonLength", data=np.array([axon_lengths]))
        settings.create_dataset("fiberDiameter", data=np.array([fiber_diameters]))

        for field in omit:
            del settings[field]


def write_stim_protocols(path, rows):
    """Write a StimSets protocol file (one row of amplitudes per protocol)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("Contact_0,Contact_1,Contact_2\n" + "\n".join(rows) + "\n")
