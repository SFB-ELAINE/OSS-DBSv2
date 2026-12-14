Axon models
===========

OSS-DBSv2 supports pathway-based analyses in which extracellular fields are
sampled along trajectories and then coupled to axon models. This extends the
workflow beyond field simulation toward estimates of neural pathway activation.

Workflow overview
-----------------

Pathway activation modelling (PAM) runs in three stages, each a command of its
own:

1. **Axon allocation**: ``prepareaxonmodel`` places axons on fibers and writes
   them to ``Allocated_axons.h5``, described by
   ``Allocated_axons_parameters.json`` (see :ref:`allocation-settings`).
2. **Field computation**: ``ossdbs`` computes the electric potential along the
   axons (``PointModel.Pathway`` in the input settings) and writes it to
   ``oss_time_result_PAM.h5`` in the results folder.
3. **Pathway activation**: ``run_pathway_activation`` simulates the axons in
   this potential with NEURON and writes, per pathway, the percentages of
   activated and damaged axons (``Pathway_status_<pathway>.json``) and the
   state of each axon (``Axon_state_<pathway>.mat``/``.csv``).

When PAM is run from Lead-DBS, Lead-DBS calls all three. The folder
``examples/PAM`` runs them by hand: its ``axonAlloc_Example`` allocates axons on
synthetic fibers, the other files compute the field and the activation for
three pathways.

.. code-block:: bash

   prepareaxonmodel <stimulation folder> --hemi_side 0 --description_file allocation.json
   ossdbs oss_dbs_parameters.json
   run_pathway_activation oss_dbs_parameters.json

This part of the software is more specialized than the basic volume conductor
workflow, but it becomes essential when the scientific question focuses on
which pathways are activated rather than only how far the field spreads.

Implemented model families
--------------------------

The codebase includes morphology handling for models such as MRG2002 and
McNeal1976, together with a neuron-simulation abstraction for running pathway
activation analyses.

The axon length sets the number of nodes of Ranvier: one node per node step
that fits into the length, made odd. The node step is the distance between
two nodes:

- McNeal1976: 100 fiber diameters plus 2.5 um, e.g. 0.3025 mm at 3 um.
- MRG2002: from the model parameters for the fiber diameter, e.g. 0.278 mm at
  3 um and 0.5 mm at 5.7 um.

The positions of the compartments are computed in Python, and their lengths
are written to the NEURON templates. So NEURON has each compartment where its
potential was computed.

When to use this part of the toolbox
------------------------------------

- use it when tract-based activation is a central study outcome
- skip it for a first validation run focused only on electric fields or basic
  VTA-like analyses
- treat it as a separate workflow layer that builds on a correct and stable
  volume conductor setup

Fiber input files
-----------------

Axons are placed on fibers (streamlines), for example from a normative or
patient-specific connectome. Each fiber yields at most one axon. The axon
is centered on the point of the fiber closest to the active contacts (or to
the centering coordinates given in a custom description file) and shifted
along the fiber where it would otherwise extend beyond one of its ends.
Fibers shorter than the axon are skipped.

Fiber files use the Lead-DBS format. They are MAT-files, either MATLAB v7.3
(HDF5-based) or older MAT-files (v5/v7), as written by MATLAB or by
:func:`scipy.io.savemat`. Other tractography formats, such as TrackVis
(``.trk``) or MRtrix (``.tck``), are not read; convert them to this format
first, for example with Lead-DBS.

When pathway activation is run from Lead-DBS, these files are created
automatically. Lead-DBS filters the connectome, keeping the fibers close to
the active contacts, and saves them as ``data1.mat`` (right hemisphere) and
``data2.mat`` (left hemisphere) in ``<stimulation folder>/<connectome name>/``.
The format below matters if you prepare fibers yourself.

Single pathway
^^^^^^^^^^^^^^

A file with a single pathway contains the following variables:

``fibers`` (required)
   Array of size ``n_points x 4`` or ``n_points x 5``. Columns 1--3 are the
   x, y and z coordinates in mm. Column 4 is the fiber id. The optional
   column 5 holds the fiber id in the original connectome; it is written by
   Lead-DBS and ignored by OSS-DBS. The points of one fiber are stored in
   consecutive rows.

``idx`` (required)
   Vector with one entry per fiber: the number of points of that fiber, in
   the order in which the fibers are stored. Its sum must equal
   ``n_points``. Row and column vectors are accepted.

``origNum`` (optional)
   Number of fibers before any pre-filtering, for example in the full
   connectome. It is the reference for the percentage of activated fibers.
   If it is missing, the number of fibers in the file is used and a warning
   is logged.

``voxmm`` (optional)
   Character array. If present, it must be ``'mm'``. Files with voxel
   coordinates (``'vox'``) are rejected.

The following rules apply:

- Fibers are separated by ``idx``, as in Lead-DBS. Files without ``idx`` are
  rejected.
- Every fiber needs at least two points, and all coordinates must be
  finite.
- The fiber id (column 4) must be the same for all points of a fiber, and
  ids must be unique within a pathway. They need not be consecutive. The
  ids are stored with the allocated axons and returned with the results;
  Lead-DBS uses them to map the activation back onto its fibers.
- The coordinates must be given in mm in the coordinate system of the
  images used for the volume conductor model, that is in template space
  (e.g. MNI) for template-space simulations and in the patient's anchor
  space for native-space simulations. This cannot be verified from the
  fiber file. Fibers in the wrong space usually end up outside the model
  domain.

Multiple pathways
^^^^^^^^^^^^^^^^^

A file can hold several pathways. It then contains one struct per pathway,
and each struct has the fields described above. The struct names are used as
pathway names and must not contain ``/``. Lead-DBS writes this layout for
Multi-Tract connectomes.

A pathway without fibers is valid if both ``fibers`` and ``idx`` are empty.
Lead-DBS writes such pathways when a tract does not pass close to the active
contacts. No axons are placed on them.

Creating fiber files
^^^^^^^^^^^^^^^^^^^^

In MATLAB, a single pathway with two fibers is saved as follows:

.. code-block:: matlab

   streamlines = {[0 0 0; 0 0.5 1; 0 1 2], [1 0 0; 1 0 1.5]};  % in mm
   idx = cellfun(@(s) size(s, 1), streamlines)';
   ids = repelem((1:numel(streamlines))', idx);
   fibers = [vertcat(streamlines{:}), ids];
   origNum = numel(streamlines);
   voxmm = 'mm';
   save('my_tract.mat', 'fibers', 'idx', 'origNum', 'voxmm', '-v7.3');

For several pathways, put the fields in one struct per pathway and save the
structs as variables:

.. code-block:: matlab

   tracts.DRTT = struct('fibers', fibers, 'idx', idx, 'origNum', origNum);
   save('my_tracts.mat', '-struct', 'tracts', '-v7.3');

In Python, use :func:`scipy.io.savemat`. Dictionaries are saved as structs,
so several pathways are saved by passing one dictionary per pathway:

.. code-block:: python

   import numpy as np
   from scipy.io import savemat

   streamlines = [
       np.array([[0.0, 0.0, 0.0], [0.0, 0.5, 1.0], [0.0, 1.0, 2.0]]),  # in mm
       np.array([[1.0, 0.0, 0.0], [1.0, 0.0, 1.5]]),
   ]
   idx = np.array([len(s) for s in streamlines])
   ids = np.repeat(np.arange(1, len(streamlines) + 1), idx)
   fibers = np.column_stack([np.vstack(streamlines), ids])
   savemat(
       "my_tract.mat",
       {"fibers": fibers, "idx": idx[:, None], "origNum": 2, "voxmm": "mm"},
   )

Prefer :func:`scipy.io.savemat` over writing HDF5 files with ``h5py``. MATLAB
v7.3 files store arrays in column-major order, so a file written with
``h5py`` must contain the transposed arrays (``fibers`` with shape
``(4, n_points)`` or ``(5, n_points)``). Files that seem to be stored in the
wrong orientation are rejected with a corresponding message.

Validation
^^^^^^^^^^

When axons are allocated, with ``prepareaxonmodel`` or
:meth:`~ossdbs.axon_processing.axon_models.AxonModels.convert_fibers_to_axons`, all fiber
files are read and validated before anything is written. If a file does not
follow the format, an :class:`~ossdbs.axon_processing.fibers.AxonInputError`
names the file, the pathway and the field, and no output is written.
Otherwise, an existing file of allocated axons (``Allocated_axons.h5`` when
called from Lead-DBS) is overwritten.

To check a file beforehand, read it with
:func:`ossdbs.axon_processing.fibers.read_leaddbs_fibers`, which applies the
same checks:

.. code-block:: python

   from ossdbs.axon_processing.fibers import read_leaddbs_fibers

   for bundle in read_leaddbs_fibers("my_tract.mat"):
       print(bundle.name, bundle.n_streamlines, bundle.orig_count)

.. _allocation-settings:

Allocation settings
-------------------

The allocation is described by a settings file: which fiber files to read,
the axon model, the axon diameter and length per pathway, where to center
the axons and where to store them. Two formats are supported, chosen by the
file extension:

- ``oss-dbs_parameters.mat``, written by Lead-DBS (``.mat``)
- a custom JSON file for use without Lead-DBS (``.json``)

Axons are allocated on the command line with

.. code-block:: bash

   prepareaxonmodel <stimulation folder> --hemi_side 0 --description_file <settings file>

or in Python with

.. code-block:: python

   from ossdbs.axon_processing import AxonModels

   axon_models = AxonModels("stimulation_folder", 0, "settings.json")
   axon_models.convert_fibers_to_axons()

The stimulation folder and the hemisphere (``0``: right, ``1``: left) are
only used for Lead-DBS settings, but have to be given in both cases and the
folder has to exist.

The settings are validated when they are read, before any fiber file is
opened. Invalid settings raise an
:class:`~ossdbs.axon_processing.fibers.AxonInputError` that names the
settings file and the key or field. To check a file beforehand, read it with
:func:`~ossdbs.axon_processing.allocation_config.read_allocation_config`.

Custom JSON format
^^^^^^^^^^^^^^^^^^

The file contains one JSON object with the following keys:

``pathway_mat_file`` (required)
   List of fiber files in the Lead-DBS format (see `Fiber input files`_).
   Either one file that holds all pathways, or one file per pathway in the
   order of the pathways.

``axon_diams_all`` (required)
   List of numbers: the fiber diameter in micrometers, one per pathway. It is
   the same for all axons of a pathway. For ``MRG2002`` and ``MRG2002_DS``,
   parameters exist only for 2.0, 3.0, 5.7, 7.3, 8.7, 10.0, 11.5, 12.8, 14.0,
   15.0 and 16.0 micrometers. ``McNeal1976`` accepts any positive diameter.

``axon_lengths_all`` (required)
   List of numbers: the axon length in mm, one per pathway.

``centering_coordinates`` (required)
   List of ``[x, y, z]`` points in mm, at least one, in the same coordinate
   system as the fibers. Each axon is centered on the point of its fiber that
   is closest to any of these points, typically the active contacts.

``axon_model`` (required)
   ``"MRG2002"``, ``"MRG2002_DS"`` (downsampled MRG2002) or
   ``"McNeal1976"``.

``combined_h5_file`` (required)
   HDF5 file the allocated axons are written to. ``.h5`` is appended if
   missing.

``projection_names`` (optional)
   List of pathway names, one per pathway. For a fiber file with several
   pathways, the names of the structs to read, in the order of the other
   lists. Required if a single fiber file holds several pathways. Defaults
   to the names of the fiber files without extension.

``connectome_name`` (optional)
   Name of the connectome, stored in the parameter file. Defaults to
   ``"MyTracts"``.

The following rules apply:

- There is one pathway per entry of ``projection_names`` (or per fiber
  file if it is not given). ``axon_diams_all`` and ``axon_lengths_all`` need
  exactly one entry per pathway.
- Pathway names must be unique and must not contain ``/``.
- Relative paths are relative to the working directory, not to the
  settings file.
- Unknown keys are ignored with a warning, so that misspelled keys are
  noticed.

Example with two pathways stored in one fiber file:

.. code-block:: json

   {
       "pathway_mat_file": ["fibers/motor_tracts.mat"],
       "projection_names": ["DRTT", "BA6"],
       "axon_diams_all": [5.7, 3.0],
       "axon_lengths_all": [15.0, 10.0],
       "centering_coordinates": [[12.3, -13.1, -7.9]],
       "axon_model": "MRG2002",
       "combined_h5_file": "results/Allocated_axons.h5",
       "connectome_name": "Motor tracts"
   }

Lead-DBS settings
^^^^^^^^^^^^^^^^^

Lead-DBS writes ``oss-dbs_parameters.mat`` (MATLAB v7.3) into the
stimulation folder. Older MAT-file versions are read as well. The following
fields of the struct ``settings`` are read:

``neuronModel``
   Axon model, as in ``axon_model`` above. Defaults to ``McNeal1976`` if
   the field is missing.

``connectome``
   Name of the connectome. Names of Multi-Tract connectomes start with
   ``'Multi-Tract: '``.

``connectomeTractNames``
   Cell array with the pathway names. Only read for Multi-Tract connectomes;
   a single connectome has one pathway named ``default``.

``axonLength``, ``fiberDiameter``
   One value per pathway, as ``axon_lengths_all`` and ``axon_diams_all``
   above.

``contactLocation``
   Cell array with one ``n_contacts x 3`` array of contact coordinates per
   hemisphere (right first).

``stimSetMode``, ``Phi_vector``
   The axons are centered on the active contacts, i.e. contacts with an
   amplitude that is neither zero nor NaN. Without StimSets
   (``stimSetMode`` false), the amplitudes are read from ``Phi_vector``
   (``2 x n_contacts``, right hemisphere first). With StimSets, a contact is
   active if it is active in any protocol of the StimSets protocol file. At
   least one contact has to be active.

The other files are expected in the stimulation folder, with ``<hemi>``
being ``rh`` or ``lh``, ``<n>`` being 1 (right) or 2 (left) and ``<i>``
being 0 (right) or 1 (left):

Fiber file
   ``<connectome>/data<n>.mat``, written by Lead-DBS. For Multi-Tract
   connectomes, the folder is named without the ``'Multi-Tract: '`` prefix.

StimSets protocol file
   ``OSS_sim_files_<hemi>/Current_protocols_<i>.csv``, one row per
   protocol and one column per contact, with a header row.

Allocated axons
   ``OSS_sim_files_<hemi>/Allocated_axons.h5``

Output files
^^^^^^^^^^^^

The allocation writes two files, which are overwritten if they exist. They
are the input of the pathway activation step and are given in the OSS-DBS
input settings: the axons in ``PointModel.Pathway.FileName``, the parameter
file in ``PathwayFile``. Both files are validated when they are read.

Allocated axons (HDF5, the file given in the settings)
   One group per pathway, named after the pathway, with one dataset
   ``axon0``, ``axon1``, ... per axon. Each dataset is an
   ``n_points x 3`` array with the coordinates in mm of the compartments of
   the axon. Its attribute ``inx`` holds the id of the fiber the axon was
   placed on. No group is created for a pathway without fibers.

``Allocated_axons_parameters.json`` (next to the HDF5 file)
   A JSON object with the keys

   - ``Axon_Model_Type``: axon model
   - ``connectome_name``: name of the connectome
   - ``pathway_names``: names of the pathways with axons
   - ``axon_diams``: fiber diameter in micrometers
   - ``n_Ranvier``: number of nodes of Ranvier per axon
   - ``N_seeded_neurons``: number of allocated axons
   - ``N_orig_neurons``: number of fibers before pre-filtering, the
     reference for the percentage of activated fibers
   - ``Name_prepared_neuron_array``: the HDF5 file

   All keys but the last are lists with one entry per pathway, in the order
   of ``pathway_names``. They are matched to the HDF5 groups by name. Files
   written by older versions have no ``pathway_names``; their lists are
   matched to the groups by position, which assumes the pathways were
   allocated in alphabetical order. A warning is logged in this case.

Axons that are (partially) outside the computational domain are not
simulated. If this applies to more than 10 % of all axons, a warning is
logged, and if it applies to all of them, the simulation stops. The usual
cause is that the fibers are not in the coordinate system of the images, or
that the domain is too small for the axon length.

Related pages
-------------

- :doc:`point_analysis` — lattice and pathway evaluation that feeds into
  axon models
- :doc:`volume_conductor_model` — the upstream FEM solve
- :doc:`input_settings` — ``PointModel.Pathway`` configuration

API reference
-------------

Fiber input
^^^^^^^^^^^

.. automodule:: ossdbs.axon_processing.fibers
    :members:
    :show-inheritance:

Allocation settings
^^^^^^^^^^^^^^^^^^^

.. automodule:: ossdbs.axon_processing.allocation_config
    :members:
    :show-inheritance:

Allocated axons
^^^^^^^^^^^^^^^

.. automodule:: ossdbs.axon_processing.allocated_axons
    :members:

Axon models
^^^^^^^^^^^

.. automodule:: ossdbs.axon_processing.axon_models
    :members:
    :undoc-members:
    :show-inheritance:

Neuron simulator
^^^^^^^^^^^^^^^^

.. automodule:: ossdbs.axon_processing.neuron_model
    :members:
    :undoc-members:
    :show-inheritance:
