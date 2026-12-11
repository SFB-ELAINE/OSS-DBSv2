Axon models
===========

OSS-DBSv2 supports pathway-based analyses in which extracellular fields are
sampled along trajectories and then coupled to axon models. This extends the
workflow beyond field simulation toward estimates of neural pathway activation.

Workflow overview
-----------------

A typical pathway-based workflow consists of:

1. generating or importing pathway trajectories
2. evaluating the extracellular solution along those pathways
3. mapping the sampled signal to a neuron model
4. computing activation-related outputs

This part of the software is more specialized than the basic volume conductor
workflow, but it becomes essential when the scientific question focuses on
which pathways are activated rather than only how far the field spreads.

Implemented model families
--------------------------

The codebase includes morphology handling for models such as MRG2002 and
McNeal1976, together with a neuron-simulation abstraction for running pathway
activation analyses.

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
:func:`scipy.io.savemat`.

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
