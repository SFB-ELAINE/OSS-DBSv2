# PAM Examples

Pathway activation modelling (PAM) runs in three stages:

1. **Axon allocation** (`prepareaxonmodel`): axons are placed on fibers and
   written to `Allocated_axons.h5`, together with their description,
   `Allocated_axons_parameters.json`.
2. **Field computation** (`ossdbs`): the electric potential is computed along
   the axons.
3. **Pathway activation** (`run_pathway_activation`): NEURON simulates the
   axons in this potential.

The input formats are described in the documentation page *Axon models*
(`docs/axon_models.rst`).

## Contents

- `axonAlloc_Example/`: stage 1 with synthetic fibers and a custom JSON
  settings file
- `oss_dbs_parameters.json`, `Allocated_axons.h5`,
  `Allocated_axons_parameters.json`: stages 2 and 3 for three pathways
  (McNeal1976 axons, 3.0 um, 43 nodes of Ranvier). The axons were allocated
  on the axons of the convergence study, the MRI is the convergence study's
  (`../ConvergenceStudy/PAM/segmask.nii.gz`).
- `NEURON_Test/`, `NEURON_McNeal_Test/`: stage 3 as Python scripts
- `NEURON_MRG_Test/`: all three stages with the MRG2002 model, on the same
  three pathways (see below)

## Prerequisites

- OSS-DBS installed, e.g. with `uv sync` in the repository root. The commands
  below use `uv run`, which also puts NEURON's compiler on the `PATH`.
- NEURON, for stage 3. For Windows, see `docs/windows_neuron_setup.rst`.

## Stage 1: Axon allocation

```
cd examples/PAM/axonAlloc_Example
uv run python make_fibers.py
uv run prepareaxonmodel . --hemi_side 0 --description_file allocation.json
```

`make_fibers.py` writes two pathways of straight fibers next to the
electrode of `../oss_dbs_parameters.json` to `fibers.mat` (Lead-DBS format).
`allocation.json` describes the allocation: the pathways, the axon model,
diameter and length, and the point to center the axons on (the second
contact). The axons are written to `Allocated_axons.h5`.

When PAM is run from Lead-DBS, Lead-DBS prepares the fibers and the settings
file (`oss-dbs_parameters.mat`) and calls this step itself.

## Stage 2: Field computation

From `examples/PAM`:

```
uv run ossdbs oss_dbs_parameters.json
```

This computes the potential along the axons of `Allocated_axons.h5`
(`PointModel.Pathway.FileName`) and writes it to
`Results_rh/oss_time_result_PAM.h5`. Axons (partially) outside the
computational domain are not simulated; their number is logged per pathway.
It needs about 8.5 GB of memory.

## Stage 3: Pathway activation

From `examples/PAM`:

```
uv run run_pathway_activation oss_dbs_parameters.json
```

This reads `Allocated_axons_parameters.json` (`PathwayFile`) and writes, per
pathway, `Pathway_status_<pathway>.json` (percentages of activated, damaged
and CSF-affected axons) and `Axon_state_<pathway>.mat/.csv` to `Results_rh`.

The scripts `NEURON_Test/test.py` and `NEURON_McNeal_Test/test.py` do the
same from Python and write their results to `pam_results` in their folder:

```
uv run python NEURON_McNeal_Test/test.py
```

## All stages with the MRG2002 model

An axon model needs axons allocated for it: an MRG2002 axon of 3.0 um with
23 nodes of Ranvier has 177 points, a McNeal1976 axon 45. Simulating axons
allocated for another model stops with a message saying so.
`NEURON_MRG_Test` therefore allocates its own axons. From
`examples/PAM/NEURON_MRG_Test`:

```
uv run bash test.sh
```

This runs

1. `make_fibers.py`: every fourth of the bundled McNeal1976 axons becomes a
   fiber (`fibers.mat`). The memory of the field computation grows with the
   number of points; with fewer axons it stays at about 5 GB.
2. `prepareaxonmodel . --hemi_side 0 --description_file allocation.json`:
   MRG2002 axons (3.0 um, 6.5 mm, which gives 23 nodes of Ranvier) are
   centered on the active contacts 2 to 4.
3. `ossdbs oss_dbs_parameters.json`: the field along these axons
   (`Results_rh`).
4. `python test.py`: the NEURON simulation (`pam_results`).

It takes about a minute.
