# Run from this folder with OSS-DBS and NEURON installed
# (e.g. "uv run bash test.sh").
set -e

# use the bundled McNeal1976 axons as fibers (fibers.mat)
python make_fibers.py

# allocate MRG2002 axons (3.0 um, 23 nodes of Ranvier) on them, centered on
# the active contacts 2 to 4: Allocated_axons.h5 and
# Allocated_axons_parameters.json
prepareaxonmodel . --hemi_side 0 --description_file allocation.json

# compute the electric potential along these axons (Results_rh)
ossdbs oss_dbs_parameters.json

# simulate the axons with NEURON (pam_results)
python test.py
