# Run from this folder with OSS-DBS installed (e.g. "uv run bash test.sh").

# write synthetic fibers in the Lead-DBS format (fibers.mat)
python make_fibers.py

# allocate axons as described in allocation.json; the first argument is the
# stimulation folder, which is only used for Lead-DBS settings
prepareaxonmodel . --hemi_side 0 --description_file allocation.json
