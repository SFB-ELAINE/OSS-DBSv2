"""Write fibers for the MRG2002 example from the bundled McNeal1976 axons.

The axons of ``../Allocated_axons.h5`` (three pathways, 13.2 mm long) are
used as fibers, so that MRG2002 axons can be allocated on the same
trajectories. Every fourth axon is kept: an MRG2002 axon has four times as
many points as a McNeal1976 axon, and the memory of the field computation
grows with the number of points. The fibers are written in the Lead-DBS
format to ``fibers.mat``, one struct per pathway.
"""

import h5py
import numpy as np
from scipy.io import savemat

STEP = 4  # keep every fourth axon


def pathway(group):
    """Lead-DBS fields of one pathway, one fiber per kept axon."""
    axons = [group[f"axon{i}"][()] for i in range(0, len(group), STEP)]
    ids = np.concatenate([np.full(len(a), i + 1) for i, a in enumerate(axons)])
    return {
        # x, y, z in mm and the fiber id
        "fibers": np.column_stack([np.vstack(axons), ids]),
        # number of points per fiber
        "idx": np.array([[len(a)] for a in axons]),
        # number of fibers before any pre-filtering; the kept axons stand for
        # the whole pathway, so that the percentages compare with those of
        # the McNeal1976 example
        "origNum": len(axons),
    }


if __name__ == "__main__":
    with h5py.File("../Allocated_axons.h5", "r") as f:
        savemat("fibers.mat", {name: pathway(f[name]) for name in f})
    print("Wrote fibers.mat")
