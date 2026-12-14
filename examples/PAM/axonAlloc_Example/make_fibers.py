"""Write synthetic fibers in the Lead-DBS format for the allocation example.

Two pathways of straight fibers pass the Medtronic 3389 electrode of
``../oss_dbs_parameters.json`` close to its second contact, at distances of
1 to 4 mm from the electrode axis. Both pathways are stored in one file,
``fibers.mat``, with one struct per pathway.
"""

import numpy as np
from scipy.io import savemat

# electrode of ../oss_dbs_parameters.json (mm)
TIP = np.array([12.956, -9.902, -12.017])
AXIS = np.array([0.243, 0.179, 0.953])
AXIS /= np.linalg.norm(AXIS)
CONTACT_2 = TIP + 4.25 * AXIS  # center of the second contact


def pathway(direction, n_fibers=20, length=40.0, step=0.5, seed=0):
    """Straight fibers perpendicular to the electrode, in Lead-DBS fields."""
    rng = np.random.default_rng(seed)
    direction = np.cross(AXIS, direction)
    direction /= np.linalg.norm(direction)
    offset_direction = np.cross(AXIS, direction)
    n_points = int(length / step) + 1
    s = np.linspace(-length / 2, length / 2, n_points)[:, None]
    points = []
    for _ in range(n_fibers):
        center = (
            CONTACT_2
            + rng.uniform(1.0, 4.0) * rng.choice([-1, 1]) * offset_direction
            + rng.uniform(-1.0, 1.0) * AXIS
        )
        points.append(center + s * direction)
    ids = np.repeat(np.arange(1, n_fibers + 1), n_points)
    return {
        # x, y, z in mm and the fiber id
        "fibers": np.column_stack([np.vstack(points), ids]),
        # number of points per fiber
        "idx": np.full((n_fibers, 1), n_points),
        # number of fibers before any pre-filtering
        "origNum": n_fibers,
    }


if __name__ == "__main__":
    savemat(
        "fibers.mat",
        {
            "lateral": pathway(np.array([1.0, 0.0, 0.0]), seed=1),
            "anterior": pathway(np.array([0.0, 1.0, 0.0]), seed=2),
        },
    )
    print("Wrote fibers.mat")
