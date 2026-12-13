# Copyright 2024 Konstantin Butenko, Julius Zimmermann
# SPDX-License-Identifier: GPL-3.0-or-later

"""Vectorised allocation of axons on streamlines.

The functions in this module process all streamlines of a pathway with array
operations. They reproduce the per-streamline reference implementation in
:mod:`ossdbs.axon_processing.utilities` (``convert_fibers_to_streamlines``,
``resample_fibers_to_Ranviers``, ``place_axons_on_streamlines``) operation by
operation, so that the resulting node coordinates are identical to it (up to
round-off in the rare cases listed in :func:`seed_axon_nodes`).

Streamlines are handled in chunks of similar point count, padded to a common
width by repeating their last point. Padding adds zero-length segments, which
leaves cumulative lengths unchanged.
"""

import logging

import numpy as np

from .utilities import place_axons_on_streamlines, resample_streamline_for_Ranvier

_logger = logging.getLogger(__name__)

# streamlines processed at once (bounds the memory of the padded arrays)
_CHUNK_SIZE = 2048


def split_fibers(fiber_array: np.ndarray):
    """Split a Lead-DBS fiber table into point coordinates and streamline offsets.

    Parameters
    ----------
    fiber_array: np.ndarray
        Lead-DBS fiber table with rows x, y, z, fiber index (1-based),
        and optionally further rows, as read from the .mat file.

    Returns
    -------
    tuple or None
        coordinates (3 x N), offsets (n_streamlines + 1) into them and the
        original (1-based) fiber indices. None if the fiber indices are not
        consecutive blocks 1, 2, ..., n (then the reference implementation
        has to be used).
    """
    ids = fiber_array[3]
    n_points = ids.shape[0]
    if n_points == 0:
        return None
    starts = np.flatnonzero(np.r_[True, ids[1:] != ids[:-1]])
    start_ids = ids[starts]
    if not np.array_equal(start_ids, np.arange(1, len(starts) + 1)):
        return None
    offsets = np.r_[starts, n_points]
    xyz = np.ascontiguousarray(fiber_array[:3], dtype=float)
    return xyz, offsets, start_ids.astype(int).tolist()


def _streamline_lengths(offsets, seg):
    """Lengths of all streamlines (approximately, see seed_axon_nodes)."""
    counts = np.diff(offsets)
    seg_per_point = np.zeros(offsets[-1])
    seg_per_point[:-1] = seg
    # no segment between consecutive streamlines
    seg_per_point[offsets[1:] - 1] = 0.0
    lengths = np.add.reduceat(seg_per_point, offsets[:-1])
    lengths[counts < 2] = 0.0
    return lengths


def _row_searchsorted(a, t):
    """Row-wise ``np.searchsorted(a[i], t[i], side='left')`` for sorted rows."""
    n_rows, width = a.shape
    # Approximate global keys (rows separated by a power of two larger than
    # all values), then exact correction. Rounding is monotone, so the
    # approximate count never exceeds the exact one.
    span = 2.0 ** np.ceil(np.log2(max(a.max(), t.max(), 1.0) + 2.0))
    row_base = np.arange(n_rows, dtype=float)[:, None] * span
    k = np.searchsorted((row_base + a).ravel(), (row_base + t).ravel(), side="left")
    k = k.reshape(t.shape) - np.arange(n_rows)[:, None] * width
    k = np.clip(k, 0, width)
    rows = np.broadcast_to(np.arange(n_rows)[:, None], t.shape)
    while True:
        k_clipped = np.minimum(k, width - 1)
        advance = (k < width) & (a[rows, k_clipped] < t)
        if not advance.any():
            break
        k = k + advance
    return k


def _norm3(x, y, z):
    """Euclidean norm, summed in the same order as ``(v**2).sum(axis=-1)``."""
    return np.sqrt(x * x + y * y + z * z)


def _chunk_nodes(xyz, seg, offsets, rows, n_this, node_step, n_Ranvier, centers):
    """Seed axon nodes for one chunk of streamlines (see seed_axon_nodes).

    Parameters
    ----------
    xyz: np.ndarray
        3 x N coordinates of all streamline points
    seg: np.ndarray
        N - 1 distances between consecutive points
    offsets: np.ndarray
        start of each streamline in xyz, plus the total number of points
    rows: np.ndarray
        indices of the streamlines in this chunk
    n_this: np.ndarray
        number of nodes of Ranvier the streamlines are resampled to
    node_step: float
        distance between nodes of Ranvier
    n_Ranvier: int
        number of nodes of Ranvier per axon
    centers: np.ndarray
        n_centers x 3 coordinates used to center the axons

    Returns
    -------
    nodes: np.ndarray
        n_rows x n_Ranvier x 3 (undefined where fallback is True)
    fallback: np.ndarray
        rows that need the reference implementation
    """
    first = offsets[rows]
    counts = (offsets[rows + 1] - first).astype(np.int64)
    n_rows = len(rows)
    width = int(counts.max())
    r = np.arange(n_rows)
    if width < 3:
        return np.empty((n_rows, n_Ranvier, 3)), np.ones(n_rows, dtype=bool)
    col = np.arange(width)

    # utilities.index_for_length: cumulative lengths (padded with zero-length
    # segments) and truncation index
    seg_index = first[:, None] + col[None, :-1]
    padding = col[None, :-1] >= (counts - 1)[:, None]
    cum = seg[np.minimum(seg_index, len(seg) - 1)]
    cum[padding] = 0.0
    np.cumsum(cum, axis=1, out=cum)
    estim = n_this * node_step
    cut = np.argmin(np.abs(cum - estim[:, None]), axis=1)
    cut = cut - (cum[r, cut] > estim)
    fallback = (cut < 0) | (cut + 2 >= counts)
    cut = np.where(fallback, 0, cut)
    # index of point cut + 1 in xyz (kept in range for fallback rows)
    p1 = np.minimum(first + cut + 1, xyz.shape[1] - 2)

    # utilities.resample_streamline_for_Ranvier: the streamline T is P up to
    # index cut + 1, followed by one point Q at the exact length
    last_segment_length = estim - cum[r, cut]
    v = [c[p1 + 1] - c[p1] for c in xyz]
    v_norm = (v[0] ** 2 + v[1] ** 2 + v[2] ** 2) ** 0.5
    # zero-length segment after the truncation point: the reference
    # implementation fails there, let it raise the same error
    fallback |= v_norm == 0
    v_norm[fallback] = 1.0
    Q = [last_segment_length * (v[i] / v_norm) + xyz[i][p1] for i in range(3)]
    n_T = cut + 3  # number of points of T

    # dipy set_number_of_points on T with n_this points: arc lengths of T
    # are those of P up to cut + 1 and one more segment to Q
    a = np.empty((n_rows, width))
    a[:, 0] = 0.0
    a[:, 1:] = cum
    del cum
    q_segment = _norm3(*[Q[i] - xyz[i][p1] for i in range(3)])
    total = a[r, cut + 1] + q_segment
    a = np.where(col[None, :] >= (n_T - 1)[:, None], total[:, None], a)

    nb_max = int(n_this.max())
    step = total / (n_this - 1)
    t = np.empty((n_rows, nb_max))
    t[:, 0] = 0.0
    np.cumsum(
        np.broadcast_to(step[:, None], (n_rows, nb_max - 1)), axis=1, out=t[:, 1:]
    )
    valid = np.arange(nb_max)[None, :] < (n_this - 1)[:, None]
    # dipy stops early if the accumulated targets reach the end
    fallback |= ~np.all(~valid | (t < total[:, None]), axis=1)
    # targets that are not used, keep them in range
    t = np.where(valid, t, 0.0)
    k = np.minimum(_row_searchsorted(a, t), width - 1)
    km1 = np.maximum(k - 1, 0)
    row_base = (r * width)[:, None]
    a_flat = a.ravel()
    a_k = a_flat[row_base + k]
    a_km1 = a_flat[row_base + km1]
    exact = a_k == t
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = 1 - ((a_k - t) / (a_k - a_km1))
    del a, a_k, a_km1, t
    is_q_k = k >= (n_T - 1)[:, None]
    is_q_km1 = km1 >= (n_T - 1)[:, None]
    last = n_this - 1
    # point indices in xyz (clipped where T is Q)
    p_k = first[:, None] + np.minimum(k, (counts - 1)[:, None])
    p_km1 = first[:, None] + np.minimum(km1, (counts - 1)[:, None])
    R = []
    for i in range(3):
        T_k = np.where(is_q_k, Q[i][:, None], xyz[i][p_k])
        T_km1 = np.where(is_q_km1, Q[i][:, None], xyz[i][p_km1])
        R_i = np.where(exact, T_k, T_km1 + ratio * (T_k - T_km1))
        R_i[r, last] = Q[i]
        R.append(R_i)

    # utilities.place_axons_on_streamlines: closest node to any centering point
    in_range = np.arange(nb_max)[None, :] < n_this[:, None]
    best_dist = np.full(n_rows, np.inf)
    index = np.zeros(n_rows, dtype=np.int64)
    for center in centers:
        dist = _norm3(*[R[i] - center[i] for i in range(3)])
        dist[~in_range] = np.inf
        idx_c = np.argmin(dist, axis=1)
        d_c = dist[r, idx_c]
        closer = d_c < best_dist
        best_dist = np.where(closer, d_c, best_dist)
        index = np.where(closer, idx_c, index)

    half = n_Ranvier // 2
    start = index - half
    start = np.where(index + half + 1 > n_this, n_this - n_Ranvier, start)
    start = np.where(index < half, 0, start)
    window = start[:, None] + np.arange(n_Ranvier)[None, :]
    nodes = np.stack([R_i[r[:, None], window] for R_i in R], axis=-1)
    return nodes, fallback


def _reference_nodes(streamline, n_this, node_step, n_Ranvier, centers):
    """Reference (per-streamline) implementation for one streamline."""
    resampled = resample_streamline_for_Ranvier(streamline, n_this * node_step, n_this)
    return place_axons_on_streamlines([resampled], n_Ranvier, list(centers))[0]


def seed_axon_nodes(
    xyz: np.ndarray,
    offsets: np.ndarray,
    inx_orig: list,
    node_step: float,
    n_Ranvier: int,
    centering_coordinates,
    chunk_size: int = _CHUNK_SIZE,
):
    """Resample streamlines to nodes of Ranvier and cut out the axons.

    Vectorised equivalent of ``resample_fibers_to_Ranviers`` followed by
    ``place_axons_on_streamlines``.

    Parameters
    ----------
    xyz: np.ndarray
        3 x N coordinates of all streamline points
    offsets: np.ndarray
        start of each streamline in xyz, plus the total number of points
    inx_orig: list
        original indices of the streamlines
    node_step: float
        distance between nodes of Ranvier
    n_Ranvier: int
        number of nodes of Ranvier per axon
    centering_coordinates: list
        3-D coordinates used to center axons on the streamlines
    chunk_size: int, optional
        number of streamlines processed at once

    Returns
    -------
    np.ndarray
        n_axons x n_Ranvier x 3 coordinates of the nodes of Ranvier
    list
        original indices of the seeded axons

    Notes
    -----
    Streamlines whose truncation point lies at the very start or end of the
    streamline (the edge cases handled by clamping in
    ``resample_streamline_for_Ranvier``) are passed to the reference
    implementation. The streamline length decides the number of nodes via
    ``int(length / node_step)``; it is summed in a different order than in
    dipy and recomputed with dipy's order when the quotient is close to an
    integer, so the result is the same.
    """
    centers = np.asarray(centering_coordinates, dtype=float).reshape(-1, 3)
    n_streamlines = len(offsets) - 1
    counts = np.diff(offsets)
    xyz = np.ascontiguousarray(xyz, dtype=float)
    seg = _norm3(*[np.diff(c) for c in xyz])
    lengths = _streamline_lengths(offsets, seg)

    quotient = lengths / node_step
    near_integer = np.abs(quotient - np.rint(quotient)) <= 1e-9 * np.maximum(
        quotient, 1.0
    )
    for i in np.flatnonzero(near_integer & (counts >= 2)):
        lengths[i] = np.sum(seg[offsets[i] : offsets[i + 1] - 1])
    n_this = (lengths / node_step).astype(np.int64)

    keep = n_this >= n_Ranvier
    for i in np.flatnonzero(~keep):
        _logger.info(f"Streamline {inx_orig[i]} is too short")

    kept = np.flatnonzero(keep)
    nodes = np.empty((len(kept), n_Ranvier, 3))
    if len(kept) == 0:
        return nodes, []

    # sort by point count to reduce padding
    order = kept[np.argsort(counts[kept], kind="stable")]
    position = np.empty(n_streamlines, dtype=np.int64)
    position[kept] = np.arange(len(kept))
    for start in range(0, len(order), chunk_size):
        rows = order[start : start + chunk_size]
        chunk_nodes, fallback = _chunk_nodes(
            xyz, seg, offsets, rows, n_this[rows], node_step, n_Ranvier, centers
        )
        nodes[position[rows]] = chunk_nodes
        for j in np.flatnonzero(fallback):
            i = rows[j]
            nodes[position[i]] = _reference_nodes(
                xyz[:, offsets[i] : offsets[i + 1]].T,
                int(n_this[i]),
                node_step,
                n_Ranvier,
                centers,
            )

    return nodes, [inx_orig[i] for i in kept]


def compartment_coordinates(nodes: np.ndarray, local_comp_coords: np.ndarray):
    """Place internodal compartments between nodes of Ranvier.

    Parameters
    ----------
    nodes: np.ndarray
        n_axons x n_Ranvier x 3 coordinates of the nodes of Ranvier
    local_comp_coords: np.ndarray
        distances of the internodal compartments from the preceding node

    Returns
    -------
    np.ndarray
        n_axons x n_segments x 3 coordinates of all compartments
    """
    n_axons, n_Ranvier, _ = nodes.shape
    n_comp = len(local_comp_coords) + 1
    n_segments = (n_Ranvier - 1) * n_comp + 1
    out = np.empty((n_axons, n_segments, 3))
    internodal = nodes[:, 1:] - nodes[:, :-1]
    # same arithmetic as utilities.normalized
    l2 = np.linalg.norm(internodal, 2, -1)
    l2[l2 == 0] = 1
    internodal = internodal / l2[..., None]
    body = out[:, :-1].reshape(n_axons, n_Ranvier - 1, n_comp, 3)
    body[:, :, 0] = nodes[:, :-1]
    for k in range(1, n_comp):
        body[:, :, k] = nodes[:, :-1] + local_comp_coords[k - 1] * internodal
    out[:, -1] = nodes[:, -1]
    return out
