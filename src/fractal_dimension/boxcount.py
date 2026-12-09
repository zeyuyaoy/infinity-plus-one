"""Count occupied cells on a Cartesian grid.

Cells are half-open, with indices floor((point - offset) / epsilon).
By default, the zero-offset grid clamps indices to include the unit-square
boundary in the last row and column. Shifted grids use no clamping.

The counters nudge coordinates towards the upper right to resolve ties.
An edge through a grid corner can gain a spurious cell. For example, the
unit-square diagonal gives 7 cells at epsilon=0.25 instead of 4.
"""

from __future__ import annotations

import math
from typing import Sequence, Tuple

import numpy as np
import pandas as pd

# Shift in grid units; the two components differ
# so the shift is not parallel to any line of
# slope 1 through a grid corner
TIE_SHIFT = np.array([1e-9, 1.618e-9])

Offset = Tuple[float, float]


def _grid_coords(points: np.ndarray, eps: float, offset: Offset) -> np.ndarray:
    """Convert points to grid units and apply the tie-breaking shift."""
    _check_epsilons(eps)
    return (np.asarray(points, dtype=float) - np.asarray(offset, dtype=float)) / eps + TIE_SHIFT


def _n_cells(eps: float) -> int:
    """Return the number of cells per axis, with tolerance for integer reciprocals."""
    return math.ceil(1.0 / eps - 1e-9)


def _unique_boxes(idx: np.ndarray, eps: float, close_unit: bool) -> np.ndarray:
    """Deduplicate cell indices after applying any boundary clamping."""
    if close_unit:
        idx = np.minimum(idx, _n_cells(eps) - 1)
    return np.unique(idx, axis=0)


def _unique_count(idx: np.ndarray, eps: float, close_unit: bool) -> int:
    return int(_unique_boxes(idx, eps, close_unit).shape[0])


def _records(epsilons: Sequence[float], counts: Sequence[int]) -> pd.DataFrame:
    """Format counts as a table ordered from coarse to fine (decreasing epsilon)."""
    eps = np.asarray(epsilons, dtype=float)
    n = np.asarray(counts, dtype=float)
    df = pd.DataFrame(
        {
            "epsilon": eps,
            "log_epsilon": np.log(eps),
            "counts": n.astype(int),
            "log_counts": np.log(n),
        }
    )
    return df.sort_values("epsilon", ascending=False).reset_index(drop=True)


def _check_epsilons(epsilons) -> np.ndarray:
    eps = np.atleast_1d(np.asarray(epsilons, dtype=float))
    if np.any(eps <= 0):
        raise ValueError("epsilons must be positive")
    return eps


def box_count(
        points: np.ndarray,
        epsilons,
        *,
        offset: Offset = (0.0, 0.0),
        close_unit: bool | None = None,
) -> pd.DataFrame:
    """Count the cells occupied by an (N, 2) point cloud.

    Return a DataFrame with epsilon, log_epsilon, counts and log_counts,
    ordered from coarse to fine. By default, clamp the unit boundary only
    at zero offset. Samples can miss cells that intersect the full geometry.
    """
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 2:
        raise ValueError("points must have shape (N, 2)")
    eps_arr = _check_epsilons(epsilons)
    if close_unit is None:
        close_unit = tuple(offset) == (0.0, 0.0)
    counts = [
        _unique_count(
            np.floor(_grid_coords(points, e, offset)).astype(np.int64), e, close_unit
        )
        for e in eps_arr
    ]
    return _records(eps_arr, counts)


def count_segments(
        vertices: np.ndarray,
        eps: float,
        *,
        offset: Offset = (0.0, 0.0),
        close_unit: bool | None = None,
        return_boxes: bool = False,
):
    """Count occupied cells for the polyline through vertices.

    Split segments at grid lines and bin the piece midpoints and vertices.
    With return_boxes=True, return the occupied (i, j) indices. See the
    module docstring for the corner limitation.
    """
    if close_unit is None:
        close_unit = tuple(offset) == (0.0, 0.0)
    v = _grid_coords(vertices, eps, offset)
    p0, d = v[:-1], v[1:] - v[:-1]
    cuts = [np.zeros((len(p0), 1)), np.ones((len(p0), 1))]
    for ax in (0, 1):
        lo = np.minimum(v[:-1, ax], v[1:, ax])
        hi = np.maximum(v[:-1, ax], v[1:, ax])
        k0 = np.floor(lo) + 1
        n_cross = (np.floor(hi) - k0 + 1).astype(int)
        width = int(n_cross.max(initial=0))
        if width == 0:
            continue
        k = k0[:, None] + np.arange(width)
        with np.errstate(divide="ignore", invalid="ignore"):
            t = (k - p0[:, ax, None]) / d[:, ax, None]
        t[np.arange(width)[None, :] >= n_cross[:, None]] = np.nan
        cuts.append(t)
    t_all = np.sort(np.hstack(cuts), axis=1)  # NaNs sort to the end
    mids = 0.5 * (t_all[:, :-1] + t_all[:, 1:])
    pts = p0[:, None, :] + mids[..., None] * d[:, None, :]
    pts = pts[np.isfinite(mids)]
    idx = np.floor(np.vstack([pts, v])).astype(np.int64)
    boxes = _unique_boxes(idx, eps, close_unit)
    return boxes if return_boxes else int(len(boxes))


def count_triangles(
        triangles,
        eps: float,
        *,
        offset: Offset = (0.0, 0.0),
        close_unit: bool | None = None,
        chunk: int = 256,
        return_boxes: bool = False,
):
    """Count occupied cells for a union of closed, filled triangles.

    Test candidate cells in each triangle's bounding box using the separating
    axis theorem. Process at most chunk triangles at a time. With
    return_boxes=True, return the occupied (i, j) indices. See the module
    docstring for the corner limitation.
    """
    if close_unit is None:
        close_unit = tuple(offset) == (0.0, 0.0)
    if len(triangles) == 0:
        return np.empty((0, 2), dtype=np.int64) if return_boxes else 0
    tris = _grid_coords(np.asarray(triangles, dtype=float), eps, offset)  # (T,3,2)
    n_last = _n_cells(eps) - 1
    found = []
    for s in range(0, len(tris), chunk):
        t = tris[s: s + chunk]
        lo = np.floor(t.min(axis=1)).astype(np.int64)  # (T,2)
        hi = np.floor(t.max(axis=1)).astype(np.int64)
        if close_unit:
            lo, hi = np.minimum(lo, n_last), np.minimum(hi, n_last)
        ni, nj = (hi - lo + 1).max(axis=0)
        i = lo[:, 0, None, None] + np.arange(ni)[None, :, None]  # (T,ni,1)
        j = lo[:, 1, None, None] + np.arange(nj)[None, None, :]  # (T,1,nj)
        valid = (i <= hi[:, 0, None, None]) & (j <= hi[:, 1, None, None])
        # Box [x0,x1] x [y0,y1]; the closed last cell absorbs coordinates up to 1+shift
        x1 = i + 1 + (close_unit & (i == n_last))
        y1 = j + 1 + (close_unit & (j == n_last))
        tmin, tmax = t.min(axis=1), t.max(axis=1)
        hit = (
                valid
                & (tmax[:, 0, None, None] >= i)
                & (tmin[:, 0, None, None] <= x1)
                & (tmax[:, 1, None, None] >= j)
                & (tmin[:, 1, None, None] <= y1)
        )
        cx, cy = (i + x1) / 2, (j + y1) / 2
        hx, hy = (x1 - i) / 2, (y1 - j) / 2
        for e in range(3):
            edge = t[:, (e + 1) % 3] - t[:, e]
            nrm = np.stack([-edge[:, 1], edge[:, 0]], axis=1)  # (T,2)
            proj = np.einsum("tvk,tk->tv", t, nrm)
            a, b = proj.min(axis=1), proj.max(axis=1)
            nx, ny = nrm[:, 0, None, None], nrm[:, 1, None, None]
            c = nx * cx + ny * cy
            r = np.abs(nx) * hx + np.abs(ny) * hy
            hit &= (c + r >= a[:, None, None]) & (c - r <= b[:, None, None])
        ii, jj = np.broadcast_arrays(i, j)
        found.append(np.column_stack([ii[hit], jj[hit]]))
    boxes = np.unique(np.vstack(found), axis=0)
    return boxes if return_boxes else int(len(boxes))
