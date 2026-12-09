"""Construct finite Koch polylines and filled Sierpiński triangles, and sample points from them."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import List, Sequence

import numpy as np

MAX_ITER = 10
SQRT3_2 = math.sqrt(3) / 2

# Counter-clockwise rotation by pi/3: turns the middle third of a segment
# into the left side of the outward equilateral "bump"
_ROT60 = np.array([[0.5, -SQRT3_2], [SQRT3_2, 0.5]])


def _check_iterations(iterations: int) -> None:
    if not 0 <= iterations <= MAX_ITER:
        raise ValueError(f"iterations must be between 0 and {MAX_ITER}")


def _koch_iteration(vertices: np.ndarray) -> np.ndarray:
    """Replace each segment with four one-third-length segments, forming a bump on its middle third."""
    p, q = vertices[:-1], vertices[1:]
    u = (q - p) / 3
    a = p + u
    b = a + u @ _ROT60.T
    c = p + 2 * u
    out = np.stack([p, a, b, c], axis=1).reshape(-1, 2)
    return np.vstack([out, vertices[-1:]])


def get_koch_vertices(iterations: int) -> np.ndarray:
    """Return the 4**iterations + 1 Koch vertices in order from (0, 0) to (1, 0)."""
    _check_iterations(iterations)
    vertices = np.array([[0.0, 0.0], [1.0, 0.0]])
    for _ in range(iterations):
        vertices = _koch_iteration(vertices)
    return vertices


def _subdivide_triangle(triangle: np.ndarray) -> List[np.ndarray]:
    """Join the edge midpoints and return the three corner triangles."""
    a, b, c = triangle
    ab, ac, bc = (a + b) / 2, (a + c) / 2, (b + c) / 2
    return [np.vstack([a, ab, ac]), np.vstack([ab, b, bc]), np.vstack([ac, bc, c])]


def get_sierpinski_triangles(iterations: int) -> List[np.ndarray]:
    """Return the 3**iterations filled Sierpiński triangles as (3, 2) vertex arrays."""
    _check_iterations(iterations)
    triangles = [np.array([[0.0, 0.0], [1.0, 0.0], [0.5, SQRT3_2]])]
    for _ in range(iterations):
        triangles = [t for tri in triangles for t in _subdivide_triangle(tri)]
    return triangles


def _sample_polyline(vertices: np.ndarray, samples_per_segment: int) -> np.ndarray:
    """Sample each segment without its endpoint, then append the final vertex."""
    t = np.arange(samples_per_segment) / samples_per_segment
    p, q = vertices[:-1], vertices[1:]
    pts = p[:, None, :] + t[None, :, None] * (q - p)[:, None, :]
    return np.vstack([pts.reshape(-1, 2), vertices[-1:]])


def sample_koch_with_epsilon(vertices: np.ndarray, epsilon: float) -> np.ndarray:
    """Sample an equal-length Koch polyline at intervals of at most epsilon/4."""
    seg_len = float(np.linalg.norm(vertices[1] - vertices[0]))
    return _sample_polyline(vertices, max(1, math.ceil(seg_len / (epsilon / 4))))


def generate_koch_curve(*, iterations: int = 4, samples_per_segment: int = 120) -> np.ndarray:
    """Return a point cloud on :math:`K_n` with a fixed number of samples per segment."""
    return _sample_polyline(get_koch_vertices(iterations), samples_per_segment)


def _is_point_in_triangle_vectorized(pts: np.ndarray, tri: np.ndarray) -> np.ndarray:
    """Find points inside or on the triangle using barycentric coordinates."""
    a, b, c = tri
    v0, v1, v2 = c - a, b - a, pts - a
    d00, d01, d11 = v0 @ v0, v0 @ v1, v1 @ v1
    d02, d12 = v2 @ v0, v2 @ v1
    inv = 1.0 / (d00 * d11 - d01 * d01)
    u = (d11 * d02 - d01 * d12) * inv
    v = (d00 * d12 - d01 * d02) * inv
    return (u >= 0) & (v >= 0) & (u + v <= 1)


def sample_sierpinski_with_epsilon(triangles: List[np.ndarray], epsilon: float) -> np.ndarray:
    """Sample points on an epsilon/3 lattice inside the triangles.

    A triangle smaller than the lattice spacing can be missed entirely.
    """
    spacing = epsilon / 3.0
    out = []
    for tri in triangles:
        lo = np.floor(tri.min(axis=0) / spacing).astype(int)
        hi = np.ceil(tri.max(axis=0) / spacing).astype(int)
        xx, yy = np.meshgrid(np.arange(lo[0], hi[0] + 1), np.arange(lo[1], hi[1] + 1))
        pts = np.column_stack([xx.ravel(), yy.ravel()]) * spacing
        out.append(pts[_is_point_in_triangle_vectorized(pts, tri)])
    pts = np.vstack(out) if out else np.zeros((0, 2))
    return np.unique(pts, axis=0)


def generate_sierpinski_triangle(*, iterations: int = 4, samples_per_triangle: int = 120) -> np.ndarray:
    """Return a point cloud on :math:`S_n` from a barycentric grid in every triangle."""
    base = max(1, int(math.sqrt(samples_per_triangle)))
    g = np.arange(base) / base
    u, v = np.meshgrid(g, g)
    keep = (u + v) < 1
    u, v = u[keep], v[keep]
    w = 1 - u - v
    pts = []
    for a, b, c in get_sierpinski_triangles(iterations):
        pts.append(np.outer(u, a) + np.outer(v, b) + np.outer(w, c))
        pts.append(np.vstack([a, b, c]))
    return np.vstack(pts)


@dataclass(frozen=True)
class FractalSpec:
    """Describe a self-similar construction with copies of a common ratio.

    The similarity dimension is ln(copies) / ln(1 / ratio). It gives the
    Hausdorff and box dimensions of the limit under the open set condition.
    """

    name: str
    copies: int
    ratio: float

    @property
    def theoretical_dimension(self) -> float:
        return math.log(self.copies) / math.log(1 / self.ratio)

    @property
    def scale_base(self) -> float:
        """Return the reciprocal of the contraction ratio."""
        return 1 / self.ratio


DEFAULT_SPECS: Sequence[FractalSpec] = (
    FractalSpec("koch", copies=4, ratio=1 / 3),
    FractalSpec("sierpinski", copies=3, ratio=1 / 2),
)
