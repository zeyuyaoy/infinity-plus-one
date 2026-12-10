"""Certified Koch count stabilisation on dyadic, triadic and quarter-octave grids.

A level-m copy of the Koch curve K is stored as a lattice start point P and
a direction d. A lattice point (a, b) at level m has coordinates

    x = (2a + b) / (2 * 3^m),    y = b * sqrt(3) / (2 * 3^m),

and the six unit steps are E[d]. The copy joins P to P + E[d]. Its hull is the
closed triangle with those endpoints and the bump apex. The hull contains the
copy of K and every later polyline K_n (n >= m) restricted to the copy.

Two kinds of certificate decide a box B of side eps:

* yes at level m: a lattice vertex of K_m lies in B. Box indices are computed
  in exact integer arithmetic. The vertex lies on K and on every K_n (n >= m).
* no: the search stops at leaf copies whose hulls meet only boxes that are
  already certified yes. Every K_n with n >= (leaf level) and K itself lie in
  the union of the leaf hulls, so they meet no other box.

If the search finishes at level L, N_eps(K_n) = N_eps(K) for every n >= L.
Hull-box disjointness along the axes is exact. Along the slanted hull edges it
uses floating point, and a pair counts as disjoint only when the gap exceeds
MARGIN, far above rounding error. This keeps the "no" certificate conservative.
"""

from __future__ import annotations

from fractions import Fraction
from math import floor, isqrt, sqrt
from typing import Dict, List, Optional, Tuple

E = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
MARGIN = 1e-12
S3 = sqrt(3.0)

Box = Tuple[int, int]


def _xy(a: int, b: int, m: int) -> Tuple[float, float]:
    d = 2.0 * 3.0**m
    return (2 * a + b) / d, b * S3 / d


class Grid:
    """A square grid of side eps with exact cell indices for lattice points.

    kind is "dyadic" (eps = 2^-i), "triadic" (eps = 3^-i) or "qoct"
    (eps = 2^(-i/4)). off=None is the anchored grid; its last cell along each
    axis is closed at 1 when 1/eps is an integer, as in the segment counter.
    Otherwise off = (fx, fy), rational fractions of eps, shifts the lines to
    (fx + j) * eps and (fy + k) * eps with no closure (dyadic grids only).
    """

    def __init__(self, i: int, kind: str = "dyadic", off: Optional[Tuple[Fraction, Fraction]] = None):
        if off is not None and kind != "dyadic":
            raise ValueError("offsets are supported on dyadic grids only")
        if kind == "qoct" and i % 4 == 0:
            kind, i = "dyadic", i // 4
        self.i, self.kind, self.off = i, kind, off
        self.S = {"dyadic": 2**i, "triadic": 3**i}.get(kind)  # 1/eps when an integer
        self.eps = 2.0 ** (-i / 4) if kind == "qoct" else 1.0 / self.S
        self.last = None if off is not None else (self.S - 1 if self.S else int(2 ** (i / 4)))

    @staticmethod
    def _floor_root4(num: int, den4: int) -> int:
        """floor(t) for t >= 0 with t^4 = num / den4, exactly."""
        j = int((num / den4) ** 0.25)
        while j > 0 and j**4 * den4 > num:
            j -= 1
        while (j + 1) ** 4 * den4 <= num:
            j += 1
        return j

    def cell(self, a: int, b: int, m: int) -> Box:
        """Exact half-open cell of the level-m lattice point (a, b); requires b >= 0."""
        den = 2 * 3**m
        X = 2 * a + b
        if self.kind == "qoct":
            col = self._floor_root4(X**4 * 2**self.i, den**4)
            row = self._floor_root4(9 * b**4 * 2**self.i, den**4)
        elif self.off is None:
            col = (X * self.S) // den
            row = isqrt(3 * b * b * self.S * self.S) // den
        else:
            fx, fy = self.off
            col = floor(Fraction(X * self.S, den) - fx)
            q = fy.denominator
            # floor(t - p/q) = (floor(q t) - p) // q for t = b*sqrt3*S/den
            row = (isqrt(3 * q * q * b * b * self.S * self.S) // den - fy.numerator) // q
        if self.last is not None:
            col, row = min(col, self.last), min(row, self.last)
        return col, row

    def origin(self) -> Tuple[float, float]:
        if self.off is None:
            return 0.0, 0.0
        return float(self.off[0]) * self.eps, float(self.off[1]) * self.eps


def _hull(a: int, b: int, d: int, m: int):
    """Lattice vertices, at level m+1, of the witness triangle of a level-m copy."""
    ex, ey = E[d]
    fx, fy = E[(d + 1) % 6]
    return (3 * a, 3 * b), (3 * (a + ex), 3 * (b + ey)), (3 * a + ex + fx, 3 * b + ey + fy)


def _separated(tri, x0: float, y0: float, x1: float, y1: float) -> bool:
    """True if a triangle edge line separates it from the closed box by a gap > MARGIN."""
    corners = [(x0, y0), (x1, y0), (x0, y1), (x1, y1)]
    for k in range(3):
        (px, py), (qx, qy) = tri[k], tri[(k + 1) % 3]
        ox, oy = tri[(k + 2) % 3]
        nx, ny = qy - py, px - qx
        norm = sqrt(nx * nx + ny * ny)
        sgn = 1.0 if nx * (ox - px) + ny * (oy - py) > 0 else -1.0
        if all(sgn * (nx * (cx - px) + ny * (cy - py)) < -MARGIN * norm for cx, cy in corners):
            return True
    return False


def _candidates(hull, m: int, grid: Grid) -> List[Box]:
    """Cells that may meet the hull of a level-m copy.

    The column and row ranges come from exact cells of the hull vertices, so a
    hull that only touches the excluded edge of a half-open cell is left out.
    The slanted edges use the floating-point test with MARGIN.
    """
    cells = [grid.cell(a, b, m + 1) for a, b in hull]
    tri = [_xy(a, b, m + 1) for a, b in hull]
    ox, oy = grid.origin()
    e = grid.eps
    return [
        (c, r)
        for c in range(min(c for c, _ in cells), max(c for c, _ in cells) + 1)
        for r in range(min(r for _, r in cells), max(r for _, r in cells) + 1)
        if not _separated(tri, ox + c * e, oy + r * e, ox + (c + 1) * e, oy + (r + 1) * e)
    ]


def certify_koch(
    i: int,
    offset: Optional[Tuple[Fraction, Fraction]] = None,
    kind: str = "dyadic",
    max_level: int = 40,
) -> Dict[str, int]:
    """Return N_eps(K) and a level L with N_eps(K_n) = N_eps(K) for all n >= L.

    The grid is Grid(i, kind, offset). Raises RuntimeError if the search has
    not finished by max_level.
    """
    grid = Grid(i, kind, offset)
    yes: Dict[Box, int] = {grid.cell(0, 0, 0): 0}
    yes.setdefault(grid.cell(1, 0, 0), 0)
    active = [(0, 0, 0)]  # (a, b, d) at level m
    m = 0
    while active:
        if m >= max_level:
            raise RuntimeError(f"{kind} i={i}: {len(active)} copies undecided at level {m}")
        children = []
        for a, b, d in active:
            pa, pb = 3 * a, 3 * b
            for dd in (d, (d + 1) % 6, (d - 1) % 6, d):
                children.append((pa, pb, dd))
                ex, ey = E[dd]
                pa, pb = pa + ex, pb + ey
                yes.setdefault(grid.cell(pa, pb, m + 1), m + 1)
        m += 1
        active = [c for c in children if any(box not in yes for box in _candidates(_hull(*c, m), m, grid))]
    return {"i": i, "N_limit": len(yes), "certified_n": max(m, max(yes.values()))}
