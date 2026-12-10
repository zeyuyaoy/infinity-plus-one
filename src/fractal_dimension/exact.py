"""Exact occupied-cell counts for the Sierpiński approximants.

This is an independent check on count_triangles. Vertices of S_n have rational
x and y in sqrt(3) * Q, so every clipping point lies in Q(sqrt 3). Numbers
a + b*sqrt(3) are held as pairs of Fractions and compared exactly.

A cell is half-open, [x0, x1) x [y0, y1), and is occupied when the closed
triangle meets it. The triangle is clipped to the closed cell
(Sutherland-Hodgman). The cell is occupied unless the clip is empty or lies
on an excluded edge (x = x1 or y = y1). On the anchored grid the last column
and row are closed at 1, as in the floating-point counters.

A floating-point prefilter decides cells that are far from the triangle
boundary. It accepts a decision only with a margin of 1e-9 grid units, far
above rounding error. Every other cell is clipped exactly.
"""

from __future__ import annotations

from fractions import Fraction
from math import floor, sqrt
from typing import List, Optional, Set, Tuple

S3 = sqrt(3.0)
MARGIN = 1e-9


class Q3:
    """The number a + b*sqrt(3) with rational a and b."""

    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    def __add__(self, o):
        o = _q(o)
        return Q3(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        o = _q(o)
        return Q3(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        o = _q(o)
        return Q3(self.a * o.a + 3 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __truediv__(self, o):
        o = _q(o)
        n = o.a * o.a - 3 * o.b * o.b  # non-zero for o != 0 since sqrt(3) is irrational
        return self * Q3(o.a / n, -o.b / n)

    def sign(self) -> int:
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return 0 if a == 0 and b == 0 else 1
        if a <= 0 and b <= 0:
            return -1
        d = a * a - 3 * b * b  # a and b have opposite signs
        s = (d > 0) - (d < 0)
        return s if a > 0 else -s

    def __float__(self):
        return float(self.a) + float(self.b) * S3

    def floor(self) -> int:
        g = floor(float(self))
        while (self - g).sign() < 0:
            g -= 1
        while (self - (g + 1)).sign() >= 0:
            g += 1
        return g


def _q(x) -> Q3:
    return x if isinstance(x, Q3) else Q3(x)


Point = Tuple[Q3, Q3]


def sierpinski_triangles(n: int) -> List[Tuple[Point, Point, Point]]:
    """The 3^n triangles of S_n with exact vertices."""
    tris = [((Q3(0), Q3(0)), (Q3(1), Q3(0)), (Q3(Fraction(1, 2)), Q3(0, Fraction(1, 2))))]
    half = Fraction(1, 2)

    def mid(p, q):
        return ((p[0] + q[0]) * half, (p[1] + q[1]) * half)

    for _ in range(n):
        tris = [
            t
            for a, b, c in tris
            for t in ((a, mid(a, b), mid(a, c)), (mid(a, b), b, mid(b, c)), (mid(a, c), mid(b, c), c))
        ]
    return tris


def _clip(poly: List[Point], axis: int, value: Q3, keep_ge: bool) -> List[Point]:
    """Clip a convex polygon to the closed half-plane coord >= value (or <= value)."""
    s = 1 if keep_ge else -1

    def f(p):
        return (p[axis] - value) * s

    out: List[Point] = []
    for k in range(len(poly)):
        p, q = poly[k], poly[(k + 1) % len(poly)]
        fp, fq = f(p), f(q)
        sp, sq = fp.sign(), fq.sign()
        if sp >= 0:
            out.append(p)
        if sp * sq < 0:
            t = fp / (fp - fq)
            out.append((p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t))
    return out


def _meets(tri, x0: Q3, x1: Q3, y0: Q3, y1: Q3, open_right: bool, open_top: bool) -> bool:
    poly = list(tri)
    for axis, v, ge in ((0, x0, True), (0, x1, False), (1, y0, True), (1, y1, False)):
        poly = _clip(poly, axis, v, ge)
        if not poly:
            return False
    if open_right and all((p[0] - x1).sign() == 0 for p in poly):
        return False
    if open_top and all((p[1] - y1).sign() == 0 for p in poly):
        return False
    return True


def _float_decision(tri_f, x0, x1, y0, y1, eps) -> Optional[bool]:
    """True/False when the cell is clearly inside or outside the triangle, else None."""
    m = MARGIN * eps
    corners = [(x0, y0), (x1, y0), (x0, y1), (x1, y1)]
    inside_all = True
    for k in range(3):
        (px, py), (qx, qy) = tri_f[k], tri_f[(k + 1) % 3]
        ox, oy = tri_f[(k + 2) % 3]
        nx, ny = qy - py, px - qx
        norm = sqrt(nx * nx + ny * ny)
        sgn = 1.0 if nx * (ox - px) + ny * (oy - py) > 0 else -1.0
        vals = [sgn * (nx * (cx - px) + ny * (cy - py)) / norm for cx, cy in corners]
        if max(vals) < -m:
            return False
        if min(vals) <= m:
            inside_all = False
    return True if inside_all else None


def count_sierpinski_exact(
    n: int, i: int, offset: Optional[Tuple[Fraction, Fraction]] = None, base: int = 2
) -> int:
    """Exact count of cells of side base^-i met by S_n.

    offset=None is the anchored grid with unit-square closure. Otherwise the
    lines sit at (fx + j) * eps and (fy + k) * eps with no closure.
    """
    S = base**i
    eps = Fraction(1, S)
    fx, fy = offset if offset is not None else (Fraction(0), Fraction(0))
    last = None if offset is not None else S - 1
    hit: Set[Tuple[int, int]] = set()
    for tri in sierpinski_triangles(n):
        tri_f = [(float(p[0]), float(p[1])) for p in tri]
        cols = [((p[0] - fx * eps) * S).floor() for p in tri]
        rows = [((p[1] - fy * eps) * S).floor() for p in tri]
        c0, c1, r0, r1 = min(cols), max(cols), min(rows), max(rows)
        if last is not None:
            c0, c1, r0, r1 = min(c0, last), min(c1, last), min(r0, last), min(r1, last)
        for c in range(c0, c1 + 1):
            for r in range(r0, r1 + 1):
                if (c, r) in hit:
                    continue
                x0, y0 = (fx + c) * eps, (fy + r) * eps
                x1, y1 = x0 + eps, y0 + eps
                d = _float_decision(tri_f, float(x0), float(x1), float(y0), float(y1), float(eps))
                if d is None:
                    d = _meets(
                        tri, Q3(x0), Q3(x1), Q3(y0), Q3(y1),
                        open_right=not (last is not None and c == last),
                        open_top=not (last is not None and r == last),
                    )
                if d:
                    hit.add((c, r))
    return len(hit)
