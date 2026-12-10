"""Rigorous enclosure of the averaged prefactor G at two phases (E12).

Supporting computation for Proposition 8.4 in docs/mathematics.md. It
replaces the double-precision bounds of Proposition 8.2 by an argument whose
only arithmetic is on integers.

Identity. For e = exp(-s) <= 1/(6 sqrt 2), Proposition 8.3 and the exact
two-piece recursion give G(s) = (4 Zbar(s + h) - Zbar(s - h)) / 3 with
h = ln(3)/2. With 3^(D/2) = 2 this is

    G(s) = e^(D-2) / 9 * (6 Sum_phi V_phi(e/sqrt3) - (2/3) Sum_phi V_phi(sqrt3 e)),

summed over phi in {0, pi/6, pi/3}, where V_phi(d) = area(K + d Q_phi) and Q
is the centred unit square.

Enclosures of V_phi(d). Rotate the plane by -phi so that Q_phi is axis
parallel. Every vertex of K_m lies on K, so the union of the squares of side
d centred at these vertices lies in K + d Q_phi (lower bound). Every point of
K lies in a level-m witness triangle, hence in its axis-parallel bounding box
in the rotated frame, so K + d Q_phi lies in the union of those boxes grown
by d/2 (upper bound). All coordinates have the form (A + B sqrt 3) / den
with integers A, B, den. They are rounded to the grid 2^-P inwards for the
lower bound and outwards for the upper bound, using math.isqrt, and the
union of the resulting integer rectangles is measured exactly by a sweep.

The scalar e^(D-2) is common to the two phases except for the factor
(e1/e2)^(D-2), which is enclosed with the decimal module (ln and exp are
correctly rounded) and an explicit relative pad.
"""

from __future__ import annotations

import argparse
import math
from decimal import Decimal, getcontext
from fractions import Fraction
from math import isqrt
from pathlib import Path

import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results" / "extensions"
P = 40  # rounding grid 2^-P

# A number (A + B sqrt3) / den is the triple (A, B, den), den > 0.


def floor3(A, B, den, scale=1 << P):
    """floor(scale * (A + B sqrt3) / den), exactly."""
    I, J = A * scale, B * scale
    if J == 0:
        F = 0
    elif J > 0:
        F = isqrt(3 * J * J)
    else:
        F = -isqrt(3 * J * J) - 1
    return (I + F) // den


def ceil3(A, B, den):
    return -floor3(-A, -B, den)


def koch_points(m):
    """Vertices of K_m as (p, q) with z = (p + q w)/3^m, w = e^(i pi/3)."""
    pts = [(0, 0), (1, 0)]
    for _ in range(m):
        new = []
        for (p0, q0), (p1, q1) in zip(pts[:-1], pts[1:]):
            up, uq = p1 - p0, q1 - q0  # 3u in the finer lattice
            a = (3 * p0 + up, 3 * q0 + uq)
            ru = (-uq, up + uq)  # w * (up + uq w), using w^2 = w - 1
            new += [(3 * p0, 3 * q0), a, (a[0] + ru[0], a[1] + ru[1]), (a[0] + up, a[1] + uq)]
        pts = new + [(3 * pts[-1][0], 3 * pts[-1][1])]
    return pts


def frame(p, q, k):
    """Rotated coordinates of (p + q w)/3^m for rotation -30k degrees.

    Returns ((A, B), (C, E)) with x = (A + B sqrt3)/(2 * 3^m), y likewise.
    In the plane x = p + q/2, y = q sqrt3/2 (times 1/3^m).
    """
    x = (2 * p + q, 0)  # times 1/2
    y = (0, q)  # q sqrt3, times 1/2
    for _ in range(k):  # rotate by -30 degrees: (x, y) -> (sqrt3 x/2 + y/2, -x/2 + sqrt3 y/2)
        # sqrt3 * (a + b sqrt3) = 3b + a sqrt3
        sx = (3 * x[1], x[0])
        sy = (3 * y[1], y[0])
        x, y = ((sx[0] + y[0], sx[1] + y[1]), (-x[0] + sy[0], -x[1] + sy[1]))
        # each rotation introduces a factor 1/2
    return x, y


def union_area(rects):
    """Exact area of a union of integer rectangles (x0, x1, y0, y1)."""
    ys = sorted({r[2] for r in rects} | {r[3] for r in rects})
    yi = {y: i for i, y in enumerate(ys)}
    n = len(ys) - 1
    cnt = [0] * (4 * n)
    cov = [0] * (4 * n)

    def update(node, lo, hi, a, b, v):
        if b <= lo or hi <= a:
            return
        if a <= lo and hi <= b:
            cnt[node] += v
        else:
            mid = (lo + hi) // 2
            update(2 * node, lo, mid, a, b, v)
            update(2 * node + 1, mid, hi, a, b, v)
        if cnt[node]:
            cov[node] = ys[hi] - ys[lo]
        elif hi - lo == 1:
            cov[node] = 0
        else:
            cov[node] = cov[2 * node] + cov[2 * node + 1]

    ev = []
    for x0, x1, y0, y1 in rects:
        if x0 < x1 and y0 < y1:
            ev.append((x0, 1, yi[y0], yi[y1]))
            ev.append((x1, -1, yi[y0], yi[y1]))
    ev.sort()
    area, last = 0, None
    for x, v, a, b in ev:
        if last is not None:
            area += cov[1] * (x - last)
        update(1, 0, n, a, b, v)
        last = x
    return area


def enclose_V(m, k, d):
    """Integer bounds (lo, hi) on area(K + d Q_phi) * 4^P, phi = 30k degrees.

    d = (dA, dB, dden) is the square side (dA + dB sqrt3)/dden.
    """
    pts = koch_points(m)
    pos = {}
    den = 2 ** (k + 1) * 3 ** m  # coordinates (A + B sqrt3)/den
    dA, dB, dd = d
    # half side over the common denominator 2 * den * dd
    D2 = 2 * den * dd

    def shifted(c, sign):  # c over den, plus sign * d/2
        return (c[0] * 2 * dd + sign * dA * den, c[1] * 2 * dd + sign * dB * den, D2)

    for p, q in pts:
        if (p, q) not in pos:
            pos[(p, q)] = frame(p, q, k)
    lower = []
    for x, y in pos.values():
        lower.append((ceil3(*shifted(x, -1)), floor3(*shifted(x, 1)), ceil3(*shifted(y, -1)), floor3(*shifted(y, 1))))
    upper = []
    for i in range(len(pts) - 1):  # witness triangle of segment i: endpoints and apex
        (p0, q0), (p1, q1) = pts[i], pts[i + 1]
        up, uq = p1 - p0, q1 - q0
        # apex = z0 + u (1 + w)/3 ... in lattice units of 3^(m+1): 3 z0 + u + w u
        a3 = (3 * p0 + up - uq, 3 * q0 + uq + up + uq)  # u + w u = (up - uq) + (up + 2 uq) w
        tri = [(3 * p0, 3 * q0), (3 * p1, 3 * q1), a3]
        cs = [frame(p, q, k) for p, q in tri]  # over den * 3
        xs = [((x[0] * 2 * dd), (x[1] * 2 * dd)) for x, _ in cs]
        ys_ = [((y[0] * 2 * dd), (y[1] * 2 * dd)) for _, y in cs]
        D3 = 3 * D2
        x0 = min(floor3(a - 3 * dA * den, b - 3 * dB * den, D3) for a, b in xs)
        x1 = max(ceil3(a + 3 * dA * den, b + 3 * dB * den, D3) for a, b in xs)
        y0 = min(floor3(a - 3 * dA * den, b - 3 * dB * den, D3) for a, b in ys_)
        y1 = max(ceil3(a + 3 * dA * den, b + 3 * dB * den, D3) for a, b in ys_)
        upper.append((x0, x1, y0, y1))
    return union_area(lower), union_area(upper)


def enclose_G_core(m, e):
    """Bounds on B(e) = 6 Sum V(e/sqrt3) - (2/3) Sum V(sqrt3 e), times 4^P.

    e is a Fraction; e/sqrt3 = e sqrt3/3 and sqrt3 e have the form (0, B, den).
    """
    small = (0, e.numerator, 3 * e.denominator)
    big = (0, e.numerator, e.denominator)
    Vs = [enclose_V(m, k, small) for k in range(3)]
    Vb = [enclose_V(m, k, big) for k in range(3)]
    lo = 6 * sum(v[0] for v in Vs) * 3 - 2 * sum(v[1] for v in Vb)  # times 3
    hi = 6 * sum(v[1] for v in Vs) * 3 - 2 * sum(v[0] for v in Vb)
    return Fraction(lo, 3 << (2 * P)), Fraction(hi, 3 << (2 * P)), Vs, Vb


def power_bounds(e1: Fraction, e2: Fraction):
    """Enclosure of (e1/e2)^(D-2), D = ln4/ln3, via decimal at 60 digits."""
    getcontext().prec = 60
    r = Decimal(e1.numerator * e2.denominator) / Decimal(e1.denominator * e2.numerator)
    D = Decimal(4).ln() / Decimal(3).ln()
    val = ((D - 2) * r.ln()).exp()
    pad = Decimal(10) ** -50  # far above the accumulated rounding of a few correctly rounded steps
    return Fraction(val * (1 - pad)), Fraction(val * (1 + pad))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, default=8)
    ap.add_argument("--e1", default="9/100")
    ap.add_argument("--e2", default="57/500")
    args = ap.parse_args()
    e1, e2 = Fraction(args.e1), Fraction(args.e2)
    lim = 1 / (6 * math.sqrt(2))
    assert max(e1, e2) < Fraction(lim).limit_denominator(10**6) - Fraction(1, 10**5)
    b1 = enclose_G_core(args.m, e1)
    b2 = enclose_G_core(args.m, e2)
    plo, phi_ = power_bounds(e1, e2)
    # G1/G2 = (e1/e2)^(D-2) * B1/B2 ; certify G1 < G2 if hi ratio < 1, or > 1.
    ratio_hi = phi_ * b1[1] / b2[0]
    ratio_lo = plo * b1[0] / b2[1]
    D = math.log(4) / math.log(3)
    rows = []
    for e, b in ((e1, b1), (e2, b2)):
        f = float(e) ** (D - 2) / 9
        rows.append({"m": args.m, "e": str(e), "s": -math.log(float(e)),
                     "G_lower": f * float(b[0]), "G_upper": f * float(b[1])})
    df = pd.DataFrame(rows)
    df["ratio_lower"], df["ratio_upper"] = float(ratio_lo), float(ratio_hi)
    df["certified"] = bool(ratio_hi < 1 or ratio_lo > 1)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / f"e12_prefactor_certified_m{args.m}.csv", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
