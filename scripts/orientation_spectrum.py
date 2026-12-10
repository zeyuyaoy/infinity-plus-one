"""Certified dimension spectrum of right-angled cones by orientation (E14).

Supporting computation for Theorem 6.20 in docs/mathematics.md.

A right-angled open cone is fixed by the slope m = tan(phi) of its first
edge: edges (1, m) and (-m, 1), bisector theta = 45 + phi degrees. Rotations
by 60 degrees and the reflection of K in x = 1/2 reduce all orientations to
theta in [30, 60], i.e. |phi| <= 15 degrees, |m| <= 2 - sqrt 3.

For slopes ma < mb, every cone of the family lies between

    narrow = edges (1, mb), (-ma, 1)    (the intersection of the family)
    wide   = edges (1, ma), (-mb, 1)    (the union of the family).

An edge dominated for the narrow cone is dominated for every cone of the
family, so the narrow upper graph bounds dim A(C) from above for all of
them. A point that avoids the wide cone avoids each cone of the family, so
an exact hull certificate (rotated_quadrant_exact) for the dominant
component of the wide upper graph bounds dim A(C) from below. The interval
is *certified* when that component is also a strongly connected component of
the narrow graph and every other narrow component has a smaller spectral
radius (exact Collatz-Wielandt bounds). Then dim A(C) = ln(rho)/ln 3 for
every cone of the family, with rho the Perron root of the certified
component.

Slopes are numbers in Q(sqrt 3), so a single critical orientation (ma = mb)
can be certified in the same way.
"""

from __future__ import annotations

import argparse
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cone_spectrum as cs  # noqa: E402
import rotated_quadrant_exact as rq  # noqa: E402

Q3 = cs.Q3
OUT = Path(__file__).resolve().parents[1] / "results" / "extensions"


def cone(m1, m2):
    return (Q3(1), m1), (Q3(0) - m2, Q3(1))


def cw_lower(us, inner):
    """Exact lower Collatz-Wielandt bound min (A x)_i / x_i for irreducible A."""
    n = len(us)
    ix = {u: k for k, u in enumerate(us)}
    src = np.array([ix[u] for u, _ in inner])
    dst = np.array([ix[v] for _, v in inner])
    x = cs.perron(src, dst, n)
    y = [Fraction(float(v)).limit_denominator(10**12) for v in x]
    acc = [Fraction(0)] * n
    for s_, d in zip(src.tolist(), dst.tolist()):
        acc[s_] += y[d]
    return min(a / b for a, b in zip(acc, y))


# Perron roots found on certified plateaus (coefficients highest first)
PLATEAU_POLYS = [
    (1, -3, 2, -1),  # 1 + psi, psi^3 = psi + 1
    (1, -3, 1, 1, 1),
    (1, -3, 1, 1, 1, 0, 1),
    (1, -2, 0, -1),
    (1, -1, -2, -1),
]


def identify_root(us, inner, lo, hi):
    """Polynomial from PLATEAU_POLYS whose root in [lo, hi] is certified (positive eigenvector
    over Q[x]/(p)) to be the Perron root of the component; None if no listed one fits."""
    for p in PLATEAU_POLYS:
        if rq.poly_value(p, lo) * rq.poly_value(p, hi) < 0:
            rq.certify_eigenvector(us, inner, p, (lo, hi))
            return " ".join(map(str, p))
    return None


def edge_set(inner):
    return frozenset(inner)


def certify(ma: Q3, mb: Q3, L: int):
    """Try to certify the family of cones with first-edge slopes in [ma, mb].

    Returns (certificate or None, rigorous upper bound on the spectral radius for the
    whole family, from the narrow graph)."""
    gN, adjN = rq.upper_graph(L, L + 3, cone(mb, ma))
    gW, adjW = (gN, adjN) if (ma - mb).sign() == 0 else rq.upper_graph(L, L + 3, cone(ma, mb))
    compsW = rq.components(adjW)
    compsN = rq.components(adjN)
    upper = max(rq.cw_bound(u_, i_) for u_, i_ in compsN)
    rhoW = [(float(rq.cw_bound(us, inner)), us, inner) for us, inner in compsW]
    _, us, inner = max(rhoW, key=lambda t: t[0])
    lo = cw_lower(us, inner)
    hi = rq.cw_bound(us, inner)
    target = edge_set(inner)
    matched = False
    other = Fraction(0)
    for usN, innerN in compsN:
        if edge_set(innerN) == target and set(usN) == set(us):
            matched = True
        else:
            other = max(other, rq.cw_bound(usN, innerN))
    if not matched or other >= lo:
        return None, upper
    try:
        Q = rq.certify_triangles(us, adjW, rq.propose_triangles(us, adjW))
        tight = rq.certify_separation(us, Q, gW, adjW, depth=2)
    except (AssertionError, StopIteration):  # the hull of some X_v meets the wide cone: try a longer window
        return None, upper
    return {"nodes": len(us), "edges": len(inner), "rho_lower": float(lo), "rho_upper": float(hi),
            "other_upper": float(other), "tangent": tight,
            "poly": identify_root(us, inner, lo, hi)}, upper


def slope(deg: float) -> Q3:
    """A rational slope close to tan(deg)."""
    return Q3(Fraction(math.tan(math.radians(deg))).limit_denominator(10**6))


def certify_range(lo_deg, hi_deg, Ls=(4, 5), min_width=0.25):
    """Certify [lo_deg, hi_deg] (bisector degrees), bisecting where a check fails.

    Returns rows covering the range. Uncertified rows are narrower than min_width and
    carry a rigorous upper bound dim_upper valid for every orientation in the row.
    """
    upper = None
    for L in Ls:
        res, up = certify(slope(lo_deg - 45), slope(hi_deg - 45), L)
        upper = up if upper is None else min(upper, up)
        if res:
            res.update(bisector_from=lo_deg, bisector_to=hi_deg, L=L, certified=True,
                       dim=math.log(res["rho_lower"]) / math.log(3))
            return [res]
    if hi_deg - lo_deg < min_width:
        return [{"bisector_from": lo_deg, "bisector_to": hi_deg, "certified": False,
                 "dim_upper": math.log(upper) / math.log(3)}]
    mid = round((lo_deg + hi_deg) / 2, 6)
    return certify_range(lo_deg, mid, Ls, min_width) + certify_range(mid, hi_deg, Ls, min_width)


def main():
    from concurrent.futures import ProcessPoolExecutor, as_completed

    ap = argparse.ArgumentParser()
    ap.add_argument("--L", type=int, nargs="+", default=[4, 5])
    ap.add_argument("--min-width", type=float, default=0.25)
    args = ap.parse_args()
    # starting pieces: floating-point breakpoints of the L = 5 upper graph (bisector degrees);
    # rotations by 60 degrees and the reflection x -> 1 - x reduce all orientations to [30, 60]
    cuts = [30.0, 31.12, 31.48, 31.54, 31.78, 32.8, 32.96, 33.08, 33.26, 34.12, 39.94, 41.2,
            41.24, 41.34, 43.78, 45.0, 45.02, 46.24, 46.26, 48.68, 48.78, 48.82, 50.08, 50.16,
            55.9, 56.68, 56.76, 56.9, 56.94, 57.06, 57.22, 58.24, 58.48, 58.54, 58.72, 58.9, 60.0]
    rows = []
    with ProcessPoolExecutor() as ex:
        futs = [ex.submit(certify_range, a, b, tuple(args.L), args.min_width)
                for a, b in zip(cuts, cuts[1:])]
        for f in as_completed(futs):
            for row in f.result():
                rows.append(row)
                print(row, flush=True)
    df = pd.DataFrame(rows).sort_values("bisector_from")
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "e14_orientation_spectrum.csv", index=False)
    cert = df[df.certified]
    print(f"certified {(cert.bisector_to - cert.bisector_from).sum():.3f} of 30 degrees")


if __name__ == "__main__":
    main()
