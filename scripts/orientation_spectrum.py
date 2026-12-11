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
    for p in PLATEAU_POLYS + [krylov_poly(us, inner)]:
        while rq.poly_value(p, lo) * rq.poly_value(p, hi) < 0:
            try:
                rq.certify_eigenvector(us, inner, p, (lo, hi))
                return " ".join(map(str, p))
            except AssertionError:  # p has a root in [lo, hi] but not the Perron root
                break
            except ZeroDivisionError as e:  # split p by gcd with the zero divisor, keep the root
                g = poly_gcd(p, e.args[0].c[::-1])
                p = next(f for f in (g, poly_div(p, g)) if rq.poly_value(f, lo) * rq.poly_value(f, hi) < 0)
    return None


def _trim(a):
    while len(a) > 1 and a[0] == 0:
        a = a[1:]
    return a


def poly_div(a, b):
    """Quotient of a by b (exact division over Q; coefficients highest first)."""
    a, q = [Fraction(x) for x in a], []
    while len(a) >= len(b):
        f = a[0] / b[0]
        q.append(f)
        a = [x - f * y for x, y in zip(a, list(b) + [0] * (len(a) - len(b)))][1:]
    assert not any(a)
    return tuple(int(x) for x in q)  # monic integer factors of a monic integer p (Gauss)


def poly_gcd(a, b):
    """Monic gcd over Q, coefficients highest first."""
    a, b = _trim([Fraction(x) for x in a]), _trim([Fraction(x) for x in b])
    while any(b):
        while len(a) >= len(b) and any(a):
            f = a[0] / b[0]
            a = _trim([x - f * y for x, y in zip(a, b + [0] * (len(a) - len(b)))][1:] or [Fraction(0)])
        a, b = b, a
    return tuple(int(x / a[0]) for x in a)


def krylov_poly(us, inner):
    """Monic integer m with m(A) 1 = 0 (exact Krylov elimination), with the factors x - 1 and
    x + 1 divided out. The Perron root is a root of m since 1 meets the Perron vector."""
    ix = {u: k for k, u in enumerate(us)}
    n = len(us)
    vs, basis = [[1] * n], []
    while True:
        v, comb = [Fraction(x) for x in vs[-1]], [Fraction(0)] * (len(vs) - 1) + [Fraction(1)]
        for piv, row, c in basis:
            if v[piv]:
                f = v[piv] / row[piv]
                v = [x - f * y for x, y in zip(v, row)]
                comb = [x - f * y for x, y in zip(comb, c + [Fraction(0)] * (len(comb) - len(c)))]
        piv = next((i for i, x in enumerate(v) if x), None)
        if piv is None:
            break
        basis.append((piv, v, comb))
        w = [0] * n
        for s_, d in inner:
            w[ix[s_]] += vs[-1][ix[d]]
        vs.append(w)
    p = [int(c) for c in reversed(comb)]  # highest first; integral by Gauss's lemma
    for r in (1, -1):
        while len(p) > 2 and rq.poly_value(p, r) == 0:
            q = [p[0]]
            for c in p[1:-1]:
                q.append(c + r * q[-1])
            p = q
    return tuple(p)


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


def plot(df: pd.DataFrame, out: Path) -> None:
    """Certified plateaus and upper bounds on the gaps, full domain and a zoom near 45 degrees."""
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif",
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": "#dddddd", "grid.linewidth": 0.6,
                         "savefig.dpi": 200, "savefig.bbox": "tight"})
    axis = math.log(2) / math.log(3)
    df = df.sort_values("bisector_from").assign(y=lambda d: d.dim.where(d.certified, d.dim_upper).round(6))
    runs = (df.certified != df.certified.shift()) | (df.y != df.y.shift()) \
        | ((df.bisector_from - df.bisector_to.shift()).abs() > 1e-6)
    segs = df.groupby(runs.cumsum()).agg(bisector_from=("bisector_from", "min"),
                                         bisector_to=("bisector_to", "max"),
                                         certified=("certified", "first"), y=("y", "first"))
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw={"width_ratios": [2, 1]})
    for ax, (a, b) in zip(axes, [(30, 60), (43, 47)]):
        for r in segs.itertuples():
            if r.certified:
                ax.plot([r.bisector_from, r.bisector_to], [r.y, r.y], color="#257de0", lw=2.5,
                        solid_capstyle="butt", label="certified $\\dim_HA(C_\\theta)$")
            else:
                ax.plot([r.bisector_from, r.bisector_to], [r.y, r.y], color="#888888",
                        lw=1, ls=(0, (2, 1.5)), label="upper bound (uncertified)")
        ax.plot([45], [axis], "o", color="#f47230", ms=6, zorder=3, label="$\\theta=45^\\circ$: $\\ln2/\\ln3$")
        ax.set_xlim(a, b)
        ax.set_xlabel("bisector $\\theta$ (degrees)")
    axes[0].set_ylabel("dimension")
    axes[0].set_ylim(0.62, 0.775)
    axes[1].set_ylim(0.62, 0.735)
    near = segs[segs.certified & (segs.bisector_to > 43) & (segs.bisector_from < 47)]
    for dim in sorted(set(near.y)):
        x = near[near.y == dim].bisector_from.min()
        axes[1].annotate(f"{dim:.4f}", (x, dim), textcoords="offset points", xytext=(0, 4), fontsize=7)
    h, l = axes[0].get_legend_handles_labels()
    keep = dict(zip(l, h))
    axes[0].legend(keep.values(), keep.keys(), loc="lower left", fontsize=8, frameon=False)
    axes[0].set_title("E14: right-angled cones, fundamental domain")
    axes[1].set_title("near the axis orientation")
    fig.tight_layout()
    fig.savefig(out / "fig_e14_orientation_spectrum.png")
    plt.close(fig)


def main():
    from concurrent.futures import ProcessPoolExecutor, as_completed

    ap = argparse.ArgumentParser()
    ap.add_argument("--L", type=int, nargs="+", default=[4, 5])
    ap.add_argument("--min-width", type=float, default=0.25)
    ap.add_argument("--refine", action="store_true",
                    help="rerun only the uncertified rows of the existing CSV and merge")
    ap.add_argument("--chunk", type=float, default=0.16, help="refine: starting piece width")
    ap.add_argument("--plot", action="store_true", help="only redraw the figure from the CSV")
    ap.add_argument("--within", type=float, nargs=2, metavar=("FROM", "TO"),
                    help="refine: only gaps inside this bisector range; other rows are kept")
    args = ap.parse_args()
    if args.plot:
        return plot(pd.read_csv(OUT / "e14_orientation_spectrum.csv"), OUT)
    # starting pieces: floating-point breakpoints of the L = 5 upper graph (bisector degrees);
    # rotations by 60 degrees and the reflection x -> 1 - x reduce all orientations to [30, 60]
    cuts = [30.0, 31.12, 31.48, 31.54, 31.78, 32.8, 32.96, 33.08, 33.26, 34.12, 39.94, 41.2,
            41.24, 41.34, 43.78, 45.0, 45.02, 46.24, 46.26, 48.68, 48.78, 48.82, 50.08, 50.16,
            55.9, 56.68, 56.76, 56.9, 56.94, 57.06, 57.22, 58.24, 58.48, 58.54, 58.72, 58.9, 60.0]
    pieces = list(zip(cuts, cuts[1:]))
    rows = []
    if args.refine:
        old = pd.read_csv(OUT / "e14_orientation_spectrum.csv")
        rows = old[old.certified].to_dict("records")
        gaps = old[~old.certified].sort_values("bisector_from")
        if args.within:
            inside = (gaps.bisector_from >= args.within[0] - 1e-9) & (gaps.bisector_to <= args.within[1] + 1e-9)
            rows += gaps[~inside].to_dict("records")
            gaps = gaps[inside]
        pieces = []  # contiguous uncertified runs, cut into chunks of at most --chunk degrees
        for a, b in zip(gaps.bisector_from, gaps.bisector_to):
            if pieces and abs(pieces[-1][1] - a) < 1e-9:
                pieces[-1][1] = b
            else:
                pieces.append([a, b])
        pieces = [(round(a + (b - a) * k / n, 6), round(a + (b - a) * (k + 1) / n, 6))
                  for a, b in pieces for n in [math.ceil((b - a) / args.chunk - 1e-9)] for k in range(n)]

        def old_upper(a, b):  # best earlier bound valid on all of [a, b]
            hit = gaps[(gaps.bisector_to > a + 1e-9) & (gaps.bisector_from < b - 1e-9)]
            return hit.dim_upper.max()
    with ProcessPoolExecutor() as ex:
        futs = [ex.submit(certify_range, a, b, tuple(args.L), args.min_width) for a, b in pieces]
        for f in as_completed(futs):
            for row in f.result():
                if args.refine and not row["certified"]:
                    row["dim_upper"] = min(row["dim_upper"], old_upper(row["bisector_from"], row["bisector_to"]))
                rows.append(row)
                print(row, flush=True)
    df = pd.DataFrame(rows).sort_values("bisector_from")
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "e14_orientation_spectrum.csv", index=False)
    cert = df[df.certified]
    plot(df, OUT)
    print(f"certified {(cert.bisector_to - cert.bisector_from).sum():.3f} of 30 degrees")


if __name__ == "__main__":
    main()
