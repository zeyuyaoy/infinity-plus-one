"""Cone avoidance on the Koch curve for rotated cones (E11).

Supporting computation for Theorem 6.17 in docs/mathematics.md.

Fix an open cone C with apex 0 and aperture below pi. For a rotation index
r in Z/6 let C_r be C rotated by 60r degrees, and let

    Gamma_r = {x in K : K does not meet x + C_r}.

A non-vertex point p of K avoids C near p iff p = f_u(x) with x in Gamma_r
for the state r of the copy f_u(K). Writing x = f_a(x'), we have x' in
Gamma_(r - s_a), so admissible addresses are paths in a graph whose nodes are
(r, last L-1 letters) and whose edges are words w of length L.

Upper graph. The edge (r, w) is removed when a vertex z of K dominates the
witness triangle f_w(H): z - t lies in the closed cone C_r for every vertex
t of f_w(H). Then z - x lies in the open cone for every interior point x, so
only points on witness-triangle boundaries (dimension ln2/ln3, Lemma 6.10)
can use a removed edge.

Lower graph. The edge (r, w) is kept when, for every sibling b != w_1, a
line separates f_w(H) + C_r from the witness triangle f_b(H): some normal n
with <c, n> <= 0 on C_r has max <t, n> over f_w(H) at most min <y, n> over
f_b(H). Every point whose address is a path of kept edges lies in Gamma_r.

All decisions that enter a theorem are re-checked in exact arithmetic in
Q(sqrt 3): the vertices of K_k and of the witness triangles are in
Q x sqrt(3)Q, and for the cones used here the edge directions have slopes
in Q(sqrt 3). Floating point only proposes witnesses (a dominating vertex, a
separating normal); the exact check accepts or rejects them, and a rejected
proposal leaves the edge in the upper graph or out of the lower graph, so
both bounds stay valid.

Dimension bounds. Upper: the Collatz-Wielandt ratio max (Ay)_i / y_i with a
positive rational vector y bounds the spectral radius of the upper graph, and
dim Gamma_r <= ln(rho)/ln 3. Lower: the closed walks of length N at one node
of the lower graph are words whose free concatenations form a sub-IFS of
{f_w : |w| = N}, which satisfies the open set condition, so
dim Gamma_r >= ln(#walks)/(N ln 3).
"""

from __future__ import annotations

import argparse
import itertools
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from fractal_dimension.exact import Q3  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "results" / "extensions"
S = (0, 1, -1, 0)  # rotation of f_1..f_4 in units of 60 degrees
HALF, R3H = Q3(Fraction(1, 2)), Q3(0, Fraction(1, 2))  # 1/2, sqrt(3)/2
THIRD = Q3(Fraction(1, 3))
TRANS = [(Q3(0), Q3(0)), (THIRD, Q3(0)), (HALF, Q3(0, Fraction(1, 6))), (Q3(Fraction(2, 3)), Q3(0))]
HULL = [(Q3(0), Q3(0)), (Q3(1), Q3(0)), (HALF, Q3(0, Fraction(1, 6)))]


# exact plane geometry ----------------------------------------------------------
def rot(p, k):
    """Rotate p by 60k degrees."""
    x, y = p
    for _ in range(k % 6):
        x, y = x * HALF - y * R3H, x * R3H + y * HALF
    return x, y


def fmap(a, p):
    x, y = rot(p, S[a])
    return x * THIRD + TRANS[a][0], y * THIRD + TRANS[a][1]


def word_hull(w):
    pts = HULL
    for a in reversed(w):
        pts = [fmap(a, p) for p in pts]
    return pts


def dot(p, q):
    return p[0] * q[0] + p[1] * q[1]


def cross(p, q):
    return p[0] * q[1] - p[1] * q[0]


def sub(p, q):
    return p[0] - q[0], p[1] - q[1]


def tofloat(p):
    return complex(float(p[0]), float(p[1]))


def koch_vertices(n):
    """Exact vertices of K_n (as a list of points)."""
    v = [(Q3(0), Q3(0)), (Q3(1), Q3(0))]
    for _ in range(n):
        new = []
        for p, q in zip(v[:-1], v[1:]):
            u = ((q[0] - p[0]) * THIRD, (q[1] - p[1]) * THIRD)
            a = (p[0] + u[0], p[1] + u[1])
            ru = rot(u, 1)
            new += [p, a, (a[0] + ru[0], a[1] + ru[1]), (a[0] + u[0], a[1] + u[1])]
        v = new + [v[-1]]
    return v


# cones -------------------------------------------------------------------------
TAN15 = Q3(2, -1)  # tan 15 degrees = 2 - sqrt 3
CONES = {
    # name: (edge direction 1, edge direction 2), counterclockwise, aperture < 180
    "axis": ((Q3(1), Q3(0)), (Q3(0), Q3(1))),  # 0..90 degrees
    "rot15": ((Q3(1), TAN15), (Q3(0) - TAN15, Q3(1))),  # 15..105 degrees
}


def in_closed_cone(v, e1, e2):
    return cross(e1, v).sign() >= 0 and cross(v, e2).sign() >= 0


def normals(e1, e2):
    """Candidate separating normals in the polar cone of C."""
    cand = [rot((Q3(1), Q3(0)), k) for k in range(6)] + [rot((Q3(0), Q3(1)), k) for k in range(6)]
    cand += [(e1[1], Q3(0) - e1[0]), (Q3(0) - e2[1], e2[0])]  # outward edge normals
    return [n for n in cand if dot(e1, n).sign() <= 0 and dot(e2, n).sign() <= 0]


# graphs ------------------------------------------------------------------------
class ConeGraphs:
    def __init__(self, cone: str, L_up: int, L_low: int, vertex_level: int):
        e1, e2 = CONES[cone] if isinstance(cone, str) else cone
        self.edges = [(rot(e1, r), rot(e2, r)) for r in range(6)]
        self.V = koch_vertices(vertex_level)
        self.Vf = np.array([tofloat(p) for p in self.V])
        self.L_up, self.L_low = L_up, L_low
        self.sib = [[fmap(b, p) for p in HULL] for b in range(4)]

    # upper graph: edges not certified dominated
    def dominated(self, r, w):
        e1, e2 = self.edges[r]
        tri = word_hull(w)
        tf = np.array([tofloat(t) for t in tri])
        n1, n2 = tofloat(e1) * 1j, tofloat(e2) * -1j  # dot(v, n1) = cross(e1, v), dot(v, n2) = cross(v, e2)
        d = self.Vf[:, None] - tf[None, :]
        ok = ((d * np.conj(n1)).real > -1e-9).all(1) & ((d * np.conj(n2)).real > -1e-9).all(1)
        for i in np.nonzero(ok)[0]:  # exact re-check of each proposal
            z = self.V[i]
            if all(in_closed_cone(sub(z, t), e1, e2) for t in tri):
                return True
        return False

    def free(self, r, w):
        e1, e2 = self.edges[r]
        tri = word_hull(w)
        tf = [tofloat(t) for t in tri]
        ns = normals(e1, e2)
        for b in range(4):
            if b == w[0]:
                continue
            for n in ns:  # float proposal, exact acceptance
                nf = tofloat(n)
                hi = max((t * nf.conjugate()).real for t in tf)
                lo = min((tofloat(y) * nf.conjugate()).real for y in self.sib[b])
                if hi <= lo + 1e-9 and all(
                    (dot(t, n) - dot(y, n)).sign() <= 0 for t in tri for y in self.sib[b]
                ):
                    break
            else:
                return False
        return True

    def graph(self, L, keep):
        words = list(itertools.product(range(4), repeat=L))
        M = 4 ** (L - 1)
        src, dst = [], []
        for r in range(6):
            for w in words:
                if keep(r, w):
                    idx = sum(a * 4 ** (L - 1 - k) for k, a in enumerate(w))
                    src.append(r * M + idx // 4)
                    dst.append(((r - S[w[0]]) % 6) * M + idx % M)
        return np.array(src), np.array(dst), 6 * M


def perron(src, dst, n, iters=20000):
    x = np.ones(n)
    for _ in range(iters):  # power iteration on A + I (aperiodic)
        y = np.bincount(src, weights=x[dst], minlength=n) + x
        x = y / y.max()
    return x


def cw_upper(src, dst, n):
    """Exact Collatz-Wielandt upper bound for the spectral radius."""
    x = perron(src, dst, n)
    y = [Fraction(float(v)).limit_denominator(10**12) + Fraction(1, 10**9) for v in x]
    acc = [Fraction(0)] * n
    for s, d in zip(src.tolist(), dst.tolist()):
        acc[s] += y[d]
    return max(a / b for a, b in zip(acc, y))


def closed_walks(src, dst, n, node, N):
    """Exact number of closed walks of length N at node."""
    adj = [[] for _ in range(n)]
    for s, d in zip(src.tolist(), dst.tolist()):
        adj[s].append(d)
    cur = {node: 1}
    for _ in range(N):
        nxt: dict[int, int] = {}
        for s, c in cur.items():
            for d in adj[s]:
                nxt[d] = nxt.get(d, 0) + c
        cur = nxt
    return cur.get(node, 0)


def bounds(cone="rot15", L_up=4, L_low=6, vertex_level=7, N=48):
    g = ConeGraphs(cone, L_up, L_low, vertex_level)
    up = g.graph(L_up, lambda r, w: not g.dominated(r, w))
    rho_up = cw_upper(*up)
    low = g.graph(L_low, g.free)
    # a node of the dominant strongly connected component: large right and
    # left Perron weights
    x, y = perron(*low), perron(low[1], low[0], low[2])
    node = int(np.argmax(x * y))
    walks = closed_walks(*low, node, N)
    ln3 = math.log(3)
    return {
        "cone": cone,
        "L_up": L_up,
        "upper_edges": len(up[0]),
        "rho_upper": float(rho_up),
        "dim_upper": math.log(float(rho_up) + 1e-12) / ln3,
        "L_low": L_low,
        "lower_edges": len(low[0]),
        "N": N,
        "closed_walks": walks,
        "dim_lower": math.log(walks) / (N * ln3) if walks else float("nan"),
    }


def scan(L=6, step=1.0, alpha=90.0):
    """Floating-point upper bounds for right-angled cones of every orientation.

    Numerical evidence only (margin 1e-9, no exact re-check): the bisector
    runs over [30, 60] degrees, which with the 60-degree rotations and the
    reflection symmetry of K covers all orientations.
    """
    W, T = np.exp(1j * np.pi / 3), np.array([0, 1 / 3, (1 + np.exp(1j * np.pi / 3)) / 3, 2 / 3])
    Vf = np.array([tofloat(p) for p in koch_vertices(L + 2)])
    words = np.array(list(itertools.product(range(4), repeat=L)))
    h = np.tile(np.array([0, 1, 0.5 + 1j * math.sqrt(3) / 6]), (len(words), 1))
    for k in range(L - 1, -1, -1):
        a = words[:, k]
        h = (W ** np.array(S)[a])[:, None] * h / 3 + T[a][:, None]
    M = 4 ** (L - 1)
    rows = []
    for th in np.arange(30.0, 60.0 + step / 2, step):
        src, dst = [], []
        for r in range(6):
            b = math.radians(th + 60 * r)
            n1 = 1j * np.exp(1j * (b - math.radians(alpha) / 2))
            n2 = -1j * np.exp(1j * (b + math.radians(alpha) / 2))
            l1, l2 = (Vf * np.conj(n1)).real, (Vf * np.conj(n2)).real
            o = np.argsort(-l1)
            s1, best = l1[o], np.maximum.accumulate(l2[o])
            A = (h * np.conj(n1)).real.max(1) + 1e-9
            B = (h * np.conj(n2)).real.max(1) + 1e-9
            k = np.searchsorted(-s1, -A, side="left") - 1
            keep = ~((k >= 0) & (best[np.clip(k, 0, None)] > B))
            idx = np.nonzero(keep)[0]
            src.append(r * M + idx // 4)
            dst.append(((r - np.array(S)[idx // M]) % 6) * M + idx % M)
        src, dst = np.concatenate(src), np.concatenate(dst)
        x = perron(src, dst, 6 * M, 4000)  # power iteration on A + I
        rho = float((np.bincount(src, weights=x[dst], minlength=6 * M) + x).max() / x.max()) - 1
        rows.append({"bisector_deg": th, "L": L, "rho_upper_float": rho, "dim_upper_float": math.log(rho) / math.log(3)})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L-up", type=int, default=4)
    ap.add_argument("--L-low", type=int, default=6)
    ap.add_argument("--N", type=int, default=48)
    ap.add_argument("--scan", action="store_true")
    args = ap.parse_args()
    if args.scan:
        df = scan()
        df.to_csv(OUT / "e11_orientation_scan.csv", index=False)
        print(df.to_string(index=False))
        return
    rows = [bounds(c, args.L_up, args.L_low, 7, args.N) for c in ("axis", "rot15")]
    df = pd.DataFrame(rows)
    df["closed_walks"] = df["closed_walks"].astype(str)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "e11_cone_spectrum.csv", index=False)
    print(df.to_string(index=False))
    print("ln2/ln3 =", math.log(2) / math.log(3))


if __name__ == "__main__":
    main()
