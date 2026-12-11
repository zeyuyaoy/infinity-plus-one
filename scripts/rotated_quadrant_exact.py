"""Exact dimension of the rotated-quadrant avoidance set (E13).

Supporting computation for Theorem 6.19 in docs/mathematics.md:
dim_H A(C^15) = ln(1 + psi) / ln 3, where psi^3 = psi + 1.

Steps, each checked in exact arithmetic:

1. The upper graph of cone_spectrum.py (L = 4) is built with exactly
   verified dominations. Its strongly connected components are computed;
   one component D has a positive eigenvector for 1 + psi, verified in the
   field Q(psi), and every other component has a rational Collatz-Wielandt
   bound below 1 + psi. So the spectral radius of the upper graph is 1 + psi.

2. For a node v of D let X_v be the set of points whose address is an
   infinite path in D from v. A floating-point iteration proposes a triangle
   Q_v for each node, with corners f_u(0) or f_u(1) (vertices of K). The
   script checks exactly that f_a(Q_u) lies in Q_v for every edge v -> u of
   D with first letter a, so X_v lies in Q_v.

3. For every node v with first letter a and every b != a it finds a normal n
   in the polar cone of C_r with max <., n> over Q_v at most min <., n> over
   the witness triangle f_b(H). Then x + C_r misses f_b(K) for all x in X_v,
   so every path in D defines a point of Gamma_r.

The configuration is tangent (step 3 holds with equality for some pairs), so
no finite subdivision of triangles could certify it; exact hulls can.
"""

from __future__ import annotations

import collections
import itertools
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cone_spectrum as cs  # noqa: E402

Q3 = cs.Q3


# ---- upper graph and components -------------------------------------------------
def upper_graph(L=4, vertex_level=7, cone="rot15"):
    g = cs.ConeGraphs(cone, L, L, vertex_level)
    adj = collections.defaultdict(list)  # node -> [(target, first letter)]
    for r in range(6):
        for w in itertools.product(range(4), repeat=L):
            if not g.dominated(r, w):
                adj[(r, w[:-1])].append((((r - cs.S[w[0]]) % 6, w[1:]), w[0]))
    return g, adj


def components(adj):
    nodes = sorted(set(adj) | {v for vs in adj.values() for v, _ in vs})
    index, low, comp, stack, on = {}, {}, {}, [], set()
    counter = itertools.count()

    def visit(u):  # recursion depth is at most the node count (6 * 64)
        index[u] = low[u] = next(counter)
        stack.append(u)
        on.add(u)
        for v, _ in adj.get(u, []):
            if v not in index:
                visit(v)
                low[u] = min(low[u], low[v])
            elif v in on:
                low[u] = min(low[u], index[v])
        if low[u] == index[u]:
            while True:
                x = stack.pop()
                on.discard(x)
                comp[x] = u
                if x == u:
                    break

    sys.setrecursionlimit(10000)
    for u in nodes:
        if u not in index:
            visit(u)
    groups = collections.defaultdict(list)
    for u, c in comp.items():
        groups[c].append(u)
    out = []
    for us in groups.values():
        s = set(us)
        inner = [(u, v) for u in us for v, _ in adj.get(u, []) if v in s]
        if inner:
            out.append((sorted(us), inner))
    return out


# ---- exact arithmetic in Q[x]/(p) ------------------------------------------------------
LAMBDA_PSI = (1, -3, 2, -1)  # 1 + psi is the real root of x^3 - 3x^2 + 2x - 1


class Alg:
    """Element of Q[x]/(p) for a monic integer polynomial p (coefficients highest first).

    Evaluation x -> lambda is a ring map for every root lambda of p, so an identity
    proved here holds at the root isolated by `root_interval`, whether or not p is
    irreducible.
    """

    __slots__ = ("c", "p")

    def __init__(self, p, coeffs=()):
        self.p = p
        d = len(p) - 1
        c = [Fraction(v) for v in coeffs] + [Fraction(0)] * (d - len(coeffs))
        self.c = tuple(c[:d])  # lowest degree first

    def _new(self, c):
        return Alg(self.p, c)

    def __add__(self, o):
        return self._new([x + y for x, y in zip(self.c, o.c)])

    def __sub__(self, o):
        return self._new([x - y for x, y in zip(self.c, o.c)])

    def __mul__(self, o):
        d = len(self.c)
        prod = [Fraction(0)] * (2 * d - 1)
        for i, x in enumerate(self.c):
            if x:
                for j, y in enumerate(o.c):
                    if y:
                        prod[i + j] += x * y
        low = [Fraction(-v) for v in reversed(self.p[1:])]  # x^d = sum low[k] x^k
        for k in range(2 * d - 2, d - 1, -1):
            t = prod[k]
            if t:
                prod[k] = Fraction(0)
                for j in range(d):
                    prod[k - d + j] += t * low[j]
        return self._new(prod[:d])

    def is_zero(self):
        return not any(self.c)

    def inverse(self):
        d = len(self.c)
        basis = [self._new([int(i == j) for j in range(d)]) for i in range(d)]
        cols = [(self * e).c for e in basis]
        M = [[cols[j][i] for j in range(d)] + [Fraction(int(i == 0))] for i in range(d)]
        for k in range(d):
            piv = next((i for i in range(k, d) if M[i][k] != 0), None)
            if piv is None:
                raise ZeroDivisionError(self)  # a zero divisor: p is reducible
            M[k], M[piv] = M[piv], M[k]
            M[k] = [x / M[k][k] for x in M[k]]
            for i in range(d):
                if i != k and M[i][k] != 0:
                    M[i] = [x - M[i][k] * y for x, y in zip(M[i], M[k])]
        return self._new([M[i][d] for i in range(d)])

    def bounds(self, lo, hi):
        """Rational interval for the value at any lambda in [lo, hi], 0 < lo."""
        vlo = vhi = Fraction(0)
        for k, coef in enumerate(self.c):
            a, b = coef * lo ** k, coef * hi ** k
            vlo += min(a, b)
            vhi += max(a, b)
        return vlo, vhi


def poly_value(p, t):
    v = Fraction(0)
    for c in p:
        v = v * t + c
    return v


def root_interval(p, lo, hi, width=Fraction(1, 10**30)):
    """Shrink [lo, hi], on which p changes sign, to a rational interval of given width."""
    lo, hi = Fraction(lo), Fraction(hi)
    slo = poly_value(p, lo)
    assert slo * poly_value(p, hi) < 0
    while hi - lo > width:
        mid = (lo + hi) / 2
        if poly_value(p, mid) * slo > 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def certify_eigenvector(us, inner, p=LAMBDA_PSI, bracket=None):
    """Positive x over Q[x]/(p) with A x = x * x on the component, at the root of p in bracket.

    Then that root is the Perron root of the component. Returns (x, root interval).
    """
    if bracket is None:
        bracket = (Fraction(2), Fraction(3))
    lo, hi = root_interval(p, *bracket)
    n = len(us)
    ix = {u: k for k, u in enumerate(us)}
    zero, one = Alg(p), Alg(p, (1,))
    lam = Alg(p, (0, 1))
    M = [[zero] * n for _ in range(n)]
    for u, v in inner:
        M[ix[u]][ix[v]] = M[ix[u]][ix[v]] + one
    for k in range(n):
        M[k][k] = M[k][k] - lam
    piv_cols, R = [], [row[:] for row in M]
    row = 0
    for col in range(n):
        q = next((i for i in range(row, n) if not R[i][col].is_zero()), None)
        if q is None:
            continue
        R[row], R[q] = R[q], R[row]
        inv = R[row][col].inverse()
        R[row] = [x * inv for x in R[row]]
        for i in range(n):
            if i != row and not R[i][col].is_zero():
                f = R[i][col]
                R[i] = [x - f * y for x, y in zip(R[i], R[row])]
        piv_cols.append(col)
        row += 1
    free = [c for c in range(n) if c not in piv_cols]
    assert len(free) == 1, "eigenspace is not one-dimensional"
    x = [zero] * n
    x[free[0]] = one
    for r_, c in enumerate(piv_cols):
        x[c] = zero - R[r_][free[0]]
    for k in range(n):
        acc = zero
        for j in range(n):
            if not M[k][j].is_zero():
                acc = acc + M[k][j] * x[j]
        assert acc.is_zero()
    assert all(v.bounds(lo, hi)[0] > 0 for v in x)
    return x, (lo, hi)


def cw_bound(us, inner):
    n = len(us)
    ix = {u: k for k, u in enumerate(us)}
    src = np.array([ix[u] for u, _ in inner])
    dst = np.array([ix[v] for _, v in inner])
    return cs.cw_upper(src, dst, n)


# ---- hulls and separation ------------------------------------------------------------
def _f(a, z):
    W = np.exp(1j * np.pi / 3)
    T = [0, 1 / 3, (1 + W) / 3, 2 / 3]
    return W ** cs.S[a] * z / 3 + T[a]


def propose_triangles(us, adj, iters=120):
    """Float hull iteration with provenance; returns corner words per node."""
    D = set(us)
    H = [0j, 1 + 0j, 0.5 + 1j * math.sqrt(3) / 6]
    P = {u: [(z, ()) for z in H] for u in us}  # (point, word in reverse)

    def hull(items):
        items = sorted(items, key=lambda t: (round(t[0].real, 12), round(t[0].imag, 12)))

        def cr(o, a, b):
            return ((a - o).conjugate() * (b - o)).imag

        lo, up = [], []
        for t in items:
            while len(lo) >= 2 and cr(lo[-2][0], lo[-1][0], t[0]) <= 1e-13:
                lo.pop()
            lo.append(t)
        for t in reversed(items):
            while len(up) >= 2 and cr(up[-2][0], up[-1][0], t[0]) <= 1e-13:
                up.pop()
            up.append(t)
        return lo[:-1] + up[:-1]

    for _ in range(iters):
        P = {
            u: hull([(_f(a, z), (a,) + wd) for v, a in adj[u] if v in D for z, wd in P[v]])
            for u in us
        }
    out = {}
    for u in us:
        corners = []
        for z, wd in P[u]:
            # wd = prefix + loop^j + a transient left by the starting triangle H; the limit
            # corner is f_prefix(fixed point of f_loop). Drop the transient (last 30 letters).
            wd = wd[:-30]
            per = next(p for p in range(1, 13) if all(wd[i] == wd[i - p] for i in range(len(wd) - 48, len(wd))))
            k = len(wd) - 48
            while k > per - 1 and wd[k - 1] == wd[k - 1 + per]:
                k -= 1
            corners.append((wd[:k], wd[k:k + per]))  # prefix, loop
        out[u] = corners
    return out


def fixed_point(loop):
    """Exact fixed point of f_loop[0] o ... o f_loop[-1]."""
    if isinstance(loop, int):
        loop = (loop,)
    M = [[Q3(1), Q3(0)], [Q3(0), Q3(1)]]
    t = (Q3(0), Q3(0))
    for a in loop:  # F <- F o f_a
        c0, c1 = cs.rot((Q3(1), Q3(0)), cs.S[a]), cs.rot((Q3(0), Q3(1)), cs.S[a])
        Ma = [[c0[0] * cs.THIRD, c1[0] * cs.THIRD], [c0[1] * cs.THIRD, c1[1] * cs.THIRD]]
        ta = cs.TRANS[a]
        t = (M[0][0] * ta[0] + M[0][1] * ta[1] + t[0], M[1][0] * ta[0] + M[1][1] * ta[1] + t[1])
        M = [[sum((M[i][k] * Ma[k][j] for k in range(2)), Q3(0)) for j in range(2)] for i in range(2)]
    a, b = Q3(1) - M[0][0], Q3(0) - M[0][1]
    c, d = Q3(0) - M[1][0], Q3(1) - M[1][1]
    det = a * d - b * c
    return ((d * t[0] - b * t[1]) / det, (a * t[1] - c * t[0]) / det)


def exact_point(prefix, loop):
    p = fixed_point(loop)
    for a in reversed(prefix):
        p = cs.fmap(a, p)
    return p


def in_triangle(p, tri):
    """p in the closed convex polygon tri (any number of vertices, either orientation)."""
    n = len(tri)
    s = [cs.cross(cs.sub(tri[(i + 1) % n], tri[i]), cs.sub(p, tri[i])).sign() for i in range(n)]
    return all(x >= 0 for x in s) or all(x <= 0 for x in s)


def certify_triangles(us, adj, corners):
    D = set(us)
    Q = {u: [exact_point(*c) for c in corners[u]] for u in us}
    for u in us:
        for v, a in adj[u]:
            if v in D:
                for p in Q[v]:
                    assert in_triangle(cs.fmap(a, p), Q[u]), (u, v)
    return Q


def _separate(P, T, e1, e2):
    """0 if a normal in the polar cone weakly separates P + C from T, 1 if only with
    equality (tangent), None if no candidate normal works."""
    cands = cs.normals(e1, e2)
    for poly in (P, T):
        for i in range(len(poly)):
            d = cs.sub(poly[(i + 1) % len(poly)], poly[i])
            cands += [(d[1], Q3(0) - d[0]), (Q3(0) - d[1], d[0])]
    best = None
    for n in cands:
        if cs.dot(e1, n).sign() > 0 or cs.dot(e2, n).sign() > 0:
            continue
        gaps = [(cs.dot(y, n) - cs.dot(t, n)).sign() for t in P for y in T]
        if all(x >= 0 for x in gaps):
            if all(x > 0 for x in gaps):
                return 0
            best = 1
    return best


def _map_word(word, pts):
    for a in reversed(word):
        pts = [cs.fmap(a, p) for p in pts]
    return pts


def certify_separation(us, Q, g, adj=None, depth=0):
    """For each node v and sibling b != a_v, show x + C_r misses f_b(K) for x in X_v.

    A single normal is tried first; failing that, both sides are split (X side into
    f_a(X_w) along the graph, sibling side into f_bc(H)) up to `depth` times.
    Returns the number of (v, b) pairs that needed a tangent separation.
    """
    D = set(us)

    def rec(xw, node, sw, d, e1, e2):
        st = _separate(_map_word(xw, Q[node]), cs.word_hull(sw), e1, e2)
        if st is not None:
            return st
        assert d > 0 and adj is not None
        tight = 0
        for w, a in adj[node]:
            if w in D:
                for c in range(4):
                    tight |= rec(xw + (a,), w, sw + (c,), d - 1, e1, e2)
        return tight

    tight = 0
    for u in us:
        e1, e2 = g.edges[u[0]]
        for b in range(4):
            if b != u[1][0]:
                try:
                    tight += rec((), u, (b,), depth, e1, e2)
                except AssertionError:
                    raise AssertionError((u, b)) from None
    return tight


def main():
    g, adj = upper_graph()
    comps = components(adj)
    psi = 1.324717957244746
    report = []
    dominant = None
    for us, inner in comps:
        rho = cw_bound(us, inner)
        report.append((len(us), len(inner), float(rho)))
        if rho > 2.3:
            dominant = (us, inner)
        else:
            assert rho < Fraction(23, 10)  # below 1 + psi > 2.32
    us, inner = dominant
    x, _ = certify_eigenvector(us, inner)
    corners = propose_triangles(us, adj)
    Q = certify_triangles(us, adj, corners)
    tight = certify_separation(us, Q, g)
    print("components (nodes, edges, CW bound):", report)
    print("dominant component: positive eigenvector for 1 + psi verified in Q(psi)")
    print("invariant triangles verified for", len(us), "nodes;", tight, "separations are tangent")
    print("dim = ln(1+psi)/ln 3 =", math.log(1 + psi) / math.log(3))


if __name__ == "__main__":
    main()
