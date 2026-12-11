"""Independent exact checks for the cone-avoidance and prefactor results."""

import importlib.util
from fractions import Fraction
from math import sqrt
from pathlib import Path

import numpy as np
import pytest

from fractal_dimension import count_triangles, get_sierpinski_triangles
from fractal_dimension.exact import Q3

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"


def _load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cs = _load("cone_spectrum")


def test_level_one_table_independent_exact():
    """Lemma 6.11 from scratch: cones C_j via cross products in Q(sqrt 3)."""
    V1 = cs.koch_vertices(1)
    e0, e3 = (Q3(1), Q3(0)), (Q3(0), Q3(1))
    undominated = set()
    for j in range(12):
        # C_j has edges at 30j and 30j + 90 degrees; rotate C_0 (j even) or C_3 (j odd)
        base = (e0, e3) if j % 2 == 0 else (e3, (Q3(-1), Q3(0)))
        e1, e2 = (cs.rot(e, (j - 3 * (j % 2)) // 2) for e in base)
        for a in range(4):
            tri = cs.word_hull((a,))
            if not any(all(cs.in_closed_cone(cs.sub(z, t), e1, e2) for t in tri) for z in V1):
                undominated.add((j, a + 1))
    assert undominated == {(j, a) for j in (0, 1) for a in (3, 4)} | {
        (j, a) for j in (2, 3) for a in (1, 2)} | {(j, a) for j in (7, 8) for a in (1, 4)}


def test_axis_cone_upper_graph_has_radius_two():
    g = cs.ConeGraphs("axis", 4, 4, 6)
    up = g.graph(4, lambda r, w: not g.dominated(r, w))
    assert cs.cw_upper(*up) <= Fraction(2000001, 1000000)


def test_rotated_cone_upper_bound_and_free_cycle():
    """The 15-degree rotated quadrant: radius bound 1 + plastic number, and the
    periodic point of (2134)^infinity lies in Gamma_4 (a certified free cycle)."""
    g = cs.ConeGraphs("rot15", 4, 4, 6)
    up = g.graph(4, lambda r, w: not g.dominated(r, w))
    rho = cs.cw_upper(*up)
    assert 2 < rho <= Fraction(23248, 10000)
    cyc, r = (1, 0, 2, 3), 4  # letters 2,1,3,4
    for k in range(4):
        assert g.free(r, tuple(cyc[(k + i) % 4] for i in range(4)))
        r = (r - cs.S[cyc[k]]) % 6
    assert r == 4
    # the cycle breaks the base rule (letters 2, 3) and the side rule (1 -> 3)
    assert not all((a in (0, 2) and b in (0, 1)) or (a in (1, 3) and b in (2, 3))
                   for a, b in zip(cyc, cyc[1:] + cyc[:1]))


def test_closed_walk_count_matches_matrix_power():
    src, dst = np.array([0, 0, 1, 1]), np.array([0, 1, 0, 1])  # all ones 2x2
    assert cs.closed_walks(src, dst, 2, 0, 10) == 2 ** 9


@pytest.mark.parametrize("n", [0, 1, 2, 3])
def test_sierpinski_threshold_is_sharp(n):
    """Below the threshold a cell fits inside a hole of S_(n+1); at or above it,
    counts of S_n and S_(n+5) agree on random grids (Theorem 6.4)."""
    q = sqrt(3) / (2 + sqrt(3)) * 2.0 ** (-n - 1)
    tri = {k: get_sierpinski_triangles(k) for k in (n, n + 1, n + 5)}
    eps = 0.98 * q
    h = 2.0 ** -n
    y0 = (eps * sqrt(3) / 2 + sqrt(3) / 4 * h - eps) / 2  # cell inside the first hole
    off = (h / 2 - eps / 2, y0)
    N = [count_triangles(tri[k], eps, offset=off, close_unit=False) for k in (n, n + 1, n + 5)]
    assert N[0] > N[1] >= N[2]
    rng = np.random.default_rng(n)
    eps = 1.02 * q
    for o in rng.random((5, 2)) * eps:
        off = tuple(o)
        assert count_triangles(tri[n], eps, offset=off, close_unit=False) == count_triangles(
            tri[n + 5], eps, offset=off, close_unit=False)


def test_exact_floor_with_sqrt3():
    pc = _load("prefactor_certified")
    for A, B, den in [(1, 1, 3), (-5, 2, 7), (3, -2, 1), (0, -1, 2), (7, 0, 2)]:
        v = (A + B * sqrt(3)) / den
        assert pc.floor3(A, B, den, scale=1) == np.floor(v)
        assert pc.ceil3(A, B, den) >= v * 2 ** pc.P - 1


def test_union_area_exact():
    pc = _load("prefactor_certified")
    assert pc.union_area([(0, 2, 0, 2), (1, 3, 1, 3)]) == 7
    assert pc.union_area([(0, 1, 0, 1), (2, 3, 0, 1), (0, 3, 0, 1)]) == 3


def test_prefactor_is_certified_non_constant():
    """Proposition 8.4 at depth 7: G(-ln 0.09) < G(-ln 0.114) rigorously."""
    pc = _load("prefactor_certified")
    e1, e2 = Fraction(9, 100), Fraction(57, 500)
    b1, b2 = pc.enclose_G_core(7, e1), pc.enclose_G_core(7, e2)
    plo, phi = pc.power_bounds(e1, e2)
    assert phi * b1[1] / b2[0] < 1


def test_rotated_quadrant_exact_dimension():
    """Theorem 6.19: eigenvector for 1 + psi in Q(psi), invariant exact triangles,
    and exact (partly tangent) separations for the dominant component."""
    rq = _load("rotated_quadrant_exact")
    g, adj = rq.upper_graph()
    comps = rq.components(adj)
    assert sorted((len(us), len(inner)) for us, inner in comps) == [(16, 32), (34, 78)]
    us, inner = max(comps, key=lambda c: len(c[0]))
    x, _ = rq.certify_eigenvector(us, inner)
    assert len(x) == 34
    small = min(comps, key=lambda c: len(c[0]))
    assert rq.cw_bound(*small) < Fraction(23, 10)
    Q = rq.certify_triangles(us, adj, rq.propose_triangles(us, adj))
    assert rq.certify_separation(us, Q, g) > 0  # some separations are tangent


def test_quotient_ring_arithmetic():
    rq = _load("rotated_quadrant_exact")
    p = (1, -3, 2, -1)  # 1 + psi
    lam = rq.Alg(p, (0, 1))
    one = rq.Alg(p, (1,))
    assert (lam * lam * lam - rq.Alg(p, (3,)) * lam * lam + rq.Alg(p, (2,)) * lam - one).is_zero()
    psi = lam - one
    assert (psi * psi * psi - psi - one).is_zero()
    q = rq.Alg(p, (2, -1, 3))
    assert (q * q.inverse() - one).is_zero()
    lo, hi = rq.root_interval(p, 2, 3)
    assert hi - lo < Fraction(1, 10**29) and 2.3247179572 < lo < 2.3247179573


def test_krylov_polynomial_and_splitting():
    o = _load("orientation_spectrum")
    rq = _load("rotated_quadrant_exact")
    assert o.krylov_poly([0, 1], [(0, 0), (0, 1), (1, 0)]) == (1, -1, -1)  # golden ratio
    p = (1, -4, 4, 0, -1, 2, -2, 0, 1, -1)  # (x - 1)(x^8 - 3x^7 + x^6 + x^5 + 2x^3 + 1)
    with pytest.raises(ZeroDivisionError) as e:
        rq.Alg(p, (-1, 1)).inverse()  # x - 1 is a zero divisor mod p
    g = o.poly_gcd(p, e.value.args[0].c[::-1])
    assert g == (1, -1) and o.poly_div(p, g) == (1, -3, 1, 1, 0, 2, 0, 0, 1)


def test_orientation_plateau_certificate():
    """Theorem 6.20 on one plateau: every right-angled cone with bisector in [41.4, 42.5]
    degrees has dim A(C) = ln(rho)/ln 3, rho the real root of x^3 - 2x^2 - 1."""
    o = _load("orientation_spectrum")
    res, upper = o.certify(o.slope(41.4 - 45), o.slope(42.5 - 45), 4)
    assert res is not None and res["poly"] == "1 -2 0 -1"
    assert abs(res["rho_lower"] - 2.2055694304) < 1e-9 and upper >= res["rho_lower"]
