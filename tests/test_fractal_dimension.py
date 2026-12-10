"""Test box-counting conventions, geometric invariants and regression identities."""

import math

import numpy as np
import pytest

from fractal_dimension import (
    FractalExperiment,
    box_count,
    count_segments,
    count_triangles,
    fit_scaling_relationship,
    get_koch_vertices,
    get_sierpinski_triangles,
    local_slopes,
)
from fractal_dimension.fractals import (
    DEFAULT_SPECS,
    sample_koch_with_epsilon,
    sample_sierpinski_with_epsilon,
)

DYADIC = [2.0 ** -i for i in range(1, 9)]


def _area(t):
    (ax, ay), (bx, by), (cx, cy) = t
    return abs((bx - ax) * (cy - ay) - (cx - ax) * (by - ay)) / 2


@pytest.mark.parametrize("n", range(0, 6))
def test_koch_segment_count_and_length(n):
    v = get_koch_vertices(n)
    seg = np.linalg.norm(np.diff(v, axis=0), axis=1)
    assert len(seg) == 4 ** n
    assert np.allclose(seg, 3.0 ** -n)
    assert math.isclose(seg.sum(), (4 / 3) ** n)
    assert np.allclose(v[0], [0, 0]) and np.allclose(v[-1], [1, 0])
    assert v[:, 1].min() >= -1e-12
    if n > 0:
        assert math.isclose(v[:, 1].max(), math.sqrt(3) / 6)


@pytest.mark.parametrize("n", range(0, 6))
def test_sierpinski_count_and_area(n):
    tris = get_sierpinski_triangles(n)
    assert len(tris) == 3 ** n
    assert math.isclose(sum(_area(t) for t in tris), (3 / 4) ** n * math.sqrt(3) / 4)


def test_similarity_dimensions():
    koch, sier = DEFAULT_SPECS
    assert math.isclose(koch.theoretical_dimension, math.log(4) / math.log(3))
    assert math.isclose(sier.theoretical_dimension, math.log(3) / math.log(2))


@pytest.mark.parametrize("eps", DYADIC)
def test_unit_segment_and_unit_square(eps):
    assert count_segments(np.array([[0, 0], [1, 0.0]]), eps) == round(1 / eps)
    square = [np.array([[0, 0], [1, 0], [0, 1.0]]), np.array([[1, 0], [1, 1], [0, 1.0]])]
    assert count_triangles(square, eps) == round(1 / eps) ** 2


def test_hand_computed_prefractal_counts():
    k1, s1 = get_koch_vertices(1), get_sierpinski_triangles(1)
    assert [count_segments(k1, e) for e in (0.5, 0.25)] == [2, 6]
    assert [count_triangles(s1, e) for e in (0.5, 0.25)] == [4, 12]


def test_endpoint_does_not_add_a_column():
    # (1, 0) lies in the last column of the tiling of [0,1]^2, not in a column 1/eps
    pts = np.array([[0.0, 0.0], [1.0, 0.0]])
    assert box_count(pts, [0.5])["counts"].iloc[0] == 2


@pytest.mark.parametrize("n", [1, 2, 3])
def test_sampled_counts_are_lower_bounds(n):
    kv, st = get_koch_vertices(n), get_sierpinski_triangles(n)
    for eps in DYADIC[:6]:
        assert box_count(sample_koch_with_epsilon(kv, eps), [eps])["counts"].iloc[0] <= count_segments(kv, eps)
        assert box_count(sample_sierpinski_with_epsilon(st, eps), [eps])["counts"].iloc[0] <= count_triangles(st, eps)


@pytest.mark.parametrize("n", [2, 3, 4])
def test_dyadic_nesting_bounds(n):
    """The grids are nested: N(eps) <= N(eps/2) <= 4 N(eps), and N(eps) <= eps^-2."""
    for count, geom in ((count_segments, get_koch_vertices(n)), (count_triangles, get_sierpinski_triangles(n))):
        N = [count(geom, e) for e in DYADIC]
        for e, a, b in zip(DYADIC, N[:-1], N[1:]):
            assert a <= b <= 4 * a
            assert a <= round(1 / e) ** 2


@pytest.mark.parametrize("offset", [(0.1, 0.0), (0.013, 0.37), (0.5, 0.5)])
def test_offset_counts_within_factor_four(offset):
    """Each box of one grid meets at most 4 boxes of a translated grid of equal size."""
    kv = get_koch_vertices(3)
    for eps in DYADIC[:6]:
        n0 = count_segments(kv, eps, offset=(0.0, 0.0), close_unit=False)
        n1 = count_segments(kv, eps, offset=(offset[0] * eps, offset[1] * eps))
        assert n0 / 4 <= n1 <= 4 * n0


def test_ols_recovers_exact_power_law():
    eps = np.array(DYADIC)
    res = fit_scaling_relationship(np.log(eps), np.log(7.0 * eps ** -1.5), 1.5)
    assert math.isclose(res.d_est, 1.5) and math.isclose(res.r2, 1.0)
    assert res.rmse < 1e-12 and res.abs_error < 1e-12


@pytest.mark.parametrize("m", [5, 10])
def test_ols_slope_is_weighted_mean_of_local_slopes(m):
    rng = np.random.default_rng(0)
    x = -np.log(2) * np.arange(1, m + 1)
    y = rng.normal(size=m).cumsum()
    s = np.diff(y) / np.diff(x)
    k = np.arange(1, m)
    w = 6 * k * (m - k) / (m * (m * m - 1))
    assert math.isclose(w.sum(), 1.0)
    assert math.isclose(fit_scaling_relationship(x, y).slope, (w * s).sum())


def test_local_slopes_order_independent():
    x, y = np.log(np.array(DYADIC)), np.arange(len(DYADIC), dtype=float) ** 1.3
    a, b = local_slopes(x, y), local_slopes(x[::-1], y[::-1])
    assert np.allclose(a.to_numpy(), b.to_numpy())


def test_pipeline_scale_order_and_determinism():
    exp = FractalExperiment(eps_powers=range(1, 7))
    r1, r2 = exp.run("koch", 2), exp.run("koch", 2)
    assert r1.counts["epsilon"].is_monotonic_decreasing
    assert r1.counts.equals(r2.counts) and r1.regressions.equals(r2.regressions)
    assert (r1.counts["log_epsilon"] < 0).all()


GOLDEN = {
    ("koch", 1): [2, 6, 12, 24, 50, 100, 200, 402, 806, 1614],
    ("koch", 3): [2, 6, 14, 32, 88, 174, 360, 738, 1494, 2992],
    ("koch", 6): [2, 6, 14, 32, 90, 200, 536, 1238, 3092, 6590],
    ("sierpinski", 1): [4, 12, 36, 120, 408, 1480, 5606, 21912, 86358, 342836],
    ("sierpinski", 3): [4, 12, 36, 114, 354, 1128, 3726, 13468, 50910, 197598],
    ("sierpinski", 6): [4, 12, 36, 114, 354, 1076, 3228, 9780, 30510, 101816],
}


@pytest.mark.parametrize("key", list(GOLDEN))
def test_golden_exact_counts(key):
    name, n = key
    exp = FractalExperiment()
    assert exp.counts_table(name, n)["counts"].tolist() == GOLDEN[key]


@pytest.mark.parametrize("name", ["koch", "sierpinski"])
def test_unit_closure_removes_exactly_one_column(name):
    """Without the closure, the single point (1, 0) occupies one extra box."""
    exp = FractalExperiment()
    geom = exp.geometry(name, 3)
    fn = count_segments if name == "koch" else count_triangles
    for eps in DYADIC:
        assert fn(geom, eps, close_unit=False) == fn(geom, eps) + 1


@pytest.mark.parametrize("name", ["koch", "sierpinski"])
def test_translation_by_whole_boxes_is_invisible(name):
    exp = FractalExperiment()
    geom = exp.geometry(name, 3)
    fn = count_segments if name == "koch" else count_triangles
    for eps in DYADIC[:6]:
        assert fn(geom, eps, offset=(eps, -2 * eps)) == fn(geom, eps, close_unit=False)


@pytest.mark.parametrize("offset", [(0.0, 0.0), (0.37, 0.11)])
def test_sierpinski_nesting_and_stabilisation(offset):
    """Check nesting and count stabilisation from depth k - 2 at dyadic scale 2**(-k)."""
    tri = {n: get_sierpinski_triangles(n) for n in range(1, 8)}
    for k in range(1, 9):
        eps = 2.0 ** -k
        off = (offset[0] * eps, offset[1] * eps)
        N = [count_triangles(tri[n], eps, offset=off) for n in range(1, 8)]
        assert all(a >= b for a, b in zip(N, N[1:]))
        assert len({N[n - 1] for n in range(1, 8) if n >= k - 2}) <= 1


def test_vertices_are_on_or_well_away_from_grid_lines():
    """Check that vertices avoid the tolerance gap around grid lines."""
    for k in range(1, 11):
        for pts in (get_koch_vertices(6), np.vstack(get_sierpinski_triangles(6))):
            g = pts * 2.0 ** k
            d = np.abs(g - np.round(g))
            assert not np.any((d > 1e-10) & (d < 1e-6))


def test_boundary_conventions():
    eps = 0.25
    assert count_segments(np.array([[0.1, eps], [0.9, eps]]), eps, return_boxes=True)[:, 1].tolist() == [1] * 4
    # A triangle touching box (1, 1) only at its bottom-left corner (eps, eps) counts it ...
    t_bl = [np.array([[eps, eps], [0.0, eps], [eps, 0.0]])]
    assert [1, 1] in count_triangles(t_bl, eps, return_boxes=True).tolist()
    # ... while touching box (0, 0) only at its top-right corner does not
    t_tr = [np.array([[eps, eps], [2 * eps, eps], [eps, 2 * eps]])]
    assert [0, 0] not in count_triangles(t_tr, eps, return_boxes=True).tolist()


@pytest.mark.parametrize("i", range(1, 9))
def test_koch_certificate_matches_independent_counter(i):
    # The certificate (exact lattice arithmetic) and the segment counter are independent methods.
    from fractal_dimension.stabilisation import certify_koch

    cert = certify_koch(i)
    eps = 2.0**-i
    for n in (cert["certified_n"], cert["certified_n"] + 1):
        assert count_segments(get_koch_vertices(n), eps) == cert["N_limit"]


def test_koch_certificate_on_shifted_grid():
    from fractions import Fraction

    from fractal_dimension.stabilisation import certify_koch

    eps = 2.0**-6
    fx, fy = Fraction(7, 8), Fraction(3, 8)
    cert = certify_koch(6, (fx, fy))
    v = get_koch_vertices(cert["certified_n"])
    assert count_segments(v, eps, offset=(float(fx) * eps, float(fy) * eps)) == cert["N_limit"]


@pytest.mark.parametrize("kind,i", [("triadic", 3), ("triadic", 4), ("qoct", 13), ("qoct", 22), ("qoct", 30)])
def test_koch_certificate_on_triadic_and_quarter_octave_grids(kind, i):
    from fractal_dimension.stabilisation import certify_koch

    cert = certify_koch(i, kind=kind)
    eps = 3.0**-i if kind == "triadic" else 2.0 ** (-i / 4)
    assert count_segments(get_koch_vertices(cert["certified_n"]), eps) == cert["N_limit"]


@pytest.mark.parametrize("n", range(1, 7))
def test_exact_sierpinski_counter_matches_triangle_counter(n):
    # Independent exact arithmetic in Q(sqrt 3); the full 60-case comparison to i=10 is in docs/methodology.md
    from fractions import Fraction

    from fractal_dimension.exact import count_sierpinski_exact

    tris = get_sierpinski_triangles(n)
    for i in range(1, 6):
        assert count_sierpinski_exact(n, i) == count_triangles(tris, 2.0**-i)
    eps = 2.0**-5
    fx, fy = Fraction(3, 8), Fraction(5, 8)
    assert count_sierpinski_exact(n, 5, (fx, fy)) == count_triangles(tris, eps, offset=(float(fx) * eps, float(fy) * eps))


def test_quadrant_avoidance_bound_contains_base_cantor_set():
    """The base Cantor set avoids lower quadrants, so its paths are never pruned
    and the spectral-radius bound cannot drop below 2 (Proposition 6.14)."""
    import importlib.util
    from pathlib import Path

    spec = importlib.util.spec_from_file_location(
        "quadrant_avoidance", Path(__file__).resolve().parent.parent / "scripts" / "quadrant_avoidance.py")
    qa = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(qa)
    V = np.array([0, 1], complex)
    for _ in range(6):
        V = np.concatenate([qa.W ** qa.S[i] * V / 3 + qa.T[i] for i in range(4)])
    ok = qa.unpruned(4, V)
    words = [int("".join(map(str, w)), 4) for w in np.ndindex(*(4,) * 4) if set(w) <= {0, 3}]
    assert ok[7, words].all()  # cone with bisector 255 degrees, pointing down
    lam, upper = qa.spectral_radius(ok, 4)
    assert 2 <= lam <= upper


def _load_script(name):
    import importlib.util
    from pathlib import Path

    spec = importlib.util.spec_from_file_location(
        name, Path(__file__).resolve().parent.parent / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_mixed_cycle_is_a_closed_unpruned_path():
    qa = _load_script("quadrant_avoidance")
    V = np.array([0, 1], complex)
    for _ in range(6):
        V = np.concatenate([qa.W ** qa.S[i] * V / 3 + qa.T[i] for i in range(4)])
    L = 3
    ok = qa.unpruned(L, V)
    n, letters, j0 = qa.mixed_cycle(ok, L)
    w = [int(c) - 1 for c in letters]
    assert len(w) == n and w[0] in (1, 2)  # first edge breaks the base rule
    assert not ((w[0] in (0, 2) and w[1] in (0, 1)) or (w[0] in (1, 3) and w[1] in (2, 3)))
    j = j0
    for k in range(n):
        assert ok[j, sum(w[(k + i) % n] * 4 ** (L - 1 - i) for i in range(L))]
        j = (j - 2 * qa.S[w[k]]) % 12
    assert j == j0


def test_cantor_cells_matches_endpoint_count():
    """Every cell meeting C contains an endpoint of a level-14 Cantor interval."""
    from fractions import Fraction

    ap = _load_script("anchored_prefactor")
    level = [Fraction(0)]
    for _ in range(14):
        level = [x / 3 for x in level] + [Fraction(2, 3) + x / 3 for x in level]
    pts = level + [x + Fraction(1, 3 ** 14) for x in level]
    for i in range(1, 9):
        n = 2 ** i
        assert ap.cantor_cells(i) == len({min(int(p * n), n - 1) for p in pts})


def test_level_one_table_undominated_pairs_and_float_check():
    """Lemma 6.11: the exact table, and each listed vertex rechecked in floats."""
    qa = _load_script("quadrant_avoidance")
    t = qa.level_one_table()
    free = {(r.cone, r.letter) for r in t.itertuples() if r.dominating_vertex == "none"}
    assert free == {(j, a) for j in (0, 1) for a in (3, 4)} | {(j, a) for j in (2, 3) for a in (1, 2)} \
        | {(j, a) for j in (7, 8) for a in (1, 4)}
    pts = {"0": 0, "1/3": 1 / 3, "J": 0.5 + 1j * np.sqrt(3) / 6, "2/3": 2 / 3, "1": 1}
    for r in t.itertuples():
        if r.dominating_vertex == "none":
            continue
        a = r.letter - 1
        tri = [qa.W ** qa.S[a] * z / 3 + qa.T[a] for z in (0, 1, pts["J"])]
        z = pts[r.dominating_vertex]
        for k in (r.cone, r.cone + 3):
            e = np.exp(1j * np.pi * k / 6)
            assert min(((z - t_) * np.conj(e)).real for t_ in tri) > -1e-12
