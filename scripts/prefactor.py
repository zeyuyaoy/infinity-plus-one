"""Bound the periodic limit G of the grid-averaged Koch count (E7).

Averaging the half-open grid count over all grid offsets gives
Ntilde(eps) = area(K + eps*Q) / eps^2, with Q the unit square. By the identity
in docs/mathematics.md (Proposition 8.1), for eps <= EPS0,

    G(t) = eps^(D-2) * mean_phi [ V_phi(eps) - O_phi(eps) / 3 ],   t = -ln(eps) mod ln 3,

where V_phi is the area of K + eps*R_phi(Q), O_phi is the sum of the
overlaps of the neighbourhoods of adjacent first-level copies, and phi runs
over the square orientations 0, 30 and 60 degrees. The vertices of K_n lie on
K, and K lies in the union of the witness triangles of the K_n segments. The
neighbourhoods of these two sets bracket every area and overlap, which gives
lower and upper bounds for G(t). Areas are computed by shapely in double
precision; rounding is far below the reported band widths.

Run python scripts/prefactor.py to write results/extensions/e7_prefactor.csv,
e7_prefactor_checks.csv (depth-9 and half-period cross-checks at the two
extreme phases) and fig_e7_prefactor.png. Requires shapely (in the dev extras). It runs for
several minutes.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import shapely  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_analysis  # noqa: E402,F401  (shared figure style)

from fractal_dimension import get_koch_vertices  # noqa: E402

D = np.log(4) / np.log(3)
EPS0 = 0.06  # below the germ radius (1/9)/(2*sqrt(2/3)) = 0.068 and the copy gap 0.2887/sqrt(2)
DEPTH = 8
PHASES = 24
ORIENT = np.deg2rad([0.0, 30.0, 60.0])


def _square(eps: float, phi: float) -> np.ndarray:
    c = np.array([[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]]) * eps
    return c @ np.array([[np.cos(phi), np.sin(phi)], [-np.sin(phi), np.cos(phi)]])


def _copy_unions(V: np.ndarray, eps: float, phi: float, outer: bool, parts: int = 4):
    """Neighbourhoods of the first-level copies (parts=4) or halves (parts=2).

    Inner: squares about the vertices of K_n, which lie on K.
    Outer: witness triangles of the K_n segments plus the square; K lies in
    the union of the triangles.
    """
    c = _square(eps, phi)
    q = (len(V) - 1) // parts
    out = []
    for j in range(parts):
        P = V[j * q:(j + 1) * q + 1]
        if outer:
            d = P[1:] - P[:-1]
            apex = (P[1:] + P[:-1]) / 2 + np.stack([-d[:, 1], d[:, 0]], axis=1) * (np.sqrt(3) / 6)
            tri = np.stack([P[:-1], P[1:], apex], axis=1)  # (S,3,2)
            pts = (tri[:, :, None, :] + c[None, None]).reshape(len(tri), 12, 2)
            geoms = shapely.convex_hull(shapely.multipoints(pts))
        else:
            geoms = shapely.polygons(P[:, None, :] + c[None])
        out.append(shapely.union_all(geoms))
    return out


def _areas(V: np.ndarray, eps: float, phi: float, outer: bool):
    """Return (area of the whole neighbourhood, sum of adjacent-copy overlaps)."""
    U = _copy_unions(V, eps, phi, outer)
    total = shapely.union_all(U).area
    overlap = sum(U[j].intersection(U[j + 1]).area for j in range(3))
    return total, overlap


def g_bounds(depth: int = DEPTH, phases: int = PHASES) -> pd.DataFrame:
    V = get_koch_vertices(depth)
    rows = []
    for u in np.arange(phases) / phases:
        eps = EPS0 * 3.0**-u
        lo, hi = [], []
        for phi in ORIENT:
            v_in, o_in = _areas(V, eps, phi, outer=False)
            v_out, o_out = _areas(V, eps, phi, outer=True)
            lo.append(v_in - o_out / 3)
            hi.append(v_out - o_in / 3)
        w = eps ** (D - 2)
        t = (-np.log(eps)) % np.log(3)
        rows.append({"t": t, "epsilon": eps, "G_lower": w * np.mean(lo), "G_upper": w * np.mean(hi)})
        print(f"t={t:.4f} G in [{rows[-1]['G_lower']:.5f}, {rows[-1]['G_upper']:.5f}]", flush=True)
    return pd.DataFrame(rows).sort_values("t").reset_index(drop=True)


def _half_overlap(V: np.ndarray, eps: float, phi: float, outer: bool) -> float:
    """Area where the neighbourhoods of the two halves g1(K), g2(K) overlap."""
    a, b = _copy_unions(V, eps, phi, outer, parts=2)
    return a.intersection(b).area


def checks(phases=(3, 10)) -> pd.DataFrame:
    """Cross-checks at the two extreme phases of e7_prefactor.csv.

    prop81_depth9: the Proposition 8.1 bounds recomputed with K_9.
    prop83_depth8: bounds from the half-period formula of Proposition 8.3,
        G = eps^(D-2) Vbar(eps) - (4/3) e^(D-2) Pbar(e) - (1/3) eps^(D-2) Pbar(eps), e = eps/sqrt(3),
        where Pbar is the mean overlap of the neighbourhoods of the two halves.
    """
    V8, V9 = get_koch_vertices(8), get_koch_vertices(9)
    rows = []
    for k in phases:
        eps = EPS0 * 3.0 ** (-k / PHASES)
        e = eps / np.sqrt(3)
        t = (-np.log(eps)) % np.log(3)
        lo9, hi9, lo3, hi3 = [], [], [], []
        for phi in ORIENT:
            vi, oi = _areas(V9, eps, phi, outer=False)
            vo, oo = _areas(V9, eps, phi, outer=True)
            lo9.append(vi - oo / 3)
            hi9.append(vo - oi / 3)
            vi8 = shapely.union_all(_copy_unions(V8, eps, phi, False)).area
            vo8 = shapely.union_all(_copy_unions(V8, eps, phi, True)).area
            w, we = eps ** (D - 2), e ** (D - 2)
            lo3.append(w * vi8 - 4 / 3 * we * _half_overlap(V8, e, phi, True) - w / 3 * _half_overlap(V8, eps, phi, True))
            hi3.append(w * vo8 - 4 / 3 * we * _half_overlap(V8, e, phi, False) - w / 3 * _half_overlap(V8, eps, phi, False))
        w = eps ** (D - 2)
        rows.append({"t": t, "epsilon": eps,
                     "prop81_depth9_lower": w * np.mean(lo9), "prop81_depth9_upper": w * np.mean(hi9),
                     "prop83_depth8_lower": np.mean(lo3), "prop83_depth8_upper": np.mean(hi3)})
        print(rows[-1], flush=True)
    return pd.DataFrame(rows)


def fig(g: pd.DataFrame, limit_csv: Path, out: Path) -> None:
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4))
    a.fill_between(g.t, g.G_lower, g.G_upper, color="#257de0", alpha=0.5, lw=0, label="certified band")
    a.plot(g.t, (g.G_lower + g.G_upper) / 2, color="#257de0", lw=1)
    a.set_xlabel(r"$t=-\ln\varepsilon\ \mathrm{mod}\ \ln 3$")
    a.set_ylabel(r"$G(t)$")
    a.set_title("Offset-averaged prefactor (Proposition 8.1)")
    a.legend(frameon=False)
    if limit_csv.exists():
        d = pd.read_csv(limit_csv)
        d = d[d.grid == "dyadic"]
        b.plot(d.i, d.log_prefactor, "-o", ms=4, color="#f47230", label=r"anchored grid, limit $K$")
        b.axhspan(np.log(g.G_lower.min()), np.log(g.G_upper.max()), color="#257de0", alpha=0.5, lw=0,
                  label=r"range of $\ln G$")
        b.set_xlabel(r"$i$ in $\varepsilon=2^{-i}$")
        b.set_ylabel(r"$\ln\left(N_\varepsilon\,\varepsilon^{D}\right)$")
        b.set_title("Anchored dyadic grid (certified counts)")
        b.legend(frameon=False)
    fig.suptitle("E7: prefactor of the Koch box count")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path, default=Path("results/extensions"))
    out = ap.parse_args().output
    out.mkdir(parents=True, exist_ok=True)
    g = g_bounds()
    g.to_csv(out / "e7_prefactor.csv", index=False, float_format="%.8g")
    fig(g, out / "e6_koch_limit_counts.csv", out / "fig_e7_prefactor.png")
    checks().to_csv(out / "e7_prefactor_checks.csv", index=False, float_format="%.8g")
    sep = g.G_lower.max() - g.G_upper.min()
    print(f"max lower - min upper = {sep:.5f} ({'G is not constant' if sep > 0 else 'inconclusive'})")


if __name__ == "__main__":
    main()
