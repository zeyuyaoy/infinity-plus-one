"""Analyse crossover scaling, count stabilisation, grid placement and window selection.

Run python scripts/extensions.py to write tables and figures to
results/extensions/. Use --output to choose another directory.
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

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from run_analysis import LABEL, iteration_colors  # noqa: E402  (shared style)

from fractal_dimension import DEFAULT_SPECS, FractalExperiment, fit_scaling_relationship  # noqa: E402

SPEC = {s.name: s for s in DEFAULT_SPECS}

# Deepest approximant used as a proxy for the limit set on the scales studied (eps >= 2^-12)
PROXY_N = {"koch": 9, "sierpinski": 10}  # It is only a proxy: E2 reports where it is provably or observably exact

DENSE_K = np.arange(4, 49)  # eps = 2^(-k/4): from 1/2 down to 2^-12
STEP = 4  # octave secants on the quarter-octave grid
DYADIC = 2.0 ** -np.arange(1, 11)
OFFSETS = [((a + 0.5) / 4, (b + 0.5) / 4) for a in range(4) for b in range(4)]

exp = FractalExperiment()


def _count(name, n, eps, offset=(0.0, 0.0)):
    return exp.count(name, n, eps, offset=offset)


def e1_dense_counts(max_n: int = 8) -> pd.DataFrame:
    rows = []
    for name in SPEC:
        for n in list(range(1, max_n + 1)) + [PROXY_N[name]]:
            print(f"E1 {name} n={n}", flush=True)
            for k in DENSE_K:
                eps = 2.0 ** (-k / 4)
                rows.append({"fractal": name, "iteration": n, "k": k, "epsilon": eps, "N": _count(name, n, eps)})
    d = pd.DataFrame(rows).drop_duplicates(["fractal", "iteration", "k"])
    d["log_epsilon"] = np.log(d.epsilon)
    d["log_N"] = np.log(d.N)
    return d


def e1_local_slopes(dense: pd.DataFrame) -> pd.DataFrame:
    out = []
    for (name, n), g in dense.groupby(["fractal", "iteration"]):
        g = g.sort_values("k")
        x, y = g.log_epsilon.to_numpy(), g.log_N.to_numpy()
        # Octave secants: compare eps with 2 eps (4 quarter-octave steps apart)
        # Quarter-octave secants are dominated by integer jumps of small counts
        x0, x1, y0, y1 = x[:-STEP], x[STEP:], y[:-STEP], y[STEP:]
        mid = (x0 + x1) / 2
        b = SPEC[name].scale_base
        out.append(
            pd.DataFrame(
                {
                    "fractal": name,
                    "iteration": n,
                    "log_epsilon_mid": mid,
                    "log_xi_mid": mid + n * np.log(b),
                    "local_dimension": -(y1 - y0) / (x1 - x0),
                }
            )
        )
    return pd.concat(out, ignore_index=True)


def sierpinski_area_perimeter_model(log_xi: np.ndarray) -> np.ndarray:
    """Return the negative log derivative of the area and projected-width count model."""
    beta = (4 / np.sqrt(3) + 2) * np.exp(log_xi)
    return (2 + beta) / (1 + beta)


def e1_collapse_spread(slopes: pd.DataFrame, min_n: int = 3) -> pd.DataFrame:
    """Measure the range of local slopes across depths in each log(xi) bin.

    Round log(xi) to the nearest 0.1 for both geometries. Exclude the deepest
    proxy and depths below min_n. Keep bins with at least three depths.
    """
    rows = []
    for name, g in slopes.groupby("fractal"):
        g = g[(g.iteration >= min_n) & (g.iteration != PROXY_N[name])].copy()
        g["bin"] = np.round(g.log_xi_mid, 1)
        for b, h in g.groupby("bin"):
            if h.iteration.nunique() >= 3:
                rows.append(
                    {
                        "fractal": name,
                        "log_xi": b,
                        "n_curves": h.iteration.nunique(),
                        "D_loc_min": h.local_dimension.min(),
                        "D_loc_max": h.local_dimension.max(),
                        "spread": h.local_dimension.max() - h.local_dimension.min(),
                    }
                )
    return pd.DataFrame(rows)


def fig_collapse(slopes: pd.DataFrame, out: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.5))
    for col, name in enumerate(SPEC):
        d = slopes[slopes.fractal == name]
        ns = sorted(n for n in d.iteration.unique() if n != PROXY_N[name])
        cols = iteration_colors(len(ns))
        for row, xcol in enumerate(("log_epsilon_mid", "log_xi_mid")):
            ax = axes[row, col]
            for c, n in zip(cols, ns):
                g = d[d.iteration == n]
                ax.plot(g[xcol], g.local_dimension, "-", lw=1.4, color=c, label=f"$n={n}$")
            ax.axhline(SPEC[name].theoretical_dimension, color="#191919", ls="--", lw=1, label="$D$")
            if row == 1:
                ax.axvline(0, color="#666666", ls=":", lw=1)
                if name == "sierpinski":
                    # Heuristic 7.2 only claims validity for xi << 1: solid there, dashed beyond.
                    xs = np.linspace(d.log_xi_mid.min(), -1.0, 200)
                    ax.plot(xs, sierpinski_area_perimeter_model(xs), color="#f47230", lw=2,
                            label=r"area + perimeter model ($\xi\ll1$)")
                    xs = np.linspace(-1.0, 0.0, 50)
                    ax.plot(xs, sierpinski_area_perimeter_model(xs), color="#f47230", lw=1.2, ls="--",
                            label="model outside its range")
                ax.set_xlabel(r"$\ln\xi = \ln\varepsilon + n\ln b$")
            else:
                ax.set_xlabel(r"$\ln\varepsilon$")
            ax.set_title(LABEL[name])
            ax.set_ylabel(r"$D_{\mathrm{loc}}$ (secant over $[\varepsilon, 2\varepsilon]$)")
            loc = "upper right" if (row, name) == (1, "sierpinski") else "best"
            ax.legend(fontsize=7, frameon=False, ncol=3, loc=loc)
    fig.suptitle(
        r"E1: local slopes against $\ln\varepsilon$ (top) and against the dimensionless scale $\ln\xi$ (bottom)", y=1.0)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def fig_prefactor(dense: pd.DataFrame, out: Path) -> None:
    """Plot log(N * epsilon**D) for the deepest approximants."""
    fig, ax = plt.subplots(figsize=(7, 4))
    for name, color in (("koch", "#257de0"), ("sierpinski", "#f47230")):
        g = dense[(dense.fractal == name) & (dense.iteration == PROXY_N[name])]
        ax.plot(g.log_epsilon, g.log_N + SPEC[name].theoretical_dimension * g.log_epsilon, "-o", ms=3, color=color,
                label=f"{LABEL[name]}, $n={PROXY_N[name]}$")
    ax.set_xlabel(r"$\ln\varepsilon$")
    ax.set_ylabel(r"$\ln\left(N_\varepsilon\,\varepsilon^{D}\right)$")
    ax.set_title("E1: departure of the deep approximants from an exact power law")
    ax.legend(frameon=False)
    fig.savefig(out)
    plt.close(fig)


def e2_stabilisation() -> pd.DataFrame:
    rows = []
    for name in SPEC:
        top = PROXY_N[name]
        for i, eps in enumerate(DYADIC, start=1):
            N = {n: _count(name, n, eps) for n in range(1, top + 1)}
            n0 = top
            while n0 > 1 and N[n0 - 1] == N[top]:
                n0 -= 1
            b = SPEC[name].scale_base
            rows.append(
                {
                    "fractal": name,
                    "i": i,
                    "epsilon": eps,
                    "N_proxy": N[top],
                    "n0": n0 if n0 < top else np.nan,
                    "xi_at_n0": eps * b ** n0 if n0 < top else np.nan,
                }
            )
    return pd.DataFrame(rows)


def _fit(eps, counts):
    return fit_scaling_relationship(np.log(eps), np.log(np.asarray(counts, float))).d_est


def e3_scales_and_offsets(max_n: int = 6) -> pd.DataFrame:
    rows = []
    for name in SPEC:
        D = SPEC[name].theoretical_dimension
        for n in list(range(1, max_n + 1)) + [PROXY_N[name]]:
            print(f"E3 {name} n={n}", flush=True)
            fine = DYADIC[5:]
            anchored = [_count(name, n, e) for e in fine]
            off = np.array([[_count(name, n, e, (a * e, b * e)) for (a, b) in OFFSETS] for e in fine])
            row = {
                "fractal": name,
                "iteration": n,
                "D_fine_anchored": _fit(fine, anchored),
                "D_fine_offset_mean": _fit(fine, off.mean(axis=1)),
                "D_fine_offset_min": _fit(fine, off.min(axis=1)),
                "D_fine_offset_each_min": min(_fit(fine, off[:, j]) for j in range(len(OFFSETS))),
                "D_fine_offset_each_max": max(_fit(fine, off[:, j]) for j in range(len(OFFSETS))),
                "D": D,
            }
            if name == "koch":
                tri = 3.0 ** -np.arange(4, 7)  # 3^-4..3^-6, a ratio of 27, comparable to 2^-6..2^-10 (16)
                tri_wide = 3.0 ** -np.arange(2, 7)
                row["D_triadic_3^-4..3^-6"] = _fit(tri, [_count(name, n, e) for e in tri])
                row["D_triadic_3^-2..3^-6"] = _fit(tri_wide, [_count(name, n, e) for e in tri_wide])
            rows.append(row)
    return pd.DataFrame(rows)


def e4_window_rule(c: float = 1.0, min_points: int = 5) -> pd.DataFrame:
    """Select the window with the smallest range of local slopes.

    Use dyadic scales from c * b**(-n) through 1/4 and require min_points.
    On ties, prefer more scales, then the coarsest starting scale. Report
    the fitted dimension and slope range for each selected window.
    """
    rows = []
    for name in SPEC:
        b = SPEC[name].scale_base
        for n in range(1, 7):
            adm = [e for e in DYADIC if c * b ** -n <= e <= 0.25]
            row = {"fractal": name, "iteration": n, "c": c, "admissible_scales": len(adm)}
            if len(adm) >= min_points:
                N = [_count(name, n, e) for e in adm]
                x, y = np.log(adm), np.log(N)
                s = -np.diff(y) / np.diff(x)
                best = None
                for i in range(len(adm)):
                    for j in range(i + min_points, len(adm) + 1):
                        band = s[i: j - 1]
                        key = (band.max() - band.min(), -(j - i))
                        if best is None or key < best[0]:
                            best = (key, i, j)
                _, i, j = best
                band = s[i: j - 1]
                d_hat = fit_scaling_relationship(x[i:j], y[i:j]).d_est
                row.update(
                    {
                        "eps_max": adm[i],
                        "eps_min": adm[j - 1],
                        "D_hat": d_hat,
                        "band_min": band.min(),
                        "band_max": band.max(),
                        "signed_error_after_the_fact": d_hat - SPEC[name].theoretical_dimension,
                    }
                )
            rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path, default=Path("results/extensions"))
    out = ap.parse_args().output
    out.mkdir(parents=True, exist_ok=True)

    dense = e1_dense_counts()
    dense.to_csv(out / "e1_dense_counts.csv", index=False, float_format="%.10g")
    slopes = e1_local_slopes(dense)
    slopes.to_csv(out / "e1_local_slopes.csv", index=False, float_format="%.10g")
    e1_collapse_spread(slopes).to_csv(out / "e1_collapse_spread.csv", index=False, float_format="%.6g")
    fig_collapse(slopes, out / "fig_e1_collapse.png")
    fig_prefactor(dense, out / "fig_e1_prefactor.png")

    e2_stabilisation().to_csv(out / "e2_stabilisation.csv", index=False, float_format="%.10g")
    e3_scales_and_offsets().to_csv(out / "e3_scales_and_offsets.csv", index=False, float_format="%.6g")
    for c in (1.0, 2.0):
        e4_window_rule(c=c).to_csv(out / f"e4_window_rule_c{c:g}.csv", index=False, float_format="%.6g")
    print(f"wrote extension outputs to {out}/")


if __name__ == "__main__":
    main()
