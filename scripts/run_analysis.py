"""Generate count, regression and sampling-comparison tables and figures.

Run python scripts/run_analysis.py to write to results/. Use --output
to change the destination and --max-iter to change the maximum depth.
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
from matplotlib.patches import Rectangle  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from fractal_dimension import (  # noqa: E402
    DEFAULT_SPECS,
    FractalExperiment,
    count_segments,
    count_triangles,
    fit_scaling_relationship,
    local_slopes,
)

LABEL = {"koch": "Koch curve $K_n$", "sierpinski": "Sierpiński triangle $S_n$"}
EUCLID = {"koch": 1.0, "sierpinski": 2.0}
WINDOW_COLORS = {"full": "#257de0", "coarse": "#f47230", "fine": "#00b894"}

plt.rcParams.update(
    {
        "font.family": "serif",
        "mathtext.fontset": "dejavuserif",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": "#dddddd",
        "grid.linewidth": 0.6,
        "lines.linewidth": 2,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
        "figure.facecolor": "white",
    }
)


def iteration_colors(max_iter: int) -> list:
    """Return one shade of blue per depth, from light to dark."""
    return [plt.cm.Blues(v) for v in np.linspace(0.35, 0.95, max_iter)]


def describe_error_trend(errors: pd.DataFrame, base: float) -> dict:
    """Fit log absolute error against depth and report leave-one-out sensitivity."""
    d = errors[errors["abs_error"] > 0]
    n, y = d["iteration"].to_numpy(float), np.log(d["abs_error"].to_numpy())
    fit = fit_scaling_relationship(n, y)
    loo = [fit_scaling_relationship(np.delete(n, k), np.delete(y, k)).slope for k in range(len(n))]
    lam = [-b / np.log(base) for b in loo]
    return {
        "n_points": len(n),
        "beta": fit.slope,
        "lambda": -fit.slope / np.log(base),
        "r2_descriptive": fit.r2,
        "lambda_loo_min": min(lam),
        "lambda_loo_max": max(lam),
        "sign_changes": int((np.diff(np.sign(errors["signed_error"])) != 0).sum()),
    }


def compute(max_iter: int) -> dict[str, pd.DataFrame]:
    exp = FractalExperiment()
    counts, regs, slopes, resid = [], [], [], []
    for spec in DEFAULT_SPECS:
        for n in range(1, max_iter + 1):
            print(f"{spec.name} n={n}", flush=True)
            res = exp.run(spec.name, n)
            dens = exp.run_density_check(spec.name, n)
            c = res.counts.rename(columns={"counts": "N_exact"})
            c = c.merge(dens.drop(columns=["log_epsilon", "N_exact"]), on="epsilon")
            c.insert(0, "iteration", n)
            c.insert(0, "fractal", spec.name)
            counts.append(c)
            r = res.regressions.assign(fractal=spec.name, iteration=n)
            regs.append(r)
            ls = local_slopes(c["log_epsilon"].to_numpy(), c["log_counts"].to_numpy())
            slopes.append(ls.assign(fractal=spec.name, iteration=n))
            full = fit_scaling_relationship(c["log_epsilon"].to_numpy(), c["log_counts"].to_numpy())
            resid.append(
                pd.DataFrame(
                    {"fractal": spec.name, "iteration": n, "log_epsilon": c["log_epsilon"], "residual": full.residuals})
            )

    regs = pd.concat(regs, ignore_index=True)
    cols = ["fractal", "iteration"] + [c for c in regs.columns if c not in ("fractal", "iteration")]
    regs = regs[cols]

    summary, trend = [], []
    for spec in DEFAULT_SPECS:
        r = regs[regs["fractal"] == spec.name]
        for n, g in r.groupby("iteration"):
            fine = g[g["window"] == "fine"].iloc[0]
            slide = g[g["window"].str.startswith("slide_")]["d_est"]
            summary.append(
                {
                    "fractal": spec.name,
                    "iteration": n,
                    "window": "fine",
                    **{k: fine[k] for k in
                       ("d_est", "signed_error", "abs_error", "rel_error", "r2", "rmse", "max_residual", "std_err")},
                    "sliding_sd": slide.std(ddof=0),
                    "sliding_min": slide.min(),
                    "sliding_max": slide.max(),
                }
            )
        for w in ("full", "coarse", "fine"):
            e = r[r["window"] == w][["iteration", "signed_error", "abs_error"]]
            trend.append({"fractal": spec.name, "window": w, "scale_base_b": spec.scale_base,
                          **describe_error_trend(e, spec.scale_base)})

    return {
        "counts": pd.concat(counts, ignore_index=True),
        "regressions": regs,
        "local_slopes": pd.concat(slopes, ignore_index=True),
        "residuals": pd.concat(resid, ignore_index=True),
        "iteration_accuracy": pd.DataFrame(summary),
        "error_trend_descriptive": pd.DataFrame(trend),
    }


def fig_construction(out: Path, eps: float = 1 / 16) -> None:
    """Plot both approximants and their occupied cells at depths 1 to 3."""
    fig, axes = plt.subplots(2, 3, figsize=(11, 5.6), gridspec_kw={"height_ratios": [0.42, 0.9]})
    exp = FractalExperiment()
    for row, name in enumerate(("koch", "sierpinski")):
        for col, n in enumerate((1, 2, 3)):
            ax = axes[row, col]
            geom = exp.geometry(name, n)
            fn = count_segments if name == "koch" else count_triangles
            boxes = fn(geom, eps, return_boxes=True)
            for i, j in boxes:
                ax.add_patch(Rectangle((i * eps, j * eps), eps, eps, facecolor="#f47230", alpha=0.35, linewidth=0))
            for t in np.arange(0, 1 + eps / 2, eps):
                ax.axvline(t, color="#cccccc", lw=0.4)
                ax.axhline(t, color="#cccccc", lw=0.4)
            if name == "koch":
                ax.plot(geom[:, 0], geom[:, 1], color="#191919", lw=1)
                ax.set_ylim(-0.02, 0.4)
            else:
                for tri in geom:
                    ax.fill(tri[:, 0], tri[:, 1], color="#191919", lw=0)
                ax.set_ylim(-0.02, 0.9)
            ax.set_xlim(-0.02, 1.02)
            ax.set_aspect("equal")
            ax.grid(False)
            ax.set_xticks([])
            ax.set_yticks([])
            sym = "K" if name == "koch" else "S"
            ax.set_title(f"${sym}_{n}$,  $N_{{1/16}} = {len(boxes)}$", fontsize=11)
    fig.suptitle(r"Approximants and exactly occupied boxes, $\varepsilon = 1/16$ (anchored grid)", y=1.0)
    fig.savefig(out)
    plt.close(fig)


def fig_loglog(counts: pd.DataFrame, out: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, spec in zip(axes, DEFAULT_SPECS):
        d = counts[counts.fractal == spec.name]
        cols = iteration_colors(d.iteration.max())
        for n, g in d.groupby("iteration"):
            ax.plot(g.log_epsilon, g.log_counts, "-o", ms=4, color=cols[n - 1], label=f"$n={n}$")
        x = np.array([d.log_epsilon.max(), d.log_epsilon.min()])
        y0 = d[d.log_epsilon == x[0]].log_counts.min()
        ax.plot(x, y0 - spec.theoretical_dimension * (x - x[0]), "--", color="#666666", lw=1.2,
                label=f"slope $-D={-spec.theoretical_dimension:.3f}$")
        ax.set_xlabel(r"$\ln\varepsilon$")
        ax.set_ylabel(r"$\ln N_\varepsilon$")
        ax.set_title(LABEL[spec.name])
        ax.legend(fontsize=8, frameon=False)
    fig.savefig(out)
    plt.close(fig)


def fig_local_slopes(slopes: pd.DataFrame, out: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for ax, spec in zip(axes, DEFAULT_SPECS):
        d = slopes[slopes.fractal == spec.name]
        cols = iteration_colors(d.iteration.max())
        ax.axvspan(np.log(2.0 ** -10), np.log(2.0 ** -6), color="#eeeeee", zorder=0, label="fine window")
        for n, g in d.groupby("iteration"):
            ax.plot(g.log_epsilon_mid, g.local_dimension, "-o", ms=4, color=cols[n - 1], label=f"$n={n}$")
        ax.axhline(spec.theoretical_dimension, color="#191919", ls="--", lw=1,
                   label=f"$D={spec.theoretical_dimension:.4f}$")
        ax.axhline(EUCLID[spec.name], color="#666666", ls=":", lw=1, label=f"Euclidean value {EUCLID[spec.name]:.0f}")
        ax.set_xlabel(r"$\ln\varepsilon$ (midpoint of consecutive scales)")
        ax.set_title(LABEL[spec.name])
        ax.set_ylim(0.95, 2.05)
        ax.legend(fontsize=8, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.17))
    axes[0].set_ylabel(r"local slope $D_{\mathrm{loc}}$")
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


def fig_window_heatmap(regs: pd.DataFrame, out: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
    slides = regs[regs.window.str.startswith("slide_")]
    lim = np.abs(slides.signed_error).max()  # one colour scale for both panels
    for ax, spec in zip(axes, DEFAULT_SPECS):
        d = slides[slides.fractal == spec.name].copy()
        d["start"] = d.window.str.extract(r"slide_(\d+)_").astype(int)
        piv = d.pivot(index="iteration", columns="start", values="signed_error")
        im = ax.imshow(piv.to_numpy(), cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
        for (i, j), v in np.ndenumerate(piv.to_numpy()):
            ink = "white" if abs(v) > 0.55 * lim else "#191919"
            ax.text(j, i, f"{v:+.3f}", ha="center", va="center", fontsize=7, color=ink)
        ax.set_xticks(range(piv.shape[1]), [f"$2^{{-{s}}}$..$2^{{-{s + 4}}}$" for s in piv.columns], fontsize=8)
        ax.set_yticks(range(piv.shape[0]), [f"$n={n}$" for n in piv.index])
        ax.set_xlabel(r"sliding window (range of $\varepsilon$)")
        ax.set_title(LABEL[spec.name] + r": $\hat D_W - D$")
        ax.grid(False)
        fig.colorbar(im, ax=ax, label=r"signed error $\hat D_W - D$")
    fig.savefig(out)
    plt.close(fig)


def fig_error_vs_n(regs: pd.DataFrame, out: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, spec in zip(axes, DEFAULT_SPECS):
        for w in ("full", "coarse", "fine"):
            g = regs[(regs.fractal == spec.name) & (regs.window == w)]
            ax.plot(g.iteration, g.signed_error, "-o", ms=5, color=WINDOW_COLORS[w], label=w)
        ax.axhline(0, color="#191919", lw=0.8)
        ax.set_xlabel("iteration depth $n$")
        ax.set_title(LABEL[spec.name])
        ax.legend(frameon=False, fontsize=9)
    axes[0].set_ylabel(r"signed error $\hat D_W - D$")
    fig.savefig(out)
    plt.close(fig)


def fig_sampling_deficit(counts: pd.DataFrame, out: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, spec in zip(axes, DEFAULT_SPECS):
        d = counts[counts.fractal == spec.name]
        cols = iteration_colors(d.iteration.max())
        for n, g in d.groupby("iteration"):
            ax.plot(g.log_epsilon, g.deficit_percent, "-o", ms=4, color=cols[n - 1], label=f"$n={n}$")
        ax.set_xlabel(r"$\ln\varepsilon$")
        ax.set_title(LABEL[spec.name])
        ax.legend(fontsize=8, frameon=False)
    axes[0].set_ylabel(r"$100\,(N_\varepsilon - \tilde N_\varepsilon)/N_\varepsilon$  (%)")
    fig.suptitle("Shortfall of the original sampled counts relative to exact counts", y=1.02)
    fig.savefig(out)
    plt.close(fig)


def fig_residuals(resid: pd.DataFrame, out: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, spec in zip(axes, DEFAULT_SPECS):
        d = resid[resid.fractal == spec.name]
        cols = iteration_colors(d.iteration.max())
        for n, g in d.groupby("iteration"):
            ax.plot(g.log_epsilon, g.residual, "-o", ms=4, color=cols[n - 1], label=f"$n={n}$")
        ax.axhline(0, color="#191919", lw=0.8)
        ax.set_xlabel(r"$\ln\varepsilon$")
        ax.set_title(LABEL[spec.name] + " (full-window fit)")
        ax.legend(fontsize=8, frameon=False)
    axes[0].set_ylabel(r"residual $\ln N_\varepsilon - (a + b\ln\varepsilon)$")
    fig.savefig(out)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--output", type=Path, default=Path("results"))
    ap.add_argument("--max-iter", type=int, default=6)
    args = ap.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)

    tables = compute(args.max_iter)
    for name, df in tables.items():
        df.to_csv(out / f"{name}.csv", index=False, float_format="%.10g")

    fig_construction(out / "fig_construction.png")
    fig_loglog(tables["counts"], out / "fig_loglog.png")
    fig_local_slopes(tables["local_slopes"], out / "fig_local_slopes.png")
    fig_window_heatmap(tables["regressions"], out / "fig_window_heatmap.png")
    fig_error_vs_n(tables["regressions"], out / "fig_error_vs_n.png")
    fig_sampling_deficit(tables["counts"], out / "fig_sampling_deficit.png")
    fig_residuals(tables["residuals"], out / "fig_residuals.png")
    print(f"wrote {len(tables)} tables and 7 figures to {out}/")


if __name__ == "__main__":
    main()
