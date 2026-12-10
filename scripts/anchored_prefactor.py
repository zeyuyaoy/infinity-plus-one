"""Anchored-grid prefactor of the Koch limit curve against G (E9).

For eps = 2^-i on the anchored dyadic grid this writes the certified limit
count N(K), its log prefactor ln(N eps^D) and the band of ln G at the same
phase, read from e7_prefactor.csv (run scripts/prefactor.py first).

For i = OFFSET_MIN..OFFSET_MAX it also certifies N(K) on three seeded families
of OFFSETS translated grids, with offsets as fractions of eps:
  random  both coordinates random;
  y0      x random, y = 0, so a grid line runs along the base of K;
  x0      x = 0, y random, so grid lines pass through the endpoints and the
          symmetry axis x = 1/2.
The anchored grid has both alignments. The families give the mean, standard
deviation and standard error of the log prefactor.

Run python scripts/anchored_prefactor.py. It takes about half an hour, mostly
for the certificates at i = 12, 14 and 15. Outputs:
e9_anchored_prefactor.csv, e9_offset_families.csv and
fig_e9_anchored_prefactor.png. It also writes e9_base_shift.csv, which
compares the shift of the y0 family from the random family with the share
N(C)/N(K) of cells met by the middle-thirds Cantor set C = K on y = 0 (exact
rational count). With --figure-only it redraws the figure and that table
from the saved tables.
"""

from __future__ import annotations

import argparse
import sys
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_analysis  # noqa: E402,F401  (shared figure style)
from fractal_dimension.stabilisation import certify_koch  # noqa: E402

D = np.log(4) / np.log(3)
I_MAX = 15
OFFSETS = 32
OFFSET_MIN, OFFSET_MAX = 6, 12


def _families():
    rng = np.random.default_rng(1)
    a, b = (([Fraction(int(v), 4096) for v in rng.integers(0, 4096, OFFSETS)]) for _ in range(2))
    z = Fraction(0)
    return {"random": list(zip(a, b)), "y0": [(v, z) for v in a], "x0": [(z, v) for v in b]}


def _ln_g_band(g: pd.DataFrame, t: float):
    """Interpolate the lower and upper bounds of G, periodic in t with period ln 3."""
    tt = np.r_[g.t - np.log(3), g.t, g.t + np.log(3)]
    lo = np.interp(t, tt, np.tile(g.G_lower, 3))
    hi = np.interp(t, tt, np.tile(g.G_upper, 3))
    return np.log(lo), np.log(hi)


def families() -> pd.DataFrame:
    rows = []
    for i in range(OFFSET_MIN, OFFSET_MAX + 1):
        for name, offs in _families().items():
            lp = np.array([np.log(certify_koch(i, f)["N_limit"]) for f in offs]) - i * D * np.log(2)
            rows.append({"i": i, "family": name, "n": len(lp), "mean_log_prefactor": lp.mean(),
                         "sd": lp.std(ddof=1), "se": lp.std(ddof=1) / np.sqrt(len(lp))})
            print(rows[-1], flush=True)
    return pd.DataFrame(rows)


def table(g: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for i in range(1, I_MAX + 1):
        c = certify_koch(i)
        lp = np.log(c["N_limit"]) - i * D * np.log(2)
        lo, hi = _ln_g_band(g, (i * np.log(2)) % np.log(3))
        row = {"i": i, "N_limit": c["N_limit"], "certified_n": c["certified_n"], "log_prefactor": lp,
               "ln_G_lower": lo, "ln_G_upper": hi, "residual": lp - (lo + hi) / 2,
               "N_inv_sqrt": c["N_limit"] ** -0.5}
        rows.append(row)
        print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
    return pd.DataFrame(rows)


FAMILY_STYLE = {
    "random": ("#257de0", "s", "random offsets"),
    "y0": ("#f47230", "^", "grid line along $y=0$"),
    "x0": ("#00b894", "v", "grid lines through $x=0$"),
}


def fig(out: Path) -> None:
    a = pd.read_csv(out / "e9_anchored_prefactor.csv")
    f = pd.read_csv(out / "e9_offset_families.csv")
    a = a[a.i >= 5]
    fam = {k: g.set_index("i") for k, g in f.groupby("family")}
    fig, (p, q) = plt.subplots(1, 2, figsize=(11, 4.2))
    p.fill_between(a.i, a.ln_G_lower, a.ln_G_upper, color="#999999", lw=1.5, label=r"$\ln G$ at the same phase")
    for k, (c, m, lab) in FAMILY_STYLE.items():
        g = fam[k]
        p.errorbar(g.index, g.mean_log_prefactor, yerr=2 * g.se, color=c, marker=m, ms=5, lw=1.2, capsize=2,
                   label=f"{lab} (mean $\\pm$2 s.e.)")
    p.plot(a.i, a.log_prefactor, "-o", color="#191919", ms=4, lw=1.5, label="anchored grid")
    p.set_xlabel(r"$i$ in $\varepsilon=2^{-i}$")
    p.set_ylabel(r"$\ln\left(N_\varepsilon(K)\,\varepsilon^{D}\right)$")
    p.set_title("Certified Koch counts by grid placement")
    p.legend(frameon=False, fontsize=8)
    r0 = fam["random"].mean_log_prefactor
    i = r0.index
    dy = fam["y0"].mean_log_prefactor - r0
    dx = fam["x0"].mean_log_prefactor - r0
    anch = a.set_index("i").log_prefactor.reindex(i) - r0
    q.axhline(0, color="#666666", lw=0.8)
    q.plot(i, dy, "-^", color="#f47230", ms=5, label="line along $y=0$ minus random")
    q.plot(i, dx, "-v", color="#00b894", ms=5, label="lines through $x=0$ minus random")
    q.plot(i, anch, "-o", color="#191919", ms=5, label="anchored minus random")
    q.plot(i, dy + dx, "--o", color="#191919", mfc="white", ms=5, lw=1, label="sum of the two shifts")
    q.set_xlabel(r"$i$ in $\varepsilon=2^{-i}$")
    q.set_ylabel("shift in log prefactor")
    q.set_title("Alignment shifts")
    q.legend(frameon=False, fontsize=8)
    fig.suptitle("E9: anchored-grid prefactor of the Koch curve")
    fig.tight_layout()
    fig.savefig(out / "fig_e9_anchored_prefactor.png")
    plt.close(fig)


def cantor_cells(i: int, cap: int = 40) -> int:
    """Cells of the anchored grid of side 2^-i (unit-square closure) that
    meet the middle-thirds Cantor set. A level-cap interval still crossing a
    cell boundary b counts both cells: b is dyadic, so b is not an endpoint of
    a removed interval and C has points on both sides of b if b is in C."""
    n, cells = 2 ** i, set()

    def rec(a: Fraction, length: Fraction, depth: int) -> None:
        lo, hi = int(a * n), (a + length) * n
        hi = n - 1 if hi == n else int(hi)
        if lo == hi:
            cells.add(lo)
        elif depth == cap:
            cells.update(range(lo, hi + 1))
        else:
            t = length / 3
            rec(a, t, depth + 1)
            rec(a + 2 * t, t, depth + 1)

    rec(Fraction(0), Fraction(1), 0)
    return len(cells)


def base_shift(out: Path) -> pd.DataFrame:
    a = pd.read_csv(out / "e9_anchored_prefactor.csv").set_index("i")
    f = pd.read_csv(out / "e9_offset_families.csv")
    m = f.pivot(index="i", columns="family", values="mean_log_prefactor")
    se = f.pivot(index="i", columns="family", values="se")
    rows = []
    for i in m.index:
        share = cantor_cells(i) / a.N_limit[i]
        shift = m.y0[i] - m.random[i]
        rows.append({"i": i, "N_cantor": cantor_cells(i), "N_limit": a.N_limit[i], "share": share,
                     "y0_minus_random": shift, "se": float(np.hypot(se.y0[i], se.random[i])),
                     "shift_over_share": shift / share})
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path, default=Path("results/extensions"))
    ap.add_argument("--figure-only", action="store_true")
    args = ap.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    if args.figure_only:
        fig(out)
        base_shift(out).to_csv(out / "e9_base_shift.csv", index=False, float_format="%.8g")
        return
    g = pd.read_csv(out / "e7_prefactor.csv")
    table(g).to_csv(out / "e9_anchored_prefactor.csv", index=False, float_format="%.8g")
    families().to_csv(out / "e9_offset_families.csv", index=False, float_format="%.8g")
    fig(out)
    base_shift(out).to_csv(out / "e9_base_shift.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    main()
