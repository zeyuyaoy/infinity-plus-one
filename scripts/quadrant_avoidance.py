"""Where can the Koch curve avoid an open quadrant? (E10)

Supporting computation for the corner discussion after Proposition 6.8 in
docs/mathematics.md. In the frame of a copy of K, an axis-parallel quadrant
becomes one of 12 open right-angled cones C_j with bisector 45 + 30j degrees.
A point p at which K avoids such a cone near p has, at every level m, a
position u_m in its level-m copy such that the copy avoids u_m + C_(j_m).
Children f_2 and f_3 rotate the frame, so j_(m+1) = j_m - 2 s with
s = 0, +1, -1, 0 for f_1..f_4.

A word w of length L is pruned for state j when one vertex v of K dominates
its witness triangle: v - t lies in C_j, with a margin of 1e-9, for every
vertex t of f_w(H). Then no point of f_w(K) avoids C_j within K. Every point
avoiding a quadrant follows an infinite path in the sliding-window graph whose
nodes are (j, last L-1 letters) and whose edges are unpruned words. The
spectral radius of that graph, bounded above by the Collatz-Wielandt ratio
of a positive vector, bounds the growth of such points per level. The Cantor sets along contact lines grow by exactly 2 per level.

Run python scripts/quadrant_avoidance.py (about a minute). Writes
e10_quadrant_avoidance.csv and fig_e10_quadrant_avoidance.png.
"""

from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_analysis  # noqa: E402,F401  (shared figure style)

W = np.exp(1j * np.pi / 3)
S = np.array([0, 1, -1, 0])
T = np.array([0, 1 / 3, (1 + W) / 3, 2 / 3])
HULL = np.array([0, 1, 0.5 + 1j * np.sqrt(3) / 6])
MARGIN = 1e-9
VERTEX_LEVEL = 9


def unpruned(L: int, V: np.ndarray) -> np.ndarray:
    words = np.array(list(itertools.product(range(4), repeat=L)))
    h = np.tile(HULL, (len(words), 1))
    for k in range(L - 1, -1, -1):
        a = words[:, k]
        h = (W ** S[a])[:, None] * h / 3 + T[a][:, None]
    ok = np.zeros((12, len(words)), bool)
    for j in range(12):
        e1 = np.exp(1j * np.pi * j / 6)
        e2 = e1 * 1j
        l1, l2 = (V * np.conj(e1)).real, (V * np.conj(e2)).real
        o = np.argsort(-l1)
        s1, best = l1[o], np.maximum.accumulate(l2[o])
        A = (h * np.conj(e1)).real.max(1) + MARGIN
        B = (h * np.conj(e2)).real.max(1) + MARGIN
        k = np.searchsorted(-s1, -A, side="left") - 1  # vertices with l1 > A are s1[:k+1]
        ok[j] = ~((k >= 0) & (best[np.clip(k, 0, None)] > B))
    return ok


def spectral_radius(ok: np.ndarray, L: int) -> float:
    n = 4 ** L
    first, rest = np.arange(n) // 4 ** (L - 1), np.arange(n) % 4 ** (L - 1)
    src, dst = [], []
    for j in range(12):
        idx = np.nonzero(ok[j])[0]
        src.append(j * 4 ** (L - 1) + idx // 4)
        dst.append(((j - 2 * S[first[idx]]) % 12) * 4 ** (L - 1) + rest[idx])
    src, dst = np.concatenate(src), np.concatenate(dst)
    x = np.ones(12 * 4 ** (L - 1))
    lam = 0.0
    for _ in range(1000):
        y = np.bincount(src, weights=x[dst], minlength=len(x))
        lam_new = y.max()
        x = y / lam_new
        if abs(lam_new - lam) < 1e-12:
            break
        lam = lam_new
    # Collatz-Wielandt: for a positive vector z, max_i (Az)_i / z_i bounds the
    # spectral radius from above.
    z = x + 1e-6
    return lam_new, float((np.bincount(src, weights=z[dst], minlength=len(z)) / z).max())


def fig(d: pd.DataFrame, out: Path) -> None:
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.axhline(2, color="#666666", ls="--", lw=1)
    ax.text(d.L.max(), 2.01, "growth of contact-line Cantor sets", ha="right", va="bottom", fontsize=8, color="#444444")
    ax.plot(d.L, d.spectral_radius_upper, "-o", color="#257de0", ms=5)
    for L, v in zip(d.L, d.spectral_radius_upper):
        ax.annotate(f"{v:.3f}", (L, v), textcoords="offset points", xytext=(7, 3), ha="left", fontsize=8)
    ax.set_xlabel("window length $L$")
    ax.set_ylabel("bound on growth per level")
    ax.set_title("E10: points where $K$ avoids a quadrant")
    fig.tight_layout()
    fig.savefig(out / "fig_e10_quadrant_avoidance.png")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path, default=Path("results/extensions"))
    out = ap.parse_args().output
    out.mkdir(parents=True, exist_ok=True)
    V = np.array([0, 1], complex)
    for _ in range(VERTEX_LEVEL):
        V = np.concatenate([W ** S[i] * V / 3 + T[i] for i in range(4)])
    rows = []
    for L in range(2, 9):
        ok = unpruned(L, V)
        lam, upper = spectral_radius(ok, L)
        rows.append({"L": L, "spectral_radius": lam, "spectral_radius_upper": upper,
                     "dimension_bound": np.log(upper) / np.log(3),
                     **{f"unpruned_C{j}": int(c) for j, c in enumerate(ok.sum(1))}})
        print(rows[-1], flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(out / "e10_quadrant_avoidance.csv", index=False, float_format="%.8g")
    fig(d, out)


if __name__ == "__main__":
    main()
