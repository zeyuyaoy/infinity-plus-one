"""Where can the Koch curve avoid an open quadrant? (E10)

Supporting computation for Lemma 6.11, Theorem 6.12 and Proposition 6.14 in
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

A point lies on the boundary of a witness triangle iff its address is
eventually in {1,4} (base) or eventually obeys the side rule (Lemma 6.10).
mixed_cycle finds the shortest window-graph cycle through an edge that breaks
both rules, and cycle_point_avoids checks its periodic points.

level_one_table is the exact check behind Lemma 6.11 and Theorem 6.12: for
each cone C_j and letter a, a vertex of K_1 that weakly dominates the witness
triangle of f_a(K), in integer arithmetic. It writes e10_level_one.csv.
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


def _graph(ok: np.ndarray, L: int):
    M = 4 ** (L - 1)
    src, dst, word = [], [], []
    for j in range(12):
        idx = np.nonzero(ok[j])[0]
        src.append(j * M + idx // 4)
        dst.append(((j - 2 * S[idx // M]) % 12) * M + idx % M)
        word.append(idx)
    return map(np.concatenate, (src, dst, word))


def mixed_cycle(ok: np.ndarray, L: int) -> tuple[int, str, int]:
    """Shortest cycle through an edge whose first two letters break both
    the base rule and the side rule. Returns (length, letters 1-4, cone)."""
    M = 4 ** (L - 1)
    src, dst, word = _graph(ok, L)
    a, b = word // M, (word // 4 ** (L - 2)) % 4
    side_ok = (np.isin(a, [0, 2]) & np.isin(b, [0, 1])) | (np.isin(a, [1, 3]) & np.isin(b, [2, 3]))
    adj: dict[int, list[int]] = {}
    for u, v in zip(src.tolist(), dst.tolist()):
        adj.setdefault(u, []).append(v)
    best = None
    for e in np.nonzero(np.isin(a, [1, 2]) & ~side_ok)[0]:
        prev, frontier = {int(dst[e]): None}, [int(dst[e])]  # BFS dst -> src
        while frontier and int(src[e]) not in prev:
            nxt = []
            for u in frontier:
                for v in adj.get(u, ()):
                    if v not in prev:
                        prev[v] = u
                        nxt.append(v)
            frontier = nxt
        if int(src[e]) not in prev:
            continue
        path, v = [], int(src[e])
        while v is not None:
            path.append(v)
            v = prev[v]
        nodes = path[::-1][:-1]  # dst .. node before src
        if best is None or len(nodes) < len(best[1]):
            best = (e, nodes)
    e, nodes = best
    letters = [int(a[e])] + [(n % M) // 4 ** (L - 2) for n in nodes]
    return len(letters), "".join(str(x + 1) for x in letters), int(src[e] // M)


def cycle_point_avoids(letters: str, V: np.ndarray) -> bool:
    """Whether some cyclic shift's fixed point q and some cone C_j have no
    vertex of K in q + C_j (with the pruning margin)."""
    w = [int(c) - 1 for c in letters]
    for k in range(len(w)):
        A, B = 1 + 0j, 0j
        for x in reversed(w[k:] + w[:k]):
            A, B = W ** S[x] / 3 * A, W ** S[x] / 3 * B + T[x]
        d = V - B / (1 - A)
        for j in range(12):
            e1 = np.exp(1j * np.pi * j / 6)
            if not (((d * np.conj(e1)).real > MARGIN) & ((d * np.conj(1j * e1)).real > MARGIN)).any():
                return True
    return False


# Exact check for Lemma 6.11. Points are Eisenstein integers (p + q w) / 9
# with w = exp(i pi/3); for a direction 30k degrees, <z, e> is a positive
# multiple of the integer form F_k(2p + q, q) below, so signs are exact.
FORMS = [(1, 0), (1, 1), (1, 3), (0, 1), (-1, 3), (-1, 1),
         (-1, 0), (-1, -1), (-1, -3), (0, -1), (1, -3), (1, -1)]
K1 = {"0": (0, 0), "1/3": (3, 0), "J": (3, 3), "2/3": (6, 0), "1": (9, 0)}  # K_1 vertices, level 2
CHILD = [((0, 0), (3, 0), (1, 1)), ((3, 0), (3, 3), (2, 2)),   # witness triangles of f_1..f_4(K)
         ((3, 3), (6, 0), (5, 2)), ((6, 0), (9, 0), (7, 1))]


def _form(k: int, z: tuple[int, int]) -> int:
    a, b = FORMS[k % 12]
    return a * (2 * z[0] + z[1]) + b * z[1]


def level_one_table() -> pd.DataFrame:
    """For each cone C_j and letter a, a vertex z of K_1 with <z - t, e> >= 0
    on both edge normals of C_j for every vertex t of the triangle of f_a(K),
    or none. Such z lies in p + C_j for every interior point p of that triangle."""
    rows = []
    for j in range(12):
        for a, tri in enumerate(CHILD):
            dom = [name for name, z in K1.items()
                   if all(_form(k, z) >= max(_form(k, t) for t in tri) for k in (j, j + 3))]
            rows.append({"cone": j, "letter": a + 1, "dominating_vertex": dom[0] if dom else "none"})
    return pd.DataFrame(rows)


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
        length, letters, cone = mixed_cycle(ok, L)
        rows.append({"L": L, "spectral_radius": lam, "spectral_radius_upper": upper,
                     "dimension_bound": np.log(upper) / np.log(3),
                     "mixed_cycle_length": length, "mixed_cycle_word": letters, "mixed_cycle_cone": cone,
                     "mixed_cycle_point_avoids": cycle_point_avoids(letters, V),
                     **{f"unpruned_C{j}": int(c) for j, c in enumerate(ok.sum(1))}})
        print(rows[-1], flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(out / "e10_quadrant_avoidance.csv", index=False, float_format="%.8g")
    level_one_table().to_csv(out / "e10_level_one.csv", index=False)
    fig(d, out)


if __name__ == "__main__":
    main()
