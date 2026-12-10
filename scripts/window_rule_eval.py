"""Evaluate the E4 window rule on more depths and two further fractals (E8).

The rule keeps dyadic scales c * b^-n <= eps <= 1/4 and selects the window of
at least five consecutive scales whose adjacent-scale slopes have the
smallest range. Its error is compared with the fixed coarse (i = 1..5),
fine (i = 6..10) and full (i = 1..10) windows.

Fractals: Koch and Sierpinski (n = 1..10), Cantor dust (4 corner squares of
ratio 1/3, D = ln 4 / ln 3) and the Vicsek fractal (corners and centre,
D = ln 5 / ln 3), both for n = 1..8. Square counts use exact integer
arithmetic: a closed square [x, x + s] meets the half-open cells with
floor(x / eps) <= index <= floor((x + s) / eps), with unit-square closure.

Run python scripts/window_rule_eval.py to write
results/extensions/e8_window_rule_eval.csv.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from extensions import DYADIC, SPEC, _count, select_window  # noqa: E402

from fractal_dimension import fit_scaling_relationship  # noqa: E402

SQUARE_FRACTALS = {
    "cantor_dust": [(0, 0), (0, 2), (2, 0), (2, 2)],
    "vicsek": [(0, 0), (0, 2), (2, 0), (2, 2), (1, 1)],
}
WINDOWS = {"coarse": slice(0, 5), "fine": slice(5, 10), "full": slice(0, 10)}


def square_count(digits, n: int, i: int) -> int:
    """Exact count of half-open dyadic cells of side 2^-i met by the level-n squares."""
    pos = [(0, 0)]
    for _ in range(n):
        pos = [(3 * a + u, 3 * b + v) for a, b in pos for u, v in digits]
    S, den, last = 2**i, 3**n, 2**i - 1
    cells = set()
    for a, b in pos:
        c0, c1 = min(a * S // den, last), min((a + 1) * S // den, last)
        r0, r1 = min(b * S // den, last), min((b + 1) * S // den, last)
        cells.update((c, r) for c in range(c0, c1 + 1) for r in range(r0, r1 + 1))
    return len(cells)


def _fit(eps, N) -> float:
    return fit_scaling_relationship(np.log(eps), np.log(np.asarray(N, float))).d_est


def evaluate() -> pd.DataFrame:
    cases = [(name, SPEC[name].scale_base, SPEC[name].theoretical_dimension, range(1, 11)) for name in SPEC]
    cases += [(name, 3.0, np.log(len(d)) / np.log(3), range(1, 9)) for name, d in SQUARE_FRACTALS.items()]
    rows = []
    for name, b, D, depths in cases:
        for n in depths:
            if name in SQUARE_FRACTALS:
                N = np.array([square_count(SQUARE_FRACTALS[name], n, i) for i in range(1, 11)])
            else:
                N = np.array([_count(name, n, e) for e in DYADIC])
            row = {"fractal": name, "iteration": n, "D": D}
            for w, sl in WINDOWS.items():
                row[f"error_{w}"] = _fit(DYADIC[sl], N[sl]) - D
            for c in (1.0, 2.0):
                mask = (DYADIC >= c * b ** -n) & (DYADIC <= 0.25)
                sel = select_window(DYADIC[mask], N[mask])
                row[f"error_rule_c{c:g}"] = np.nan if sel is None else sel["D_hat"] - D
            rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path, default=Path("results/extensions"))
    out = ap.parse_args().output
    out.mkdir(parents=True, exist_ok=True)
    d = evaluate()
    d.to_csv(out / "e8_window_rule_eval.csv", index=False, float_format="%.6g")
    err = [c for c in d.columns if c.startswith("error_")]
    for c in ("error_rule_c1", "error_rule_c2"):
        sub = d[d[c].notna()]
        print(f"{c}: {len(sub)} cases; median |error|:",
              {k: round(float(sub[k].abs().median()), 4) for k in err})


if __name__ == "__main__":
    main()
