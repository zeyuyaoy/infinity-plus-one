# Scale dependence in box-counting dimension estimates

Box counts of the Koch polylines $K_n$ and filled Sierpiński approximants $S_n$ on an anchored dyadic grid, $\varepsilon_i=2^{-i}$ for $i=1,\ldots,10$ and $n=1,\ldots,6$, with further grids, scales and depths. $\dim_B K_n=1$ and $\dim_B S_n=2$; the limits have $D_K=\ln 4/\ln 3$ and $D_S=\ln 3/\ln 2$. $\hat D_W$ is the negative least-squares slope over a window $W$ of scales. Definitions and proofs are in the [mathematics](docs/mathematics.md), numbers in the [results](docs/results.md) and conventions in the [methods](docs/methodology.md).

## Results

- Fine window ($i=6,\ldots,10$): $\hat D_W-D$ goes from $-0.258$ to $-0.001$ for Koch and from $+0.381$ to $+0.052$ for Sierpiński as $n$ goes from 1 to 6. Every fine-window fit has $R^2\ge0.997$; $K_1$ has $R^2=0.999999$ and relative error $20.5\%$.
- At $n=6$ the Koch error is $-0.001$ on the fine window, $+0.035$ on the full window, and $-0.056$ to $-0.022$ on 16 translated grids.
- Counts stabilise at finite depth: $N_\varepsilon(S_n)=N_\varepsilon(S)$ on the fine window for $n\ge8$, and $N_\varepsilon(K_n)=N_\varepsilon(K)$ for $n\ge10$ (certified). The limit errors are $+0.004$ for $S$ and $+0.037$ for $K$.
- Averaged over grid offsets, $N_\varepsilon(K)\varepsilon^D$ approaches a non-constant function of $\ln\varepsilon$ with period $\tfrac12\ln3$ and relative amplitude about $0.13\%$, so it has no limit.
- On the single anchored grid, whether $\ln(N_{2^{-i}}(K)2^{-iD})-\ln G(i\ln2)\to0$ is open; for $9\le i\le15$ the difference lies in $[-0.0132,0.0243]$.
- $N_{2^{-i}}(K_n)=N_{2^{-i}}(K)$ for all large $n$ at every anchored dyadic scale (proof via an exact level-one table), and certified depths for $i\le15$. The points where $K$ avoids an open quadrant have Hausdorff dimension $\ln2/\ln3$.
- Point sampling missed up to $6.5\%$ of occupied Koch boxes and $15.9\%$ of occupied Sierpiński boxes at $\varepsilon\le2^{-5}$.
- The minimum-slope-range window rule had a larger error than the fixed fine window in 10 of 22 cases on four fractals and a smaller one in 5.

## Reproducibility

Run from the repository root with Python 3.10 or later.

~~~bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev]"
python scripts/run_analysis.py
python scripts/extensions.py
python scripts/prefactor.py
python scripts/anchored_prefactor.py
python scripts/quadrant_avoidance.py
python scripts/window_rule_eval.py
python scripts/cone_spectrum.py --L-low 7 --N 160
python scripts/cone_spectrum.py --scan
python scripts/prefactor_certified.py --m 9
python scripts/rotated_quadrant_exact.py
python scripts/orientation_spectrum.py
python -m pytest
~~~

The first script writes to [results/](results/) and the others to [results/extensions/](results/extensions/). The prefactor script needs shapely, which the `dev` extra installs, and takes several minutes. The anchored-prefactor script reads its output and takes about half an hour. The cone-spectrum run takes about ten minutes, the certified prefactor at depth 9 a few minutes, and the orientation spectrum about an hour on 12 cores; its `--refine --L 6` pass over the remaining gaps takes about ten hours. Each accepts an alternative `--output` directory.

## Study provenance

The repository supports an International Baccalaureate Mathematics: analysis and approaches HL internal assessment from the May 2026 session.

The repository is distributed under the [MIT licence](LICENSE).
