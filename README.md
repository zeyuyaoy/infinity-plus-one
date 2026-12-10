# Scale dependence in box-counting dimension estimates

This study measures how the choice of box sizes affects log–log slope estimates for the Koch polylines $K_n$ and filled Sierpiński approximants $S_n$. We count intersected boxes on an anchored dyadic grid at sides $\varepsilon_i=2^{-i}$ for $i=1,\ldots,10$ and depths $n=1,\ldots,6$. We further examine the effects of grid placement, scale spacing and construction depth.

The finite sets have box dimensions $1$ and $2$, respectively. Their limiting fractals have dimensions $D_K=\ln 4/\ln 3$ and $D_S=\ln 3/\ln 2$. The negative fitted slope $\hat D_W$ over a window $W$ measures finite-scale resemblance to the limit. At fixed $n$, refining the grid eventually resolves segments or filled triangles. Increasing $n$ at fixed resolution moves the smallest construction length below the box size, changing which scaling behaviour the fit samples. The [mathematical analysis](docs/mathematics.md) quantifies the dependence on scale and proves count stabilisation for both constructions.

## Results

On the five finest dyadic scales, the signed error $\hat D_W-D$ changes from $-0.258$ to $-0.001$ for Koch and from $+0.381$ to $+0.052$ for Sierpiński between depths 1 and 6. All fine-window fits have $R^2\ge 0.997$. At Koch depth 6 the error ranges from $-0.056$ to $-0.022$ over 16 translated grids, under the shifted-grid boundary convention. The near-zero anchored error is specific to its counting setup. On the anchored dyadic fine window, Sierpiński counts equal the limit counts from depth 8, leaving a signed error of $+0.004$. Koch counts also stabilise: a certified computation gives the limit counts on every dyadic scale used and shows equality from depth 10, leaving a signed error of $+0.037$.

Point sampling missed up to 6.5% of occupied Koch boxes and 15.9% of occupied Sierpiński boxes at $\varepsilon\le 2^{-5}$. The [results](docs/results.md) give the window and grid comparisons. The [methodology](docs/methodology.md) specifies the counting conventions, floating-point limitations and output schema.

## Significance

A box-counting slope depends on the choices behind it as well as on the shape. Every fine-window fit has $R^2\ge0.997$, yet $K_1$ reaches $R^2=0.999999$ with a relative error of $20.5\%$. Each finite approximant has box dimension $1$ or $2$, so a near-linear log–log plot can reflect Euclidean scaling as easily as fractal scaling. At depth 6 the Koch error is $-0.001$ on the fine window and $+0.035$ on the full window. Over 16 translated grids it ranges from $-0.056$ to $-0.022$. The near-zero anchored value is therefore specific to that setup and does not show accuracy. Point sampling adds a separate bias by missing up to $15.9\%$ of occupied boxes.

The results settle the role of depth and mark what remains open. Both errors become exactly constant at finite depth, so the fine-window bias of the limit sets, $+0.037$ for Koch and $+0.004$ for Sierpiński, is what remains. The error trends across depths describe only the transient, and no convergence rate exists to estimate. Averaged over grid offsets, the Koch prefactor $N_\varepsilon\varepsilon^D$ oscillates log-periodically by about $0.13\%$ and has no limit. On the single anchored grid it varies far more, and whether it converges remains open. A rule that picks the window with the flattest local slopes was no more accurate than the fixed fine window over 22 cases on four fractals. Flat slopes mark a stable regime, which need not be the limiting one. Apart from the window evaluation, these conclusions apply to the two constructions studied here.

## Reproducibility

Run from the repository root with Python 3.10 or later.

~~~bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev]"
python scripts/run_analysis.py
python scripts/extensions.py
python scripts/prefactor.py
python scripts/window_rule_eval.py
python -m pytest
~~~

The first script writes to [results/](results/) and the others to [results/extensions/](results/extensions/). The prefactor script needs shapely, which the `dev` extra installs, and takes a few minutes. Each accepts an alternative `--output` directory.

## Study provenance

The repository supports an International Baccalaureate Mathematics: analysis and approaches HL internal assessment from the May 2026 session.

The repository is distributed under the [MIT licence](LICENSE).
