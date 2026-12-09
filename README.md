### Scale dependence in box-counting dimension estimates

This study measures how the choice of box sizes affects log–log slope estimates for the Koch polylines $K_n$ and filled Sierpiński approximants $S_n$. We count intersected boxes on an anchored dyadic grid at sides $\varepsilon_i=2^{-i}$ for $i=1,\ldots,10$ and depths $n=1,\ldots,6$. We further examine the effects of grid placement, scale spacing and construction depth.

The finite sets have box dimensions $1$ and $2$, respectively. Their limiting fractals have dimensions $D_K=\ln 4/\ln 3$ and $D_S=\ln 3/\ln 2$. The negative fitted slope $\hat D_W$ over a window $W$ measures finite-scale resemblance to the limit. At fixed $n$, refining the grid eventually resolves segments or filled triangles. Increasing $n$ at fixed resolution moves the smallest construction length below the box size, changing which scaling behaviour the fit samples. The [mathematical analysis](docs/mathematics.md) quantifies the dependence on scale and proves Sierpiński count stabilisation.

#### Results

On the five finest dyadic scales, the signed error $\hat D_W-D$ changes from $-0.258$ to $-0.001$ for Koch and from $+0.381$ to $+0.052$ for Sierpiński between depths 1 and 6. All fine-window fits have $R^2\ge 0.997$. At Koch depth 6 the error ranges from $-0.056$ to $-0.022$ over 16 translated grids, under the shifted-grid boundary convention. The near-zero anchored error is specific to its counting setup. On the anchored dyadic fine window, Sierpiński counts equal the limit counts from depth 8, leaving a signed error of $+0.004$. The corresponding Koch experiments use $K_9$ as a proxy. At the finest dyadic scale, the counts for $K_8$ and $K_9$ differ.

Point sampling missed up to 6.5% of occupied Koch boxes and 15.9% of occupied Sierpiński boxes at $\varepsilon\le 2^{-5}$. The [results](docs/results.md) give the window and grid comparisons. The [methodology](docs/methodology.md) specifies the counting conventions, floating-point limitations and output schema.

#### Reproducibility

Run from the repository root with Python 3.10 or later.

~~~bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev]"
python scripts/run_analysis.py
python scripts/extensions.py
python -m pytest
~~~

The scripts write their outputs to [results/](results/) and [results/extensions/](results/extensions/), respectively. Each accepts an alternative `--output` directory.

#### Study provenance

The repository supports an International Baccalaureate Mathematics: analysis and approaches HL internal assessment from the May 2026 session.

The repository is distributed under the [MIT licence](LICENSE).
