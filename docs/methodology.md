# Methods

Counts are computed for the Koch polylines $K_n$ and the unions of filled Sierpiński triangles $S_n$ for $n=1,\ldots,6$ at box sides $\varepsilon_i=2^{-i}$ for $i=1,\ldots,10$. The [mathematical foundations](mathematics.md) define the sets, their limiting dimensions $D$ and the occupancy count $N_\varepsilon(E)$ for a set $E$. The [box-counting script](../scripts/run_analysis.py) calls [FractalExperiment](../src/fractal_dimension/pipeline.py), using the vertices and triangles constructed in [fractals.py](../src/fractal_dimension/fractals.py).

## Grid definition and box counting

An offset $o=(o_x,o_y)$ and side $\varepsilon$ specify the cells

$$
[o_x+i\varepsilon,o_x+(i+1)\varepsilon)\times
[o_y+j\varepsilon,o_y+(j+1)\varepsilon),
\qquad i,j\in\mathbb Z.
$$

On the anchored grid ($o=(0,0)$) the code defaults to `close_unit=True`. At reciprocal-integer scales it includes coordinate 1 in the last column and row of the unit-square tiling. At other scales it uses $\lceil 1/\varepsilon\rceil$ cells per axis, subject to a numerical tolerance. For the anchored dyadic cases the infinite half-open convention gives one additional box, containing $(1,0)$. Shifted grids default to the infinite half-open convention.

The [segment counter](../src/fractal_dimension/boxcount.py) splits each segment at vertical and horizontal grid lines. It collects the cells containing the midpoints of the resulting pieces and the original vertices. The triangle counter tests cells in each triangle's bounding rectangle using the separating-axis theorem. A closed rectangle and a closed triangle intersect if their projections overlap on both coordinate axes and the three triangle edge normals. Both counters deduplicate occupied cell indices.

> [!CAUTION]
> The implementation uses floating-point arithmetic and translates the geometry by $(1,1.618)\times10^{-9}$ grid units to resolve ties towards the upper or right cell. The translation can introduce spurious occupancy at corner incidences. For example, the positive diagonal of the unit square gives seven cells at $\varepsilon=1/4$ under the counter and four under the intended convention.

Two exact methods check the floating-point counters. For Koch, the certificate in [stabilisation.py](../src/fractal_dimension/stabilisation.py) agrees with the segment counter on anchored dyadic, translated, triadic and quarter-octave grids. For Sierpiński, the counter in [exact.py](../src/fractal_dimension/exact.py) clips triangles in exact $\mathbb Q(\sqrt3)$ arithmetic. It matched the triangle counter in all 60 anchored cases ($n\le6$, $i\le10$) and in 96 translated cases. The [test suite](../tests/test_fractal_dimension.py) includes hand counts, frozen counts, distances of non-tied vertices from grid lines for the depths and dyadic scales above, dyadic nesting and Sierpiński stabilisation. It runs a subset of the exact comparisons. The CSV column `N_exact` is the geometry-based floating-point count.

## Point sampling

The point-sampling counts use a scale-dependent cloud. At base density the Koch sampler steps along each segment with maximum spacing $\varepsilon/4$; the Sierpiński sampler uses a Cartesian mesh of spacing $\varepsilon/3$ inside the triangles. For a cloud contained in the geometry, the sampled count $\tilde N_\varepsilon$ satisfies $\tilde N_\varepsilon\le N_\varepsilon$. With $\tilde N_1$ and $\tilde N_2$ denoting sampled counts at base and double density at a fixed scale, `delta_percent` reports $100\lvert\tilde N_2-\tilde N_1\rvert/\tilde N_2$. The deficit against the geometry-based count is $100(N_\varepsilon-\tilde N_1)/N_\varepsilon$.

## Scale windows and regression

Set $x_k=\ln\varepsilon_k$ and $y_k=\ln N_{\varepsilon_k}(E)$ in a window $W$ of $m$ consecutive scales. The [regression module](../src/fractal_dimension/regression.py) fits an intercept and a slope by ordinary least squares, giving

$$
\hat D_W=-\frac{\sum_{k=1}^{m}(x_k-\bar x)(y_k-\bar y)}
                  {\sum_{k=1}^{m}(x_k-\bar x)^2}.
$$

For $E=K_n$ or $E=S_n$, the signed error is $e_W(n)=\hat D_W-D$, with $D$ the dimension of the corresponding limit. For equally spaced $x_k$, let $s_k=-(y_{k+1}-y_k)/(x_{k+1}-x_k)$ denote the negative secant slope. The weighted-slope identity gives

$$
\hat D_W=\sum_{k=1}^{m-1}\frac{6k(m-k)}{m(m^2-1)}\,s_k .
$$

The five-point weights are $(0.2,0.3,0.3,0.2)$.

The full, coarse and fine windows use indices $1$–$10$, $1$–$5$ and $6$–$10$, respectively. Six sliding windows contain five consecutive scales each. Their first and last members coincide with the coarse and fine windows. Sliding summaries use only the six members of that family.

> [!NOTE]
> The counts are deterministic and the windows overlap. The OLS standard error column assumes a stochastic error model that the counts do not have.

| Table                                                                 | Content                                                                                                                                                           |
|-----------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| [counts.csv](../results/counts.csv)                                   | Geometry and sampling counts, natural logarithms, density comparison and deficit, ordered coarse to fine within each geometry and depth                           |
| [regressions.csv](../results/regressions.csv)                         | Window fits, $R^2$, root mean square and maximum absolute residual, signed and absolute errors and relative absolute error $\lvert e_W\rvert/D$                   |
| [local_slopes.csv](../results/local_slopes.csv)                       | Negative secant slopes at logarithmic midpoints, ordered fine to coarse                                                                                           |
| [residuals.csv](../results/residuals.csv)                             | Full-window residuals in decreasing order of box size                                                                                                             |
| [iteration_accuracy.csv](../results/iteration_accuracy.csv)           | Fine-window diagnostics and the range and population standard deviation of the six sliding estimates                                                              |
| [error_trend_descriptive.csv](../results/error_trend_descriptive.csv) | Fits of $\ln\lvert e_W(n)\rvert=\alpha+\beta n$ on non-zero errors for the full, coarse and fine windows, with $\lambda=-\beta/\ln b$ and its leave-one-out range |

Here $b=3$ for Koch and $b=2$ for Sierpiński. The CSV field `iteration` records depth $n$.

## Sensitivity and window selection

The [sensitivity analysis script](../scripts/extensions.py) writes nine tables and two figures for E1–E6, and four further scripts write E7–E10 to [results/extensions/](../results/extensions/). The characteristic scale is $\xi=\varepsilon b^n$, the side of a box in units of the smallest construction length.

| Analysis                   | Design                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           |
|----------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| E1. Crossover              | Counts at $\varepsilon=2^{-k/4}$, $k=4,\ldots,48$, for $n=1,\ldots,8$ and the deep approximants $K_9$ and $S_{10}$. The prefactor figure uses $S_{10}$, which has the counts of $S$ at these scales, and the certified Koch limit counts of E6. Octave secants use $[\varepsilon,2\varepsilon]$ and are assigned to $\varepsilon_{\mathrm{mid}}=\sqrt2\,\varepsilon$ and $\xi_{\mathrm{mid}}=b^n\varepsilon_{\mathrm{mid}}$. The spread summary rounds $\ln\xi_{\mathrm{mid}}$ to the nearest 0.1 for both geometries and retains bins with at least three distinct depths among $n=3,\ldots,8$. |
| E2. Stabilisation          | At each dyadic scale specified above, reports the limit count, a certified depth from which equality holds (Proposition 6.4 for Sierpiński, `certify_koch` for Koch) and the earliest depth $n_0$ from which every count equals the limit. Depths below the certified one are checked by direct exact counts.                                                                                                                                                                                                                                                                                    |
| E3. Grid and scales        | Compares the anchored fine fit with fits to the per-scale mean and minimum of counts over 16 phases $o/\varepsilon=((u+1/2)/4,(v+1/2)/4)$, $u,v\in\{0,1,2,3\}$. Each single-offset fit holds the relative phase fixed. The table also reports their range and anchored Koch fits on two triadic windows.                                                                                                                                                                                                                                                                                         |
| E4. Window selection       | For $c=1$ and $c=2$, considers dyadic scales with $cb^{-n}\le\varepsilon\le1/4$. It minimises the range of local slopes over contiguous windows of at least five scales, preferring a wider window on an exact tie and then the coarsest starting scale. $D$ is used only to compute the error of the selected window.                                                                                                                                                                                                                                                                                |
| E5. Koch limit fits        | Fine-window fits to certified limit counts $N_\varepsilon(K)$ on the anchored grid and the 16 phases of E3.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
| E6. Koch limit counts      | Certified $N_\varepsilon(K)$ and certified depth on anchored dyadic ($i\le13$), triadic ($i\le7$) and quarter-octave ($4\le k\le48$) grids, with $\ln(N_\varepsilon\varepsilon^{D})$.                                                                                                                                                                                                                                                                                                                                                                                                            |
| E7. Prefactor              | Lower and upper bounds for the periodic limit $G$ of Proposition 8.1 at 24 phases, using $K_8$ vertices and witness triangles at $\varepsilon_0 3^{-u}$ with $\varepsilon_0=0.06$. A second table repeats the two extreme phases with $K_9$ and with the half-period formula of Proposition 8.3.                                                                                                                                                                                                                                                                                                 |
| E8. Window rule evaluation | Errors of the E4 rule ($c=1,2$) and of the coarse, fine and full windows for Koch and Sierpiński ($n\le10$), Cantor dust and the Vicsek fractal ($n\le8$). Square counts use exact integer arithmetic.                                                                                                                                                                                                                                                                                                                                                                                           |
| E9. Anchored prefactor     | Certified anchored dyadic counts for $i\le15$, their log prefactor and the band of $\ln G$ at the same phase. For $6\le i\le12$, certified counts on three families of 32 seeded translated grids: random, a grid line along $y=0$, and grid lines through $x=0$. Exact counts of cells meeting the middle-thirds Cantor set $K\cap\{y=0\}$ for the same $i$.                                                                                                                                                                                                                                                                                                                                |
| E10. Quadrant avoidance    | For word lengths $L=2,\ldots,8$, the number of words not dominated in each of the 12 cone orientations and the Collatz–Wielandt bound on the spectral radius of the sliding-window graph (Proposition 6.11), and the shortest cycle through an edge breaking both boundary rules with a check of its periodic points (Lemma 6.12, Proposition 6.13).                                                                                                                                                                                                                                                                                                                                                                                     |

## Outputs and reproducibility

Figures: [construction](../results/fig_construction.png) (occupied boxes at $\varepsilon=1/16$, $n=1,2,3$), [log–log counts](../results/fig_loglog.png), [local slopes](../results/fig_local_slopes.png), [full-window residuals](../results/fig_residuals.png), [window heatmap](../results/fig_window_heatmap.png), [error by depth](../results/fig_error_vs_n.png), [sampling deficit](../results/fig_sampling_deficit.png), [octave secants](../results/extensions/fig_e1_collapse.png), [normalised counts](../results/extensions/fig_e1_prefactor.png), [prefactor bounds](../results/extensions/fig_e7_prefactor.png), [anchored prefactor](../results/extensions/fig_e9_anchored_prefactor.png) and [quadrant avoidance](../results/extensions/fig_e10_quadrant_avoidance.png).

Commands are in the [README](../README.md#reproducibility). The anchored-prefactor script draws grid offsets from a seeded generator; the other scripts use no random draws.
