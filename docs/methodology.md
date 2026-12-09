### Methods

We evaluate the Koch polylines $K_n$ and the unions of filled Sierpiński triangles $S_n$ for $n=1,\ldots,6$ at box sides $\varepsilon_i=2^{-i}$ for $i=1,\ldots,10$. The [mathematical foundations](mathematics.md) define the sets, their limiting dimensions $D$ and the occupancy count $N_\varepsilon(E)$ for a set $E$. The [box-counting script](../scripts/run_analysis.py) calls [FractalExperiment](../src/fractal_dimension/pipeline.py), using the vertices and triangles constructed in [fractals.py](../src/fractal_dimension/fractals.py).

#### Grid definition and box counting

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

A previous independent exact-arithmetic comparison reported agreement for 240 anchored cases (two geometries, six depths, ten dyadic scales and two boundary conventions) and 64 translated cases. The independent counter is absent from this repository. The [test suite](../tests/test_fractal_dimension.py) includes hand counts, frozen counts, distances of non-tied vertices from grid lines for the depths and dyadic scales above, dyadic nesting and Sierpiński stabilisation. The earlier oracle comparison did not cover the full triadic, quarter-octave or higher-depth designs. The CSV label `N_exact` identifies the geometry-based counter within this validation scope.

#### Point sampling

The original investigation counted cells occupied by a scale-dependent cloud. At base density the Koch sampler steps along each segment with maximum spacing $\varepsilon/4$; the Sierpiński sampler uses a Cartesian mesh of spacing $\varepsilon/3$ inside the triangles. For a cloud contained in the geometry, the sampled count $\tilde N_\varepsilon$ satisfies $\tilde N_\varepsilon\le N_\varepsilon$. With $\tilde N_1$ and $\tilde N_2$ denoting sampled counts at base and double density at a fixed scale, `delta_percent` reports $100\lvert\tilde N_2-\tilde N_1\rvert/\tilde N_2$. Two densities can miss the same cells. The deficit against the geometry-based count is $100(N_\varepsilon-\tilde N_1)/N_\varepsilon$.

#### Scale windows and regression

Set $x_k=\ln\varepsilon_k$ and $y_k=\ln N_{\varepsilon_k}(E)$ in a window $W$ of $m$ consecutive scales. The [regression module](../src/fractal_dimension/regression.py) fits an intercept and a slope by ordinary least squares, giving

$$
\hat D_W=-\frac{\sum_{k=1}^{m}(x_k-\bar x)(y_k-\bar y)}
                  {\sum_{k=1}^{m}(x_k-\bar x)^2}.
$$

For $E=K_n$ or $E=S_n$, the signed error is $e_W(n)=\hat D_W-D$, with $D$ the dimension of the corresponding limit. For equally spaced $x_k$, let $s_k=-(y_{k+1}-y_k)/(x_{k+1}-x_k)$ denote the negative secant slope. The weighted-slope identity gives

$$
\hat D_W=\sum_{k=1}^{m-1}\frac{6k(m-k)}{m(m^2-1)}\,s_k .
$$

The five-point weights are $(0.2,0.3,0.3,0.2)$. A window that straddles the crossover averages slopes from different regimes, with greatest weight near its centre.

The full, coarse and fine windows use indices $1$–$10$, $1$–$5$ and $6$–$10$, respectively. Six sliding windows contain five consecutive scales each. Their first and last members coincide with the coarse and fine windows. Sliding summaries use only the six members of that family.

> [!NOTE]
> The counts are deterministic, and the scale windows overlap. $R^2$ and residual summaries describe departures from a fitted line. The retained textbook OLS standard error has no inferential interpretation without a stochastic error model.

| Table                                                                 | Content                                                                                                                                                           |
|-----------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| [counts.csv](../results/counts.csv)                                   | Geometry and sampling counts, natural logarithms, density comparison and deficit, ordered coarse to fine within each geometry and depth                           |
| [regressions.csv](../results/regressions.csv)                         | Window fits, $R^2$, root mean square and maximum absolute residual, signed and absolute errors and relative absolute error $\lvert e_W\rvert/D$                   |
| [local_slopes.csv](../results/local_slopes.csv)                       | Negative secant slopes at logarithmic midpoints, ordered fine to coarse                                                                                           |
| [residuals.csv](../results/residuals.csv)                             | Full-window residuals in decreasing order of box size                                                                                                             |
| [iteration_accuracy.csv](../results/iteration_accuracy.csv)           | Fine-window diagnostics and the range and population standard deviation of the six sliding estimates                                                              |
| [error_trend_descriptive.csv](../results/error_trend_descriptive.csv) | Fits of $\ln\lvert e_W(n)\rvert=\alpha+\beta n$ on non-zero errors for the full, coarse and fine windows, with $\lambda=-\beta/\ln b$ and its leave-one-out range |

Here $b=3$ for Koch and $b=2$ for Sierpiński. The CSV field `iteration` records depth $n$. The log-linear fit describes the original rate model over the observed depths. Its coefficient $\lambda$ is descriptive.

#### Sensitivity and window selection

We further examine crossover scaling, fixed-scale stabilisation, grid placement and window selection. The [sensitivity analysis script](../scripts/extensions.py) writes seven tables and two figures to [results/extensions/](../results/extensions/). The characteristic scale is $\xi=\varepsilon b^n$, the side of a box in units of the smallest construction length.

| Analysis             | Design                                                                                                                                                                                                                                                                                                                                                                                                                                                               |
|----------------------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| E1. Crossover        | Counts at $\varepsilon=2^{-k/4}$, $k=4,\ldots,48$, for $n=1,\ldots,8$ and the deep approximants $K_9$ and $S_{10}$. Octave secants use $[\varepsilon,2\varepsilon]$ and are assigned to $\varepsilon_{\mathrm{mid}}=\sqrt2\,\varepsilon$ and $\xi_{\mathrm{mid}}=b^n\varepsilon_{\mathrm{mid}}$. The spread summary rounds $\ln\xi_{\mathrm{mid}}$ to the nearest 0.1 for both geometries and retains bins with at least three distinct depths among $n=3,\ldots,8$. |
| E2. Stabilisation    | At each dyadic scale specified above, reports the first depth of the constant suffix matching the deepest count. The search spans $n=1,\ldots,9$ for Koch and $n=1,\ldots,10$ for Sierpiński. The field is left blank if the final two counts differ.                                                                                                                                                                                                                |
| E3. Grid and scales  | Compares the anchored fine fit with fits to the per-scale mean and minimum of counts over 16 phases $o/\varepsilon=((u+1/2)/4,(v+1/2)/4)$, $u,v\in\{0,1,2,3\}$. Each single-offset fit holds the relative phase fixed. The table also reports their range and anchored Koch fits on two triadic windows.                                                                                                                                                             |
| E4. Window selection | For $c=1$ and $c=2$, considers dyadic scales with $cb^{-n}\le\varepsilon\le1/4$. It minimises the range of local slopes over contiguous windows of at least five scales, preferring a wider window on an exact tie and then the coarsest starting scale. The known $D$ is used after selection to evaluate error.                                                                                                                                                    |

#### Outputs and reproducibility

The [construction figure](../results/fig_construction.png) shows the occupied boxes at $\varepsilon=1/16$ for depths 1 to 3. The [log–log counts](../results/fig_loglog.png), [local slopes](../results/fig_local_slopes.png) and [full-window residuals](../results/fig_residuals.png) show scaling and departures from linearity. The [window heatmap](../results/fig_window_heatmap.png) and [depth trajectories](../results/fig_error_vs_n.png) track signed error. The [deficit plot](../results/fig_sampling_deficit.png) isolates sampling losses. The sensitivity figures compare [octave secants](../results/extensions/fig_e1_collapse.png) with the derivative of a smoothed area and projected-width model, and show the [normalised counts](../results/extensions/fig_e1_prefactor.png) of the deepest approximants.

The [repository reproduction procedure](../README.md#reproducibility) gives the commands. Neither script uses random draws.
