### Results

Let $K_n$ and $S_n$ denote the Koch and Sierpiński approximants at depth $n$. The reference dimensions are $D_K=\ln 4/\ln 3\approx1.2619$ for the Koch curve and $D_S=\ln 3/\ln 2\approx1.5850$ for the Sierpiński triangle. For a scale window $W$, $\hat D_W$ is the negative least-squares slope of log count against log box size, and $e_W(n)=\hat D_W-D$ is its signed error relative to the limiting fractal. The principal results use occupied-box counts $N_\varepsilon$ computed from the segment and triangle geometry on the anchored dyadic grid with unit-square closure. [Mathematical definitions and proofs](mathematics.md) · [Computational methods](methodology.md)

#### Scale-window dependence

The fine window uses $\varepsilon=2^{-i}$ for $i=6,\ldots,10$. At small $n$, its boxes resolve the polyline segments of the Koch approximant and the filled triangles of the Sierpiński approximant, giving slopes near their respective dimensions of 1 and 2. Increasing $n$ reduces the smallest feature size relative to the fixed window, and the slopes move towards the corresponding fractal dimensions over the six depths. [Iteration summary](../results/iteration_accuracy.csv)

| $n$ | Koch $\hat D_W$ | Koch $e_W$ | Sierpiński $\hat D_W$ | Sierpiński $e_W$ |
|----:|----------------:|-----------:|----------------------:|-----------------:|
|   1 |           1.004 |     −0.258 |                 1.966 |           +0.381 |
|   2 |           1.015 |     −0.247 |                 1.930 |           +0.345 |
|   3 |           1.026 |     −0.236 |                 1.868 |           +0.283 |
|   4 |           1.077 |     −0.185 |                 1.790 |           +0.205 |
|   5 |           1.166 |     −0.096 |                 1.704 |           +0.119 |
|   6 |           1.261 |     −0.001 |                 1.637 |           +0.052 |

At $n=6$, the six consecutive five-scale windows give $\hat D_W$ from $1.261$ to $1.340$ for Koch and from $1.603$ to $1.637$ for Sierpiński. For Koch, the full window already gives a positive error at $n=6$ while the fine window gives a negative one. Every fine-window fit has $R^2\ge0.997$. In particular, for $K_1$, $R^2=0.999999$ at a relative error of $20.5\%$. The coefficient of determination measures agreement with the fitted line. Both Euclidean scaling and fractal scaling can produce nearly linear log–log relations. [Window regressions](../results/regressions.csv) · [Sliding-window errors](../results/fig_window_heatmap.png)

| Approximant | Full error ($i=1,\ldots,10$) | Coarse error ($i=1,\ldots,5$) | Fine error ($i=6,\ldots,10$) |
|-------------|-----------------------------:|------------------------------:|-----------------------------:|
| $K_1$       |                       −0.220 |                        −0.133 |                       −0.258 |
| $K_6$       |                       +0.035 |                        +0.078 |                       −0.001 |
| $S_1$       |                       +0.245 |                        +0.082 |                       +0.381 |
| $S_6$       |                       +0.036 |                        +0.033 |                       +0.052 |

#### Sampling deficit

The original sampling scheme can miss boxes with short segment intersections or triangles containing no lattice point. Relative to the geometric counts, the largest deficits at $\varepsilon\le2^{-5}$ were $6.5\%$ for Koch ($n=3$, $\varepsilon=2^{-8}$) and $15.9\%$ for Sierpiński ($n=6$, $\varepsilon=2^{-6}$). Over all scales, the maxima were $16.7\%$ for Koch (5 of 6 boxes at $n=1,2$ and $\varepsilon=1/4$) and $50\%$ for Sierpiński (2 of 4 boxes at $n=6$ and $\varepsilon=1/2$). Relative to the fine-window estimates at commit `e6b2434`, the combined change from replacing sample counts and closing the unit square reached $+0.021$ for Koch and $-0.052$ for Sierpiński. A logarithmic count correction that covaries with log box size changes the fitted slope. [Count comparison](../results/counts.csv) · [Corrected fine-window estimates](../results/iteration_accuracy.csv)

#### Error by construction depth

For an approximant $E_n$ of a fractal $E$, the fixed-window error decomposes as

$$
e_W(n)=[\hat D_W(E)-D]+[\hat D_W(E_n)-\hat D_W(E)].
$$

For Sierpiński, the stabilisation proposition gives equality of anchored dyadic counts at every scale in the fine window once $n\ge8$. The resulting error is approximately $+0.004$. For Koch, the anchored fine-window error changes from $-0.096$ at $n=5$ to $-0.001$ at $n=6$ and $+0.036$ at $n=9$. The count for $K_9$ remains a proxy for the limiting Koch count. [Stabilisation proof](mathematics.md#sierpiński-stabilisation) · [Iteration summary](../results/iteration_accuracy.csv) · [Deep-approximant fits](../results/extensions/e3_scales_and_offsets.csv)

The original assessment fitted an exponential relation to the absolute error. The descriptive fit $\ln\lvert e_W(n)\rvert=\alpha+\beta n$ over $n=1,\ldots,6$ gives $\lambda=-\beta/\ln b$, where $b=3$ for Koch and $b=2$ for Sierpiński. The Koch fine-window fit yields $\lambda=0.87$ ($R^2=0.56$), with a range of $0.21$–$1.18$ on omitting one depth at a time. The Koch coarse-window fit yields $\lambda=-0.03$. The Sierpiński fine-window value is $0.56$, with a deletion range of $0.41$–$0.67$. The Koch absolute error grows from about $0.001$ at $n=6$ to $0.036$ at $n=9$, and the Sierpiński error stabilises above zero. The dependence on the window and on individual depths further limits the descriptive fit. These calculations give no asymptotic convergence rate. [Descriptive trend fits](../results/error_trend_descriptive.csv)

#### Crossover scaling

We further compare octave secants $\ln(N_{\varepsilon}/N_{2\varepsilon})/\ln 2$ on the grid $\varepsilon=2^{-k/4}$. Each secant is located at the geometric midpoint of its two scales. Write $\xi$ for box size in units of the smallest feature length $b^{-n}$, using the midpoint box size for the secants. The table gives the median and maximum within-bin spread of the slopes over $n=3,\ldots,8$. Bins group midpoint values of $\ln\xi$ rounded to one decimal place and contain at least three distinct depths. [Octave secants](../results/extensions/e1_local_slopes.csv) · [Within-bin spreads](../results/extensions/e1_collapse_spread.csv)

| Bin centre in $\ln\xi$ | Sierpiński median (maximum) | Koch median (maximum) |
|------------------------|----------------------------:|----------------------:|
| $(-\infty,-2.3)$       |               0.005 (0.027) |                     — |
| $[-2.3,-1)$            |               0.018 (0.047) |         0.025 (0.042) |
| $[-1,0)$               |               0.055 (0.078) |         0.096 (0.193) |
| $[0,\infty)$           |               0.073 (0.128) |         0.128 (0.415) |

Sierpiński slopes align most closely at small $\xi$. The Koch table contains no eligible bins below $-2.3$ and only two between $-2.3$ and $-1$. The increase in spread towards and above $\xi=1$ limits the range over which a single function of $\xi$ describes the observations. Once counts agree with those of the limiting set, their scale dependence is governed by the absolute box size and its alignment with the geometry. Rotations of Koch subarcs and the non-matching triadic construction and dyadic grid supply additional sources of variation.

![Octave slopes against absolute and relative box size. Relative scaling brings the Sierpiński curves together at small box sizes, while the Koch curves remain more dispersed near the crossover.](../results/extensions/fig_e1_collapse.png)

The orange curve gives the logarithmic derivative of the area and projected-width count model. Evaluated at the Sierpiński secant midpoints, it differs from the secants by a median absolute amount of $0.005$ for $\ln\xi<-2.3$, $0.089$ for $-2.3\le\ln\xi<-1$ and $0.321$ for $-1\le\ln\xi<0$. The local model omits the constant contribution of each triangle and double-counts boxes shared by neighbouring triangles. Both effects matter more near the crossover.

For $S_{10}$ at the last three dyadic scales ($i=10,11,12$), the normalised counts $N_{2^{-i}}3^{-i}$ all round to $1.489$. This subsequence omits the intervening quarter-octave scales. For $K_9$, the log normalised count $\ln(N_{\varepsilon}\varepsilon^{D_K})$ fluctuates and increases by $0.344$ from $\varepsilon=1/2$ to $2^{-12}$. The sampled variation leaves an asymptotic prefactor limit and any fixed-grid oscillation period undetermined. [Dense counts](../results/extensions/e1_dense_counts.csv) · [Normalised counts](../results/extensions/fig_e1_prefactor.png)

#### Grid-offset sensitivity

We further compare the anchored fine-window fit with 16 fixed relative phases on translated grids. The mean-count fit averages counts at each scale before taking logarithms. The range uses separate fits at each phase. The anchored and translated grids use different endpoint conventions, so the comparison includes both translation and boundary treatment. [Offset and scale fits](../results/extensions/e3_scales_and_offsets.csv)

| Approximant | Anchored $\hat D_W$ | Mean-count $\hat D_W$ | Range of translated fits |
|-------------|--------------------:|----------------------:|-------------------------:|
| $K_6$       |               1.261 |                 1.216 |              1.206–1.240 |
| $K_9$       |               1.298 |                 1.255 |              1.245–1.276 |
| $S_6$       |               1.637 |                 1.632 |              1.622–1.639 |
| $S_{10}$    |               1.589 |                 1.584 |              1.574–1.592 |

All 16 translated fits for $K_6$ underestimate $D_K$, with errors from $-0.056$ to $-0.022$. At $K_9$ the error is $+0.036$ on the anchored grid and $-0.007$ for the mean-count fit. The translated fits have a narrower range for Sierpiński in these comparisons. These ranges describe the chosen phases. Triadic scales leave a discrepancy for Koch even at $n=9$, giving slopes of $1.284$ for $i=4,\ldots,6$ and $1.319$ for $i=2,\ldots,6$ with $\varepsilon=3^{-i}$. The corresponding $n=6$ values are $1.212$ and $1.291$.

#### Fixed-scale count stabilisation

We further record the earliest depth of a run of counts equal to the corresponding deep-approximant count through the largest computed $n$. For Sierpiński at $\varepsilon=2^{-i}$ and $i=3,\ldots,10$, the earliest reported equality occurs at $n=i-2$, or $\xi=1/4$. The mathematical bound guarantees equality with the limit from those depths. For Koch, using $K_9$ for comparison, the earliest matching depths are $1,1,2,3,5,5,7,7,8$ for $i=1,\ldots,9$, with $\xi$ as large as $17.09$. At $i=10$, $K_8$ meets 7,384 boxes and $K_9$ meets 7,398. The observed matches leave stabilisation beyond the computed depths open. [Stabilisation table](../results/extensions/e2_stabilisation.csv) · [Dense counts](../results/extensions/e1_dense_counts.csv)

#### Scale-window selection

We further select a window by minimising the range of its adjacent-scale slopes using construction size and counts. For $c=1$, the admissible scales permit estimates for Koch at $n=4,5,6$ and Sierpiński at $n=6$. Raising the admissible lower scale to $2b^{-n}$ ($c=2$) leaves only the Koch cases $n=5,6$. The reported band spans the local slopes and contains the fitted dimension estimate by the weighted-slope identity. Its width measures variation across scales within that window. [Selection method](methodology.md) · [Window rule at $c=1$](../results/extensions/e4_window_rule_c1.csv) · [Window rule at $c=2$](../results/extensions/e4_window_rule_c2.csv)

| Approximant | $\hat D_W$ at $c=1$ | Local-slope band | Signed error |
|-------------|--------------------:|-----------------:|-------------:|
| $K_4$       |               1.271 |      1.155–1.459 |       +0.009 |
| $K_5$       |               1.294 |      1.152–1.492 |       +0.032 |
| $K_6$       |               1.283 |      1.152–1.422 |       +0.022 |
| $S_6$       |               1.627 |      1.585–1.663 |       +0.042 |
