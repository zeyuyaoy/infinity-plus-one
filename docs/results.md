# Results

Let $K_n$ and $S_n$ denote the Koch and Sierpiński approximants at depth $n$. The reference dimensions are $D_K=\ln 4/\ln 3\approx1.2619$ for the Koch curve and $D_S=\ln 3/\ln 2\approx1.5850$ for the Sierpiński triangle. For a scale window $W$, $\hat D_W$ is the negative least-squares slope of log count against log box size, and $e_W(n)=\hat D_W-D$ is its signed error relative to the limiting fractal. The principal results use occupied-box counts $N_\varepsilon$ computed from the segment and triangle geometry on the anchored dyadic grid with unit-square closure. The [definitions and proofs](mathematics.md) and the [computational methods](methodology.md) are documented separately.

## Scale-window dependence

The fine window uses $\varepsilon=2^{-i}$ for $i=6,\ldots,10$. At small $n$, its boxes resolve the polyline segments of the Koch approximant and the filled triangles of the Sierpiński approximant, giving slopes near their respective dimensions of 1 and 2. Increasing $n$ reduces the smallest feature size relative to the fixed window, and the [fine-window slopes](../results/iteration_accuracy.csv) move towards the corresponding fractal dimensions over the six depths.

| $n$ | Koch $\hat D_W$ | Koch $e_W$ | Sierpiński $\hat D_W$ | Sierpiński $e_W$ |
|----:|----------------:|-----------:|----------------------:|-----------------:|
|   1 |           1.004 |     −0.258 |                 1.966 |           +0.381 |
|   2 |           1.015 |     −0.247 |                 1.930 |           +0.345 |
|   3 |           1.026 |     −0.236 |                 1.868 |           +0.283 |
|   4 |           1.077 |     −0.185 |                 1.790 |           +0.205 |
|   5 |           1.166 |     −0.096 |                 1.704 |           +0.119 |
|   6 |           1.261 |     −0.001 |                 1.637 |           +0.052 |

At $n=6$, the six consecutive five-scale windows (see the [window regressions](../results/regressions.csv) and the [sliding-window errors](../results/fig_window_heatmap.png)) give $\hat D_W$ from $1.261$ to $1.340$ for Koch and from $1.603$ to $1.637$ for Sierpiński. For Koch, the full window already gives a positive error at $n=6$ while the fine window gives a negative one. Every fine-window fit has $R^2\ge0.997$. In particular, for $K_1$, $R^2=0.999999$ at a relative error of $20.5\%$. The coefficient of determination measures agreement with the fitted line. Both Euclidean scaling and fractal scaling can produce nearly linear log–log relations.

| Approximant | Full error ($i=1,\ldots,10$) | Coarse error ($i=1,\ldots,5$) | Fine error ($i=6,\ldots,10$) |
|-------------|-----------------------------:|------------------------------:|-----------------------------:|
| $K_1$       |                       −0.220 |                        −0.133 |                       −0.258 |
| $K_6$       |                       +0.035 |                        +0.078 |                       −0.001 |
| $S_1$       |                       +0.245 |                        +0.082 |                       +0.381 |
| $S_6$       |                       +0.036 |                        +0.033 |                       +0.052 |

## Sampling deficit

The original sampling scheme can miss boxes with short segment intersections or triangles containing no lattice point. Relative to the geometric counts in [counts.csv](../results/counts.csv), the largest deficits at $\varepsilon\le2^{-5}$ were $6.5\%$ for Koch ($n=3$, $\varepsilon=2^{-8}$) and $15.9\%$ for Sierpiński ($n=6$, $\varepsilon=2^{-6}$). Over all scales, the maxima were $16.7\%$ for Koch (5 of 6 boxes at $n=1,2$ and $\varepsilon=1/4$) and $50\%$ for Sierpiński (2 of 4 boxes at $n=6$ and $\varepsilon=1/2$). Relative to the fine-window estimates at commit `e6b2434`, the combined change (see the [corrected fine-window estimates](../results/iteration_accuracy.csv)) from replacing sample counts and closing the unit square reached $+0.021$ for Koch and $-0.052$ for Sierpiński. A logarithmic count correction that covaries with log box size changes the fitted slope.

## Error by construction depth

For an approximant $E_n$ of a fractal $E$, the fixed-window error decomposes as

$$
e_W(n)=[\hat D_W(E)-D]+[\hat D_W(E_n)-\hat D_W(E)].
$$

For Sierpiński, the [stabilisation proposition](mathematics.md#sierpiński-stabilisation) gives equality of anchored dyadic counts at every scale in the fine window once $n\ge8$. The resulting error is approximately $+0.004$. For Koch, the anchored fine-window error ([iteration summary](../results/iteration_accuracy.csv)) changes from $-0.096$ at $n=5$ to $-0.001$ at $n=6$. Propositions 6.6 and 6.7 give exact limit counts on this window and equality from $n=10$. The limit error is $+0.037$, so the Koch error is eventually constant at that value.

The original assessment fitted an exponential relation to the absolute error. The [descriptive fit](../results/error_trend_descriptive.csv) $\ln\lvert e_W(n)\rvert=\alpha+\beta n$ over $n=1,\ldots,6$ gives $\lambda=-\beta/\ln b$, where $b=3$ for Koch and $b=2$ for Sierpiński. The Koch fine-window fit yields $\lambda=0.87$ ($R^2=0.56$), with a range of $0.21$–$1.18$ on omitting one depth at a time. The Koch coarse-window fit yields $\lambda=-0.03$. The Sierpiński fine-window value is $0.56$, with a deletion range of $0.41$–$0.67$. The Koch absolute error grows from about $0.001$ at $n=6$ to its limit value $0.037$, and the Sierpiński error stabilises at $+0.004$. Both errors are exactly constant from $n=10$ and $n=8$, respectively. The dependence on the window and on individual depths further limits the descriptive fit. An error that becomes exactly constant at finite depth has no asymptotic convergence rate, so the fitted $\lambda$ describes only the transient.

## Crossover scaling

We further compare [octave secants](../results/extensions/e1_local_slopes.csv) $\ln(N_{\varepsilon}/N_{2\varepsilon})/\ln 2$ on the grid $\varepsilon=2^{-k/4}$. Each secant is located at the geometric midpoint of its two scales. Write $\xi$ for box size in units of the smallest feature length $b^{-n}$, using the midpoint box size for the secants. The table gives the median and maximum [within-bin spread](../results/extensions/e1_collapse_spread.csv) of the slopes over $n=3,\ldots,8$. Bins group midpoint values of $\ln\xi$ rounded to one decimal place and contain at least three distinct depths.

| Bin centre in $\ln\xi$ | Sierpiński median (maximum) | Koch median (maximum) |
|------------------------|----------------------------:|----------------------:|
| $(-\infty,-2.3)$       |               0.005 (0.027) |                     — |
| $[-2.3,-1)$            |               0.018 (0.047) |         0.025 (0.042) |
| $[-1,0)$               |               0.055 (0.078) |         0.096 (0.193) |
| $[0,\infty)$           |               0.073 (0.128) |         0.128 (0.415) |

Sierpiński slopes align most closely at small $\xi$. The Koch table contains no eligible bins below $-2.3$ and only two between $-2.3$ and $-1$. The increase in spread towards and above $\xi=1$ limits the range over which a single function of $\xi$ describes the observations. Once counts agree with those of the limiting set, their scale dependence is governed by the absolute box size and its alignment with the geometry. Rotations of Koch subarcs and the non-matching triadic construction and dyadic grid supply additional sources of variation.

![Octave slopes against absolute and relative box size. Relative scaling brings the Sierpiński curves together at small box sizes, while the Koch curves remain more dispersed near the crossover.](../results/extensions/fig_e1_collapse.png)

The orange curve gives the logarithmic derivative of the area and projected-width count model. Evaluated at the Sierpiński secant midpoints, it differs from the secants by a median absolute amount of $0.005$ for $\ln\xi<-2.3$, $0.089$ for $-2.3\le\ln\xi<-1$ and $0.321$ for $-1\le\ln\xi<0$. The local model omits the constant contribution of each triangle and double-counts boxes shared by neighbouring triangles. Both effects matter more near the crossover.

For $S_{10}$ at the last three dyadic scales ($i=10,11,12$), the [normalised counts](../results/extensions/fig_e1_prefactor.png) $N_{2^{-i}}3^{-i}$, computed from the [dense counts](../results/extensions/e1_dense_counts.csv), all round to $1.489$. By Proposition 6.4, $S_{10}$ has the counts of $S$ at every one of these scales. For Koch the figure uses [certified limit counts](../results/extensions/e6_koch_limit_counts.csv) on the quarter-octave grid. The log normalised count $\ln(N_{\varepsilon}(K)\varepsilon^{D_K})$ fluctuates and increases by $0.348$ from $\varepsilon=1/2$ to $2^{-12}$.

## Prefactor oscillation

Proposition 8.1 shows that the offset-averaged prefactor $\tilde N_\varepsilon(K)\varepsilon^{D}$ approaches a function $G(-\ln\varepsilon)$ of period $\ln3$, and Proposition 8.3 shows that the period is in fact $\tfrac12\ln3$. The [certified bounds](../results/extensions/e7_prefactor.csv) place $G$ between $1.1849$ and $1.1865$ and show that it is not constant (Proposition 8.2). The averaged prefactor therefore oscillates log-periodically with a relative amplitude of about $0.13\%$ and has no limit. A recomputation with $K_9$ at the two extreme phases confirms the separation, with bounds at most $2.2\times10^{-5}$ wide.

The anchored grid behaves differently. Over $i=1,\ldots,13$, $\ln(N_{2^{-i}}(K)2^{-iD})$ ranges from $-0.182$ to $0.194$, whereas $\ln G$ stays between $0.1697$ and $0.1710$. For $i=10,\ldots,13$ the anchored values lie between $0.163$ and $0.169$, slightly below that band. This [comparison figure](../results/extensions/fig_e7_prefactor.png) shows that a single fixed grid adds placement effects far larger than the intrinsic oscillation. Through $i=15$ the anchored value minus $\ln G$ does not decrease. It is $-0.001$ at $i=11$, $-0.013$ at $i=14$ and $-0.001$ at $i=15$. Whether the anchored prefactor converges remains open. The [prefactor section of the mathematics](mathematics.md#prefactor-oscillation) explains what a proof would need.

## Grid-offset sensitivity

We further compare the anchored fine-window fit with 16 fixed relative phases ([offset and scale fits](../results/extensions/e3_scales_and_offsets.csv)) on translated grids. The mean-count fit averages counts at each scale before taking logarithms. The range uses separate fits at each phase. The anchored and translated grids use different endpoint conventions, so the comparison includes both translation and boundary treatment.

| Approximant | Anchored $\hat D_W$ | Mean-count $\hat D_W$ | Range of translated fits |
|-------------|--------------------:|----------------------:|-------------------------:|
| $K_6$       |               1.261 |                 1.216 |              1.206–1.240 |
| $K$ (certified) |           1.298 |                 1.255 |              1.245–1.276 |
| $S_6$       |               1.637 |                 1.632 |              1.622–1.639 |
| $S_{10}$    |               1.589 |                 1.584 |              1.574–1.592 |

All 16 translated fits for $K_6$ underestimate $D_K$, with errors from $-0.056$ to $-0.022$. For the limit curve the [certified counts](../results/extensions/e5_koch_limit_fits.csv) give $+0.037$ on the anchored grid and $-0.007$ for the mean-count fit, with translated fits from $-0.016$ to $+0.015$. The former proxy $K_9$ gave the same values to three decimals. The translated fits have a narrower range for Sierpiński in these comparisons. These ranges describe the chosen phases. Triadic scales leave a discrepancy for the limit curve itself, with [certified triadic counts](../results/extensions/e5_koch_limit_fits.csv) giving slopes of $1.284$ for $i=4,\ldots,6$ and $1.319$ for $i=2,\ldots,6$ with $\varepsilon=3^{-i}$. The corresponding $n=6$ values are $1.212$ and $1.291$.

## Fixed-scale count stabilisation

We further record, in the [stabilisation table](../results/extensions/e2_stabilisation.csv), the earliest depth $n_0$ from which every count equals the limit count. For Sierpiński at $\varepsilon=2^{-i}$ and $i=3,\ldots,10$, the earliest reported equality occurs at $n=i-2$, or $\xi=1/4$. Proposition 6.4 guarantees equality with the limit from those depths. For Koch, Proposition 6.7 gives $n_0=1,1,2,3,5,5,7,7,8,10$ for $i=1,\ldots,10$, with $\xi$ as large as $57.7$. At $i=10$, $K_9$ meets 7,398 boxes and the limit curve meets 7,402, so the former proxy was four boxes short there. The Koch threshold in $\xi$ is irregular, unlike the constant $\xi=1/4$ for Sierpiński. The pipeline certifies the limit counts down to $i=13$ ($102{,}062$ boxes). One-off runs outside the pipeline gave $243{,}386$ at $i=14$ and $590{,}848$ at $i=15$; each finer scale costs about four times as much.

## Scale-window selection

We further select a window ([selection method](methodology.md)) by minimising the range of its adjacent-scale slopes using construction size and counts. For $c=1$ ([window-rule table](../results/extensions/e4_window_rule_c1.csv)), the admissible scales permit estimates for Koch at $n=4,5,6$ and Sierpiński at $n=6$. Raising the admissible lower scale to $2b^{-n}$ ($c=2$, [window-rule table](../results/extensions/e4_window_rule_c2.csv)) leaves only the Koch cases $n=5,6$. The reported band spans the local slopes and contains the fitted dimension estimate by the weighted-slope identity. Its width measures variation across scales within that window.

| Approximant | $\hat D_W$ at $c=1$ | Local-slope band | Signed error |
|-------------|--------------------:|-----------------:|-------------:|
| $K_4$       |               1.271 |      1.155–1.459 |       +0.009 |
| $K_5$       |               1.294 |      1.152–1.492 |       +0.032 |
| $K_6$       |               1.283 |      1.152–1.422 |       +0.022 |
| $S_6$       |               1.627 |      1.585–1.663 |       +0.042 |

The [wider evaluation](../results/extensions/e8_window_rule_eval.csv) applies the same rule to Koch and Sierpiński for $n=1,\ldots,10$, and to two square fractals with known dimension for $n=1,\ldots,8$. These are the Cantor dust of four corner squares ($D=\ln4/\ln3$) and the Vicsek fractal ($D=\ln5/\ln3$). With $c=1$ the rule applies in 22 cases. Compared with the fixed fine window, it gives a smaller absolute error in 5 cases, the same in 7 and a larger one in 10. The median absolute errors are $0.036$ for the rule, $0.025$ for the fine window, $0.048$ for the full window and $0.078$ for the coarse window.

| Fractal     | Cases | Rule median $\lvert e\rvert$ | Fine-window median $\lvert e\rvert$ |
|-------------|------:|-----------------------------:|------------------------------------:|
| Koch        |     7 |                        0.033 |                               0.036 |
| Sierpiński  |     5 |                        0.018 |                               0.004 |
| Cantor dust |     5 |                        0.144 |                               0.022 |
| Vicsek      |     5 |                        0.120 |                               0.001 |

The smallest-range criterion therefore does not identify the most accurate window on these examples. It beats the full window in 13 of the 22 cases but not the fine window. Flat local slopes indicate a stable scaling regime, which need not be the regime of the limiting set.
