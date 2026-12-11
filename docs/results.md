# Results

## Scale-window dependence

Fine window $\varepsilon=2^{-i}$, $i=6,\ldots,10$ ([fine-window slopes](../results/iteration_accuracy.csv)):

| $n$ | Koch $\hat D_W$ | Koch $e_W$ | Sierpiński $\hat D_W$ | Sierpiński $e_W$ |
|----:|----------------:|-----------:|----------------------:|-----------------:|
|   1 |           1.004 |     $-0.258$ |                 1.966 |           $+0.381$ |
|   2 |           1.015 |     $-0.247$ |                 1.930 |           $+0.345$ |
|   3 |           1.026 |     $-0.236$ |                 1.868 |           $+0.283$ |
|   4 |           1.077 |     $-0.185$ |                 1.790 |           $+0.205$ |
|   5 |           1.166 |     $-0.096$ |                 1.704 |           $+0.119$ |
|   6 |           1.261 |     $-0.001$ |                 1.637 |           $+0.052$ |

At $n=6$ the six five-scale sliding windows ([window regressions](../results/regressions.csv), [sliding-window errors](../results/fig_window_heatmap.png)) give $\hat D_W\in[1.261,1.340]$ for Koch and $[1.603,1.637]$ for Sierpiński. Every fine-window fit has $R^2\ge0.997$; for $K_1$, $R^2=0.999999$ and the relative error is $20.5\%$.

| Approximant | Full error ($i=1,\ldots,10$) | Coarse error ($i=1,\ldots,5$) | Fine error ($i=6,\ldots,10$) |
|-------------|-----------------------------:|------------------------------:|-----------------------------:|
| $K_1$       |                       $-0.220$ |                        $-0.133$ |                       $-0.258$ |
| $K_6$       |                       $+0.035$ |                        $+0.078$ |                       $-0.001$ |
| $S_1$       |                       $+0.245$ |                        $+0.082$ |                       $+0.381$ |
| $S_6$       |                       $+0.036$ |                        $+0.033$ |                       $+0.052$ |

## Sampling deficit

Against the geometric counts in [counts.csv](../results/counts.csv), point sampling missed at most $6.5\%$ of Koch boxes ($n=3$, $\varepsilon=2^{-8}$) and $15.9\%$ of Sierpiński boxes ($n=6$, $\varepsilon=2^{-6}$) at $\varepsilon\le2^{-5}$. Over all scales the maxima are $16.7\%$ for Koch (5 of 6 boxes, $n=1,2$, $\varepsilon=1/4$) and $50\%$ for Sierpiński (2 of 4 boxes, $n=6$, $\varepsilon=1/2$). Relative to the fine-window estimates at commit `e6b2434`, replacing sample counts and closing the unit square changed $\hat D_W$ by at most $+0.021$ for Koch and $-0.052$ for Sierpiński ([corrected estimates](../results/iteration_accuracy.csv)).

## Error by construction depth

$$
e_W(n)=[\hat D_W(E)-D]+[\hat D_W(E_n)-\hat D_W(E)].
$$

On the fine window the second term is $0$ for $S_n$ with $n\ge8$ (Proposition 6.4) and for $K_n$ with $n\ge10$ (Propositions 6.6 and 6.7). The limit errors are $+0.004$ for $S$ and $+0.037$ for $K$.

The [descriptive fit](../results/error_trend_descriptive.csv) $\ln\lvert e_W(n)\rvert=\alpha+\beta n$, $n=1,\ldots,6$, with $\lambda=-\beta/\ln b$ ($b=3$ Koch, $b=2$ Sierpiński):

| Fit | $\lambda$ | Leave-one-out range |
|-----|----------:|--------------------:|
| Koch fine ($R^2=0.56$) | 0.87 | 0.21–1.18 |
| Koch coarse | $-0.03$ | |
| Sierpiński fine | 0.56 | 0.41–0.67 |

## Crossover scaling

[Octave secants](../results/extensions/e1_local_slopes.csv) $\ln(N_{\varepsilon}/N_{2\varepsilon})/\ln 2$ on $\varepsilon=2^{-k/4}$, placed at the geometric midpoint, with $\xi=\varepsilon b^n$. Median and maximum [within-bin spread](../results/extensions/e1_collapse_spread.csv) over $n=3,\ldots,8$, for bins of $\ln\xi$ rounded to $0.1$ that contain at least three depths:

| Bin centre in $\ln\xi$ | Sierpiński median (maximum) | Koch median (maximum) |
|------------------------|----------------------------:|----------------------:|
| $(-\infty,-2.3)$       |               0.005 (0.027) |                     — |
| $[-2.3,-1)$            |               0.018 (0.047) |         0.025 (0.042) |
| $[-1,0)$               |               0.055 (0.078) |         0.096 (0.193) |
| $[0,\infty)$           |               0.073 (0.128) |         0.128 (0.415) |

![Octave slopes against absolute and relative box size, with the derivative of the triangle-count model.](../results/extensions/fig_e1_collapse.png)

The derivative $D_{\mathrm{model}}$ of the triangle-count model differs from the Sierpiński secants by a median absolute $0.005$ for $\ln\xi<-2.3$, $0.089$ for $-2.3\le\ln\xi<-1$ and $0.321$ for $-1\le\ln\xi<0$.

For $S_{10}$ at $i=10,11,12$ the [normalised counts](../results/extensions/fig_e1_prefactor.png) $N_{2^{-i}}3^{-i}$ ([dense counts](../results/extensions/e1_dense_counts.csv)) all round to $1.489$; by Proposition 6.4 these are counts of $S$. For $K$ on the quarter-octave grid ([certified counts](../results/extensions/e6_koch_limit_counts.csv)), $\ln(N_{\varepsilon}(K)\varepsilon^{D_K})$ increases by $0.348$ from $\varepsilon=1/2$ to $2^{-12}$.

## Prefactor oscillation

[Bounds on $G$](../results/extensions/e7_prefactor.csv) (Propositions 8.1–8.3): over 24 phases $G\in[1.1849,1.1865]$; at $t=0.754$, $G\le1.18506$; at $t=1.074$, $G\ge1.18636$. With $K_9$ ([prefactor checks](../results/extensions/e7_prefactor_checks.csv)) these become $1.185054$ and $1.186428$, with band widths at most $2.2\times10^{-5}$. The relative amplitude of $G$ is about $0.13\%$.

![Left: bounds on G over one period. Right: anchored dyadic log prefactor of K against the range of ln G.](../results/extensions/fig_e7_prefactor.png)

### Anchored grid

Certified anchored dyadic counts ([anchored-prefactor table](../results/extensions/e9_anchored_prefactor.csv)) and means of $\ln(N_\varepsilon(K)\varepsilon^{D})$ over three families of 32 translated grids ([offset families](../results/extensions/e9_offset_families.csv)): random offsets, a grid line along $y=0$, and grid lines through $x=0$.

![Left: log prefactor by grid placement against the band of ln G. Right: alignment shifts relative to random offsets.](../results/extensions/fig_e9_anchored_prefactor.png)

| $i$ | Anchored | Random | Line $y=0$ | Lines $x=0$ | $\ln G(i\ln2)$ |
|----:|---------:|-------:|-----------:|------------:|---------------:|
|   6 |   0.0504 | 0.1736 |     0.0936 |      0.1487 |         0.1700 |
|   7 |   0.1653 | 0.1775 |     0.1518 |      0.1985 |         0.1707 |
|   8 |   0.1369 | 0.1712 |     0.1380 |      0.1720 |         0.1705 |
|   9 |   0.1940 | 0.1694 |     0.1657 |      0.1952 |         0.1698 |
|  10 |   0.1630 | 0.1722 |     0.1576 |      0.1759 |         0.1701 |
|  11 |   0.1693 | 0.1701 |     0.1610 |      0.1796 |         0.1707 |
|  12 |   0.1666 | 0.1719 |     0.1662 |      0.1724 |         0.1703 |

- Random-offset means differ from $\ln G(i\ln2)$ by at most $1.3$ standard errors.
- The $y=0$ family lies below the random family for $i=6,\ldots,12$.
- For $8\le i\le12$ the anchored shift from the random mean equals the sum of the two alignment shifts to within $0.003$.
- Anchored values for $i=13,14,15$: $0.1628$, $0.1572$, $0.1695$.

Let $C=K\cap\{y=0\}$, the middle-thirds Cantor set. The [base-shift table](../results/extensions/e9_base_shift.csv) compares the $y=0$ shift $\Delta_y$ (line-$y=0$ mean minus random mean) with the share $N_\varepsilon(C)/N_\varepsilon(K)$ of anchored cells meeting $C$:

| $i$ | $N_\varepsilon(C)$ | $N_\varepsilon(C)/N_\varepsilon(K)$ | $\Delta_y$ | standard error | $\Delta_y\big/\tfrac{N_\varepsilon(C)}{N_\varepsilon(K)}$ |
|----:|---:|---:|---:|---:|---:|
|   6 |  28 | 0.1400 | $-0.0800$ | 0.0088 | $-0.57$ |
|   7 |  42 | 0.0781 | $-0.0258$ | 0.0059 | $-0.33$ |
|   8 |  70 | 0.0558 | $-0.0332$ | 0.0037 | $-0.60$ |
|   9 | 102 | 0.0320 | $-0.0037$ | 0.0038 | $-0.12$ |
|  10 | 154 | 0.0208 | $-0.0146$ | 0.0026 | $-0.70$ |
|  11 | 240 | 0.0134 | $-0.0091$ | 0.0017 | $-0.68$ |
|  12 | 362 | 0.0085 | $-0.0057$ | 0.0013 | $-0.68$ |

## Grid-offset sensitivity

Fine-window fits on the anchored grid and on 16 translated grids with relative phases $((u+\tfrac12)/4,(v+\tfrac12)/4)$ ([offset and scale fits](../results/extensions/e3_scales_and_offsets.csv), [limit fits](../results/extensions/e5_koch_limit_fits.csv)). The mean-count fit averages counts over phases before taking logarithms. Translated grids use the infinite half-open convention.

| Set             | Anchored $\hat D_W$ | Mean-count $\hat D_W$ | Range of translated fits |
|-----------------|--------------------:|----------------------:|-------------------------:|
| $K_6$           |               1.261 |                 1.216 |              1.206–1.240 |
| $K$             |               1.298 |                 1.255 |              1.245–1.276 |
| $S_6$           |               1.637 |                 1.632 |              1.622–1.639 |
| $S_{10}$        |               1.589 |                 1.584 |              1.574–1.592 |

Errors: $K_6$ translated fits $-0.056$ to $-0.022$; $K$ anchored $+0.037$, mean-count $-0.007$, translated $-0.016$ to $+0.015$. Triadic scales $\varepsilon=3^{-i}$ give $\hat D_W=1.284$ ($i=4,\ldots,6$) and $1.319$ ($i=2,\ldots,6$) for $K$, and $1.212$ and $1.291$ for $K_6$.

## Fixed-scale count stabilisation

Earliest depth $n_0$ with $N_\varepsilon(E_n)=N_\varepsilon(E)$ for all $n\ge n_0$ ([stabilisation table](../results/extensions/e2_stabilisation.csv)):

- Sierpiński, $\varepsilon=2^{-i}$, $i=3,\ldots,10$: $n_0=i-2$ ($\xi=1/4$).
- Koch, $i=1,\ldots,10$ (finite $n_0$ for every $i$ by Corollary 6.13): $n_0=1,1,2,3,5,5,7,7,8,10$; $\xi$ at $n_0$ up to $57.7$. $N_{2^{-10}}(K_9)=7398$ and $N_{2^{-10}}(K)=7402$.

Certified anchored dyadic limit counts: $102{,}062$ at $i=13$ ([limit counts](../results/extensions/e6_koch_limit_counts.csv)); $243{,}386$ at $i=14$ and $590{,}848$ at $i=15$ ([anchored-prefactor table](../results/extensions/e9_anchored_prefactor.csv)).

## Quadrant avoidance

![Sliding-window upper bounds on the growth rate of points where K avoids an open quadrant, by window length.](../results/extensions/fig_e10_quadrant_avoidance.png)

Undominated pairs (cone $C_j$, letter) in the [level-one table](../results/extensions/e10_level_one.csv) of Lemma 6.11: $j\in\{0,1\}$ with letters $3,4$; $j\in\{2,3\}$ with letters $1,2$; $j\in\{7,8\}$ with letters $1,4$. Every other pair is dominated by a vertex of $K_1$. Consequences: Theorem 6.12, Corollary 6.13 (stabilisation at every anchored dyadic scale) and $\dim_HA=\ln2/\ln3$ (Proposition 6.14).

Collatz–Wielandt bounds on the spectral radius of the sliding-window graph with margin $10^{-9}$ ([table](../results/extensions/e10_quadrant_avoidance.csv)):

| $L$                                                |     2 |     3 |     4 |     5 |     6 |     7 |     8 |
|----------------------------------------------------|------:|------:|------:|------:|------:|------:|------:|
| bound                                              | 2.697 | 2.361 | 2.239 | 2.164 | 2.115 | 2.082 | 2.058 |
| $\ln(\text{bound})/\ln3$                           | 0.903 | 0.782 | 0.734 | 0.703 | 0.682 | 0.667 | 0.657 |
| shortest cycle through an edge breaking both rules |     3 |     5 |     6 |     7 |     8 |     9 |    10 |

The cycles are $3\,4\,2$ and $3\,3\,2\,2\,4^{L-2}$, with rules as in Lemma 6.10.

The supporting-line description of Theorem 6.15 shows that these cycles are the only obstruction to equality of the base/side description: every point of $A$ has a local supporting line, so $\dim_PA=\ln2/\ln3$ and $\mathcal H^{\ln2/\ln3}(A\cap U)=\infty$ for every open $U$ meeting $K$ (Corollary 6.16).

## Rotated cones

Certified bounds ([cone-spectrum table](../results/extensions/e11_cone_spectrum.csv), Theorem 6.18):

| Cone                           | Upper graph $L$ | Spectral-radius bound | Upper bound on $\dim_H$ | Lower graph $L$, $N$ |       Lower bound on $\dim_H$ |
|--------------------------------|----------------:|----------------------:|------------------------:|---------------------:|------------------------------:|
| axis quadrant $C^0$            |               4 |              2.000000 |                  0.6309 |               7, 160 | 0.6073 (exact value $0.6309$) |
| quadrant rotated by $15^\circ$ |               4 |              2.324718 |                  0.7679 |               7, 160 |                        0.7311 |

With exact hulls of the graph-directed sets in place of witness triangles, the two bounds meet: $\dim_HA(C^{15})=\ln(1+\psi)/\ln3\approx0.76788$, $\psi^3=\psi+1$ (Theorem 6.19, [exact script](../scripts/rotated_quadrant_exact.py)). The dominant component of the upper graph has 34 nodes and 78 edges, its hulls are triangles with corners at vertices of $K$, and 6 of the separating inequalities hold with equality.

Floating-point upper bounds at $L=6$ for right-angled cones by bisector ([orientation scan](../results/extensions/e11_orientation_scan.csv), numerical only): $2.3247$ at $30^\circ$ and $60^\circ$, $2.2888$ for $34^\circ$–$39^\circ$ and $51^\circ$–$56^\circ$, $2.2056$ at $42^\circ$ and $48^\circ$, and $2.1151$ at $45^\circ$, where the exact value is $2$.

![Certified plateaus of the orientation spectrum and upper bounds on the uncertified ranges, over the fundamental domain and near the axis orientation.](../results/extensions/fig_e14_orientation_spectrum.png)

Certified spectrum of right-angled cones $C_\theta$ by bisector $\theta$ (Theorem 6.20, [spectrum table](../results/extensions/e14_orientation_spectrum.csv)). Each value is $\ln\rho/\ln3$ for an algebraic Perron root $\rho$ and holds for every orientation in the interval:

| Bisector $\theta$ (degrees)      |      $\rho$ | $\dim_HA(C_\theta)$ |
|----------------------------------|------------:|--------------------:|
| $[30.00,30.52]$, $[59.49,60.00]$ | $2.3247180$ |          $0.767877$ |
| $[30.93,31.00]$, $[59.00,59.13]$ | $2.3158337$ |          $0.764391$ |
| $[31.41,31.51]$, $[58.48,58.57]$ | $2.3034504$ |          $0.759511$ |
| $[34.12,39.16]$, $[50.84,55.87]$ | $2.2887950$ |          $0.753701$ |
| $[33.59,33.73]$, $[56.27,56.41]$ | $2.2829719$ |          $0.751382$ |
| $[39.48,39.63]$, $[50.44,50.51]$ | $2.2751666$ |          $0.748265$ |
| $[39.94,40.49]$, $[49.49,50.04]$ | $2.2561072$ |          $0.740608$ |
| $[40.80,40.94]$, $[49.05,49.19]$ | $2.2392141$ |          $0.733767$ |
| $[41.24,43.09]$, $[46.91,48.75]$ | $2.2055694$ |          $0.719986$ |
| $[43.37,43.50]$, $[46.49,46.62]$ | $2.1820910$ |          $0.710245$ |
| $[43.78,44.35]$, $[45.63,46.20]$ | $2.1478990$ |          $0.695869$ |
| $[44.68,44.75]$, $[45.24,45.39]$ | $2.1069193$ |          $0.678335$ |

These cover $18.9^\circ$ of the $30^\circ$ fundamental domain, with windows of length 4, 5 and 6. On the remaining $11.1^\circ$ the upper bounds lie between $0.6818$ (on $(44.75,45.24)$) and $0.7690$ (on $(31.51,33.59)$), and each gap's bound is at most the larger of its two neighbouring plateaus except on $(31.51,33.59)$ and $(56.41,58.48)$. Past the edge of each plateau a corner of an invariant polygon meets a point of $K$ inside the cone, so longer windows resolve new, narrower plateaus rather than closing the gaps.

## Certified prefactor oscillation

Enclosures of $G$ from integer arithmetic ([depth 7](../results/extensions/e12_prefactor_certified_m7.csv), [depth 9](../results/extensions/e12_prefactor_certified_m9.csv)), Proposition 8.4:

| $\varepsilon$ | $s=-\ln\varepsilon$ | depth 7               | depth 9               |
|--------------:|--------------------:|-----------------------|-----------------------|
|       $9/100$ |              2.4079 | $[1.184703,1.185289]$ | $[1.185038,1.185067]$ |
|      $57/500$ |              2.1716 | $[1.186191,1.186615]$ | $[1.186425,1.186446]$ |

Both depth-9 intervals lie inside the double-precision band $[1.18494,1.18647]$ of Proposition 8.2.

## Sharp Sierpiński threshold

Proposition 6.4 is sharp over grid translations: at $\varepsilon=0.98\,q_n$ a cell inside the first hole of $S_{n+1}$ gives $N_\varepsilon(S_n)>N_\varepsilon(S_{n+1})$ for $n\le3$. On the anchored dyadic grids the observed earliest depth $n_0=i-2$ (above) coincides with the translation-uniform threshold.

## Scale-window selection

The rule of E4 ([methods](methodology.md)) selects the window with the smallest range of adjacent-scale slopes among admissible scales $cb^{-n}\le\varepsilon\le1/4$. With $c=1$ ([window-rule table](../results/extensions/e4_window_rule_c1.csv)) it applies to Koch $n=4,5,6$ and Sierpiński $n=6$; with $c=2$ ([window-rule table](../results/extensions/e4_window_rule_c2.csv)) to Koch $n=5,6$.

| Approximant | $\hat D_W$ at $c=1$ | Local-slope band | Signed error |
|-------------|--------------------:|-----------------:|-------------:|
| $K_4$       |               1.271 |      1.155–1.459 |     $+0.009$ |
| $K_5$       |               1.294 |      1.152–1.492 |     $+0.032$ |
| $K_6$       |               1.283 |      1.152–1.422 |     $+0.022$ |
| $S_6$       |               1.627 |      1.585–1.663 |     $+0.042$ |

[Wider evaluation](../results/extensions/e8_window_rule_eval.csv): Koch and Sierpiński $n=1,\ldots,10$; Cantor dust of four corner squares ($D=\ln4/\ln3$) and the Vicsek fractal ($D=\ln5/\ln3$), $n=1,\ldots,8$. With $c=1$ the rule applies in 22 cases. Against the fine window its absolute error is smaller in 5, equal in 7 and larger in 10; against the full window it is smaller in 13. Median absolute errors: rule $0.036$, fine $0.025$, full $0.048$, coarse $0.078$.

| Fractal     | Cases | Rule median $\lvert e\rvert$ | Fine-window median $\lvert e\rvert$ |
|-------------|------:|-----------------------------:|------------------------------------:|
| Koch        |     7 |                        0.033 |                               0.036 |
| Sierpiński  |     5 |                        0.018 |                               0.004 |
| Cantor dust |     5 |                        0.144 |                               0.022 |
| Vicsek      |     5 |                        0.120 |                               0.001 |
