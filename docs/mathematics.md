# Mathematical analysis

The box counts compare finite constructions of the Koch curve and Sierpiński triangle with their self-similar limits. This distinction determines what the fitted slopes measure. See the [counting and fitting methods](methodology.md) and [numerical results](results.md).

## Geometric constructions

Write $K$ and $S$ for the limiting sets, and $K_n$ and $S_n$ for their stage-$n$ constructions. For either construction, $E_n$ denotes the approximant and $E$ its limit. Each step uses $m$ similarities of ratio $r=1/b$. The characteristic feature at stage $n$ has size $b^{-n}$.

### Koch curve

Start with the segment $K_0$ from $(0,0)$ to $(1,0)$. To replace an oriented segment from $p$ to $q$, set $u=(q-p)/3$ and let $R$ be counterclockwise rotation through $\pi/3$. Join the points

$$
p,\quad p+u,\quad p+u+Ru,\quad p+2u,\quad q.
$$

The middle two segments form the sides of an equilateral triangle on the middle third. Each replacement quadruples the segment count and divides each segment length by three. Thus $K_n$ has $4^n$ segments of length $3^{-n}$ and total length $L_n=(4/3)^n$. All stages lie in the closed triangle with base $K_0$ and apex $(1/2,\sqrt{3}/6)$, as verified below.

### Sierpiński triangle

Start with the closed filled triangle $S_0=\Delta$ with vertices $(0,0)$, $(1,0)$ and $(1/2,\sqrt{3}/2)$. At each stage retain the three closed corner triangles formed by joining the edge midpoints. The removed central triangle is open, so the sets are nested and each component's boundary persists. The $3^n$ retained triangles have side $2^{-n}$ and disjoint interiors. Their total area and sum of perimeters are

$$
A_n=\frac{\sqrt{3}}4\left(\frac34\right)^n,\qquad
3\left(\frac32\right)^n.
$$

## Dimensions of self-similar sets

Identify the plane with $\mathbb C$ and write $\omega=e^{i\pi/3}$. The Koch similarities are

$$
f_1(z)=\frac z3,\quad f_2(z)=\frac13+\frac{\omega z}3,\quad
f_3(z)=\frac12+\frac{i\sqrt{3}}6+\frac{\overline{\omega} z}3,\quad
f_4(z)=\frac23+\frac z3.
$$

The Sierpiński maps are $g_j(z)=z/2+t_j$, where $t_j$ ranges over $0$, $1/2$ and $1/4+i\sqrt{3}/4$. At stage $n$ the construction is the union of all $n$-fold compositions applied to the starting set. Hutchinson's theorem gives a unique non-empty compact attractor for each family, with $K=\bigcup_j f_j(K)$ and $S=\bigcup_j g_j(S)$. In the Sierpiński case, $S=\bigcap_{n\ge0}S_n$.

For an iterated family of similarities with contraction ratios $r_j$, the open set condition requires a non-empty bounded open set $U$ whose images are pairwise disjoint subsets of $U$. For the Koch maps, take the interior of the triangle with base $K_0$ and apex $(1/2,\sqrt3/6)$. The first two image apices are $(1/6,\sqrt3/18)$ and $(1/3,\sqrt3/9)$, and the other two are their reflections about $x=1/2$. All four lie on the sides of the closed triangle, and the image bases are the four segments of $K_1$. Thus the closed images lie in the triangle, which also contains each $K_n$. The open images project onto the disjoint consecutive intervals delimited by $0$, $1/3$, $1/2$, $2/3$ and $1$. For Sierpiński, the images of the interior of $\Delta$ are the interiors of the three corner triangles.

**Theorem (Moran and Hutchinson).** Under the open set condition, the unique $D$ solving $\sum_j r_j^D=1$ is both the Hausdorff and box-counting dimension of the attractor, and $0<\mathcal H^D(E)<\infty$, where $\mathcal H^D$ denotes $D$-dimensional Hausdorff measure. Without the condition, the similarity dimension still bounds the upper box dimension from above. Schief proved that positivity of $\mathcal H^D(E)$ implies the open set condition. (Falconer 2014; Hutchinson 1981; Moran 1946; Schief 1994; see [references.bib](../references/references.bib))

For a common ratio $r=1/b$, the equation reduces to $m b^{-D}=1$, so

$$
D_K=\frac{\ln 4}{\ln 3}\approx1.2619,\qquad
D_S=\frac{\ln 3}{\ln 2}\approx1.5850.
$$

## Box dimension and slope estimation

For a box side $\varepsilon>0$ and grid origin $o=(o_x,o_y)$, set

$$
B_{ij}=[o_x+i\varepsilon,o_x+(i+1)\varepsilon)
       \times[o_y+j\varepsilon,o_y+(j+1)\varepsilon),\qquad i,j\in\mathbb Z.
$$

For a non-empty bounded set $E$, let $N_\varepsilon(E)$ be the number of cells meeting $E$. The grid origin is implicit. The experiments on the anchored reciprocal scales close the final cells at the coordinate $1$, as specified in the [counting methods](methodology.md). Define the lower and upper box dimensions by

$$
\underline{\dim}_B E=\liminf_{\varepsilon\downarrow0}
    \frac{\ln N_\varepsilon(E)}{-\ln\varepsilon},\qquad
\overline{\dim}_B E=\limsup_{\varepsilon\downarrow0}
    \frac{\ln N_\varepsilon(E)}{-\ln\varepsilon}.
$$

Their common value, when they agree, is $\dim_B E$.

**Proposition 4.2 (grid counts and covers).** If $N^{\min}_\delta(E)$ is the least number of sets of diameter at most $\delta$ covering $E$, then

$$
N^{\min}_{\sqrt2\,\varepsilon}(E)\le N_\varepsilon(E)\le 4N^{\min}_\varepsilon(E).
$$

The occupied cells cover $E$ and have diameter $\sqrt2\,\varepsilon$. Conversely, a set of diameter at most $\varepsilon$ projects onto an interval of length at most $\varepsilon$ in each coordinate. Each projection meets at most two half-open grid intervals, so each member of a minimal cover meets at most four cells.

The multiplicative constants disappear in the dimension ratios, and rescaling the argument by $\sqrt2$ preserves their limits. Thus both dimensions are independent of the grid offset. Monotonicity of the minimal cover number permits restriction to dyadic scales. For $2^{-k-1}<\delta\le2^{-k}$ the numerator lies between the logarithms of the cover numbers at these two dyadic scales, and the corresponding denominators have ratio $(k+1)/k\to1$. The same argument applies to any decreasing sequence tending to zero with successive scale ratios bounded away from zero. Finite counts retain their [dependence on grid position](results.md#grid-offset-sensitivity).

**Finite-scale power laws.** Suppose heuristically that $N_\varepsilon(E)\approx C\varepsilon^{-D}$ for some constant $C>0$. If each copy contributes additively and can be counted in its own coordinates at scale $\varepsilon/r$, the leading terms satisfy $C\varepsilon^{-D}\approx m C (\varepsilon/r)^{-D}$. Cancelling gives $mr^D=1$.

The open set condition gives positive Hausdorff measure. At sufficiently small $\varepsilon$, the occupied cells therefore give $N_\varepsilon(E)(\sqrt2\,\varepsilon)^D\ge c>0$, since covers with maximal diameter tending to zero must have their sums of $D$th powers bounded away from zero. For the upper bound, cover the limit by its stage-$j$ copies, taking $j$ so their diameters lie in $(\varepsilon/b,\varepsilon]$. The $m^j$ copies then meet at most $4m^j=O(\varepsilon^{-D})$ cells. Consequently,

$$
\ln N_\varepsilon(E)=-D\ln\varepsilon+\ln C(\varepsilon),
\qquad C(\varepsilon)=\varepsilon^D N_\varepsilon(E),
$$

with $C(\varepsilon)$ bounded above and away from zero. An exact power law requires constant $C(\varepsilon)$. The bounds allow variation with scale, and a change in $\ln C(\varepsilon)$ can shift a fitted slope. Log-periodic terms arise in related self-similar covering and volume problems. (Falconer 1995; Lapidus and van Frankenhuijsen 2013; see [references.bib](../references/references.bib))

On the dyadic sequence $\varepsilon_i=2^{-i}$ write $x_i=\ln\varepsilon_i$ and $y_i=\ln N_{\varepsilon_i}(E_n)$. For a contiguous window $W$ of indices, $\hat D_W$ is the negative least-squares slope of $y_i$ against $x_i$, and $e_W(n)=\hat D_W-D$ is its signed difference from the limiting dimension. A local slope $D_{\mathrm{loc}}$ is the negative secant slope between two scales. These quantities use log-transformed variables on linear axes.

## Dimensions of finite approximants

**Proposition 5.1.** For each finite $n$, $\dim_B K_n=1$ and $\dim_B S_n=2$. Every non-empty finite point set has box dimension zero.

A segment of length $\ell$ meets at least $\ell/(\sqrt2\,\varepsilon)$ cells because each cell contains at most $\sqrt2\,\varepsilon$ of its length. Its projected lengths are $\ell|\cos\theta|$ and $\ell|\sin\theta|$, where $\theta$ is its direction. As its coordinates vary monotonically, the successive cell indices change by one in at least one coordinate whenever a new cell is met. Thus the cell count is at most one plus the sum of the two index ranges, which is at most $2\ell/\varepsilon+3$. A single segment gives the lower bound for $K_n$, and summation over segments gives the upper bound. These bounds have order $\varepsilon^{-1}$ at fixed $n$. For $S_n$, the occupied cells cover area $A_n>0$, and a bounded square meets $O(\varepsilon^{-2})$ cells. Hence $A_n/\varepsilon^2\le N_\varepsilon(S_n)=O(\varepsilon^{-2})$. For a finite point set $P$, $1\le N_\varepsilon(P)\le|P|$, which gives dimension zero.

The original sampler produced a separate finite subset $P(\varepsilon)\subset E_n$ at each scale. Under the same grid convention, $\tilde N_\varepsilon=N_\varepsilon(P(\varepsilon))\le N_\varepsilon(E_n)$ by inclusion. A box can miss every sample even when it intersects the geometry. The count for a fixed cloud becomes $|P|$ at sufficiently small $\varepsilon$. Comparing $\hat D_W$ with $D$ measures how the finite construction behaves relative to its limit over the selected scales.

## Depth and resolution limits

Let $\xi=\varepsilon b^n$ be the box side in units of the stage-$n$ feature, and put $R(n,\varepsilon)=\ln N_\varepsilon(E_n)/(-\ln\varepsilon)$ for $0<\varepsilon<1$.

**Lemma 6.1.** If each point of $A$ is within distance $\varepsilon$ of some point of $B$, then $N_\varepsilon(A)\le9N_\varepsilon(B)$ on a half-open grid. For the anchored reciprocal grids with unit-square closure, take $A,B\subset[0,1]^2$.

The two points differ by at most one grid index along each axis. Thus every cell meeting $A$ belongs to the $3\times3$ neighbourhood of a cell meeting $B$.

**Proposition 6.2.** The Hausdorff distances obey $d_H(K_n,K)\le3^{-n}$ and $d_H(S_n,S)\le2^{-n}$. If $\xi\ge1$, then

$$
\tfrac19 N_\varepsilon(E)\le N_\varepsilon(E_n)\le9N_\varepsilon(E).
$$

At level $n$, each Koch segment forms the base of a scaled copy of the closed witness triangle. The corresponding copy of $K$ and the segment lie inside that triangle and share both endpoints. Its diameter is $3^{-n}$. For Sierpiński, each retained triangle meets $S$ at its vertices and has diameter $2^{-n}$, while $S\subset S_n$. Applying the lemma in both directions gives the count comparison.

**Proposition 6.3 (order of limits).** Let $d_E=1$ for the Koch construction and $d_E=2$ for Sierpiński. Then

$$
\begin{aligned}
\lim_{n\to\infty}\lim_{\varepsilon\downarrow0}R(n,\varepsilon)&=d_E,\\
\lim_{\varepsilon\downarrow0}\liminf_{n\to\infty}R(n,\varepsilon)
&=\lim_{\varepsilon\downarrow0}\limsup_{n\to\infty}R(n,\varepsilon)=D.
\end{aligned}
$$

The first identity follows from Proposition 5.1. For fixed $\varepsilon$, the hypothesis of Proposition 6.2 eventually holds, so $|R(n,\varepsilon)-\ln N_\varepsilon(E)/(-\ln\varepsilon)|\le\ln 9/(-\ln\varepsilon)$. This bound tends to zero with $\varepsilon$, giving the second identity. The same argument applies along any path with $\varepsilon\downarrow0$ and $\xi\ge1$. It controls the logarithmic ratio and allows variation in slopes over a fixed window.

### Sierpiński stabilisation

**Proposition 6.4.** On any axis-aligned grid of square cells of side $\varepsilon$, $N_\varepsilon(S_n)$ is non-increasing in $n$. If

$$
\varepsilon>\frac{\sqrt3}{2(2+\sqrt3)}\,2^{-n},
$$

then the occupied cells of $S_m$ and $S$ coincide for every $m\ge n$. The same statement holds with the outer boundary closed on the anchored reciprocal grids. For dyadic scales $\varepsilon=2^{-i}$ the sufficient condition is $n\ge i-2$, or $\xi\ge1/4$.

*Proof.* Nesting gives monotonicity. Any axis-aligned square of side $q$ contained in an equilateral triangle of side $a$ with a horizontal edge must fit at a distance of at least $q$ from that edge. The width there is at most $a-2q/\sqrt3$, so $q\le a\sqrt3/(2+\sqrt3)$. The bound also applies when the triangle is inverted.

Take a point of $S_n$ in an occupied cell. Shrink the cell by an equal, sufficiently small amount along each axis to obtain a closed square $Q$ that contains the point and whose side exceeds the stated threshold. Along a half-open axis shrink from the excluded edge. If both edges are included, choose an edge at positive distance from the point. At any stage $m\ge n$, suppose $Q$ meets a retained triangle $T$ but misses all three of its corner triangles. Then $Q\cap T$ lies in the open removed triangle $H$, so $Q$ misses $\partial T$. By connectedness $Q\subset\mathrm{int}T$, hence $Q\subset H$. This contradicts the square bound because $H$ has side $2^{-m-1}\le2^{-n-1}$. It follows that $Q$ meets every later stage. The decreasing compact sets $Q\cap S_m$ have non-empty intersection, so the cell meets $S$. The converse follows from $S\subseteq S_m$. $\square$

The $S_6$ counts therefore equal the limit counts at all dyadic scales $\varepsilon\ge2^{-8}$. On the fine window $i=6,\ldots,10$, equality holds at every scale from $n=8$ onwards. The [stabilisation experiment](results.md#fixed-scale-count-stabilisation) documents the first stage of equality.

### Koch stabilisation

The Koch approximants are not nested, so the Sierpiński argument does not transfer. Two facts replace it. Every vertex of $K_m$ lies on $K$ and on every later $K_n$. Every level-$m$ copy of $K$, together with the part of each later $K_n$ over the same segment, lies in that segment's closed witness triangle.

Write the level-$m$ lattice point $(a,b)$ for $x=(2a+b)/(2\cdot3^m)$ and $y=\sqrt3\,b/(2\cdot3^m)$. Every vertex of $K_m$ is such a point. Hence vertex abscissae lie in $\tfrac12 3^{-m}\mathbb Z$ and vertex ordinates in $\tfrac{\sqrt3}{2}3^{-m}\mathbb Z$.

**Lemma 6.5 (one-sided contacts).** Suppose $p\in K$ lies on a line $y=c$ and $K$ stays on one side of the line near $p$. Then $c\in\tfrac{\sqrt3}{2}3^{-m}\mathbb Z$ for some $m$, so $c=0$ if $c$ is rational. For a vertical line $x=c$ with $c$ dyadic, the same argument gives $c\in\{0,\tfrac12,1\}$.

*Proof.* Choose a copy $C\ni p$ of small enough level $m$ to lie in the neighbourhood. Suppose $y\le c$ on $C$; the other case is symmetric. Since $y(p)=c$, the maximum of $y$ over $C$ is $c$. The witness triangle of $C$ contains $C$, and its vertices are vertices of $K_{m+1}$ lying on $C$. A linear function attains its maximum over the triangle at a vertex $v$, so $y(v)=c$. A dyadic $c$ in $\tfrac12 3^{-m}\mathbb Z$ lies in $\tfrac12\mathbb Z$. $\square$

The line $x=\tfrac12$ meets $K$ only at the apex, and $K$ lies on both sides of it there. The lines $x=0$ and $x=1$ meet $K$ only at its endpoints.

**Proposition 6.6.** Let $\varepsilon=2^{-i}$ on the anchored grid with unit-square closure. Suppose no grid vertex $(j\varepsilon,k\varepsilon)$ with $k\ge1$ lies on $K$. Then there is an $n_0$ with $N_\varepsilon(K_n)=N_\varepsilon(K)$ for every $n\ge n_0$.

*Proof.* There are finitely many cells, so it suffices to treat one cell $B$. If $K$ misses the closure $\bar B$, then $\mathrm{dist}(K,\bar B)>0$. Because $d_H(K_n,K)\le3^{-n}$, $K_n$ misses $B$ for large $n$.

Otherwise take $p\in K\cap\bar B$. Suppose first that $p$ lies inside $B$ or on the relative interior of an edge. Lemma 6.5 and the remarks above give one of two cases. Either $K$ has points on both sides of that edge's line arbitrarily close to $p$, and so meets the interior of $B$. Or the edge is part of the baseline $y=0$, where the closed bottom edge belongs to $B$. In both cases a small disc $U$ about a point of $K$ meets the witness triangle of $K$ only inside $B$. The witness triangle contains every $K_n$, so $K_n$ meets $U$ and hence $B$ for large $n$.

By hypothesis, a corner of $B$ that lies on $K$ is on $y=0$. Such a corner is an endpoint of $K$ or a dyadic point of the Cantor set $K\cap\{y=0\}$. A dyadic point in $(0,1)$ is not an endpoint of a removed interval, so Cantor points lie on both sides of it. Hence $p$ can be replaced by a point on the relative interior of an edge of $B$, which reduces to the previous case. $\square$

**Proposition 6.8.** Fix a countable set of scales. For Lebesgue-almost every grid origin, the translated half-open grid has the following property at every one of these scales: $N_\varepsilon(K_n)=N_\varepsilon(K)$ for all sufficiently large $n$.

*Proof.* By Lemma 6.5, a one-sided contact with a horizontal or vertical line occurs only at heights in $\tfrac{\sqrt3}2 3^{-m}\mathbb Z$ or abscissae in $\tfrac12 3^{-m}\mathbb Z$. These are countable sets, so almost every origin puts no grid line through such a point. $K$ has zero area because $D<2$, so almost every origin also puts no grid corner on $K$. With no corners on $K$ and no one-sided contacts, the proof of Proposition 6.6 applies to every cell. $\square$

On the anchored grid the hypothesis of Proposition 6.6 can be weakened. A corner on $K$ causes trouble only if $K$ avoids, near the corner, the open quadrant that faces into the cell. Lattice vertices cannot be such corners, because their heights are irrational unless they are $0$. Some non-vertex points of $K$ do avoid a quadrant, and they form uncountable sets away from the baseline. For example, $K$ touches the line $x=\tfrac23$ from the left along a Cantor set. A dyadic corner with $y>0$ among such points has not been excluded, so the general hypothesis remains. The certificate removes it on every scale where it is run.

Proposition 6.6 gives existence but no depth. The function `certify_koch` in [stabilisation.py](../src/fractal_dimension/stabilisation.py) supplies a depth and the limit count. It descends through the copies of $K$ level by level.

1. It marks a cell yes at level $m$ when the cell contains a lattice vertex of $K_m$. Box indices of lattice points are computed in exact integer arithmetic.
2. It discards a copy once every cell meeting its witness triangle is already marked. A floating-point separation test treats a cell as meeting the triangle unless the gap exceeds $10^{-12}$.

When no copy remains at level $L$, the marked cells are exactly those met by $K$ and by every $K_n$ with $n\ge L$. This needs no hypothesis on grid vertices.

**Proposition 6.7 (certified).** On the anchored dyadic grids, $N_{2^{-i}}(K)=2,6,14,32,90,200,538,1254,3184,7402$ for $i=1,\ldots,10$. Equality $N_{2^{-i}}(K_n)=N_{2^{-i}}(K)$ holds for every $n\ge n_0$, with $n_0=1,1,2,3,5,5,7,7,8,10$. For depths below the certified level, the proof combines the certificate with direct exact counts of $K_n$. The 16 translated grids of the offset experiment are also certified, up to level $13$. The same procedure certifies the anchored triadic grids $\varepsilon=3^{-i}$ for $i\le7$, the quarter-octave grids $\varepsilon=2^{-k/4}$ for $4\le k\le48$, and the dyadic grids down to $i=15$. On triadic grids some vertices lie on grid lines, and the exact half-open test on the axes handles them.

Hence $K_9$ is exact at $i\le9$ but undercounts by four cells at $i=10$. The tests check the certificate against the independent segment counter.

## Crossover models

At $\varepsilon$ comparable to the unit diameter, a few cells can determine the slope. When $\xi\ll1$, a box resolves individual segments or filled triangles, and the finite construction governs the count. The following offset averages motivate descriptions of that regime. Applying them to a fixed grid introduces alignment effects and, when summing components, shared cells.

### Segment counts

Average the grid origin uniformly over $[0,\varepsilon)^2$. A segment of length $\ell$ at angle $\theta$ crosses, on average, $\ell|\cos\theta|/\varepsilon$ vertical lines and $\ell|\sin\theta|/\varepsilon$ horizontal lines. Corner crossings occur on a set of offsets of measure zero. Thus the mean count for a single segment is

$$
\mathbb E_o[N_\varepsilon(\text{segment})]
=1+\frac{\ell(|\cos\theta|+|\sin\theta|)}{\varepsilon}.
$$

The Koch segment directions modulo $\pi$ are $0$ and $\pm\pi/3$. A horizontal segment has two horizontal children and a sloping segment has one, so the number $h_n$ of horizontal segments satisfies $h_{n+1}=h_n+4^n$ with $h_0=1$. The horizontal fraction $f_n=h_n/4^n$ is therefore $1/3+(2/3)4^{-n}$. Summing the length terms and neglecting shared cells and constants gives the fine-scale approximation

$$
N_\varepsilon(K_n)\approx c_n\frac{L_n}{\varepsilon},\qquad
c_n=f_n+(1-f_n)\frac{1+\sqrt3}{2}.
$$

Here $c_1\approx1.183$ and $c_n\to1.244$. The model has slope $-1$ in log-transformed coordinates at fixed $n$.

### Triangle counts

For a convex set $T$ of area $A$ and coordinate widths $w_x,w_y$, the same offset average gives

$$
\mathbb E_o[N_\varepsilon(T)]
=\frac{\mathrm{area}(T\oplus[-\varepsilon,0]^2)}{\varepsilon^2}
=\frac{A}{\varepsilon^2}+\frac{w_x+w_y}{\varepsilon}+1.
$$

Here $\oplus$ denotes the Minkowski sum. Cell origins meeting $T$ lie in the stated sum up to boundary sets of area zero. Adding a horizontal segment of length $\varepsilon$ adds area $\varepsilon w_y$, and adding a vertical segment after that adds $\varepsilon(w_x+\varepsilon)$.

A retained triangle of side $2^{-n}$ has $w_x+w_y=(1+\sqrt3/2)2^{-n}$. Summing over the $3^n$ triangles and omitting shared cells and the constant term produces a smooth model $M_n$:

$$
M_n(\varepsilon)=\frac{A_n}{\varepsilon^2}+\frac{p_n}{\varepsilon},
\qquad p_n=\left(1+\frac{\sqrt3}{2}\right)\left(\frac32\right)^n.
$$

Writing $\beta=p_n\varepsilon/A_n=(4/\sqrt3+2)\xi$, its differential slope is

$$
D_{\mathrm{model}}=-\frac{d\ln M_n}{d\ln\varepsilon}
=\frac{2+\beta}{1+\beta}.
$$

The projected widths determine the leading departure of this model from the area law as $\xi$ increases from zero. The omitted constants and shared-cell corrections become material near the crossover. The [crossover experiment](results.md#crossover-scaling) compares this differential slope with finite octave secants plotted at their geometric midpoint, where $\xi_{\mathrm{mid}}=\sqrt2\,\varepsilon b^n$ for the octave $[\varepsilon,2\varepsilon]$.

### Grid alignment

The rescaling from $(n,\varepsilon)$ to $(n-1,2\varepsilon)$ preserves $\xi$ for Sierpiński. On the anchored dyadic grid, the first two corner copies have aligned horizontal translations in units of $\varepsilon$ whenever $\varepsilon\le1/2$. For $\varepsilon\le1/4$ the third copy is aligned horizontally as well, but its vertical translation is incommensurate with that grid. Approximate additivity and weak dependence on the induced offsets would give $N_\varepsilon(S_n)\approx3N_{2\varepsilon}(S_{n-1})$, which would favour coincident slope curves in $\xi$. Shared cells, boundary conventions and changing offsets limit this argument. For Koch, rotations of $\pm\pi/3$ also change grid orientation, and the refinement $\varepsilon\mapsto3\varepsilon$ does not preserve the dyadic scale sequence. These mechanisms motivate the comparison, whose accuracy is empirical.

For a fixed window $W$, let $e_W(E)$ denote the signed difference from $D$ of the same fit to the limit set. Then $e_W(n)=e_W(E)+[e_W(n)-e_W(E)]$. The first term is finite-window bias, which depends on the grid and scale range. The second quantifies the effect of finite depth. Proposition 6.4 makes that term exactly zero for Sierpiński once $n$ reaches the threshold for the finest scale in $W$. Propositions 6.6 and 6.7 make it zero for Koch on the anchored dyadic fine window once $n\ge10$. For any fixed window covered by the propositions, $e_W(n)$ is eventually constant, so it has no asymptotic convergence rate. The decomposition and the factor-nine bound give no exponential law for the errors.

## Prefactor oscillation

Write $N_\varepsilon(K)\varepsilon^{D}$ for the prefactor. Its limit as $\varepsilon\to0$ is a separate question from stabilisation in $n$. Average the grid origin uniformly over $[0,\varepsilon)^2$ on the infinite half-open grid. As in the triangle-count model, the mean count is $\tilde N_\varepsilon(K)=\mathrm{area}(K\oplus\varepsilon Q)/\varepsilon^2$, where $Q$ is the unit square. Let $Q_\varphi$ be $Q$ rotated by $\varphi$, and put $V_\varphi(\varepsilon)=\mathrm{area}(K\oplus\varepsilon Q_\varphi)$, $s=-\ln\varepsilon$ and $Z_\varphi(s)=\varepsilon^{D-2}V_\varphi(\varepsilon)$. Then $\tilde N_\varepsilon(K)\varepsilon^D=Z_0(s)$. Let $O_\varphi(\varepsilon)$ be the sum of the three areas $\mathrm{area}\big((K_j\oplus\varepsilon Q_\varphi)\cap(K_{j+1}\oplus\varepsilon Q_\varphi)\big)$ over adjacent first-level copies $K_j$ and $K_{j+1}$.

**Proposition 8.1 (averaged prefactor).** There is a continuous function $G$ of period $\ln3$ with $\tilde N_\varepsilon(K)\varepsilon^D-G(-\ln\varepsilon)\to0$ as $\varepsilon\to0$. For $0<\varepsilon\le0.06$,

$$
G(-\ln\varepsilon)=\frac{\varepsilon^{D-2}}{3}\sum_{\varphi\in\{0,\pi/6,\pi/3\}}\Big(V_\varphi(\varepsilon)-\tfrac13O_\varphi(\varepsilon)\Big).
$$

*Proof.* The copies are $f_j(K)$ with ratio $1/3$ and rotations $0,\pi/3,-\pi/3,0$. Since $f_j(K)\oplus\varepsilon Q_\varphi=f_j(K\oplus3\varepsilon Q_{\varphi-\theta_j})$, and $Q$ is invariant under quarter turns, only $\varphi$ modulo $\pi/2$ matters. The three classes $0,\pi/6,\pi/3$ are permuted by each $\varphi\mapsto\varphi-\theta_j$. Inclusion–exclusion gives

$$
V_\varphi(\varepsilon)=\tfrac19\sum_jV_{\varphi-\theta_j}(3\varepsilon)-O_\varphi(\varepsilon)
$$

once non-adjacent neighbourhoods are disjoint. That holds when $\sqrt2\,\varepsilon$ is less than $0.2887$, the distance between non-adjacent witness triangles. At a junction $J$, the two witness triangles occupy sectors of angle $\pi/6$ whose directions differ by between $\pi/3$ and $2\pi/3$. Points $a$ and $b$ of the two copies with $|a-b|\le\sqrt2\,\varepsilon$ therefore satisfy $|a-J|,|b-J|\le2\sqrt{2/3}\,\varepsilon$. Within distance $1/9$ of $J$, each copy is invariant under the homothety of ratio $1/3$ about $J$, because the endpoints of $K$ are fixed points of $f_1$ and $f_4$. Hence $O_\varphi(\varepsilon/3)=O_\varphi(\varepsilon)/9$ for $\varepsilon\le0.06$.

Since $3^{-D}=1/4$, the decomposition becomes $Z_\varphi(s)=\tfrac14\sum_jZ_{\varphi-\theta_j}(s-\ln3)-z_\varphi(s)$ with $z_\varphi(s)=\varepsilon^{D-2}O_\varphi(\varepsilon)$. Averaging over the three classes gives $\bar Z(s)=\bar Z(s-\ln3)-\bar z(s)$. The invariance gives $\bar z(s+m\ln3)=4^{-m}\bar z(s)$. Thus $\bar Z(s+k\ln3)=\bar Z(s)-\bar z(s)\sum_{m=1}^k4^{-m}$, which tends to $G(s)=\bar Z(s)-\bar z(s)/3$. A direct check gives $G(s+\ln3)=G(s)$.

The vector recursion has a circulant transition matrix with entries $\tfrac12,\tfrac14,\tfrac14$ and eigenvalues $1,\tfrac14,\tfrac14$. Each $Z_\varphi$ therefore approaches $\bar Z$ geometrically, so $Z_0(s)-G(s)\to0$. Continuity of $G$ follows from continuity of the areas. $\square$

**Proposition 8.2.** $G$ is not constant. Consequently $\tilde N_\varepsilon(K)\varepsilon^D$ has no limit as $\varepsilon\to0$. Along $\varepsilon=2^{-i}$, the phases $i\ln2$ modulo $\ln3$ are equidistributed because $\ln2/\ln3$ is irrational. The limit points of $\tilde N_{2^{-i}}(K)2^{-iD}$ therefore fill the interval $[\min G,\max G]$.

*Proof.* The vertices of $K_8$ lie on $K$, and $K$ lies in the union of the witness triangles of the $K_8$ segments. The neighbourhoods of these two sets bracket every area and overlap in Proposition 8.1, giving lower and upper bounds for $G$. The [prefactor script](../scripts/prefactor.py) evaluates them at 24 phases over one period, in double precision. At $t=0.754$ the upper bound is $1.18506$, and at $t=1.074$ the lower bound is $1.18636$. Over the sampled phases the bounds lie in $[1.18494,1.18647]$, so $G$ varies by about $0.13\%$. Repeating the computation with $K_9$ at these two phases tightens the bounds to $1.185054$ and $1.186428$. $\square$

The bounds rest on floating-point polygon areas rather than interval arithmetic. Rounding error is many orders of magnitude below the separation.

The computed values also repeat after half a period. This follows from the similarity of $K$ to its two halves. Put $a=\tfrac12+\tfrac{\sqrt3}6\,\mathrm i$, $g_1(z)=a\bar z$ and $g_2(z)=\bar a\bar z+a$. Then $K=g_1(K)\cup g_2(K)$, each $g_k$ has ratio $1/\sqrt3$, and $g_1g_1,g_1g_2,g_2g_1,g_2g_2$ are $f_1,f_2,f_3,f_4$.

**Proposition 8.3 (half period).** $G$ has period $\tfrac12\ln3$. Along $\varepsilon=2^{-i}$ the phases $i\ln2$ modulo $\tfrac12\ln3$ are equidistributed, so the conclusion of Proposition 8.2 is unchanged.

*Proof.* Let $P_\varphi(\varepsilon)=\mathrm{area}\big((g_1(K)\oplus\varepsilon Q_\varphi)\cap(g_2(K)\oplus\varepsilon Q_\varphi)\big)$. Take $Q$ centred, so that it is symmetric under reflection. The linear part of $g_1$ is a reflection followed by a rotation through $\pi/6$, so $g_1(K)\oplus\varepsilon Q_\varphi=g_1(K\oplus\sqrt3\,\varepsilon Q_{\pi/6-\varphi})$. For $g_2$ the angle is $-\pi/6-\varphi$. Both maps permute the classes $0,\pi/6,\pi/3$ modulo $\pi/2$. Inclusion–exclusion for two sets is exact, so averaging over the classes gives

$$
\bar V(\varepsilon)=\tfrac23\bar V(\sqrt3\,\varepsilon)-\bar P(\varepsilon).
$$

Since $3^{-D/2}=\tfrac12$, this becomes $\bar Z(s)=\bar Z(s-h)-\bar p(s)$ with $h=\tfrac12\ln3$ and $\bar p(s)=\varepsilon^{D-2}\bar P(\varepsilon)$.

The halves lie in the triangles with vertices $0,a,\tfrac13$ and $a,1,\tfrac23$, which meet only at the apex $a$. At $a$ these triangles occupy sectors of angle $\pi/6$ whose directions differ by between $\pi/3$ and $2\pi/3$. As in Proposition 8.1, only points within $2\sqrt{2/3}\,\varepsilon$ of $a$ contribute to $P_\varphi(\varepsilon)$. Near $a$ the two halves are images of $K$ near its endpoints, and $K\cap B(1,r)$ and $K\cap B(0,r)$ are invariant under the homotheties $f_4$ and $f_1$ for $r\le\tfrac13$. Hence both halves are invariant within distance $1/(3\sqrt3)$ of $a$ under the homothety of ratio $\tfrac13$ about $a$. This gives $P_\varphi(\varepsilon/3)=P_\varphi(\varepsilon)/9$ and $\bar p(s+2h)=\bar p(s)/4$ for $\varepsilon\le1/(6\sqrt2)$. The sum $\sum_m\bar p(s+mh)$ therefore converges, so $\bar Z(s+kh)$ has a limit as $k\to\infty$. That limit is unchanged when $s$ is replaced by $s+h$. Along even $k$ it equals $G(s)$, so $G(s+h)=G(s)$. Since $2\ln2/\ln3$ is irrational, the phases are equidistributed. $\square$

The proof also gives $G(s)=\bar Z(s)-\tfrac43\bar p(s+h)-\tfrac13\bar p(s)$ for $\varepsilon\le1/(6\sqrt2)$.

Proposition 8.1 concerns the count averaged over grid positions. On the single anchored grid, $\ln(N_{2^{-i}}(K)2^{-iD})$ ranges over an interval about 300 times wider than the oscillation of $\ln G$, so most of its variation comes from where the fixed grid sits relative to the curve. One-off certified counts give $N=243{,}386$ at $i=14$ and $590{,}848$ at $i=15$. From $i=9$ to $15$, the anchored value minus $\ln G(i\ln2)$ lies between $-0.013$ and $+0.024$, without a downward trend: it is $-0.001$ at $i=11$ and $-0.013$ at $i=14$. The difference at $i=14$ is about 6.5 times $N^{-1/2}$. To prove convergence one would compare each small copy of $K$ with a uniformly placed grid. That needs the copies' positions modulo $2^{-i}$ to be equidistributed. The copies have $x\in\tfrac12 3^{-m}\mathbb Z$ and $y\in\tfrac{\sqrt3}2 3^{-m}\mathbb Z$, and this joint equidistribution is not established here. Whether the anchored prefactor converges, and to what, remains open.
