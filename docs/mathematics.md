### Mathematical analysis

The box counts compare finite constructions of the Koch curve and Sierpiński triangle with their self-similar limits. This distinction determines what the fitted slopes measure. See the [counting and fitting methods](methodology.md) and [numerical results](results.md).

#### Geometric constructions

Write $K$ and $S$ for the limiting sets, and $K_n$ and $S_n$ for their stage-$n$ constructions. For either construction, $E_n$ denotes the approximant and $E$ its limit. Each step uses $m$ similarities of ratio $r=1/b$. The characteristic feature at stage $n$ has size $b^{-n}$.

##### Koch curve

Start with the segment $K_0$ from $(0,0)$ to $(1,0)$. To replace an oriented segment from $p$ to $q$, set $u=(q-p)/3$ and let $R$ be counterclockwise rotation through $\pi/3$. Join the points

$$
p,\quad p+u,\quad p+u+Ru,\quad p+2u,\quad q.
$$

The middle two segments form the sides of an equilateral triangle on the middle third. Each replacement quadruples the segment count and divides each segment length by three. Thus $K_n$ has $4^n$ segments of length $3^{-n}$ and total length $L_n=(4/3)^n$. All stages lie in the closed triangle with base $K_0$ and apex $(1/2,\sqrt{3}/6)$, as verified below.

##### Sierpiński triangle

Start with the closed filled triangle $S_0=\Delta$ with vertices $(0,0)$, $(1,0)$ and $(1/2,\sqrt{3}/2)$. At each stage retain the three closed corner triangles formed by joining the edge midpoints. The removed central triangle is open, so the sets are nested and each component's boundary persists. The $3^n$ retained triangles have side $2^{-n}$ and disjoint interiors. Their total area and sum of perimeters are

$$
A_n=\frac{\sqrt{3}}4\left(\frac34\right)^n,\qquad
3\left(\frac32\right)^n.
$$

#### Dimensions of self-similar sets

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

#### Box dimension and slope estimation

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

#### Dimensions of finite approximants

**Proposition 5.1.** For each finite $n$, $\dim_B K_n=1$ and $\dim_B S_n=2$. Every non-empty finite point set has box dimension zero.

A segment of length $\ell$ meets at least $\ell/(\sqrt2\,\varepsilon)$ cells because each cell contains at most $\sqrt2\,\varepsilon$ of its length. Its projected lengths are $\ell|\cos\theta|$ and $\ell|\sin\theta|$, where $\theta$ is its direction. As its coordinates vary monotonically, the successive cell indices change by one in at least one coordinate whenever a new cell is met. Thus the cell count is at most one plus the sum of the two index ranges, which is at most $2\ell/\varepsilon+3$. A single segment gives the lower bound for $K_n$, and summation over segments gives the upper bound. These bounds have order $\varepsilon^{-1}$ at fixed $n$. For $S_n$, the occupied cells cover area $A_n>0$, and a bounded square meets $O(\varepsilon^{-2})$ cells. Hence $A_n/\varepsilon^2\le N_\varepsilon(S_n)=O(\varepsilon^{-2})$. For a finite point set $P$, $1\le N_\varepsilon(P)\le|P|$, which gives dimension zero.

The original sampler produced a separate finite subset $P(\varepsilon)\subset E_n$ at each scale. Under the same grid convention, $\tilde N_\varepsilon=N_\varepsilon(P(\varepsilon))\le N_\varepsilon(E_n)$ by inclusion. A box can miss every sample even when it intersects the geometry. The count for a fixed cloud becomes $|P|$ at sufficiently small $\varepsilon$. Comparing $\hat D_W$ with $D$ measures how the finite construction behaves relative to its limit over the selected scales.

#### Depth and resolution limits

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

##### Sierpiński stabilisation

**Proposition 6.4.** On any axis-aligned grid of square cells of side $\varepsilon$, $N_\varepsilon(S_n)$ is non-increasing in $n$. If

$$
\varepsilon>\frac{\sqrt3}{2(2+\sqrt3)}\,2^{-n},
$$

then the occupied cells of $S_m$ and $S$ coincide for every $m\ge n$. The same statement holds with the outer boundary closed on the anchored reciprocal grids. For dyadic scales $\varepsilon=2^{-i}$ the sufficient condition is $n\ge i-2$, or $\xi\ge1/4$.

*Proof.* Nesting gives monotonicity. Any axis-aligned square of side $q$ contained in an equilateral triangle of side $a$ with a horizontal edge must fit at a distance of at least $q$ from that edge. The width there is at most $a-2q/\sqrt3$, so $q\le a\sqrt3/(2+\sqrt3)$. The bound also applies when the triangle is inverted.

Take a point of $S_n$ in an occupied cell. Shrink the cell by an equal, sufficiently small amount along each axis to obtain a closed square $Q$ that contains the point and whose side exceeds the stated threshold. Along a half-open axis shrink from the excluded edge. If both edges are included, choose an edge at positive distance from the point. At any stage $m\ge n$, suppose $Q$ meets a retained triangle $T$ but misses all three of its corner triangles. Then $Q\cap T$ lies in the open removed triangle $H$, so $Q$ misses $\partial T$. By connectedness $Q\subset\mathrm{int}T$, hence $Q\subset H$. This contradicts the square bound because $H$ has side $2^{-m-1}\le2^{-n-1}$. It follows that $Q$ meets every later stage. The decreasing compact sets $Q\cap S_m$ have non-empty intersection, so the cell meets $S$. The converse follows from $S\subseteq S_m$. $\square$

The $S_6$ counts therefore equal the limit counts at all dyadic scales $\varepsilon\ge2^{-8}$. On the fine window $i=6,\ldots,10$, equality holds at every scale from $n=8$ onwards. The [stabilisation experiment](results.md#fixed-scale-count-stabilisation) documents the first stage of equality. Its Koch results compare with the finite proxy $K_9$.

#### Crossover models

At $\varepsilon$ comparable to the unit diameter, a few cells can determine the slope. When $\xi\ll1$, a box resolves individual segments or filled triangles, and the finite construction governs the count. The following offset averages motivate descriptions of that regime. Applying them to a fixed grid introduces alignment effects and, when summing components, shared cells.

##### Segment counts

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

##### Triangle counts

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

##### Grid alignment

The rescaling from $(n,\varepsilon)$ to $(n-1,2\varepsilon)$ preserves $\xi$ for Sierpiński. On the anchored dyadic grid, the first two corner copies have aligned horizontal translations in units of $\varepsilon$ whenever $\varepsilon\le1/2$. For $\varepsilon\le1/4$ the third copy is aligned horizontally as well, but its vertical translation is incommensurate with that grid. Approximate additivity and weak dependence on the induced offsets would give $N_\varepsilon(S_n)\approx3N_{2\varepsilon}(S_{n-1})$, which would favour coincident slope curves in $\xi$. Shared cells, boundary conventions and changing offsets limit this argument. For Koch, rotations of $\pm\pi/3$ also change grid orientation, and the refinement $\varepsilon\mapsto3\varepsilon$ does not preserve the dyadic scale sequence. These mechanisms motivate the comparison, whose accuracy is empirical.

For a fixed window $W$, let $e_W(E)$ denote the signed difference from $D$ of the same fit to the limit set. Then $e_W(n)=e_W(E)+[e_W(n)-e_W(E)]$. The first term is finite-window bias, which depends on the grid and scale range. The second quantifies the effect of finite depth. Proposition 6.4 makes that term exactly zero for Sierpiński once $n$ reaches the threshold for the finest scale in $W$. The Koch proxy supplies a finite-depth comparison only. The decomposition and the factor-nine bound give no exponential law for the errors.
