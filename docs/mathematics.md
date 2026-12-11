# Mathematical analysis

Definitions, statements and proofs for the Koch curve and Sierpiński triangle, their finite constructions and their box counts. The [counting methods](methodology.md) and [results](results.md) use this notation.

## Geometric constructions

Write $K$ and $S$ for the limiting sets, and $K_n$ and $S_n$ for their stage-$n$ constructions. For either construction, $E_n$ denotes the approximant and $E$ its limit. Each step uses $m$ similarities of ratio $r=1/b$. The characteristic feature at stage $n$ has size $b^{-n}$.

### Koch curve

Start with the segment $K_0$ from $(0,0)$ to $(1,0)$. To replace an oriented segment from $p$ to $q$, set $u=(q-p)/3$ and let $R$ be counterclockwise rotation through $\pi/3$. Join the points

$$
p,\quad p+u,\quad p+u+Ru,\quad p+2u,\quad q.
$$

The middle two segments form the sides of an equilateral triangle on the middle third. Each replacement quadruples the segment count and divides each segment length by three. Thus $K_n$ has $4^n$ segments of length $3^{-n}$ and total length $L_n=(4/3)^n$. All stages lie in the closed triangle with base $K_0$ and apex $(1/2,\sqrt{3}/6)$.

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

The multiplicative constants disappear in the dimension ratios, and rescaling the argument by $\sqrt2$ preserves their limits. Thus both dimensions are independent of the grid offset. Monotonicity of the minimal cover number permits restriction to dyadic scales. For $2^{-k-1}<\delta\le2^{-k}$ the numerator lies between the logarithms of the cover numbers at these two dyadic scales, and the corresponding denominators have ratio $(k+1)/k\to1$. The same argument applies to any decreasing sequence tending to zero with successive scale ratios bounded away from zero.

**Prefactor bounds.** The open set condition gives positive Hausdorff measure. At sufficiently small $\varepsilon$, the occupied cells therefore give $N_\varepsilon(E)(\sqrt2\,\varepsilon)^D\ge c>0$, since covers with maximal diameter tending to zero must have their sums of $D$th powers bounded away from zero. For the upper bound, cover the limit by its stage-$j$ copies, taking $j$ so their diameters lie in $(\varepsilon/b,\varepsilon]$. The $m^j$ copies then meet at most $4m^j=O(\varepsilon^{-D})$ cells. Consequently,

$$
\ln N_\varepsilon(E)=-D\ln\varepsilon+\ln C(\varepsilon),
\qquad C(\varepsilon)=\varepsilon^D N_\varepsilon(E),
$$

with $C(\varepsilon)$ bounded above and away from zero.

On the dyadic sequence $\varepsilon_i=2^{-i}$ write $x_i=\ln\varepsilon_i$ and $y_i=\ln N_{\varepsilon_i}(E_n)$. For a contiguous window $W$ of indices, $\hat D_W$ is the negative least-squares slope of $y_i$ against $x_i$, and $e_W(n)=\hat D_W-D$ is its signed difference from the limiting dimension. A local slope $D_{\mathrm{loc}}$ is the negative secant slope between two scales.

## Dimensions of finite approximants

**Proposition 5.1.** For each finite $n$, $\dim_B K_n=1$ and $\dim_B S_n=2$. Every non-empty finite point set has box dimension zero.

A segment of length $\ell$ meets at least $\ell/(\sqrt2\,\varepsilon)$ cells because each cell contains at most $\sqrt2\,\varepsilon$ of its length. Its projected lengths are $\ell|\cos\theta|$ and $\ell|\sin\theta|$, where $\theta$ is its direction. As its coordinates vary monotonically, the successive cell indices change by one in at least one coordinate whenever a new cell is met. Thus the cell count is at most one plus the sum of the two index ranges, which is at most $2\ell/\varepsilon+3$. A single segment gives the lower bound for $K_n$, and summation over segments gives the upper bound. These bounds have order $\varepsilon^{-1}$ at fixed $n$. For $S_n$, the occupied cells cover area $A_n>0$, and a bounded square meets $O(\varepsilon^{-2})$ cells. Hence $A_n/\varepsilon^2\le N_\varepsilon(S_n)=O(\varepsilon^{-2})$. For a finite point set $P$, $1\le N_\varepsilon(P)\le|P|$, which gives dimension zero.

For a finite sample $P(\varepsilon)\subset E_n$, inclusion gives $N_\varepsilon(P(\varepsilon))\le N_\varepsilon(E_n)$, and $N_\varepsilon(P)=|P|$ for a fixed finite $P$ and sufficiently small $\varepsilon$.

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

The first identity follows from Proposition 5.1. For fixed $\varepsilon$, the hypothesis of Proposition 6.2 eventually holds, so $|R(n,\varepsilon)-\ln N_\varepsilon(E)/(-\ln\varepsilon)|\le\ln 9/(-\ln\varepsilon)$. This bound tends to zero with $\varepsilon$, giving the second identity. The same argument applies along any path with $\varepsilon\downarrow0$ and $\xi\ge1$.

### Sierpiński stabilisation

**Proposition 6.4 (sharp Sierpiński threshold).** Let $q_n=\frac{\sqrt3}{2+\sqrt3}\,2^{-n-1}$, the side of the largest axis-parallel square in an equilateral triangle of side $2^{-n-1}$. On grids of half-open cells $[x,x+\varepsilon)\times[y,y+\varepsilon)$, $N_\varepsilon(S_n)$ is non-increasing in $n$, and:

1. if $\varepsilon\ge q_n$, then for every grid origin the occupied cells of $S_m$ and $S$ coincide for every $m\ge n$;
2. if $\varepsilon<q_n$, there is a non-empty open set of grid origins for which $N_\varepsilon(S_n)>N_\varepsilon(S_{n+1})\ge N_\varepsilon(S)$.

The same holds with the outer boundary closed on the anchored reciprocal grids. With closed cells, part 1 holds unchanged; with open cells, part 1 holds for $\varepsilon>q_n$ and fails at $\varepsilon=q_n$. Since $S\subseteq S_m$, equality of occupied-cell sets and equality of counts are equivalent here. For dyadic scales $\varepsilon=2^{-i}$, part 1 gives $n\ge i-2$, and part 2 shows that $n=i-3$ fails for some origin.

*Proof.* Nesting gives monotonicity and $\mathcal O(S)\subseteq\mathcal O(S_m)$. An axis-parallel square of side $s$ inside a closed equilateral triangle of side $a$ with a horizontal edge must lie at distance at least $s$ from the opposite vertex measured along the altitude; the width at that level is at most $a-2s/\sqrt3$, so $s\le a\sqrt3/(2+\sqrt3)$, with equality only for one square. For an inverted triangle that square has its top edge on the horizontal edge and its two lower corners on the slanted edges.

Part 1. The boundary of every stage-$k$ triangle is the union of edges of its three corner triangles, so by induction it lies in every later stage and hence in $S$. Let $B$ be a cell meeting $S_m$ with $m\ge n$, and let $T$ be a stage-$m$ triangle meeting $B$. If $B$ meets $\partial T$, it meets $S$. Otherwise $B$ is convex, meets $T$ and misses $\partial T$, so $B\subseteq\operatorname{int}T$. Then $B$ meets a corner triangle $T'$ of $T$: if not, $B$ lies in the open removed triangle $H$ of side $2^{-m-1}\le2^{-n-1}$. Its closure is then a closed square of side $\varepsilon\ge q_n$ in $\bar H$, which forces $\varepsilon=q_n$, $m=n$ and $\bar B$ equal to the unique maximal square of $\bar H$; but the lower-left corner of that square belongs to the half-open cell $B$ and lies on a slanted edge of $H$, so $B\not\subseteq H$. Repeat with $T'$ in place of $T$. The triangles shrink to points while $B$ has positive diameter, so after finitely many steps $B$ meets the boundary of a triangle, and hence meets $S$. For the closed last row and column of the anchored grids, a cell contains points with a coordinate equal to $1$, which lie in no open hole, so the same argument applies.

Part 2. If $\varepsilon<q_n$, a closed square of side $\varepsilon$ fits in the open hole $H$ of the stage-$n$ triangle at the origin, and so does every small translate of it. Choosing the grid origin at the lower-left corner of such a square, the cell lies in $H\subseteq S_n$ and misses $S_{n+1}$.

For open cells at $\varepsilon=q_n$ the open maximal square lies in $H$. For closed cells the closed maximal square meets $\partial H\subseteq S$. $\square$

The test `test_sierpinski_threshold_is_sharp` places a cell inside the first hole at $\varepsilon=0.98\,q_n$ and checks random origins at $1.02\,q_n$ for $n\le3$.

In particular $N_{2^{-i}}(S_6)=N_{2^{-i}}(S)$ for $i\le8$, and $N_{2^{-i}}(S_n)=N_{2^{-i}}(S)$ for $i\le10$ and $n\ge8$.

### Koch stabilisation

The Koch approximants are not nested. Two facts are used. Every vertex of $K_m$ lies on $K$ and on every later $K_n$. Every level-$m$ copy of $K$, together with the part of each later $K_n$ over the same segment, lies in that segment's closed witness triangle.

Write the level-$m$ lattice point $(a,b)$ for $x=(2a+b)/(2\cdot3^m)$ and $y=\sqrt3\,b/(2\cdot3^m)$. Every vertex of $K_m$ is such a point. Hence vertex abscissae lie in $\tfrac12 3^{-m}\mathbb Z$ and vertex ordinates in $\tfrac{\sqrt3}{2}3^{-m}\mathbb Z$.

**Lemma 6.5 (one-sided contacts).** Suppose $p\in K$ lies on a line $y=c$ and $K$ stays on one side of the line near $p$. Then $c\in\tfrac{\sqrt3}{2}3^{-m}\mathbb Z$ for some $m$, so $c=0$ if $c$ is rational. For a vertical line $x=c$ with $c$ dyadic, the same argument gives $c\in\{0,\tfrac12,1\}$.

*Proof.* Choose a copy $C\ni p$ of small enough level $m$ to lie in the neighbourhood. Suppose $y\le c$ on $C$; the other case is symmetric. Since $y(p)=c$, the maximum of $y$ over $C$ is $c$. The witness triangle of $C$ contains $C$, and its vertices are vertices of $K_{m+1}$ lying on $C$. A linear function attains its maximum over the triangle at a vertex $v$, so $y(v)=c$. A dyadic $c$ in $\tfrac12 3^{-m}\mathbb Z$ lies in $\tfrac12\mathbb Z$. $\square$

The line $x=\tfrac12$ meets $K$ only at the apex, and $K$ lies on both sides of it there. The lines $x=0$ and $x=1$ meet $K$ only at its endpoints.

**Proposition 6.6.** Let $\varepsilon=2^{-i}$ on the anchored grid with unit-square closure. Suppose no grid vertex $(j\varepsilon,k\varepsilon)$ with $k\ge1$ lies on $K$. Then there is an $n_0$ with $N_\varepsilon(K_n)=N_\varepsilon(K)$ for every $n\ge n_0$.

*Proof.* There are finitely many cells, so it suffices to treat one cell $B$. If $K$ misses the closure $\bar B$, then $\mathrm{dist}(K,\bar B)>0$. Because $d_H(K_n,K)\le3^{-n}$, $K_n$ misses $B$ for large $n$.

Otherwise take $p\in K\cap\bar B$. Suppose first that $p$ lies inside $B$ or on the relative interior of an edge. Lemma 6.5 and the remarks above give one of two cases. Either $K$ has points on both sides of that edge's line arbitrarily close to $p$, and so meets the interior of $B$. Or the edge is part of the baseline $y=0$, where the closed bottom edge belongs to $B$. In both cases a small disc $U$ about a point of $K$ meets the witness triangle of $K$ only inside $B$. The witness triangle contains every $K_n$, so $K_n$ meets $U$ and hence $B$ for large $n$.

By hypothesis, a corner of $B$ that lies on $K$ is on $y=0$. Such a corner is an endpoint of $K$ or a dyadic point of the Cantor set $K\cap\{y=0\}$. A dyadic point in $(0,1)$ is not an endpoint of a removed interval, so Cantor points lie on both sides of it. Hence $p$ can be replaced by a point on the relative interior of an edge of $B$, which reduces to the previous case. $\square$

**Certificate.** The function `certify_koch` in [stabilisation.py](../src/fractal_dimension/stabilisation.py) descends through the copies of $K$ level by level.

1. It marks a cell yes at level $m$ when the cell contains a lattice vertex of $K_m$. Box indices of lattice points are computed in exact integer arithmetic.
2. It discards a copy once every cell meeting its witness triangle is already marked. A floating-point separation test treats a cell as meeting the triangle unless the gap exceeds $10^{-12}$.

If no copy remains at level $L$, the marked cells are exactly those met by $K$ and by every $K_n$ with $n\ge L$. No hypothesis on grid vertices is used.

**Proposition 6.7.** On the anchored dyadic grids, $N_{2^{-i}}(K)=2,6,14,32,90,200,538,1254,3184,7402$ for $i=1,\ldots,10$. Equality $N_{2^{-i}}(K_n)=N_{2^{-i}}(K)$ holds for every $n\ge n_0$, with $n_0=1,1,2,3,5,5,7,7,8,10$. Depths below the certified level are covered by exact counts of $K_n$. The 16 translated grids of the offset experiment are also certified, up to level $13$. The same procedure certifies the anchored triadic grids $\varepsilon=3^{-i}$ for $i\le7$, the quarter-octave grids $\varepsilon=2^{-k/4}$ for $4\le k\le48$, and the dyadic grids down to $i=15$. On triadic grids some vertices lie on grid lines; the half-open test on the axes is exact.

In particular $N_{2^{-i}}(K_9)=N_{2^{-i}}(K)$ for $i\le9$ and $N_{2^{-10}}(K_9)=N_{2^{-10}}(K)-4$.

**Proposition 6.8.** Fix a countable set of scales. For Lebesgue-almost every grid origin, the translated half-open grid has the following property at every one of these scales: $N_\varepsilon(K_n)=N_\varepsilon(K)$ for all sufficiently large $n$.

*Proof.* By Lemma 6.5, a one-sided contact with a horizontal or vertical line occurs only at heights in $\tfrac{\sqrt3}2 3^{-m}\mathbb Z$ or abscissae in $\tfrac12 3^{-m}\mathbb Z$. These are countable sets, so almost every origin puts no grid line through such a point. $K$ has zero area because $D<2$, so almost every origin also puts no grid corner on $K$. With no corners on $K$ and no one-sided contacts, the proof of Proposition 6.6 applies to every cell. $\square$

**Remark.** In Proposition 6.6 the hypothesis can be replaced by: $K$ meets, arbitrarily close to $p$, the open quadrant at $p$ facing into the cell, for every grid vertex $p\in K$ with $k\ge1$. Then $K$ meets the interior of the cell and the first case of the proof applies. No lattice vertex is a grid vertex with $k\ge1$, because lattice vertices have $y\in\sqrt3\,\mathbb Q$.

**Proposition 6.9.** Let $p\in K$ have dyadic coordinates with $y>0$, and suppose $p$ is not a lattice vertex. Then $p$ lies in the interior of the witness triangle of every copy of $K$ that contains it.

*Proof.* Suppose $p$ lies on an edge of the witness triangle of a copy at level $m$. The edge lies on a line through two vertices of $K_{m+1}$. Those vertices have rational $x$ and $y\in\sqrt3\,\mathbb Q$, so the line has a point $(x_0,\sqrt3y_0)$ and a direction $(r,\sqrt3q)$ with $x_0,y_0,r,q$ rational. If $r\ne0$, the parameter of $p$ along the line is rational because $x(p)$ is rational. Then $y(p)\in\sqrt3\,\mathbb Q$, which forces $y(p)=0$. If $r=0$, the edge is vertical at $x=x_0\in\tfrac12 3^{-m}\mathbb Z$, and a dyadic $x_0$ in $[0,1]$ is $0$, $\tfrac12$ or $1$. These lines meet $K$ only at lattice vertices. $\square$

Witness triangles are nested, so a point on an edge of one lies on an edge at every finer level. A non-vertex point of $K$ lies on the boundary of a witness triangle if and only if $K$ lies locally on one side of a line through it.

Write addresses with letters $1,2,3,4$ for $f_1,\ldots,f_4$. Call a sequence of letters *base* if it lies in $\{1,4\}^{\mathbb N}$, and *side* if every letter $1$ or $3$ is followed by $1$ or $2$ and every letter $2$ or $4$ is followed by $3$ or $4$.

**Lemma 6.10.** Let $p\in K$ not be a lattice vertex, with address $a_1a_2\cdots$. Then $p$ lies on the boundary of the witness triangle of its level-$m$ copy if and only if $a_{m+1}a_{m+2}\cdots$ is base or side.

*Proof.* By self-similarity take $m=0$. The copies $f_2(K)$ and $f_3(K)$ meet the base $[0,1]$ only at $\tfrac13$ and $\tfrac23$, and $f_1$, $f_4$ map the base into the base, so the non-vertex points of $K$ on the base are those with base addresses. The left edge from $0$ to $J$ contains the left edge of the witness triangle of $f_1(K)$ and the image under $f_2$ of the right edge from $J$ to $1$; $f_3(K)$ and $f_4(K)$ meet it only at $J$. Symmetrically, the right edge contains $f_3$ of the left edge and $f_4$ of the right edge. Hence a point on the left edge has first letter $1$ (and stays on a left edge) or $2$ (and moves to a right edge), and a point on the right edge has first letter $3$ (left edge next) or $4$ (right edge next). Non-vertex points have unique addresses, and the edges are closed, which gives both directions. $\square$

For $j\in\mathbb Z/12$ let $C_j$ be the open right-angled cone with edge directions $30j^\circ$ and $30j^\circ+90^\circ$. The axis-parallel quadrants are $C_0$, $C_3$, $C_6$ and $C_9$. The map $f_a$ rotates by $s_a\pi/3$ with $s=(0,1,-1,0)$, so a cone $C_j$ in the frame of a copy $f_u(K)$ is the cone $C_{j-2s_a}$ in the frame of $f_{ua}(K)$. Call the pair $(j,a)$ *dominated* if some vertex $z$ of $K_1$ satisfies $\langle z-t,e\rangle\ge0$ for both inward edge normals $e$ of $C_j$ and all three vertices $t$ of the witness triangle of $f_a(K)$.

**Lemma 6.11.** The pair $(j,a)$ is dominated unless $j\in\{0,1\}$ and $a\in\{3,4\}$, or $j\in\{2,3\}$ and $a\in\{1,2\}$, or $j\in\{7,8\}$ and $a\in\{1,4\}$. If $(j,a)$ is dominated by $z$, then $z-t\in C_j$ for every interior point $t$ of the witness triangle of $f_a(K)$.

*Proof.* The [level-one table](../results/extensions/e10_level_one.csv) gives a dominating vertex for each of the other $36$ pairs. The check is exact: the vertices of $K_1$ and of the four witness triangles are $(p+q\omega)/9$ with integers $p,q$, and for a direction at $30k^\circ$ the inner product with $(p+q\omega)/9$ is a positive multiple of an integer linear form in $2p+q$ and $q$. For the second statement, $t\mapsto\langle z-t,e\rangle$ is a non-constant affine function that is non-negative at the vertices of the triangle, so it is positive on the interior. $\square$

**Theorem 6.12.** If $p\in K$ lies in the interior of every witness triangle that contains it, then $K$ meets every open axis-parallel quadrant with apex $p$ arbitrarily close to $p$.

*Proof.* Suppose $K$ misses $(p+Q)\cap B(p,r)$ for a quadrant $Q$. Let $a_1a_2\cdots$ be an address of $p$, take $m_0$ with $3^{-m_0}<r$, and for $m\ge m_0$ let $C_{j_m}$ be the image of $Q$ in the frame of the level-$m$ copy, so $j_{m+1}=j_m-2s_{a_{m+1}}$. The point $p$ lies in the interior of the witness triangle of its level-$(m+1)$ copy. If $(j_m,a_{m+1})$ were dominated by $z$, Lemma 6.11 would give a point of $K$ (the image of $z$, a vertex of $K_{m+1}$) in $p+Q$ at distance at most $3^{-m}$ from $p$. So no pair $(j_m,a_{m+1})$ with $m\ge m_0$ is dominated. If $j_{m_0}\in\{7,8\}$, then every later letter is $1$ or $4$ and the cone does not change, so $a_{m_0+1}a_{m_0+2}\cdots$ is base. Otherwise $j_{m_0}\in\{0,1,2,3\}$. Letters $1$ and $3$ lead to cone $2$ or $3$, where the next letter is $1$ or $2$; letters $2$ and $4$ lead to cone $0$ or $1$, where the next letter is $3$ or $4$. So $a_{m_0+1}a_{m_0+2}\cdots$ is side. The point $p$ is not a lattice vertex, because lattice vertices lie on edges of witness triangles. Lemma 6.10 then puts $p$ on the boundary of the witness triangle of its level-$m_0$ copy, a contradiction. $\square$

**Corollary 6.13.** For every $i\ge1$, on the anchored grid of side $2^{-i}$ with unit-square closure, $N_{2^{-i}}(K_n)=N_{2^{-i}}(K)$ for all sufficiently large $n$.

*Proof.* Let $p\in K$ be a grid vertex with $k\ge1$. Its coordinates are dyadic with $y>0$, so it is not a lattice vertex, and by Proposition 6.9 it lies in the interior of every witness triangle containing it. By Theorem 6.12, $K$ meets the open quadrant at $p$ facing into the cell arbitrarily close to $p$, which is the condition of the remark. $\square$

Proposition 6.9 does not extend to triadic coordinates: $K$ lies locally to the left of $x=\tfrac23$ along a Cantor set.

**Proposition 6.14.** Let $A$ be the set of points of $K$ near which $K$ avoids some open axis-parallel quadrant. Then $\dim_HA=\ln2/\ln3$.

*Proof.* $K$ lies in $\{y\ge0\}$, so $A$ contains the middle-thirds Cantor set $K\cap\{y=0\}$, of dimension $\ln2/\ln3$. By Theorem 6.12, every point of $A$ lies on the boundary of a witness triangle containing it. The lattice vertices are countable. By Lemma 6.10, every other such point is $f_u(x)$ for a word $u$ and a point $x$ with a base or side address. There are $2^n$ base words and $4\cdot2^{n-1}$ side words of length $n$, and their copies have diameter $3^{-n}$, so both sets have upper box dimension at most $\ln2/\ln3$. $A$ lies in a countable union of their images. $\square$

The sliding-window graph of the [quadrant-avoidance script](../scripts/quadrant_avoidance.py) gives the bound $\dim_HA\le\ln2.05816/\ln3=0.6571$ at window length $8$ ([spectral-radius table](../results/extensions/e10_quadrant_avoidance.csv)).

### Exact description of the quadrant-avoidance set

Let $H$ be the closed witness triangle of $K$, and $V$ the set of vertices of all $K_m$ (the points $f_u(0)$ and $f_u(1)$).

**Theorem 6.15.** The following sets are equal:

1. $A$, the points of $K$ near which $K$ avoids some open axis-parallel quadrant;
2. the points $p\in K$ near which $K$ avoids an open half-plane whose boundary line passes through $p$;
3. $\bigcup_u f_u(K\cap\partial H)$, over all finite words $u$;
4. $V$ together with the non-vertex points of $K$ whose address has a base or side tail.

*Proof.* (3)=(4): $V\subseteq\bigcup_u f_u(K\cap\partial H)$ because $0,1\in\partial H$, and for non-vertex points Lemma 6.10 identifies $f_u(K\cap\partial H)$ with the points whose tail after $u$ is base or side.

$(4)\subseteq(2)$: Let $p\in f_u(K\cap\partial H)$ be a non-vertex point. Distinct copies of the same level meet only at vertices, and each copy is compact, so $K\cap B(p,r)\subseteq f_u(K)\subseteq f_u(H)$ for small $r$. As $p$ is not a corner of $f_u(H)$, it lies in the relative interior of an edge, and $K$ near $p$ lies in the closed half-plane bounded by that edge's line. For a vertex $p$, $K$ near $p$ is contained in one or two closed sectors of angle $\pi/6$ whose edges have directions in $\frac\pi6\mathbb Z$ (the corners of the witness triangles of the copies meeting at $p$). The two segments of $K_m$ at a junction meet at an angle of $60^\circ$ or $120^\circ$, so the sectors lie in a closed angle of at most $180^\circ$, and the complementary open half-plane is free.

$(2)\subseteq(1)$: an open half-plane $\{\langle x-p,\nu\rangle<0\}$ contains $p+Q$ for the open axis-parallel quadrant $Q$ whose closure contains $-\nu$.

$(1)\subseteq(4)$: Theorem 6.12 shows that a non-vertex point of $A$ lies on the boundary of the witness triangle of one of its copies, and Lemma 6.10 converts this into a base or side tail. $\square$

So $A$ is exactly the set of points with a local supporting line, and the axis-parallel family plays no special role once the supporting line exists; it matters only in Theorem 6.12, where the 30-degree lattice of witness-triangle directions and the four axis quadrants fit together (compare Theorem 6.18).

**Corollary 6.16.** Let $s=\ln2/\ln3$.

1. $A$ is a dense, meagre $F_\sigma$ subset of $K$; its complement in $K$ is a dense $G_\delta$.
2. $\dim_HA=\dim_PA=s$, while $\underline\dim_BA=\overline\dim_BA=\ln4/\ln3$.
3. $\mathcal H^s\restriction A$ is $\sigma$-finite, but $\mathcal H^s(A\cap U)=\infty$ for every open $U$ meeting $K$. In particular $\mathcal H^{D_K}(A)=0$.

*Proof.* (1) $V\subseteq A$ is dense in $K$. Each $f_u(K\cap\partial H)$ is compact, and it contains no relatively open subset of $K$, since such a subset contains a copy of $K$, of Hausdorff dimension $D_K>s$. (2) The base and side sets have upper box dimension at most $s$ (Proposition 6.14), so their similar images do too. Packing dimension is countably stable and bounded by the upper box dimension, which gives $\dim_PA\le s\le\dim_HA$. Box dimensions do not change under closure, and $\bar A=K$. (3) Each piece has finite $\mathcal H^s$ measure. Let $C=K\cap\{y=0\}$, the middle-thirds Cantor set, with $\mathcal H^s(C)=1$ (Falconer 2014). For words $u$ ending in $2$ or $3$ the sets $f_u(C)$ are disjoint up to vertices: a non-vertex point in $f_u(C)\cap f_v(C)$ with $v=uw$ would need $w\in\{1,4\}^*$, contradicting the last letter of $v$. There are $2\cdot4^{n-1}$ such words of length $n$, each with $\mathcal H^s(f_u(C))=2^{-n}$, and $\sum_n2^{n-1}=\infty$. Every open $U$ meeting $K$ contains a copy $f_v(K)$, and $f_v(A)\subseteq A$. $\square$

### Rotated cones

For an open convex cone $C$ with apex $0$ and aperture below $\pi$, let $A(C)$ be the set of $p\in K$ with $K\cap(p+C)\cap B(p,r)=\emptyset$ for some $r>0$. Write $C_r$ for $C$ rotated by $60r$ degrees and

$$
\Gamma_r(C)=\{x\in K: K\cap(x+C_r)=\emptyset\},\qquad r\in\mathbb Z/6.
$$

Each $\Gamma_r$ is compact: if $x_k\to x$ and $y\in K\cap(x+C_r)$, then $y\in x_k+C_r$ for large $k$ because the cone is open. These are cone versions of the *visible parts* studied by Falconer and Fraser (2013), who show that the part of a set like $K$ visible along a single direction has dimension $1$; requiring visibility through a whole open cone is a stronger condition.

**Proposition 6.17.** If $f_u$ rotates by $60\rho_u$ degrees, then $A(C)\setminus V=\bigcup_uf_u(\Gamma_{-\rho_u}(C))\setminus V$, and $\dim_HA(C)=\max_r\dim_H\Gamma_r(C)$.

*Proof.* For a non-vertex $p\in A(C)$ choose a copy $f_u(K)\ni p$ inside $B(p,r)$ that contains $K\cap B(p,r')$ for some $r'>0$; it misses $p+C$, and in its frame this reads $x\in\Gamma_{-\rho_u}$ with $p=f_u(x)$. Conversely, near a non-vertex $p=f_u(x)$, $K$ coincides with $f_u(K)$. The words $2^k$ realise every rotation, which gives the dimension formula. $\square$

If $x\in\Gamma_r$ has first letter $a$, then $x=f_a(x')$ with $x'\in\Gamma_{r-s_a}$. The [cone-spectrum script](../scripts/cone_spectrum.py) turns this into two graphs on states $(r,\text{last }L-1\text{ letters})$ with edges the words $w$ of length $L$:

* an edge is removed from the *upper graph* when a vertex $z$ of $K$ satisfies $z-t\in\bar C_r$ for all three vertices $t$ of $f_w(H)$; then $z-x\in C_r$ for every interior point $x$ of $f_w(H)$ (as in Lemma 6.11), so only witness-boundary points use removed edges;
* an edge is kept in the *lower graph* when, for each $b\neq w_1$, a normal $\nu$ with $\langle c,\nu\rangle\le0$ on $C_r$ satisfies $\max_{f_w(H)}\langle\cdot,\nu\rangle\le\min_{f_b(H)}\langle\cdot,\nu\rangle$; then $(x+C_r)\cap f_b(K)=\emptyset$ for every $x\in f_w(H)$, and every address that is a path of kept edges defines a point of $\Gamma_r$.

The upper graph gives $\dim_H\Gamma_r\le\max(s,\ln\rho/\ln3)$, where $\rho$ is its spectral radius and $s$ accounts for the witness-boundary points. The closed walks of length $N$ at a node of the lower graph form a set $W_N$ of words whose free concatenations are again paths, so they generate a sub-system of $\{f_w:|w|=N\}$ satisfying the open set condition, and Moran's theorem gives $\dim_H\Gamma_r\ge\ln|W_N|/(N\ln3)$. Every decision entering these bounds is verified in exact arithmetic: for the cones below the edge directions have slopes in $\mathbb Q(\sqrt3)$, floating point only proposes a dominating vertex or separating normal, and the spectral radius is bounded by an exact Collatz–Wielandt ratio.

**Theorem 6.18.** Let $C^{0}$ be the open quadrant $\{x>0,y>0\}$ and $C^{15}$ its rotation by $15^\circ$. Then

$$
\dim_HA(C^{0})=\frac{\ln2}{\ln3}\approx0.6309,\qquad
0.7310\le\dim_HA(C^{15})\le\frac{\ln 2.32471796}{\ln3}<0.76788.
$$

The upper bound agrees to nine digits with $\ln(1+\psi)/\ln3$, where $\psi\approx1.3247$ is the real root of $\psi^3=\psi+1$. In particular $\dim_HA(C)$ is not invariant under rotation of $C$, and for the rotated quadrant there are points of $K$ with no local supporting line at which $K$ nevertheless avoids the cone; one is the fixed point of $f_2f_1f_3f_4$, about $(0.3625,0.0650)$, which avoids $C^{15}$ rotated by $240^\circ$.

*Proof.* For $C^0$: the upper graph with $L=4$ has Collatz–Wielandt bound $2$ ([cone-spectrum table](../results/extensions/e11_cone_spectrum.csv)), and $A(C^0)\supseteq f_u(C)$ for a copy $f_u$ rotated by $180^\circ$, in whose frame $C^0$ points downwards. For $C^{15}$: the upper graph with $L=4$ has 110 edges and Collatz–Wielandt bound $2.324718\ldots$, that is, $2.3247179581\ldots$. The lower graph with $L=7$ has $36\,624$ edges and $6.479\times10^{55}$ closed walks of length $160$ at one node, and $\ln(6.479\times10^{55})/(160\ln3)>0.7310$. The cycle $2134$ is a closed path of the lower graph from state $4$ that breaks both the base and the side rule, so its fixed point lies in $\Gamma_4\setminus\bigcup_uf_u(K\cap\partial H)$. $\square$

The lower bound of Theorem 6.18 comes from separating whole witness triangles, and it cannot reach the upper bound by refinement alone: the extremal configuration is tangent. Replacing triangles by the exact convex hulls of the graph-directed sets closes the gap.

**Theorem 6.19.** $\dim_HA(C^{15})=\dim_PA(C^{15})=\dfrac{\ln(1+\psi)}{\ln3}\approx0.76788$, where $\psi$ is the real root of $\psi^3=\psi+1$; equivalently $1+\psi$ is the real root of $\lambda^3-3\lambda^2+2\lambda-1$.

*Proof.* Let $G$ be the upper graph with $L=4$ for $C^{15}$ (110 edges, all removals verified exactly). Its non-trivial strongly connected components are a component of 16 nodes with exact Collatz–Wielandt bound $2$, and a component $\mathcal D$ of 34 nodes and 78 edges, all with cone states $3$ or $4$. The [exact script](../scripts/rotated_quadrant_exact.py) solves $(A_{\mathcal D}-(1+\psi)I)x=0$ in the field $\mathbb Q(\psi)$ and checks that the solution is unique up to scaling and has all coordinates positive (using $\psi\in(1.3247179572,1.3247179573)$). By Perron–Frobenius, the spectral radius of $\mathcal D$ is $1+\psi$, so that of $G$ is $\max(2,1+\psi)=1+\psi$.

*Upper bound.* By Proposition 6.17, $\dim A(C^{15})=\max_r\dim\Gamma_r$. A point of $\Gamma_r$ either lies on the boundary of one of its witness triangles, a set of dimension $\ln2/\ln3$, or has an address all of whose windows are edges of $G$ with the induced states. The number of such words of length $n$ is $O(n^k(1+\psi)^n)$, so these points have upper box dimension at most $\ln(1+\psi)/\ln3$. Packing dimension is countably stable and bounded by the upper box dimension.

*Lower bound.* For a node $v$ of $\mathcal D$ let $X_v$ be the set of points whose addresses are infinite paths in $\mathcal D$ from $v$; every edge out of $v$ has the same first letter $a_v$. The script proposes, by a floating-point hull iteration, a triangle $Q_v$ whose corners are vertices $f_u(0)$ or $f_u(1)$ of $K$, and then verifies exactly that $f_{a_v}(Q_u)\subseteq Q_v$ for every edge $v\to u$ of $\mathcal D$. Hence $X_v\subseteq Q_v$. For every $v$ and $b\ne a_v$ it finds a normal $\nu$ with $\langle c,\nu\rangle\le0$ on $C_{r(v)}$ and $\max_{Q_v}\langle\cdot,\nu\rangle\le\min_{f_b(H)}\langle\cdot,\nu\rangle$; six of these inequalities are equalities. Since the cone is open, $\langle y,\nu\rangle<\max_{Q_v}\langle\cdot,\nu\rangle$ for $y\in x+C_{r(v)}$, $x\in Q_v$, so $x+C_{r(v)}$ misses $f_b(K)$. Applying this at every level of the address shows $X_v\subseteq\Gamma_{r(v)}$. The graph is deterministic in the letters, so distinct closed walks of length $N$ at $v$ give distinct words; they generate a sub-system of $\{f_w:|w|=N\}$ with the open set condition whose attractor lies in $X_v$. By Perron–Frobenius, $(A_{\mathcal D}^N)_{vv}^{1/N}\to1+\psi$ along multiples of the period, and Moran's theorem gives $\dim_HX_v\ge\ln(1+\psi)/\ln3$. $\square$

The tangencies explain the slow growth of the lower bound in Theorem 6.18: each triangle-based separation fails by a margin that shrinks like $3^{-k}$ but never vanishes. The exact value $\ln(1+\psi)/\ln3$ exceeds the axis value $\ln2/\ln3$ by $0.137$.

### The orientation spectrum

For $\theta\in\mathbb R$ let $C_\theta=C^{\theta-45}$ be the open right-angled cone with bisector at angle $\theta$, so $C^{15}=C_{60}$. Replacing $C$ by its rotation through $60^\circ$ permutes the sets $\Gamma_r$, and the reflection $x\mapsto1-\bar x$ maps $K$ to itself and $C_\theta$ to $C_{180-\theta}$. So $\theta\mapsto\dim_HA(C_\theta)$ has period $60^\circ$ and is symmetric about $\theta=30^\circ$, and $[30^\circ,60^\circ]$ is a fundamental domain.

Cone avoidance is monotone: if $C\subseteq C'$ then $A(C')\subseteq A(C)$. For an interval $I=[\theta_1,\theta_2]$ put $C_I^-=\bigcap_{\theta\in I}C_\theta=C_{\theta_2}\cap C_{\theta_1}$ and $C_I^+=\bigcup_{\theta\in I}C_\theta$, both open cones. Then

$$
\dim_HA(C_I^+)\le\dim_HA(C_\theta)\le\dim_HA(C_I^-)\qquad(\theta\in I).
$$

**Theorem 6.20.** For $\theta$ in each interval below, $\dim_HA(C_\theta)=\dim_PA(C_\theta)=\ln\rho/\ln3$, where $\rho$ is the largest real root of the listed polynomial (the Perron root of the certifying component).

| Bisector $\theta$ (degrees)      | Polynomial with root $\rho$                                                          |      $\rho$ | $\dim_HA(C_\theta)$ |
|----------------------------------|--------------------------------------------------------------------------------------|------------:|--------------------:|
| $[30.00,30.52]$, $[59.49,60.00]$ | $\lambda^3-3\lambda^2+2\lambda-1$ (that is, $\rho=1+\psi$)                           | $2.3247180$ |          $0.767877$ |
| $[30.93,31.00]$, $[59.00,59.13]$ | $\lambda^9-3\lambda^8+\lambda^7+\lambda^6+2\lambda^4-\lambda^3+2\lambda^2-\lambda+1$ | $2.3158337$ |          $0.764391$ |
| $[31.41,31.51]$, $[58.48,58.57]$ | $\lambda^8-3\lambda^7+\lambda^6+\lambda^5+2\lambda^3+1$                              | $2.3034504$ |          $0.759511$ |
| $[34.12,39.16]$, $[50.84,55.87]$ | $\lambda^4-3\lambda^3+\lambda^2+\lambda+1$                                           | $2.2887950$ |          $0.753701$ |
| $[33.59,33.73]$, $[56.27,56.41]$ | $\lambda^5-2\lambda^4-\lambda^3+\lambda^2-1$                                         | $2.2829719$ |          $0.751382$ |
| $[39.48,39.63]$, $[50.44,50.51]$ | $\lambda^7-3\lambda^6+\lambda^5+\lambda^4+\lambda^3+1$                               | $2.2751666$ |          $0.748265$ |
| $[39.94,40.49]$, $[49.49,50.04]$ | $\lambda^6-3\lambda^5+\lambda^4+\lambda^3+\lambda^2+1$                               | $2.2561072$ |          $0.740608$ |
| $[40.80,40.94]$, $[49.05,49.19]$ | $\lambda^5-2\lambda^4-\lambda^2-1$                                                   | $2.2392141$ |          $0.733767$ |
| $[41.24,43.09]$, $[46.91,48.75]$ | $\lambda^3-2\lambda^2-1$                                                             | $2.2055694$ |          $0.719986$ |
| $[43.37,43.50]$, $[46.49,46.62]$ | $\lambda^7-3\lambda^6+\lambda^5+\lambda^4+\lambda^3+\lambda^2+1$                     | $2.1820910$ |          $0.710245$ |
| $[43.78,44.35]$, $[45.63,46.20]$ | $\lambda^3-\lambda^2-2\lambda-1$                                                     | $2.1478990$ |          $0.695869$ |
| $[44.68,44.75]$, $[45.24,45.39]$ | $\lambda^4-2\lambda^3-1$                                                             | $2.1069193$ |          $0.678335$ |

These intervals cover $18.9^\circ$ of the $30^\circ$ fundamental domain. On the rest the narrow graphs give the rigorous upper bounds of the [spectrum table](../results/extensions/e14_orientation_spectrum.csv), between $0.6818$ and $0.7690$.

*Proof.* The [orientation script](../scripts/orientation_spectrum.py) works on sub-intervals $I$ of the listed ones, with cone edges of rational slope (endpoints rounded inwards; the rounding is far below the two decimals shown). For each $I$ it builds the upper graphs $G^-$ of $C_I^-$ and $G^+$ of $C_I^+$, with window length $L\in\{4,5,6\}$ and all removals verified exactly. It checks that the component $\mathcal D$ of $G^+$ with the largest Collatz–Wielandt bound is also a strongly connected component of $G^-$, and that every other component of $G^-$ has a rational Collatz–Wielandt upper bound below the lower Collatz–Wielandt bound of $\mathcal D$. As in Theorem 6.19, this gives $\dim A(C_I^-)\le\ln\rho(\mathcal D)/\ln3$.

For the lower bound it runs the proof of Theorem 6.19 for $C_I^+$ and $\mathcal D$, with two changes. First, the corners of the invariant polygons $Q_v$ are points $f_u(z_\ell)$, where $z_\ell$ is the fixed point of a word map $f_\ell$. The floating-point hull iteration proposes $u$ and $\ell$; the corners are then computed exactly in $\mathbb Q(\sqrt3)$, and the inclusions $f_a(Q_w)\subseteq Q_v$ are verified exactly. Second, when no single normal separates $Q_v+C_I^+$ from $f_b(H)$, both sides are split, the first into the polygons $f_a(Q_w)$ along the edges of $\mathcal D$ and the second into $f_{bc}(H)$, up to two times. Each final pair is separated exactly, tangencies allowed. Hence $\dim_HA(C_I^+)\ge\ln\rho(\mathcal D)/\ln3$.

Finally, the Perron root is identified exactly. Let $p\in\mathbb Z[\lambda]$ be the monic polynomial of least degree with $p(A_{\mathcal D})\mathbf 1=0$, computed by exact elimination on the Krylov vectors $A_{\mathcal D}^k\mathbf 1$, with the factors $\lambda\mp1$ removed. Exact elimination over $\mathbb Q[\lambda]/(p)$ yields a vector $x$ with $A_{\mathcal D}x=\lambda x$; if it meets a zero divisor, $p$ is replaced by the factor of the resulting gcd splitting that changes sign on the Collatz–Wielandt bracket, and the listed polynomial is the final $p$. Since evaluation at a root of $p$ is a ring homomorphism, it suffices to isolate a root of $p$ in a rational interval of width $10^{-30}$ inside the bracket and to check that $x$ is positive there. By Perron–Frobenius that root is $\rho(\mathcal D)$. $\square$

![Certified plateaus of the orientation spectrum and upper bounds on the uncertified ranges, over the fundamental domain and near the axis orientation.](../results/extensions/fig_e14_orientation_spectrum.png)

**Remark 6.21.** (1) The certified values are symmetric about $\theta=45^\circ$. This symmetry is not implied by those above, and the two halves of the fundamental domain were certified independently.

(2) The spectrum is not monotone on $[30^\circ,45^\circ]$: the plateau $0.751382$ near $33.6^\circ$ lies below the plateau $0.753701$ on $[34.12^\circ,39.16^\circ]$.

(3) Each increase of $L$ resolves new, narrower plateaus inside the previous gaps. Just beyond the end of each plateau examined, an exact corner of an invariant polygon $Q_v$ and an exact point of $K$ differ by a vector in $C_I^+$, so the lower-bound certificate fails at that window length however finely $I$ is split. This is consistent with a staircase with infinitely many plateaus; we do not prove it.

(4) At $\theta=45^\circ$ the dimension is $\ln2/\ln3\approx0.631$ (Theorem 6.18), below every certified value. The plateau $0.678335$ extends to within $0.25^\circ$ of $45^\circ$ on both sides, and on $(44.75^\circ,45.24^\circ)$ the upper bound is $0.6818$. Whether $\theta\mapsto\dim_HA(C_\theta)$ is continuous at $45^\circ$ is open.

## Crossover models

The following identities hold for counts averaged over the grid origin. Applied to a fixed grid they are approximations, and sums over components ignore shared cells.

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

For the octave $[\varepsilon,2\varepsilon]$ the geometric midpoint is $\xi_{\mathrm{mid}}=\sqrt2\,\varepsilon b^n$.

### Grid alignment

The rescaling from $(n,\varepsilon)$ to $(n-1,2\varepsilon)$ preserves $\xi$ for Sierpiński. On the anchored dyadic grid, the first two corner copies have aligned horizontal translations in units of $\varepsilon$ whenever $\varepsilon\le1/2$. For $\varepsilon\le1/4$ the third copy is aligned horizontally as well, but its vertical translation is incommensurate with that grid. For Koch, the copies $f_2(K)$ and $f_3(K)$ are rotated by $\pm\pi/3$ relative to the grid, and $\varepsilon\mapsto3\varepsilon$ does not preserve the dyadic scale sequence.

For a fixed window $W$, let $e_W(E)$ denote the signed difference from $D$ of the same fit to the limit set. Then $e_W(n)=e_W(E)+[e_W(n)-e_W(E)]$. The first term depends on the grid and the scale range; the second on the depth. Proposition 6.4 makes that term exactly zero for Sierpiński once $n$ reaches the threshold for the finest scale in $W$. Propositions 6.6 and 6.7 make it zero for Koch on the anchored dyadic fine window once $n\ge10$. For any fixed window covered by the propositions, $e_W(n)$ is eventually constant.

## Prefactor oscillation

Write $N_\varepsilon(K)\varepsilon^{D}$ for the prefactor. Average the grid origin uniformly over $[0,\varepsilon)^2$ on the infinite half-open grid. As in the triangle-count model, the mean count is $\tilde N_\varepsilon(K)=\mathrm{area}(K\oplus\varepsilon Q)/\varepsilon^2$, where $Q$ is the unit square. Let $Q_\varphi$ be $Q$ rotated by $\varphi$, and put $V_\varphi(\varepsilon)=\mathrm{area}(K\oplus\varepsilon Q_\varphi)$, $s=-\ln\varepsilon$ and $Z_\varphi(s)=\varepsilon^{D-2}V_\varphi(\varepsilon)$. Then $\tilde N_\varepsilon(K)\varepsilon^D=Z_0(s)$. Let $O_\varphi(\varepsilon)$ be the sum of the three areas $\mathrm{area}\big((K_j\oplus\varepsilon Q_\varphi)\cap(K_{j+1}\oplus\varepsilon Q_\varphi)\big)$ over adjacent first-level copies $K_j$ and $K_{j+1}$.

**Proposition 8.1.** There is a continuous function $G$ of period $\ln3$ with $\tilde N_\varepsilon(K)\varepsilon^D-G(-\ln\varepsilon)\to0$ as $\varepsilon\to0$. For $0<\varepsilon\le0.06$,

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

*Proof.* A rigorous proof is Proposition 8.4 below; the original double-precision argument follows. The vertices of $K_8$ lie on $K$, and $K$ lies in the union of the witness triangles of the $K_8$ segments. The neighbourhoods of these two sets bracket every area and overlap in Proposition 8.1, giving lower and upper bounds for $G$. The [prefactor script](../scripts/prefactor.py) evaluates them at 24 phases over one period, in double precision. At $t=0.754$ the upper bound is $1.18506$, and at $t=1.074$ the lower bound is $1.18636$. Over the sampled phases the bounds lie in $[1.18494,1.18647]$, so $G$ varies by about $0.13\%$. Repeating the computation with $K_9$ at these two phases tightens the bounds to $1.185054$ and $1.186428$, as recorded in the [prefactor checks](../results/extensions/e7_prefactor_checks.csv). $\square$

The polygon areas are computed in double precision, not interval arithmetic; the relative rounding error is of order $10^{-15}$ and the separation is $1.4\times10^{-3}$.

Put $a=\tfrac12+\tfrac{\sqrt3}6\,\mathrm i$, $g_1(z)=a\bar z$ and $g_2(z)=\bar a\bar z+a$. Then $K=g_1(K)\cup g_2(K)$, each $g_k$ has ratio $1/\sqrt3$, and $g_1g_1,g_1g_2,g_2g_1,g_2g_2$ are $f_1,f_2,f_3,f_4$.

**Proposition 8.3 (half period).** $G$ has period $\tfrac12\ln3$. Along $\varepsilon=2^{-i}$ the phases $i\ln2$ modulo $\tfrac12\ln3$ are equidistributed, so the conclusion of Proposition 8.2 is unchanged.

*Proof.* Let $P_\varphi(\varepsilon)=\mathrm{area}\big((g_1(K)\oplus\varepsilon Q_\varphi)\cap(g_2(K)\oplus\varepsilon Q_\varphi)\big)$. Take $Q$ centred, so that it is symmetric under reflection. The linear part of $g_1$ is a reflection followed by a rotation through $\pi/6$, so $g_1(K)\oplus\varepsilon Q_\varphi=g_1(K\oplus\sqrt3\,\varepsilon Q_{\pi/6-\varphi})$. For $g_2$ the angle is $-\pi/6-\varphi$. Both maps permute the classes $0,\pi/6,\pi/3$ modulo $\pi/2$. Inclusion–exclusion for two sets is exact, so averaging over the classes gives

$$
\bar V(\varepsilon)=\tfrac23\bar V(\sqrt3\,\varepsilon)-\bar P(\varepsilon).
$$

Since $3^{-D/2}=\tfrac12$, this becomes $\bar Z(s)=\bar Z(s-h)-\bar p(s)$ with $h=\tfrac12\ln3$ and $\bar p(s)=\varepsilon^{D-2}\bar P(\varepsilon)$.

The halves lie in the triangles with vertices $0,a,\tfrac13$ and $a,1,\tfrac23$, which meet only at the apex $a$. At $a$ these triangles occupy sectors of angle $\pi/6$ whose directions differ by between $\pi/3$ and $2\pi/3$. As in Proposition 8.1, only points within $2\sqrt{2/3}\,\varepsilon$ of $a$ contribute to $P_\varphi(\varepsilon)$. Near $a$ the two halves are images of $K$ near its endpoints, and $K\cap B(1,r)$ and $K\cap B(0,r)$ are invariant under the homotheties $f_4$ and $f_1$ for $r\le\tfrac13$. Hence both halves are invariant within distance $1/(3\sqrt3)$ of $a$ under the homothety of ratio $\tfrac13$ about $a$. This gives $P_\varphi(\varepsilon/3)=P_\varphi(\varepsilon)/9$ and $\bar p(s+2h)=\bar p(s)/4$ for $\varepsilon\le1/(6\sqrt2)$. The sum $\sum_m\bar p(s+mh)$ therefore converges, so $\bar Z(s+kh)$ has a limit as $k\to\infty$. That limit is unchanged when $s$ is replaced by $s+h$. Along even $k$ it equals $G(s)$, so $G(s+h)=G(s)$. Since $2\ln2/\ln3$ is irrational, the phases are equidistributed. $\square$

The proof also gives $G(s)=\bar Z(s)-\tfrac43\bar p(s+h)-\tfrac13\bar p(s)$ for $\varepsilon\le1/(6\sqrt2)$. Bounding these areas with $K_8$ as in Proposition 8.2 gives a second enclosure of $G$; at both extreme phases it contains the band of Proposition 8.2 ([prefactor checks](../results/extensions/e7_prefactor_checks.csv)).

**Proposition 8.4.** $G(-\ln\tfrac{9}{100})\in[1.185038,1.185067]$ and $G(-\ln\tfrac{57}{500})\in[1.186425,1.186446]$. Hence $\max G-\min G>1.35\times10^{-3}$.

*Proof.* Put $h=\tfrac12\ln3$ and $e=e^{-s}\le1/(6\sqrt2)$. The two-piece recursion $\bar Z(s)=\bar Z(s-h)-\bar p(s)$ of Proposition 8.3 is exact for every $s$, and the scaling $\bar p(s+2h)=\bar p(s)/4$ holds for $e\le1/(6\sqrt2)$, hence also at $s+h$. Summing the two geometric series in $G(s)=\bar Z(s)-\sum_{j\ge1}\bar p(s+jh)$ and eliminating $\bar p$ gives

$$
G(s)=\frac{4\bar Z(s+h)-\bar Z(s-h)}3
=\frac{e^{D-2}}9\Big(6\sum_\varphi V_\varphi(e/\sqrt3)-\tfrac23\sum_\varphi V_\varphi(\sqrt3\,e)\Big),
$$

using $3^{D/2}=2$; the sums run over $\varphi\in\{0,\pi/6,\pi/3\}$. Only areas of neighbourhoods of $K$ itself appear, so no intersection areas need to be enclosed. In the frame rotated by $-\varphi$, the squares of side $d$ centred at the vertices of $K_9$ lie in $K\oplus dQ_\varphi$, and $K\oplus dQ_\varphi$ lies in the union of the axis-parallel bounding boxes of the level-$9$ witness triangles grown by $d/2$. All coordinates are $(A+B\sqrt3)/\mathrm{den}$ with integers $A,B,\mathrm{den}$, and $e\in\{9/100,57/500\}$ keeps $d$ in that form. The [certified-prefactor script](../scripts/prefactor_certified.py) rounds them inwards (lower bound) or outwards (upper bound) to the grid $2^{-40}$ using `math.isqrt`, and measures the unions of the resulting integer rectangles exactly by a sweep. The factor $e^{D-2}$ is enclosed with the `decimal` module, whose `ln` and `exp` are correctly rounded, at 60 digits with relative pad $10^{-50}$. The result ([table](../results/extensions/e12_prefactor_certified_m9.csv)) is $G(-\ln0.09)/G(-\ln0.114)\in[0.998813,0.998855]$; the stated intervals follow from the same integers. At depth $7$ the enclosures already separate (ratio at most $0.99924$), which the test suite rechecks. $\square$

This makes Proposition 8.2 a computer-assisted theorem: $\tilde N_\varepsilon(K)\varepsilon^D$ has no limit, and along $\varepsilon=2^{-i}$ its limit points fill $[\min G,\max G]$, an interval of length greater than $1.35\times10^{-3}$.

### Anchored grid

Propositions 8.1–8.3 concern the count averaged over grid positions. Put $a_i=\ln(N_{2^{-i}}(K)2^{-iD})$ on the anchored grid. The [anchored-prefactor table](../results/extensions/e9_anchored_prefactor.csv) gives certified values for $i\le15$, with $a_i\in[-0.182,0.195]$ and $\ln G\in[0.1697,0.1710]$. For $9\le i\le15$, $a_i-\ln G(i\ln2)\in[-0.0132,0.0243]$.

**Open problem.** Determine whether $a_i-\ln G(i\ln2)\to0$ as $i\to\infty$.

A level-$m$ copy of $K$ has translation in $\tfrac12 3^{-m}\mathbb Z\times\tfrac{\sqrt3}{2}3^{-m}\mathbb Z$. A proof by comparison of each copy with a uniformly placed grid requires equidistribution of these translations modulo $2^{-i}$, which is not established.
