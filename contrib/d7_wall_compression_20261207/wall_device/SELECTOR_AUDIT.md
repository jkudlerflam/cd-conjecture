# Selecting three markers and a prescribed data length

December 7, 2026. **[Proved at scalar order on fixed finite rings.]** Consider the seven-letter trimer bond in the [team interface](../INTERFACE.md). The port replaces $WW$ by $X_A B-X_B A$. Every adjacent pair of heads and every ordinary head immediately left of $W$ costs $U$. The bridge $sW\leftrightarrow Ws$ has amplitude $h$ for $s=A,B$. Add a unit boundary energy on $W X_s$. There is one wall chemical potential at the band scale. It suffices to favor both runs of three markers and the prescribed data spacing. The proof applies in the successive coefficient calculation below and for sufficiently small coupling on each fixed compatible ring. Its thresholds can depend on that ring.

## The cost of a run

Write $\tau=(\lambda h/(2U))^2$, with $h\to\infty$ and $h^2/U\to0$. At order $\lambda^2/U$ put $+\lambda^2/U$ on each $W$. On a neutral word containing data, a maximal run of $k\ge2$ markers has $k-1$ available port bonds. The last pair pays $U$ after emission, and each earlier pair pays $2U$. Each pair has two signed orthogonal orientations. The resulting term per run is exactly $-k\lambda^2/U$. A singleton retains its positive chemical cost. Distinct vacuum masks have disjoint single-port images at this order, since every such word has a uniquely placed pair of adjacent heads. In a ring containing just markers every emitted pair pays $2U$ for $L\ge3$, again giving zero net cost at this order.

Now consider patterns of runs $k_j\ge2$ separated by at least one datum. For the leading order in $h$ a port source must leave the high space in one bridge. Exactly one $W$ must follow the emitted $X_s t$ for $tW\to Wt$ to remove both penalties. Thus every run with $k_j\ge3$ supplies the last three sites, giving $X_s Wt$ in place of $WWW$. Each oriented source is normalized by $1/2$ from the high denominator. All bridges leave the subspace with neither penalty, so its free propagator fixes every $W$. The two charged heads lie in the distinct bulk intervals immediately flanking the new central $W$ whenever at least two $W$ sites remain. If at least three remain, these two intervals have at most one common *single* marker on a ring. A second leading source yielding these same two occupied intervals must use that marker, rebuilding $WWW$ at the same three sites. This comparison applies to different initial run layouts as well as different junctions in a given layout. The total neutral $W$ count is conserved between vacuum endpoints because $N_W+N_{\rm head}$ is an exact charge.

Let $d_j\ge1$ be the length of the data gap following run $j$. In interval coordinates, a head walking among $d$ data has express positions $X_0,\ldots,X_d$ and ordinary positions $D_0,\ldots,D_{d-1}$. The penalty excludes an ordinary head at the last position. The left switch connects $D_0,X_0$ when $d\ge1$. The one-particle matrix $H_d$ has diagonals $a,a+D$ on the two rails, terminal potential $+1$ on $X_0$, hoppings $-w,-1$ respectively and switch $-1$. Take $a=4$, $0<w\le1/2$. For $d=0$ define $H_0=[a+D+1]$ on its isolated express site. Put

$$
F(m,l)=\langle X_m,D_0|(H_m\otimes I+I\otimes H_l)^{-1}|X_m,D_0\rangle,\qquad m\ge0,\quad l\ge1.
$$

In units of $\tau$ the $g=0$ scalar from run $j$ is $-2F(d_{j-1},d_j)$ if $k_j=3$. At $k_j\ge4$ it is $-2F(0,d_j)$ because an extra $W$ immediately left of the emitted express head traps it against the central $W$. The ordinary switch at that site would make $sW$ and is projected out. At $k_j=2$ the scalar is zero. For every run these statements hold for arbitrary data occupancies. Each species walk has the same real tree after the prefix parity change, and different source orientations are orthogonal at $g=0$.

## Short-interval estimates

In $F_\infty$ the left tree is a semi-infinite pure express ray, seen from its free end, and the right tree consists of the two joined semi-infinite arms with the same $+1$ on $X_0$. With $\delta(m,l)=F_\infty-F(m,l)$ one has

$$
\delta(m,l)\ge b_m=\frac{2}{3(2D+2a+4)^{2m+2}},\qquad
\delta(n,n)\le B_n=2D^{-2n-2}+4^nD^{-2n-1}.
$$

For the first replacement keep the finite right leg and take one of its spectral values $E$. Set $b=D+a+E$ and let $r$ be the smaller positive solution of $r=1/(b-r)$. Eliminate the $m$ ordinary sites on the left leg first. The initial express-site value is $x=1/(b+1-\eta_m)$, where $\eta_m$ is the endpoint inverse of the ordinary path at spectral parameter $E$. For $m=0$ use $\eta_0=0$. The bounds $1\le E\le a+D+3$ and $0\le\eta_m\le1/(a-2w)\le1/3$ hold. The required finite value is $f_b^m(x)$ with $f_b(y)=1/(b-y)$. The identity $r-x=(1+r-\eta_m)rx$ gives a lower initial deficit $2/[3(b+1)^2]$. Each iteration multiplies it by $rf_b(y)\ge b^{-2}$. Its upper initial deficit is at most $2r^2$, each multiplier is at most $r^2$, and $r\le1/(b-1)\le1/D$. Integration against the right spectral measure proves the lower bound and an upper left deficit $2D^{-2m-2}$.

For the second replacement the left spectral measure lies in $[D+a-2,D+a+2]$. The finite right tree truncates both arms. Starting from $D_0$, the nearest omitted ordinary site is $D_l$, at distance $l$. The nearest omitted express site is farther. The walks entering an omitted site and returning have length at least $2l$. All resolvent walk weights are nonnegative, each denominator is at least $D+6$, and both arms form a path of maximum degree two. The sum of omitted weights is at most $4^l/D^{2l+1}$ by the geometric series. These estimates include one-site data gaps and an empty left interval.

## A single chemical potential

For fixed $n\ge1$ set

$$
\kappa=5B_n,\qquad F_n=F(n,n),\qquad
\nu=\frac{2F_n-\kappa(n+3)}{3},\qquad \rho=\nu+\kappa.
$$

Add $+\nu\tau$ per $W$. The unperturbed resolvent diagonal gives $F_n\ge1/(2a+D)$ at $n\ge1$ by the spectral Jensen inequality (or the nonnegative walk expansion). Choose finite $D$ large enough that $\nu>0$,

$$
2b_{n-1}>n\kappa+4B_n,\quad \rho>n\kappa+4B_n,
\quad 2F_n-\rho>n\kappa+2B_n.
$$

The powers $b_{n-1}=\Theta_n(D^{-2n})$, $B_n=O_n(D^{-2n-1})$ and $F_n\ge1/(2a+D)$ permit this choice, together with the strict band conditions. Every target cell then has energy $-\kappa$ per physical site in units of $\tau$.

Assign the length of each gap to the run **after** the gap. For a run with length $k$, preceding gap $d$ and following gap $l$, its scalar excess above the target density is

$$
e=\rho(k-3)+\kappa(d-n)+2[F_n-\chi_{k\ge3}F(m,l)],
\qquad m=d\ (k=3),\quad m=0\ (k\ge4).
$$

Call a run with $(k,d)=(3,n)$ a target cell. Such a cell followed by another target cell costs zero. Any other target cell can lose at most $2B_n$ because $\delta(n,l)\ge0$. Charge this loss to the following defect, at most once. For $k=3,d>n$ the assigned excess is at least $\kappa-4B_n>0$. For $k=3,d<n$ it is at least $2b_{n-1}-n\kappa-4B_n>0$. Runs of length $k\ge4$ cost at least $\rho-n\kappa-4B_n>0$. For $k=2$ the bound is $2F_n-\rho-n\kappa-2B_n>0$. Thus all large-population mixtures of wrong lengths have a strict scalar excess. This proof also works at fixed $N_W$ and compares different values of that charge when the wall energy is included.

The all-data ring has scalar energy zero. An all-marker ring of length at least five has no one-bridge escape and contributes $\nu L>0$. For neutral sectors with at most four $W$ sites, projected sources from different placements may interfere. Their order-$\tau$ energy has a lower bound independent of $L$. Indeed each neutral source column has at most eight signed outputs (at most four emitting seams, two orientations), while a row of the oriented source can only reconstruct $WWW$ on a triple $X_s Wt$, and at most two such suffix placements even without using head ordering. Thus the squared norm of the source is bounded by the product of its maximum column and row absolute sums. On two-head states $H_P\ge2(a-3)>0$ at $g=0$, by the sum of absolute rows, with either charge sign. These bounds and $\nu\ge0$ suffice for comparison to $-\kappa L$ on sufficiently long compatible rings. Patterns with a singleton already have a strictly positive earlier coefficient. Other orders on a fixed ring must be smaller than the gap just obtained. Comparing sector energies with error constants uniform in $L$ remains open.

The small-parameter order and the fixed-ring spectral errors are part of the team's trimer reduction. This scalar calculation gives a nondegenerate energy preference among wall layouts. The many-body selection refers to concentration on the target masks in the perturbative limit, since a port changes physical marker positions. Exact support of the microscopic ground state would require an additional integral of motion. See also the [eight-state selector](../../d8_wall_band_20261204/SELECTOR.md).
