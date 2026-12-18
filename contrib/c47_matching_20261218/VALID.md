# Removing the unused Fock states in the action

**[Proved]** At large inverse temperature the exact 32-state-cell trace
is obtained from the enlarged action by a small, exponentially weighted
correction. This also keeps the constant term. It strengthens the
operator comparison of the two positive partition functions.

## Inclusion and exclusion before the logical trace

Work in one of the two spatial twists with its physical logical parity
projection at the end. Let $z=\operatorname{Tr}_{\rm aux}e^{-\beta H_m}$
at **one** cell, where the auxiliary Hamiltonian $H_m$ is the sum of
the 60 occupation costs there. Its valid heat trace at fixed logical
occupation is $z_v=1+\sum_{s=1}^{15}e^{-\beta E_s}$ in either logical
state, by [the paired embedding](CELL.md). Thus

$$
 \operatorname{Tr}_{\rm aux}[(1-JJ^\dagger)e^{-\beta H_m}]
       =z r\, I_{\rm log},\qquad
 r=1-z_v/z\le 2^{60}e^{-\beta/5}.
$$

This trace is over the whole auxiliary cell. The projector is diagonal
in the occupation basis of the embedding. The equality of the two
logical weights matters here.

Use $U_X=J_X(B_X+R_X)J_X^\dagger$, with every interaction including
its full support. Each commutes with all local validity projections.
It vanishes on an invalid cell in its label. The local mass commutes
with validity as well. Split the [full connected auxiliary action](TREES.md)
$W=\sum_Y W_Y$ according to its generating union $Y$.
It is essential to retain the labels of purely logical and scalar
contributions too. Cutting all interactions incident to a set $S$
of cells simply replaces $W$ by $\sum_{Y\cap S=\emptyset}W_Y$.
This uses the full $U$ before any cancellations between its logical
and complementary terms.

Expand the projector on validity at every cell by inclusion-exclusion.
In the term requiring invalidity on $S$ the cut above is exact.
The auxiliary trace on $S$ then factors as $(zr)^{|S|}$ times
logical identity. With $z^M$ factored out, the exact action weight
inside the final logical trace is therefore

$$
 \sum_{S\subset\Lambda}(-r)^{|S|}
       \exp_\wedge\Big(\sum_{Y\cap S=\emptyset}W_Y\Big)
  =e_\wedge^W\,\Xi,\qquad
 \Xi=\sum_S(-r)^{|S|}\prod_{Y\cap S\ne\emptyset}(1+f_Y),
 \quad f_Y=e_\wedge^{-W_Y}-1.                                  \tag{1}
$$

All whole blocks are even. The products use the exterior algebra before
final logical time ordering. There is no factorization across the
logical parity projection. It is applied only after this identity.
The scalar $M\log z$ in the log weight has density
$\log(z)/\beta\le60e^{-\beta/5}/\beta$ per cell per unit time.
The original chemical constant is restored separately.

## Uniform bound on the logarithm

Here are details because a small correction to a positive trace alone
would not establish a small action. Use for now the total absolute
integrated coefficient norm at logical field weight four, with no
time-diameter weight. It is submultiplicative for exterior products.
By [TREES (1)](TREES.md), for $u_Y=\|W_Y\|/\beta$ we have

$$
 \sup_x\sum_{Y\ni x} e^{4|Y|}u_Y\le\zeta,\qquad
 \zeta\le e^{-100}.
$$

This uses (2)–(3) in CELL with the large spare spatial weight.
All statements below hold, for example, at $\beta\ge1000$.
Then $r\le e^{-0.15\beta}$.

Expand the product in (1). Draw vertices for the chosen sites and for
the selected sets $Y$, with all incidence edges between them. Each
set vertex touches at least one chosen site. A connected component
$\gamma=(S_\gamma,\mathcal Y_\gamma)$ has weight
$w_\gamma=(-r)^{|S_\gamma|}\prod_{Y\in\mathcal Y_\gamma}f_Y$
and footprint $D_\gamma=S_\gamma\cup\bigcup_{Y\in\mathcal Y_\gamma}Y$.
Single site components are allowed. Components are incompatible if
they repeat a site or set vertex, or if there would be an incidence
edge between them. This is a hard-core gas, with incompatibility
implying overlap of footprints. Intersection of two set labels on
unchosen sites alone is allowed. From
$\|f_Y\|\le\beta u_Y e^{\beta u_Y}$ and incidence with $S_\gamma$,

$$
 e^{2|D_\gamma|}\|w_\gamma\|
 \le q^{|S_\gamma|}\prod_{Y\in\mathcal Y_\gamma} p_Y,\qquad
 q=r e^{2+\beta\zeta},\quad p_Y=\beta e^{2|Y|}u_Y .
$$

The total of this majorant for connected components rooted at a fixed
chosen site is bounded by the increasing tree recursion starting at
zero,

$$
 R_{\rm next}=q\exp\!\left[\sup_x\sum_{Y\ni x}
                                  p_Y(1+R)^{|Y|}\right].
$$

Indeed take a rooted spanning tree. Children of a site are a subset
of incident sets, and children of a set are a subset of its sites.
Drop all other distinctness restrictions. Summing subsets gives the
display after $1+x\le e^x$. For $R\le e^{-0.14\beta}$ the right side
is at most $q e^{\beta\zeta}\le e^{-0.14\beta}$, uniformly in volume.
If the prescribed footprint site is covered only by a set root,
require that root to have at least one child and sum
$\sum_{Y\ni x}p_Y[(1+R)^{|Y|}-1]\le\beta\zeta R$.
Thus

$$
 \sup_x\sum_{\gamma:D_\gamma\ni x}
     e^{2|D_\gamma|}\|w_\gamma\|
 \le (1+\beta\zeta)e^{-0.14\beta}\le e^{-0.13\beta}.             \tag{2}
$$

To check the logarithm bound directly, the connected graph coefficient
of a hard-core gas is bounded in absolute value by the number of
spanning trees of its incompatibility graph. Order the edges and assign
each connected spanning subgraph its greedy tree. The other permissible
edges form a Boolean interval of optional edges, so the alternating
sum per tree has absolute value at most one. The exponential expansion
with repeated polymers allowed before imposing exclusion gives the
usual $1/k!$ at order $k$. Rooting a cluster at a polymer covering a
prescribed site leaves $1/(k-1)!$. Bounding a union weight
$e^{|\cup D_\gamma|}$ by the product of the weights, the rooted
tree majorant at $\gamma$ obeys the recursion

$$
 T_{\rm next}(\gamma)=e^{|D_\gamma|}\|w_\gamma\|
       \exp\!\left(\sum_{\gamma'\not\sim\gamma} T(\gamma')\right).
$$

This follows by the labelled partition of the children and their
descendants. By (2) it stays below
$e^{2|D_\gamma|}\|w_\gamma\|$ from zero, since incompatible footprints
intersect. The logarithm therefore converges with integrated anchored
spatial weight $e^{|\cup D_\gamma|}$ and bound $e^{-0.13\beta}$.
The proof works in the absolutely summable even coefficient algebra.
The logarithm is the branch continued from zero activities.

Restore $e^{\operatorname{diam}_t/10}\le e^{\beta/20}$ and divide by
$\beta$ for density. For a marked external field, translation of all
times around the circle gives the same division by $\beta$ per mark.
The possible degree factor $d$ is absorbed using $d\,2^d\le4^d$.
Hence the scalar and the nonconstant terms of $\log\Xi$ are
$O(e^{-0.08\beta})$ at field weight two and spatial weight one.
The scalar is interpreted per unit time and cell. Combining with
[TREES (3)](TREES.md) gives a physical action equal to the periodized
line action up to $O(e^{-\beta/80})$, with the independent known
mass normalization included. This is uniform in $M$. It controls
the massive integration. No step estimates the infrared response of
the interacting logical trace to a general time-dependent perturbation.
