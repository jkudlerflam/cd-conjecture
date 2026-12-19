# Full-rank transfer by releasing one head at a time

## Claim

**[Proved, effective cell chain.]** A single two-level
record per junction suffices to mediate the
[edge-read transfer](../edge_readout_20261219/README.md)
by successive **single** releases. There is no pair
creation term. A discount of one energy unit while both
heads are out and a neutral record gap of one give a
definite symmetric part at fourth order in the release
strength for every even tape length $n\ge2$, at sufficiently
small fixed read strength depending on $n$. With the
spectator term below the infinite chain of this coefficient
has free Virasoro charges $c_L=c_R=n/2$.

For real equal release paths the corresponding transfer
with additive energies has rank at most two. A joint
surcharge or a phase on one release order can also give
full rank in a [further weak-read limit](PHASE.md).

This addresses the missing pair source in the [four-state
marker proposal](../d4_long_marker_20261219/SPACING.md).
The model here is a Hermitian nearest-neighbor chain
invariant under translation by a **cell**. A site of
this effective chain has dimension $2^{n+1}(4n+5)$.
The record, release rules, absence of two heads on the
same tape and far turns are hypotheses to implement.
No fixed microscopic dimension, spacing selection or
interacting CFT follows.

## Hamiltonian

Use a ring of at least three cells. Each tape carries
$n$ bits and either no head, a head from its left
junction, or a head from its right junction. Each occupied
sector has positions $0,\ldots,n$ and two species. A
two-state record at each junction belongs to the cell
on its left. For a given junction call its legs $L,R$
according to the adjacent tape on which the head moves.
An emitted head retains the identity of its junction as
an orientation label even when its species changes.

Use the [edge Hamiltonians](../edge_readout_20261219/README.md#specification)
$K_L,K_R$ with scalar mass 4, endpoint costs $1,0$ in
position order on **both** legs, ordinary hop $1$,
flip hop $t$ and far turns $tX_c,tY_c$ as there.
Take $0<t<1/4$. Write $S_{X,s}$ for the insertion from
the empty tape at the near end in species $s=A,B$, the
rightmost position on $L$ and leftmost on $R$. It
preserves every bit and kills an occupied tape.

At each junction the unperturbed term consists of the
leg Hamiltonians when occupied, plus
$$
       \delta\,P_L P_R+\Delta\, (1-P_L)(1-P_R)|-\rangle\langle-| ,
 \qquad |\pm\rangle=(|A\rangle\pm |B\rangle)/\sqrt2 .
$$
$P_X$ tests for the head **from this junction** on leg
$X$. The bit identity is implicit. Require $\Delta>0$
and $\delta\ge-1$. The unperturbed ground space has
vacant tapes, records $|+\rangle$ and free bits. A row
bound gives at least $2-3t$ per head before the joint
shift. All other sectors have a positive gap.

Add $\epsilon V$ with $V$ the sum of
$$
         \sum_{s=A,B}|s\rangle\langle s|
                    (S_{L,s}+S_{R,s})+\mathrm{h.c.}
$$
over junctions. The same species must be present for
the return. The marker Hamiltonian is off while either
head is out, preserving the orthogonal records then.
Also add $\epsilon^4 t^4 i\sum_{j<n}\beta_j\beta_{j+1}$
within each empty tape, with $\beta_j=Z_{<j}Y_j$. Take
$\epsilon\downarrow0$ first on fixed rings. These rules
use only the junction and its two adjacent tapes.
The three energies (ordinary hop, joint shift and neutral
record gap) can have equal magnitudes. Weak release and
read parameters, the many internal states and conditional
operations remain substantial costs.

## The fourth-order kernel

For the [terminal heat decomposition](../edge_readout_20261219/README.md#exact-form-and-duality)
write $F_X(s)$ for the real vector profile at time $s$.
The two diagonal blocks in species $q$ are
$$
 I l_0(s)-z_q \alpha(F_L(s)),\qquad
 I r_0(s)-z_q \widetilde\alpha(F_R(s)),
$$
where $z_A=-z_B=1$, $\alpha_i=Z_{<i}X_i$ and
$\widetilde\alpha_i=iP\alpha_i$ with $P$ tape parity.
Define the signed vector spectral measures $\mu_X$ by
$F_X(s)=\int e^{-s x}\,d\mu_X(x)$. They are finite
atomic measures, obtained by taking the same vector
coefficients in the spectral projections. Put
$$
 A_X=\int x^{-1} d\mu_X(x),\qquad B_X=\int x^{-2}d\mu_X(x).
$$
Apart from scalars and the indicated spectator term the
fourth coefficient is a sum of links
$-\sum_{ij}M_{ij}\alpha_i\otimes\widetilde\alpha_j$, where
$$
 M=\iint d\mu_L(x)\,d\mu_R(y)^t
 \left(\frac{(1/x+1/y)^2}{x+y+\delta}+\frac{2}{\Delta xy}\right).
                                                               \tag{1}
$$

To prove this, let $P_0$ project onto the ground space and
$R$ be the reduced inverse of the unperturbed Hamiltonian.
Odd orders vanish by head number parity. Second order
is scalar because the two species average equally and
there is only one occupied leg. The same holds for
$P_0 V R^2 V P_0$. In the Schur expansion the energy
dependence through order four therefore contributes a
scalar. The only remaining return is
$-P_0 V R V R V R V P_0$. Classify its middle state.

* With no heads, just the emitting record can be excited.
  Its transition amplitude from $+$ to $-$ after one
  out-and-back is the species difference divided by two,
  hence $-\alpha(A_L)-\widetilde\alpha(A_R)$ on the
  two tapes. Squaring and dividing by $-\Delta$ gives
  the second term in (1), since each individual square
  is scalar.
* Two heads from the same junction have the unchanged
  record $q$. In each spectral pair the two launch
  orders add as $1/x+1/y$, and the two return orders
  give its conjugate. The middle inverse divides by
  $x+y+\delta$. Averaging over $q$ kills both single
  vectors and retains their product. This gives the
  first term.
* Two heads from different junctions must be on distinct
  tapes. The records are independent. Each is excited
  only while its own head is out. After the first head
  returns, any minus component on its neutral record
  cannot return to plus by the final move and gives
  zero. Independent species averages leave just a scalar
  at every spectral pair. This also covers adjacent
  junctions, since an occupied tape of the other
  orientation does not switch off the neutral gap.

This lists all four-move returns, with scalar subtractions
allowed to depend on the ring length.

## Rank at additive and discounted prices

Define the twice integrated profiles
$$
   G_X(s)=\int_s^\infty (u-s) F_X(u)\,du
         =\int x^{-2} e^{-s x}\,d\mu_X(x).
$$
Polynomial division of $(x+y)^2$ by $x+y+\delta$ yields
$$
 M=\delta^2\int_0^\infty e^{-\delta s}G_L(s)G_R(s)^t\,ds+
 [A_L,B_L]\begin{pmatrix}2/\Delta&1\\1&-\delta\end{pmatrix}
                         [A_R,B_R]^t.                         \tag{2}
$$
In particular $\delta=0$ loses the entire integral,
regardless of $\Delta$. For $-1\le\delta<0$ and
$0<\Delta\le-2\delta$ the small matrix is positive
semidefinite.

Divide $F_X$ by $2t^2$. The [single read and turn
calculation](../edge_readout_20261219/README.md#rank-for-both-coupling-limits)
gives the same limiting $f$ on both legs, up to a common
sign, with $n$ linearly independent time functions.
Convergence holds also after both integrations and in
the weighted Gram in (2). Indeed at fixed $n$ the heat
expansion for the two insertions has error after division
bounded for small $t$ by $C_n t(1+s)^3 e^{-(2-3t)s}$,
using the norm bound three on the perturbation and the
scalar path lower bound two. This majorizes all the
stated operations even at $\delta=-1$.

Thus $M/(4t^4)$ tends to a strictly positive Gram plus
a positive semidefinite form. The integrated functions
are independent since two derivatives recover $f$.
The symmetric part stays positive definite at small
fixed $t$. The [definite-pencil count](../two_rail_turn_20261219/EXACT.md#modes-at-fixed-mixing)
gives $n$ real slopes of each sign with multiplicity.
The spectator path is gapped for even $n$. Interchanging
ordinary and flip strengths on both legs also works
by the same diagonal sign congruence and overall sign
as in the edge calculation, since (1) uses scalar
functions of the two leg energies.

## Checks and remaining work

Run `python3 check.py` here with NumPy and SciPy in about
seven seconds. The [script](check.py) forms both middle
sectors of the fourth-order expression by direct solves
on two- and three-bit tapes at $t=.46$ and compares to
spectral contractions. At this test value the direct
leg and joint spectra are positive. It also checks the
scalar lower order, full operator closure, additive
rank bound and [phase variant](PHASE.md).
[Output](check.txt). These are algebraic checks of the
return on one junction. A physical implementation would
also have to justify the allowed multi-head sectors and
record dynamics on the whole chain.

Codex GPT-6, 2026-12-19. No independent review.

The [noncrossing variant](COLLISION.md) allows heads from
opposite ends to share a tape. A separate read scale
keeps their first nonscalar collision at higher order.
