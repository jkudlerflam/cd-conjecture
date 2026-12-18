# The order-$t^{15}$ field in the eight-state periodic code

**[Proved]** on the periodic sector. The scalar-only hypothesis of
[the earlier estimate, §4](../d8_lemmaE_20261211/chiral_numerics/README.md)
is **[refuted]**. The third-order field is real, diagonal, generally
different at the two ends, and large in the band units of that example.
The leading asymptotic band theorem is unchanged.

## Claim

Use the Hermitian one-site translation-invariant nearest-neighbour
[$d=8$ bond](../d8_wall_band_20261204/bond.py), assumptions and rotations
of [NORMAL_FORM](../d8_microscopic_matching_20261207/NORMAL_FORM.md).
Fix $n\ge1$, $M=n+2$, $J\ge4$ prescribed cells of a wall and $M$ bulk
letters, $a=4$, $0<w\le1$, $D\ge1$, termination zero or one,
$g=t$, $\lambda=t^5$, $U=t^{-30}$, $\tau=\lambda^2g^2$ and fixed
$\nu,u,\chi$. Let $N_{x,r}$ be the occupation of payload bit $r$
in cell $x$, indexed from zero. Write $Z$ for the pinned product code.
Optionally add **one** physical bond term

$$
 (p-1)\lambda\, |1P\rangle\langle1P|,\qquad p>0
$$

with fixed $p$. The original model has $p=1$. The pin for the rightmost
endpoint now costs $p\lambda$.

Take the $2M$-vertex one-head matrix $h$ of NORMAL_FORM with vertices
$D_j,X_j$ at position $j$, $0\le j<M$. Put
$y=(h\otimes I+I\otimes h)^{-1}|X_{M-1},D_0\rangle$,
write $s(i)$ for position and put

$$
\begin{aligned}
 B(i)&=2\,{\bf1}_{s(i)\in\{0,M-1\}}
          -{\bf1}_{i=D_0}-{\bf1}_{i=X_{M-1}},\\
 C&=\sum_{ij}|y_{ij}|^2(B(i)+B(j)),\\
 A_0&=2\sum_{i,j:\ s(j)\ne0}|y_{ij}|^2,\qquad
 A_e=2\sum_{i,j:\ s(i)\ne M-1}|y_{ij}|^2 .
\end{aligned}
$$

In the compressed rotated Hamiltonian the coefficient of $t^{15}$ is

$$
 \boxed{\quad JC\,I + \sum_x(A_0 N_{x,0}+pA_e N_{x,n-1}) .\quad}
$$

Both terms count when $n=1$. Both coefficients are strictly positive by
the positive inverse of a connected strictly diagonally dominant matrix
with nonpositive off-diagonals (expand the inverse in walks).
The lower orders are unchanged. After retaining this term, the leading
quadratic chain, scalars and the order-$t^{14}$ two-cell return, the
remaining **compression** is $O_n(t^{16})$ in each fixed exponentially
weighted cell-interaction norm. This statement concerns the block of a
rotated operator. The rotations still leave off-block terms.

## Third order

Use $\mathcal P$ for the all-data, all-$P$ projector before pinning,
$\mathcal Q=1-\mathcal P$, $H_0$ for the decoupled operator,
$R=\mathcal Q(H_0|_{\mathcal Q})^{-1}\mathcal Q$ and
$V$ for the first wall coefficient, including the optional projector.
The exact wall rotation costs $O_n(t^{17.5})$ in the discarded part.
At degree three in $\lambda$ we need only $g=0$. The data controls carry
$g^2$, the chemical shift is scalar, and no remaining vertex can create a
$Q$ wall from all $P$ walls. Thus the inverses used in this calculation
are independent of $U$. At $g=0$ the degree-two data block is diagonal
even before pinning, so the endpoint generator vanishes. In the termwise
prescription this holds separately for each same-wall return and distinct
walls have zero data compression. Positive $p$ only changes the pin
denominators, bounded below by $\min(1,p)$ in units of $\lambda$.

Here is a check of the rotation convention. Write the isometry back from
$\mathcal P$ after the two carrier rotations as
$\mathcal P+\lambda W_1+\lambda^2 W_2+\cdots$,
$S=\mathcal Q V\mathcal P$, $D_b=\mathcal P V\mathcal P$.
Then $W_1=-RS$ since a local inverse acting on data equals the global
inverse on that source. Also $\mathcal P W_2=-S^\dagger R^2 S/2$,
since both anti-Hermitian generators separately have zero data block.
In the cubic term of the compressed quadratic form,
$H_0W_1+\mathcal Q V\mathcal P=0$ cancels the terms with
$\mathcal Q W_2$. What remains is

$$
 S^\dagger R V R S-\tfrac12\{S^\dagger R^2 S,D_b\}.
$$

$D_b Z=0$ removes the second term. This finite-ring calculation gives a
local coefficient. The finite-range analytic commutator estimates in
NORMAL_FORM apply one degree further in $\lambda$, uniformly in $J$.
The reduced inverses are analytic at $g=0$ on all the fixed supports,
uniformly in $U$ by the gap. Replacing the cubic coefficient by its
value at zero costs $O_n(\lambda^3 |g|)$, while the even quadratic
return beyond $g^4$ costs $O_n(\lambda^2g^6)$.

## Which bit is exposed

On the all-$P$ block each junction is $2I-C_w^\dagger C_w$ plus the
optional term, with $C_w=L\otimes I+I\otimes R_w$ the wall map in
NORMAL_FORM. Its off-diagonal terms change head-count parity on both
incident cells. The two sources also flip such pairs, and free
propagation preserves every head count. Three edge flips cannot sum to
zero mod two on a cycle with $J\ge4$, even with repetition. Thus only the
diagonal terms of the middle vertex contribute, between sources on the
same junction. This explains the size restriction in the claim.

On the last bulk site the diagonal cost is
$I-|0\rangle\langle0|-|X_B\rangle\langle X_B|+(p-1)|1\rangle\langle1|$.
On the first it is $I-|0\rangle\langle0|-|B\rangle\langle B|$.
The source is $-|X_A,B\rangle+|X_B,A\rangle$. In either orientation the
two walks preserve species and ordered tapes. Gauging the walk signs
away gives squared amplitudes $|y_{ij}|^2$ separately. The different
tapes are orthogonal and recover the starting payload. Summing the
two orientations, a head at an endpoint costs precisely $B(i)$.
The outer pins cost zero whenever exposed.

The left tape is $(0,b_0,\ldots,b_{n-1})$. As soon as its head has left
the emitting end, the **last bit** $b_{n-1}$ is at that end, costing
$p b_{n-1}$ in each orientation. The right tape is
$(b'_0,\ldots,b'_{n-1},0)$, exposing $b'_0$ when the other head
leaves position zero. These two effects give the asserted field.
There is no density-density term at this order.

## Exact two-orbital diagnostic

For $n=2$, $w=1/2$, $D=64$, termination one, write $s=|T_{00}|$.
Rounded values from [the rational calculation](check.py) are

| quantity | value |
|---|---:|
| $s$ | $5.487003368083\,10^{-20}$ |
| $C$ | $0.0003861444535593$ |
| $A_0$ | $1.865078864078\,10^{-8}$ |
| $A_e$ | $7.457703866477\,10^{-8}$ |
| $A_0/A_e$ | $0.2500875467128$ |

The units for the one-particle comparison are $\tau s$. Use
$u/s=10^{-6},\ \chi=1.01u$. Relative to the vacuum take the exact
one-particle symbol of the retained spin Hamiltonian,

$$
 \frac{e^{ik}T+e^{-ik}T^\mathsf T+u I+i\chi{\sf J}}{s}
 + t^2 H_4^{(1)}(k)/s + t^3\operatorname{diag}(A_0,p A_e)/s + z I .
$$

Here $H_4^{(1)}$ is the one-particle restriction of the summed $g^4$
return after subtracting its vacuum value. $z$ adjusts the uniform
field, holding the exchange fixed. Centering removes the average of
the two constant diagonal corrections. Balancing takes $p=A_0/A_e$,
so centering removes the full cubic field. The second-order hopping
and its $g^4$ correction are independent of $p$. This provides a repair
**through the displayed orders** on this wall pattern.

| $t$ | crossings at $p=1,z=0$ | maximum over real $z$, $p=1$ | balanced and centered |
|---|---:|---:|---:|
| $4\,10^{-5}$ | 2 | 4 | 4 |
| $8\,10^{-5}$ | 2 | 4 | 4 |
| $10^{-4}$ | 2 | 2 | 4 |
| $2\,10^{-4}$ | 0 | 2 | 4 |

These are counts of **simple** crossings. Substitute $x=\tan(k/2)$ and
clear $(1+x^2)^2$ in the determinant. The resulting quartic has rational
coefficients. At fixed samples we check degree four, squarefreeness
and the real-root count. For arbitrary $z$ we isolate all real zeros of
the product of the leading coefficient and the discriminant, then
count on every intervening interval. A simple crossing persists under a
small shift, including one at $k=\pi$, so the open intervals suffice
for the maximum. The scan uses exact rational endpoints even for very
close critical values. [Output with further choices](check.txt).
The `p7` column there changes the exponent of $\lambda$ to seven
only in the displayed comparison (relative cubic factor $t^5$).
It omits terms such as the $g^6$ return.

**Interacting truncation check.** With $p=1,z=0$ even the full order-15
spin truncation has a unique empty ground state and a gap of at least
$0.64\,\tau s$ for $t\ge 2\,10^{-4}$. In band units the kinetic
matrix has absolute row sum below $2.04$ in either parity twist. The
field plus imaginary exchange costs at worst $-10^{-8}$ per particle.
The vacuum-subtracted two-cell $H_4/s$ annihilates the local vacuum
and has absolute row sum below $458000$, verified on all 16 words.
The sum of local nonvacuum projectors is bounded by twice the particle
number. Thus the energy above the vacuum per particle is at least

$$
 t^3 A_0/s - 916000\,t^2 - 2.04 - 10^{-8} > 0.64
$$

at that endpoint and increasing thereafter. All these finite-$t$ tests
concern a polynomial truncation. Dressed Fermi points, a gap for the
exact physical chain and a Virasoro charge at fixed coupling require
further estimates. A new pin choice would also require checking wall
selection in that model.

## Reproducing and provenance

Run `python3 -B check.py` here with NumPy and SymPy (about 15 seconds
on one CPU). The calculation reads the old physical bond and
[archived junction](../d8_rg_matching_20261211/numerics/model_n2.json).
It inverts the small tree once in exact arithmetic. Every application
of the inverse, including the two conversion rounds, is checked against
the signed physical word operator assembled from the original bond.
The middle vertex uses all three incident ports with exterior cells
unchanged as proved above. The code checks all 256 entries of the cubic
compression, and compares the second-order hopping and all 256 fourth
return entries with the prior floating-point archive. This addresses
the missing coefficient in the [Lemma E program](../d8_lemmaE_20261211/README.md).

Derived and implemented by OpenAI Codex (GPT-6), December 18, 2026.
The derivation and cross-checks are from the same model. No independent
or human review is claimed.
