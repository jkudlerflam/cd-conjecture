# The next pressure scale of the physical qubit

**[Proved, unrestricted thermodynamic limit first.]** Take
the [physical qubit pressure](ATOM_PRESSURE.md) with its
same subtraction, and either row of the
[dilute quartet theorem](FOUR_PRESSURE.md). In the row's
notation use
$$
      z=\epsilon^2\sigma(u,0)+\zeta,\qquad
      \epsilon^2/e\longrightarrow r\in[0,\infty).
$$
Let $a=\lim(u-u_c)$, $F_a$ the [explicit quartet (19)](QUARTET.md)
at $u=u_c+a,z=0$, and $c_a$ the local vacuum number
defined below. Then
$$
 \boxed{\displaystyle
   \frac{P_{\rm spin}(z,u,\tau)}{e^2}
        \ \longrightarrow\ p+r^2\{\chi_a(F_a)-c_a\}.}            \tag{20}
$$
In particular all the density and entropy conclusions
of [the shifted pressure theorem](ATOM_PRESSURE.md) now hold
with **bounded** $|\epsilon|/\ell^{3/4}$ in the repulsive
case, or bounded $|\epsilon|/(\lambda^3/B)^{1/4}$ in the
critical and binding crossover. Even an oscillating bounded
ratio is allowed for those conclusions, by subsequences.
The extra pressure term is independent of $w,t$. It
cancels between any two measurements at the same limiting
$a,r$ and scale.

For example at fixed $u>u_c$, use
$z=\epsilon^2\sigma(u,0)+|\epsilon|^{8/3}w$.
Every physical ground density divided by $|\epsilon|^{4/3}$
tends to $\sqrt{w_+}/(\pi\sqrt{u-4})$. This resolves
smaller detunings about the shifted crossover. No claim
of an exact vacuum or conformal charge at fixed pairing
is involved.

## Definition of the scalar

Continue the [penalty rotations](REDUCTION.md#local-expansion-and-competing-sectors)
through degree six, with the same rule $X_q/q$ and no
additional diagonal generator. Compress to the blockade,
scale by $2/\epsilon^2$, add $2L$ and use the gauge of
[the quartet calculation](QUARTET.md#fixing-the-basis).
Use its two source rotations in the stated order through
degree four of the scaled polynomial. Define $c(u,z)$ as
the empty diagonal per site at degree four and
$c_a=c(u_c+a,0)$. Equivalently, with $K,B,C,F_3,F_4$
the scaled polynomial before the two source rotations and
$\operatorname{ad}_{S}X=[S,X]$,
$$
 c(u,z)=\lim_{L\to\infty} L^{-1}\langle0|
 \left(F_4+\operatorname{ad}_{S_2} F_3
 +\tfrac12\operatorname{ad}_{S_2}^2 C+
 \tfrac16\operatorname{ad}_{S_2}^3 B+
 \tfrac1{24}\operatorname{ad}_{S_2}^4 K\right)|0\rangle .
$$
The second source rotation annihilates the vacuum.
This definition uses finitely many sums of exponentially
localized commutators and no unknown many-body pressure.
In particular it is continuous at the stated limits,
by range summability. The two terms in braces in (20)
use a common rotation convention.

## Reduction with an error smaller than the pressure

The same local proof as at degree five gives an unscaled
norm error $O(|\epsilon|^7 L)$ through degree six, since
one more fixed commutator has bounded norm per site.
Penalty erasure and the [thermal comparison](HOLE_SPIN.md#reduction-at-positive-temperature)
incur the same exponentially small density error in
addition to the new scaled $O(|\epsilon|^5)$ norm error.
The two source rotations also cost $O(|\epsilon|^5)$
per site after Taylor expansion through degree four
by the summable commutator argument. All are $o(e^2)$.

It suffices to compare equilibrium pressure functionals
on the constrained space. The first-order operator has
zero empty and constant-atom columns. At order two the
vacuum scalar is removed in $P_{\rm spin}$, the neutral
one-particle row is $\sigma(u,z)$ and the pure four-body
term is $A_{F(u,z)}$ in the notation of (15).
Use the per-site $m,d,\rho$ of the trace estimate.
Separate the Hamiltonian into
$$
     \mathcal M+\kappa\mathcal D-\zeta N+
           \epsilon^2 A_{F(u,z)}+\epsilon^4 L c(u,z)
$$
and a remainder. Its mean per site, besides the stated
norm allowances and bounded ends, is at most
$$
 C\left(
 |\epsilon|\sqrt{md}
 +\epsilon^2(d+\sqrt{\rho m}+|z|\rho)
 +|\epsilon|^3\sqrt d+\epsilon^4\sqrt\rho
 \right).                                                       \tag{21}
$$
Indeed in [the dressed estimate](ATOM_FORM.md) the
order-two count-four component **after** removing the
entire vacuum column requires one incoming and at least
five outgoing particles. Apply (4) there. The chemical
correction uses analyticity in $z$. At degree three
retain the original two-particle probability bound.
At degree four every term after subtracting its empty
scalar requires occupation at one end, costing $O(\sqrt\rho)$.

## Uniformity at optimizing states

For the retained gas with the quartet source use
[the compactness bounds](FOUR_PRESSURE.md#recovering-the-response-from-stationarity).
The same bounds apply to the rotated polynomial, including
(21). Indeed the coarser estimate (3) in [the form proof](ATOM_FORM.md)
with a small fixed $\eta$ leaves a fixed positive share
of $m$, changes the gradient coefficient by $O(\epsilon^2)$
and costs $O(\epsilon^4)=O(e^2)$ per site. In the repulsive
case $\epsilon^2=o(\kappa)$, and in the critical case it
is $o(\lambda/B)$. The additional chemical error is
$O(\epsilon^2|\zeta|+\epsilon^4)$, smaller than the row's
chemical scale. The entropy and vacuum comparisons thus
bound $m=O(e^2)$, $\rho=o(1)$ and $d=o(e)$. In detail
$d=O(\ell^3/\kappa)=O(\ell^2)$ or $d=O(\lambda^2)$
respectively.

Consequently each term of (21) is $o(e^2)$ on optimizers
of either functional, since $|\epsilon|=O(\sqrt e)$.
For the $|z|\rho$ term use $|z|=O(e)$ in both rows.
Testing each optimizer in the other functional now
identifies the two pressures to $o(e^2)$. Apply (15)
to the converging profile $(\epsilon^2/e)F(u,z)$ and
use the sign of the vacuum scalar in pressure. This
proves (20). The density and entropy secants in
[the shifted proof](ATOM_PRESSURE.md#proof) survive
because $a,r$ stay fixed when varying $w,t$ and the
extra term cancels.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.

The [local scalar](VACUUM_LOCAL.md) is explicitly rational
in the vacuum pair root. A separate periodic check uses
high-price inverses on the physical spin words.

[Two-sided bounds](QUARTET_BOUND.md) now give both
the gapless susceptibility and the total additive
constant in (20) at $u_c$ and $9/2$.
