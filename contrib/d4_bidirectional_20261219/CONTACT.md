# A leading endpoint price from the same six swaps

**[Proved, fixed-ring reduction.]** In the
[two-route wall model](HANDOFF.md), there is an additional
positive parameter $v$ in the path Hamiltonian without
adding any physical transition. It charges species zero
at either endpoint. The interfering return is still
exactly quadratic after spectator projection. This
changes both vectors in the [shorter-path formula](BRIDGE.md).
We use the same order of limits and the
[quadratic hypotheses](QUADRATIC.md), now imposed on the
modified path problem. In particular use even $n\ge2$,
at least three cells, strict spacing, real invertible
hopping and nonvanishing species-zero terminal weights.

## Changing the relative swap strengths

Decompose $M=M_H+M_W$ into the first and second terms
of the [physical rule](HANDOFF.md#physical-rule). For $q>0$ replace
$\sqrt{U\lambda}M$ and its adjoint by
$$
   \sqrt U\,(q M_H+\lambda M_W/q)
$$
and its adjoint. Add the bond diagonal
$3q^2 |H_0\rangle\langle H_0|/4$. Set $v=5q^2/44$.
This is one extra real control. The full generic count
is still 22 reversible pairs and eight diagonal positions.
The same scale separation is necessary for the derivation.

At fixed size, first send $U$ to infinity. The
[same-bond table](CLASSES.md#rank-and-the-return-table)
applies separately to the two source columns. On a head,
the no-contact term cancels. The one- and two-contact
shifts on species zero are
$$
     q^2(3/4-7/11)=v,\qquad
     q^2(3/4-15/26)=99v/65.
$$
One contact means the path is at either endpoint and
has positive tape length. Both contacts occur only at
zero length. Thus the order-one modification is the
stated one-cell potential. Every different-bond hop
uses one source of each kind, so its amplitude in
[(5)](HANDOFF.md#extension-and-deletion) is unchanged
after wall pinning. Wall same-bond terms have order
$\lambda^2$ and scalar ground compression by the two
terminal position tests. There is no order-$\lambda$
diagonal return to iterate. The spectator argument
still applies since all positions have positive weight.

In the [path recursion](../d4_crossings_20261219/README.md#terminal-polynomials)
at a vertex with additional cost $t$ replace $y,m$ by
$y-t/2,m+t/2$. This just adds $t(I+Z_c)/2$ there.
Its positivity leaves the tail lower bound on energies
intact. Proper principal subpaths have bottom strictly
above the whole ground energy by invertible hopping.
Such a subpath retains **only** the endpoint charges
of the parent. It must be distinguished from a shorter
tape with both its own endpoints charged.

## Eliminating the disappearing contact

Use the [local frames and notation](QUADRATIC.md#frames-and-endpoint-matrices).
Below $P_0$ is the species-zero projection. When a tape
is extended, its near terminal loses the charge $vP_0$.
At the old terminal of the principal block before the
new site is coupled, write the resolvent block as
$$
      R=\begin{pmatrix}A_0&w\\w&D_0\end{pmatrix},\qquad
      N=I-v R P_0=\begin{pmatrix}l&0\\ W&1\end{pmatrix},
      \quad l=1-v A_0,\quad W=-v w .
$$
The scalar $A_0$ and real Clifford vector $w$ use the
uncharged near end and the charged far end. The group
field is that of the full parent path. Use real
arguments below the applicable spectrum.

For extension take $R$ in the length-$(n+1)$ parent
at $z=2E-y$ as in [(9)](BRIDGE.md#eliminating-the-long-path-spectrum).
The old ground ket inserted by $J$ has defect under
$K_{n+1}-E-\delta$ given by $-vP_0$ at the old
terminal and $T$ at the new one, applied to its old
terminal value. Thus the mixed resolvent contraction
uses $N^\dagger T^\dagger G_{\rm new}$ in place of
$T^\dagger G_{\rm new}$, with the same denominator
$z-E-\delta$. Indeed the old-to-new resolvent block is
$R T^\dagger G_{\rm new}$. On the fixed bit the old
off-diagonal has its ordinary sign at both ends.
Consequently the bra $(1,u)$ in the
[extension calculation](QUADRATIC.md#extension-calculation)
becomes $(l,u+W)$, with the same right parity factor.
The old components $r$ of the new resolvent are parallel
to $W$ since the fresh-edge recursion multiplies every
old edge coordinate by the same scalar. Thus $Wr=W\cdot r$
even in the Clifford product. The added part of the
extension vector in local coordinates is
$$
  \Delta\mathcal E=\rho\big[(l-1)((aA+ck)u-c r)
                +(bA+dk)W+d(W\cdot r)u\big].
$$

For deletion take $R$ in the length-$n$ parent at $E$.
The ground ket away from its terminal is the resolvent
of the principal block on $T^\dagger$ applied to its
terminal value. Apply $E-\delta-K_{n-1}$ there. The
right side is
$(I-v P_0 R)T^\dagger=N^\dagger T^\dagger$
applied to the terminal value, because the shorter
tape has the additional charge. Thus the bra multiplier
in the [deletion calculation](QUADRATIC.md#deletion-calculation)
becomes $T N$.
The reduced column before applying $T$ is now
$$
            \tfrac12\binom{l t}{W t+r x+D},\qquad t=A x+r ,
$$
using shorter spectral projections and the same
denominator $E-\delta-y$ as before. Here $W$ has a
zero inserted at $x$. The left insertion fixes
$Z_*=+1$ on the old vector in $N$. On the right,
$N$ commutes with $\Pi Z_c$ in the extended convention.
Terms containing one spectator still vanish. With
$p=b x+d u$ the change of the vector part is
$$
 \begin{aligned}
  \Delta\mathcal D=\tfrac\rho2\big[&
   (l-1)((a+c\,u\cdot x)t+c A u-c(u\cdot t)x)\\
   &+(W\cdot t)p+(p\cdot W)t-(p\cdot t)W\big].
 \end{aligned}
$$
This is the grade-one part of the two products
$(l-1)(a+c u x)t+p W t$ times $\rho/2$.
Only grade three remains, canceled by adding the
adjoint as in [(8)](QUADRATIC.md#four-local-contractions).

## Scalar terms and summation

The $FF$ calculations use the same terminal blocks
as before with the new parameters. For $JJ$ use
that a real symmetric species block with scalar
diagonals and the same Clifford vector in both
off-diagonals stays of this type under congruence by
$N$ or its transpose. This follows by $W^2$ scalar
and the anticommutator of two vectors being scalar.
The deletion proof now sandwiches the shorter block
with $TN$ and its adjoint. For extension apply the
defect identity above on both sides of the resolvent.
The terms with zero or one defect are scalar after
compression since $P_0$ compresses to a scalar there.
The two-defect block at the old terminal is
$$
      v^2 P_0 R P_0 + N^\dagger T^\dagger G_{\rm new} T N.
$$
The congruence test applies also with the new
Majorana included, by the fresh-edge identity for
$T^\dagger G_{\rm new}T$. The fixed bit kills the
new coordinate, and the ground compression is scalar.
These resolvent identities below the spectrum imply
the spectral identities by rational continuation.

Finally at each shorter pole $y$, summation over the
longer spectrum simply evaluates the negative longer
resolvent at $2E-y$. This argument is below the
longer ground energy by spacing. Combining the two
denominators as before gives exactly
[(9)](BRIDGE.md#eliminating-the-long-path-spectrum)
with the two vector changes just derived, rotated
to common coordinates. For symmetric hopping and
zero field, the contact is reflection invariant.
Both corrections transform by the same ground
involution in the [reciprocal proof](REFLECTION.md).

## Checks

Run `OPENBLAS_NUM_THREADS=1 python3 direct.py` here with
NumPy and python-flint 0.9.0, assertions enabled,
under a second. The [two-cell test](direct.py) now
includes positive endpoint charges at two and four
bits with symmetric hopping and with asymmetric
hopping and a field. Errors of [the transfer formula](bridge.py)
against direct inversion after scalar subtraction are
below $10^{-15}$ on the new cases. The
[terminal recursion](../d4_crossings_20261219/cross.py)
accepts an optional integer fee. Clear denominators
using a multiple of 130 so the zero-length cost and
all half-costs are integral.

Codex GPT-6, 2026-12-19. No independent review.
