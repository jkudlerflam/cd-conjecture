# A free-sea form bound in one dimension

**[Proved]** The energy after subtracting the first-order vacuum
expectation has a quadratic lower error in the interaction strength.
This estimate needs no analyticity of the interacting ground energy.

## Setup

Take $J$ cells with fixed $n$ orbitals per cell, and the number-conserving
quadratic Hamiltonian $H$ with fixed finite-range Bloch symbol $h(k)$.
Assume the Fermi level zero has $2F>0$ distinct transverse single-band
crossings and no other zeros. Allow either periodic or antiperiodic
fermions, with an optional restriction to either number parity.
In particular the estimates apply to their spin Jordan–Wigner direct
sum (even with antiperiodic, odd with periodic boundary conditions).
Write $V$ as a translation sum of a fixed finite number of even
number-conserving local interactions of bounded range, using the same
boundary convention. Suppose the sum of norms of the local seeds is
at most $\epsilon$. Constants below may depend on the range, $n$ and
the fixed symbol. Take $J$ larger than twice the range.

Set $P(k)=1_{(-\infty,0)}(h(k))$, leaving exact zeros empty. Let $e_\infty$
be the negative-band energy per cell, and $v_\infty$ the sum of the
local seed expectations, both in the infinite free sea. In either twist
let $E_J=\sum_{a,k}\min(e_a(k),0)$, with $e_a(k)$ the band energies on
that grid. This reference need not have the prescribed parity. The
particle and hole excitation operators $b_{a,k}$ annihilate the finite
free sea, and

$$
 H-E_J=\sum_{a,k}|e_a(k)|b^\dagger_{a,k} b_{a,k}\ge0,\qquad
 |E_J-J e_\infty|\le C/J.                                     \tag{1}
$$

The quadrature error follows from summable $O((1+|m|)^{-2})$ Fourier
coefficients of the negative-band energy function, continuous and
piecewise smooth with bounded derivative jumps. For a density matrix
write $q=\langle H-E_J\rangle/J$ and
$d=J^{-1}\sum_{a,k}\langle b^\dagger_{a,k}b_{a,k}\rangle$.
The same symbols allow the weighted averages over twists. Then

$$
 d\le C(\sqrt q+1/J),\qquad
 \left|\frac{\langle V\rangle}{J}-v_\infty\right|
       \le C\epsilon(\sqrt q+1/J).                              \tag{2}
$$

In the first bound split at $r=\max(\sqrt q,1/J)$.
There are at most $C(Jr+1)$ modes at energy at most $r$,
and the others cost at least $r$ per excitation.

## Proof of the interaction estimate

It suffices to work on one twist. The estimates pass to mixtures by
concavity of the square root. Expand each seed into local fermion
monomials, with coefficient sum bounded by a constant times its norm
by finite dimensionality. The spin version is equivalent by the
interval Jordan–Wigner map, with the boundary sign in the chosen
parity sector. Normal order each monomial relative to the finite free
sea. Each local field splits into particle and hole pieces, each a pure
excitation creator or annihilator. Contractions have modulus at most
one. The constant is the finite-sea expectation, differing from the
infinite one by $O(\epsilon/J)$ per cell by Wick's formula and
bounded-variation grid quadrature on fixed displacements.

For a projected local annihilator $b(f_x)$, with $x$ the translated
cell, $\|f_x\|\le1$ and

$$
 J^{-1}\sum_x \langle b^\dagger(f_x)b(f_x)\rangle \le d.           \tag{3}
$$

Indeed the average diagonalizes momentum and the remaining orbital
matrix is a contraction. The same proof for an energy restriction
$|e|\ge r$ bounds the result by $q/r$. For a restriction $|e|\le r$
the operator norm is at most $C\sqrt{r+1/J}$, by mode counting. These
facts do not require an invariant density matrix.

* **Mixed monomials.** If a normal ordered term has both creators and
  annihilators, Cauchy–Schwarz at its two outer fields, followed by
  Cauchy–Schwarz over $x$, bounds the translation-averaged expectation
  by $d$. Intermediate fields have norm at most one.
* **Two creators.** By number conservation one creates a particle and
  the other a hole. Summing all translations forces equal physical
  momenta for those two fields. There exists $r_0>0$ such that at
  every momentum at most one eigenvalue lies in $[-r_0,r_0]$, by
  simplicity and compactness. Thus the low-low part vanishes exactly.
  In every remaining term put a high creator first (anticommuting
  creators), then use (3) and Cauchy–Schwarz to obtain
  $O(\sqrt{q/r_0})$. Two annihilators follow by adjunction.
* **Only creators, degree $m\ge4$.** Start at a constant $r$ above
  the bandwidth. At each dyadic scale subtract the product with every
  field restricted to $|e|\le r/2$ from the product with every field
  restricted to $|e|\le r$. The telescoping difference has $m$ terms,
  each with a designated field in $r/2<|e|\le r$ and all others below
  $r$. Anticommute the designated field to the left. For $r\ge1/J$
  its mean-square bound gives a factor $\sqrt{2q/r}$, and the other
  fields have product norm at most $C_m r^{(m-1)/2}$. The sum of
  $C_m r^{(m-2)/2}\sqrt q$ converges geometrically. The final product
  below $1/J$ costs $O_m(J^{-m/2})$ in norm. Adjunction handles the
  pure annihilators.

This proves (2). Equal pair sums, nesting at different momenta and
near-resonant quartic processes cause no small denominators here.
The simplicity and charge hypotheses enter the two-creator estimate.

## Consequences on the code

For any $0<\alpha\le1/2$ we have the form bounds in each twist

$$
 \pm(V-Jv_\infty)\le
 \alpha (H-E_J) + C(J\epsilon^2/\alpha+\epsilon) I .          \tag{4}
$$

This follows by completing a square in $\sqrt q$ for every state.
The thermodynamic ground energy per cell lies within $C\epsilon^2$
of $e_\infty+v_\infty$, using the free trial for the upper bound.
At finite $J$ a free trial in the requested parity has
$H-E_J\le C/J$ by changing one occupation if necessary, and (2)
applies to it. Thus the total error from $J(e_\infty+v_\infty)$
is at most $C(J\epsilon^2+\epsilon+1/J)$. A ground state has
$q\le C(\epsilon^2+J^{-2})$ and $d\le C(\epsilon+1/J)$.

The result controls an energy remainder. It gives neither a Taylor
series of the interacting vacuum nor the smallness of the marginal
couplings at all scales.
