# Paying for the dressed particle source by gradients

**[Proved, all particle numbers.]** Use [the atom rotation](ATOM.md)
for $u$ in a compact subset of $(13/3,\infty)$ and $z$ sufficiently
small, uniformly on that subset. In scaled units subtract the vacuum
as in [the first rotation](SOURCE.md), using its actual $\mu$.
On the constrained gas write
$$
       K=\mathcal M+(u-u_c)\mathcal D-zN
$$
in the staggered gauge of [the exclusion proof](EXCLUSION.md).
There is an unrestricted comparison with
$$
       K+\epsilon^2\sigma(u,z)N+V .
$$
For any normalized state on length $L$, set
$m=\langle\mathcal M\rangle$, $d=\langle\mathcal D\rangle$.
The error satisfies
$$
 |\langle V\rangle|
  \le C\{|\epsilon|\sqrt{dm}
           +\epsilon^2(d+\sqrt{Lm})+\epsilon^4 L\}+O(1) .       \tag{2}
$$
In particular for $0<\eta<1/2$,
$$
 |\langle V\rangle|
   \le \eta m+(C/\eta)(\epsilon^2 d+\epsilon^4 L)+O(1).         \tag{3}
$$
The lengths tend to infinity first. The $O(1)$ allowances concern
ends. Comparison is in the pressure sense of
[the thermal reduction](HOLE_SPIN.md#reduction-at-positive-temperature),
including the $O(\epsilon^4+\tau e^{-c/(\epsilon^2\tau)})$
bulk error for scaled temperature $\tau$ and its zero-temperature
convention. The key change relative to (27) in the first rotation
is that the density term in the error has become a gradient term.

## Local probabilities

Use open intervals with zero extension to the line, absorbing
bounded boundary terms. Write $p_j(I)$ for the probability
of at least $j$ particles in $I$. For intervals $I$ of $s$
consecutive sites summed over positions,
$$
    \sum_I p_2(I)\le C(s+2)^3 d,\qquad
    \sum_I p_3(I)\le C(s+2)^3\log(e+s)\,m .                   \tag{4}
$$
The second estimate is [(28)](SOURCE.md#where-the-remaining-matrix-elements-live).
For the first, in every number sector fix a consecutive pair
at distance at most $s$ and freeze all particles except the
right member. Start at the forbidden distance one, of amplitude
zero, and telescope to its actual position. The squared amplitude
is bounded by $s$ times the sum of squared steps. Summing over
right positions costs another factor $s$, and the interval
multiplicity is at most $s$. The nearest occupied left particle
in each frozen background fixes the pair, so there is no factor
of particle number in this comparison with the total gradient
$\mathcal D$. All estimates apply to mixed states and superpositions.

Equivalently, with $b_y$ the physical hard-core annihilator,
the vectors $b_y\psi$ in the common Fock space obey
$$
       \sum_y\|b_{y+1}\psi-b_y\psi\|^2=d .
$$
This follows by expanding the squares, with zero values beyond
the two ends. It uses the gradient including blocked destinations.

## The order-one cancellation

All coefficients of the rotated polynomial are sums of
exponentially localized operators in the bulk by the commutator
argument in [SOURCE.md](SOURCE.md). Take the raising part of the
new first coefficient. Remove pure pair creation from each local
term using its action on the empty interval. With constraints
tested before and after the move, these monomials sum to zero
in the bulk. Then remove its one-particle column on that interval
by subtracting the matching monomials
$$
       c_{I,\mathbf x,y} P b_{x_1}^\dagger b_{x_2}^\dagger
                              b_{x_3}^\dagger b_y P ,           \tag{5}
$$
where $\mathbf x$ is an ordered allowed triple and $y$ lies
in the interval. These subtractions cost only polynomial factors
in $s$, including their counts. One may enlarge each interval
first to include all legality tests of intermediate products.
The remaining interval terms require at least two particles
on input and four on output, so cost $C\sqrt{dm}$ by (4),
Cauchy-Schwarz and summation of the range tails.

For (5) use the **sum** of the one-particle columns.
For each fixed output triple,
$\sum_{I,y}c_{I,\mathbf x,y}=0$ by the constant-column
identity in [ATOM.md](ATOM.md#local-rotation-and-the-connected-subtraction).
Thus in every summand replace $b_y$ by $b_y-b_{x_1}$.
The subtracted monomial is identical for all $I,y$ with
the same output. This cancellation still works on many-particle
inputs, since both outer projections are the same.
The summed squared norms of the differences over translates
are at most $s^2d$ by telescoping. The bra after removing the
three specified particles has norm at most $\sqrt{p_3(I)}$.
This bounds all (5) by $C\sqrt{dm}$ too. For open intervals
the terms omitted from either cancellation near a cut have
bounded norm by the summable range moments. The lowering part
is the adjoint.

## Higher terms

At order two remove the neutral vacuum scalar and the neutral
one-particle columns analogously. What remains in the neutral
part requires at least two particles at each end and costs
$Cd$. The extracted hopping has a real symmetric translation
invariant kernel. Indeed in the staggered gauge the microscopic
operators and generators are real, and two alternating factors
restore translation invariance. Its row sum is exactly
$\sigma(u,z)$ after the vacuum subtraction. Removing that
multiple of $N$ leaves a signed sum of squared differences of
$b_y\psi$ with exponentially summable displacements, again
bounded by $Cd$ via the gradient identity. The other terms
at order two change count by four in absolute value,
so cost $C\sqrt{Lm}$ by (4).

At order three the count changes by two modulo four. At
least one end of each term needs two particles, giving
$C\sqrt{Ld}$. After multiplication by $|\epsilon|^3$
this is absorbed by $C(\epsilon^2 d+\epsilon^4 L)$.
The fourth-order scaled remainder costs $C\epsilon^4L$
by unitary Taylor expansion with a fixed number of
commutators. These are all the terms in (2).
Taking weighted squares gives (3).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
