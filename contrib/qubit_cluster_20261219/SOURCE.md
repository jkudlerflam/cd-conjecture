# Controlling the number-changing term at low density

**[Proved.]** For the [physical qubit chain](REDUCTION.md) take
$u$ near $u_c$, $\mu=E_1(u)+z$ with $z$ near zero.
Write $e_{\rm spin}$ for the unrestricted ground energy per
physical site in units of the penalty. Define
$$
 \lambda=\frac{\mu+\sqrt{\mu^2-4}}2,\quad
 a_0=\frac{b_0}{-2\mu-2/3+2\lambda},\quad b_0=4/3,\quad
 \gamma=-2\mu-14/3-b_0 a_0,\quad
 P_{\rm spin}=-2e_{\rm spin}/\epsilon^2-2+\epsilon^2\gamma .
$$
The last expression subtracts the energy of the dressed empty
state through fourth order. It need not vanish exactly below
the effective vacuum boundary. With $\kappa=u-u_c$, put
$$
     K=\mathcal M+\kappa\mathcal D-z N
$$
on constrained open intervals as in [the exclusion proof](EXCLUSION.md).
This is the gas in the real hopping gauge with chemical potential,
using the staggered convention when evaluating the positive forms.

There is a local rotation with exponentially decaying coefficients
inside the blockade for which the comparison Hamiltonian for
$-P_{\rm spin}$ is $K+V_\epsilon$. For a normalized state on
$L$ sites, including arbitrary superpositions of particle counts,
write $m=\langle\mathcal M\rangle$, $n=\langle N\rangle$. Then
$$
 |\langle V_\epsilon\rangle|\le C\big[
 |\epsilon|\sqrt{nm}+\epsilon^2(n+\sqrt{Lm})
       +|\epsilon|^3\sqrt{Ln}+\epsilon^4 L\big]+O(1).             \tag{26}
$$
In this statement comparison means that the bulk minimum of
$(K+V_\epsilon)/L$ differs from $-P_{\rm spin}$ by at most
$C\epsilon^4$. For a fixed-number test state the first and
third terms and the $\sqrt{Lm}$ term can be omitted.
In particular, for any $0<\eta<1/2$,
$$
 |\langle V_\epsilon\rangle|
 \le \eta m+C\eta^{-1}(\epsilon^2 n+\epsilon^4 L)+O(1).          \tag{27}
$$
The estimate retains the cubic operator of the
[earlier reduction check](../cusp_validation_20261109/PROOF.md).
Only its action on the empty state is removed.

## A two-particle inverse at the source momentum

Apply [(24)](REDUCTION.md). Passing from periodic to open
constrained intervals costs bounded energy for the retained
polynomial. Cutting embeds ring states into the open space,
and in the other direction padding with empty sites suffices.
All terms can be represented by local spin matrices with
constraints imposed on their input and output. This is local
on allowed states, since only bonds touching the changed sites
need checking. We work in the bulk, retaining bounded boundary
errors in norm.

Let $C_{j,d}=P b_j^\dagger b_{j+d}^\dagger P$ on the allowed
space. Define
$$
 R^+=\sum_j\sum_{k\ge0}(-1)^j a_0\lambda^k C_{j,3+2k},
 \qquad S=R^+-(R^+)^\dagger ,
$$
where the first index runs over the interval and both sites
must be present. Here $|\lambda|<1$ uniformly. At momentum
$\pi$, using phases $(-1)^j$ at the *left* particle, the
one-step hops cancel. The two-step hops add with coefficient 2.
On odd separations $3+2k$, $K$ is therefore tridiagonal with
diagonal $-2\mu-(2/3)\mathbf1_{k=0}$ and off-diagonal 2.
The equation $\lambda+\lambda^{-1}=\mu$ and the boundary
equation for $a_0$ give in the bulk
$$
             K R^+|0\rangle=B|0\rangle .
$$
This equality is of individual pair coefficients. It requires
no inverse in a many-particle sector.

Conjugate the retained polynomial by $\exp(\epsilon S)$
and expand through degree three in scaled units.
Commutators of projected moves at distance greater than
one between supports vanish. For any fixed number of
commutators the sums per site therefore still have exponentially
decaying range bounds, allowing a smaller decay exponent.
Indeed the number of translates meeting an interval is linear
in the sum of the lengths, and the product of the exponential
weights controls their sum. As in [the projection](REDUCTION.md),
the integral remainder has norm $O(\epsilon^4 L)$.
Terms crossing a boundary cost $O(1)$ since the first moment
of the range bound is finite.

The new order-one coefficient $Y=B+[S,K]$ changes number
by $\pm2$ and has zero vacuum output in the bulk.
At order two the coefficient is
$$
            C+[S,B]+\tfrac12[S,[S,K]] .
$$
Its vacuum entry per site is $\gamma$ above, since $Y$ and
its adjoint kill the empty state and
$\langle[S,B]\rangle_0/L=-2b_0 a_0$ in the limit.
The order-two number changes are still multiples of four,
and order three still changes number by two modulo four.

## Where the remaining matrix elements live

For a local interval $I$ let $p_k(I)$ be the probability of
at least $k$ particles there. Summing over translates of
an interval of length $s$, one has
$$
       \sum_I p_1(I)\le sn,\qquad
       \sum_I p_3(I)\le C(s+2)^3\log(e+s)\,m .                  \tag{28}
$$
Indeed, any three particles in $I$ give a consecutive triple
of span at most $s$ there. Each triple is counted at most
$s$ times. Apply [(15)](EXCLUSION.md) in each number sector,
with the second bound trivial for fewer than three particles.

Consider the raising part of $Y$. For each local term subtract
its pure creation part, obtained by acting on the empty
interval and using the resulting coefficients of the
$C_{j,d}$ with both sites in it. This works even when outside
sites are occupied, since the final projection implements
exactly the exterior constraints. The subtracted terms sum
to zero in the bulk by the two-particle equation. The omitted
boundary tails have bounded norm by exponential summability,
also after the polynomial cost in the number of pairs.
Every remaining term needs at least one input particle in its
support and hence at least three on output. Its expectation
is bounded by its norm times $\sqrt{p_1(I)p_3(I)}$.
Cauchy-Schwarz, (28) and summation over ranges cost at most
$C\sqrt{nm}$. The lowering part is the adjoint.

For a neutral order-two term subtract its vacuum scalar.
It then needs an occupied interval on both sides, costing
$Cn$ after summation. Any other order-two term requires
at least four particles on one side, costing $C\sqrt{Lm}$
by (28). The odd order-three terms require an occupied
interval on one side, costing $C\sqrt{Ln}$. These estimates
give (26). Applying the elementary product inequality to
each mixed term gives (27).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
The [full-spin check](dressing.py) compares the coefficient
$\gamma$ to its finite-ring version as described in
[the reduction note](REDUCTION.md#finite-checks).
