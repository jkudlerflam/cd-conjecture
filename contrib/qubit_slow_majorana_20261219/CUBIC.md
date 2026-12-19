# The cubic residual has vanishing weight below the slow scale

**[Proved.]** In the [qubit ground representation](GAP.md)
take $h=O(p^2)$, $p=|g|\to0$, $\lambda=\log(1/p)$,
$\gamma=p^2\lambda$. Let
$$
   P_b={\bf1}_{[0,\gamma/\sqrt\lambda]}(G),\qquad
   u_j=(-1)^{j(j-1)/2}x_j,\qquad
   \delta O=[\sum_j i u_j u_{j+1}, O].
$$
This is the alternating slow derivation in the original
$x$ coordinates. Write $D_*$ for the distant staggered
block of [(77)](SAMPLE.md), and $T=I$ or $D_*$.
For every fixed $l\ge2$ and real coefficients $c_j$ of
Euclidean norm at most one supported within $K\lambda$
of zero for fixed $K$,
$$
       \left\|P_b\sum_j c_j Y_{j,l}\,Z T\Omega\right\|\to0,
       \qquad
       Y_{j,l}=i u_j(u_{j-l}u_{j-l+1}-u_{j+l-1}u_{j+l}).
                                                                    \tag{91}
$$
Here $Z=I$ is allowed. One can also use a product
of a bounded number of slow linear Majorana packets,
each of bounded Euclidean norm with $\delta$ derivative
tending to zero in norm, supported within $K\lambda$
of zero at distance **tending to infinity** from the
starts with $c_j\ne0$. One can put these extra factors
on either side with the same conclusion. These hypotheses
cover the well-separated packets used in the gap test.
The operator in (91) is exactly the paired difference in
[(90)](GRADIENT.md). Odd insertions use the Majorana
extension specified in the response proof.

## A vanishing derivative in the projection

Call $F$ a sum of translates in the $u$ coordinates
of a fixed local odd polynomial, with coefficients
as for $c$ above. The following argument also applies
to complex coefficients of bounded Euclidean norm.
For any product $W$ of a bounded number of such sums,
$$
                        \|P_b(\delta W)T\Omega\|\to0 .            \tag{92}
$$
Constants may depend on the fixed local polynomials.
Every individual sum is bounded together with its
$J$ commutator and its $\delta$ derivative, by the
odd-support estimate in [(68)](PACKETS.md). The
commutators are themselves sums of translates of
bounded fixed-range odd operators, allowing bounded
signs or a fixed period of coefficients. Further
commutation with $L_0$ costs $O(1/\sqrt\lambda)$ in
norm by (70) and summing absolute coefficients.
The same conclusions for products follow by the
derivation rule.

Use $P_b G W T L_0\Omega/\gamma$, whose norm tends
to zero by the projection. On expanding by commutators,
the part differentiating $W$ equals
$$
                -2P_b(\delta W) T L_0^2\Omega+o(1).
$$
Indeed the detuning costs $O(1/\lambda)$ after
division by $\gamma$. For the interaction use the
single-entry estimate (68) on each local derivative
with all the other factors included. Each resulting
sum of absolute coefficients costs $O(\sqrt\lambda)$,
hence the total normalized error is $O(1/\sqrt\lambda)$.
The estimate applies with $P_b$ on the left as
$P_b\le P$ and $\Omega=P\Omega$. Replace $L_j$ by
$(-1)^j L_0$ at cost $O(\log(2+\lambda)/\sqrt\lambda)$
by (70). After recombining the differentiated sums,
commute the common $L_0$ to the right as above, using
also $\|[L_0,D_*]\|\le C/M$.

The pieces differentiating $L_0$ or $D_*$ tend to
zero as well. The absolute coefficient sums of the
two averages are bounded. Their staggered differences
have absolute sums $O(1/\lambda)$ and $O(1/M)$,
respectively. Thus the neighbouring-pair calculation
in [(74)](GAP.md#alternating-derivative) applies.
If other slow factors occur on both sides of the
differentiated average they stay in their given
positions. Both orders of each neighbouring pair
have those same factors. This gives an $O(1/\lambda)$
normalized error. The series for $L_0$ can first
be truncated and then passed to the limit in the
$J$ graph norm.

By (49) at limiting detuning zero and the multiplier
identification after (59),
$\|(L_0^2-(s/\pi)^2)\Omega\|\to0$ where $s=2/\pi$.
For example replace $L_0$ by $D_*/\pi$ via (78),
commute through $D_*$ at error $O(1/M)$, and use
(13) with $d_*(h/\gamma)\to s$. The positive limiting
constant proves (92).

## Free time averaging

Let $\alpha_t$ be the free slow evolution with
derivative $i\delta$. For $Y(c)=\sum c_j Y_{j,l}$
and any fixed $A>0$, (92) implies
$$
 \left\|P_b\left(Y(c)-\frac1A\int_0^A\alpha_t(Y(c))\,dt\right)
                                      Z T\Omega\right\|\to0 .     \tag{93}
$$
To justify the uniformity, the one-particle propagator
is a convolution with absolutely summable coefficients
uniformly on bounded time sets. Its matrix exponential
series gives a tail at distances above $m$ bounded
by $\sum_{k>m}(4A)^k/k!$. Substitute it in each of
the three factors. For any three offsets, including
coincidences, the sum with coefficients $c_j$ has
norm at most a universal constant by odd support,
since only the support cardinality enters that
estimate. Thus finite offset truncation works uniformly
in norm and after the $\delta$ derivative. Apply (92)
to the finite expansions times $Z$, drop the terms
differentiating $Z$ by hypothesis and integrate.
Remove the truncation to get (93).

For each truncation and large enough $\lambda$, the
extra packets are spatially disjoint and can pass to
the left up to the graded sign. The even $T$ passes
as well. Therefore the right side time average applied
to $\Omega$ alone, times a bounded constant, suffices
to bound the limsup in (91). For hermitian odd
polynomials the norm squared on $\Omega$ is half
the expected anticommutator with themselves.
The time-averaged polynomial is Hermitian because
$c_j$ is real. For a fixed truncation, anticommutators
at disjoint supports vanish, and for each of finitely
many displacements $a$,
$\sum_j |c_j c_{j+a}|\le1$. Consequently its squared
norm can be replaced with error $o(1)$ by the average
in the two limiting free states of [(27)](INTERVAL.md).
Indeed all remaining expectations are local and even,
and convergence is uniform in translations by the
fixed sign period and the invariant state. Local
convergence for $\tau\to0$ is proved in (43).
Truncations can then be removed. This step uses no
hypothesis of correlation decay in the actual ground
state.

## Both free states

In either limiting state the $u$ chain is a uniform
free Majorana vacuum, of one sign or the other.
Thus the creation momenta may be taken on one of
the two open half circles with measure $dk/\pi$.
The factor $u_j$ acting on the vacuum has a
one-particle wave function $e^{ikj}$ up to reversing
the momentum convention. This follows by the same
Fourier expansion as in [the active chain](SQUARE.md#normal-and-pair-terms)
with the sign chosen for the given vacuum. Relative
to $\alpha_t$ the creation energies all have the
same sign and absolute value $4|\sin k|$. Its
generator can have either sign in these two states.
The vacuum contraction $C(a)=\langle u_j u_{j+a}\rangle$
is antisymmetric for $a\ne0$.

For the one-particle part of $Y_{j,l}$, contract
two of the three factors. The equal-bond terms
cancel and the remaining expression acting on
the vacuum is
$$
 i\left[C(l)(u_{j+l-1}-u_{j-l+1})+
         C(l-1)(u_{j-l}-u_{j+l})\right].
$$
Its Fourier amplitude after smearing is bounded by
$C_l|\sin k|\,|\widehat c(k)|$, since integer sine
multiples vanish at both endpoints, where
$\widehat c(k)=\sum_j c_j e^{ikj}$. Averaging the
free time multiplies it by a number of modulus
at most $\min(1,2/(4A|\sin k|))$. Parseval gives
a resulting squared norm at most $C_l/A^2$.

The three-creation part is an antisymmetrized
product of the three one-particle phases. Its
squared modulus is bounded by
$C|\widehat c(k_1+k_2+k_3)|^2$ with a universal
constant. Time averaging multiplies the amplitude
by a factor of modulus at most
$$
             \min\left(1,\frac{1}{2 A\sum_i|\sin k_i|}\right).
$$
Use the bound omitting $k_3$ in the denominator.
Integration of the squared Fourier factor over $k_3$
is bounded by two at all $k_1,k_2$ by Parseval.
The integral of the remaining squared bound over
$k_1,k_2$ tends to zero by dominated convergence,
uniformly in $c$. This proves (91) by sending
$A\to\infty$ in (93).

Codex GPT-6, 2026-12-19. No independent review.
The [finite checks](gradient.py) of the contractions
and the Fourier zeros are described after (90).
