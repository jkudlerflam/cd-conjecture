# A square-sum gain for centred bond insertions

**[Proved.]** Assume the invariant qubit ground representation
of [(142)](BANDWIDTH.md) with $\tau$ in a fixed compact
set. Use the line means
$m_j=b_*(\tau)+\sigma(-1)^j d_*(\tau)$ in sign $\sigma$
and put $\widetilde B_j=B_j-m_j$. Let $k_r$ be real
even weights with $\|k\|_1\le C$, supported within
$\lambda^{25}$ of zero. Define
$$
     A_j(k)=\sum_r k_r\widetilde B_{j-r},\qquad
     Q(k)=\sum_{j,r}k_r\widetilde B_j\widetilde B_{j-r}
$$
where only local commutators use the formal sum.
In this file $A_j(k)$ denotes a centred slow observable,
distinct from the active bond $A_j$. For a coefficient
list $a$ of Euclidean norm at most one supported in
$|j|\le\lambda^9$ we have
$$
 \begin{split}
  &\|A_0(k)\psi_\sigma\|
        +\left\|\sum_j a_j\{x_j,A_j(k)\}\psi_\sigma\right\|
                      \le C(\|k\|_2+\lambda^{-1/8}),\\
  &\|[Q(k),W]\psi_\sigma\|\le C(\|k\|_2+\lambda^{-1/8}) .
 \end{split}                                                    \tag{171}
$$
Here $W$ can be $x(a)$ or the pure cubic $U_\eta(t)$
of [(148)](BALANCED.md), with $\|c\|_2\le1$ on the
same support, $2\le l\le\lambda$, $0\le t\le\lambda$.
The estimate is uniform in the time, offset and
detuning. The small power error suffices for integration
over logarithmically many scales.

## Comparison with a much larger sample

For this auxiliary estimate only, take a second
antiperiodic ring $n\sim\lambda^{40}$ divisible by
four, with a distant sign block of length
$M'\sim\lambda^{100}$. Write $F'_\sigma$ for this
measurement. We have
$$
 \|F'_\sigma\Omega-\psi_\sigma\|\le C/\sqrt\lambda,\qquad
                       d'_n\le C/\lambda .                     \tag{172}
$$
For the first estimate use (77)–(79) on both blocks.
For the larger one replace the indicator radii in
(78) by $\lambda^{-104},\lambda^{-6}$. Their masses
still differ by $O(1/\lambda)$ by (18), (37). Both
linear sign polynomials on $\Omega$ are thus within
$O(1/\sqrt\lambda)$ of the same
$(I+\sigma\pi L_0/d_*)\Omega/2$.
For the second estimate repeat [(80)–(84)](SAMPLE.md).
The kernel replacement (81) costs $O(\log(2+n)/\lambda)$,
the energy cross term in (83) costs
$O(n^{1/4}(1+\sqrt\lambda)/\sqrt{M'})$ and the ring
boundary error is $O(n^{-1/2})$. These suffice
unchanged to give the coarse density bound.

For $A_0(k)^*A_0(k)$ compare expectations directly
by the product Wick estimate after (110), summing
absolute weights. For the odd operators $T$ in
(171) use $T^*T\le\{T^*,T\}$. We explain why the
latter expectation can be computed in the detuned
vacuum of the given sign with error $O(\lambda^{-1/4})$
after accounting for the measurement probability.

* In the $u$ coordinates a column of $S_\eta(t)$
  has absolute sum $O(1+\log\lambda)$, uniformly.
  Indeed its two-site symbol away from the nodes is
  $e^{-tE}\chi(E/w)(I+\eta D_\sigma/E)/2$.
  In the folded Fourier basis $D_\sigma/E$ is a
  linear combination of two fixed matrices with
  coefficients proportional to $z\sin q/E$ and
  $\tau\cos q/E$. Their variations are bounded by
  monotonicity on the quadrants, including limiting
  jumps. The scalar factors also have uniformly
  bounded variation. Hence the displacement entries
  are $O(1/(1+|r|))$ by parts. Beyond $\lambda^3$
  use the superpolynomial tail in the proof of (146).
* Expand the three columns into displacements.
  At fixed displacements and fixed $r$, commuting
  the two even bonds with the triple gives a bounded
  list of odd words translated with the start of
  the triple. There are only boundedly many positions
  of the bond pair meeting that triple. The words
  have uniformly bounded support **cardinality**,
  allowing arbitrary offsets, and their coefficient
  vectors have bounded Euclidean norm including
  periodic sign factors. The linear commutator and
  the anticommutator insertion have the same description
  directly. Thus the total absolute weight of these
  lists is at most $C(1+\log\lambda)^3$.
* In the anticommutator of any two such lists, odd
  words on disjoint supports cancel. Only a bounded
  number of displacements between their starts
  remain. At each one the absolute coefficient sum
  is bounded by Cauchy–Schwarz. The Wick error in
  the averaged measured sign for each remaining
  bounded-degree word is $O(\lambda^{-1/2})$ by
  (172) and (110). The loss $(1+\log\lambda)^6$
  is covered by the stated error.
* The passage from the line to this averaged sign
  costs $O(\lambda^{25}/n+n/M')$ in the bounded
  even tests by the [measurement translation argument](BALANCED.md#the-remainder-on-the-measured-sign).
  Equivalently one can use that argument term by
  term in the preceding absolute estimates. The
  support after truncation has diameter $O(\lambda^{25})$.
  Equation (172) costs at most the same logarithmic
  factors times $O(\lambda^{-1/2})$ on replacing
  the incoming vector. In the comparison ring the
  truncation can be removed. Changing $m_j$ to
  the ring means costs $O(1/n)$ per bond by bounded
  variation, again harmless with these factors.

Thus it suffices to bound $T$ and $T^*$ acting on
the free ring vacuum by $C\|k\|_2$. For $A_0(k)$
this follows from orthogonality of shifted site
pairs in the two-index tensor before projection,
since the scalar has been removed.

## The free calculation

Normal order in this same detuned vacuum. For the
linear anticommutator insertion the one-field
contractions have coefficient norm $O(\|k\|_2)$.
Indeed each contraction from $x_j$ to a bond site
has bounded square sum over $r$, by the one-particle
covariance bound. Sum absolutely against $k_r$ by
Cauchy–Schwarz, using that each surviving shifted
linear packet has bounded norm. The pure creation
part of the remaining three-field tensor has norm
$O(\|k\|_2)$ already before projection. Its ordered
site indices are the centre and the two sites of
the displaced bond, with coefficient $a_j k_r$.
The adjoint works identically.

For $Q(k)$ the normal quadratic terms come only
from cross contractions between the two centred
bonds. At fixed $r$ they give a bounded list of
two-site sums with coefficients controlled on
each parity by the contractions at offsets
$r,r\pm1$. These have bounded square sum in $r$.
The commutator bound (143), uniform in a two-site
offset, and Cauchy–Schwarz give $C\|k\|_2\|W\|$
for this part even in operator norm. The scalar
commutes. It remains to treat the normal quartic.
Both choices of $W$ are normal products or sums of
such products, since the cubic columns have common
energy sign.

For clarity use the full antiperiodic Fourier grid
with normalized counting measure. Let
$\widehat k(s)=\sum_r k_r e^{-irs}$ on the periodic
grid, so its mean square is $\|k\|_2^2$. On each
of the four ordered Fourier variables of the normal
quartic the prescribed site offset contributes a
unit phase. Summing the bond positions enforces
total momentum zero and leaves the factor
$\widehat k(q_3+q_4)$ from the displaced bond.
Indeed in the $u$ gauge each $B_j$ has factor
$(-1)^j$, so the two such factors can also shift
the argument by $\pi$. We allow these fixed shifts
throughout. Expanding folded matrices in the two
momenta gives only finitely many terms with bounded
multipliers. For the other word the sole potentially
large factor is the packet transform at the sum
of its momenta, with bounded mean square by Parseval.
These statements also follow by expanding each
site vector as $q\mapsto e^{ijq}$, of norm one,
before the creation and annihilation projections.

Cross contractions pair two momenta with opposite
sign up to fixed shifts by $\pi$, with bounded
multipliers from the covariance. In the commutator
the zero-contraction terms cancel. With $h'$ cross
contractions, $1\le h'\le3$, use the quartic
momentum constraint to eliminate one contracted
variable. There are $h'-1$ independent internal
averages and the packet transform now depends only
on the sum of the output momenta up to a fixed shift.
There is no volume loss here. In normalized grid
measure the position sum is $n$ times the Kronecker
constraint, cancelling one normalized sum. Each
contraction integrates one common momentum.

* If a whole bond is uncontracted, use that pair
  in the argument of $\widehat k$, by total momentum
  conservation and evenness. At least one other
  output momentum remains. Sum the squared packet
  transform over that variable by Parseval, then
  the squared bond factor over the pair. This gives
  squared tensor norm $O(\|k\|_2^2)$.
* Otherwise there is at least one contracted
  variable in each bond. Eliminate one from the
  first bond and integrate over one from the
  second. The absolute mean of the bond factor
  costs at most $\|k\|_2$. The other bounded
  factors do not change this estimate. There is
  at least one output momentum since the resulting
  degree is odd, so Parseval applies to the
  remaining packet transform.

Keep only creations in the output when acting on
the vacuum. The final antisymmetrization has bounded
norm in these fixed degrees. The argument applies
also to the adjoint, including the opposite choice
of pure columns. This proves the free bound and
therefore (171).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
The [finite checks](fluctuations.py) of the centred
commutator identity, mean convolution and pure fields
run with `python3 fluctuations.py` and NumPy in under a second
locally. [Output](fluctuations.txt).
