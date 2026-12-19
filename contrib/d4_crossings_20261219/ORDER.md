# A physical wall crystal at fixed four-state couplings

**[Proved.]** Take any one of the [four-state
certificates](README.md), including [the two-bit
case](../d4_domain_reader_20261219/ASYMMETRIC.md).
Take $\lambda>0$ sufficiently small and $U$ sufficiently
large, both finite and held fixed as the length grows.
Write $b=n+4$, $E_L$ for the unrestricted ground energy,
$\mathfrak e$ for its thermodynamic density and
$$
                   \epsilon=\lambda^2+\sqrt{\lambda/U}+U^{-1}.
$$
All constants below are uniform once the member is fixed.
In particular they may depend very strongly on its tuned
walk coefficients. On all sufficiently long rings,
$$
 \left|\mathfrak e-a-\lambda j_1/b\right|\le C\epsilon,\qquad
 \begin{cases}
  |E_L-\mathfrak e L|\le C\epsilon,&b\mid L,\\
  E_L-\mathfrak e L\ge c,&b\nmid L ,
 \end{cases}                                                    \tag{5}
$$
with $a,j_1$ as in the [band comparison](BLOCKS.md).

In any translation-invariant ground state on a compatible
ring, measurements of $I_i=P_{YX,i}$ at any $k$ prescribed
bonds have joint law within $C k\epsilon$ in total variation
of one uniformly translated copy of
$(1\,0^{b-1})^\infty$. The same phase is used throughout
the sample at arbitrary separations. A compatible
translation-invariant ground-state limit has Bragg mass
within $C\epsilon$ of $1/b^2$ at each $2\pi j/b$ in the
uncentered two-point function of $I$. Thus even the
eight-bit member has physical period **twelve** in this
sense at fixed couplings.

With multiplicities, let $N_p(u)$ count energy levels
through $E_L+u$ in physical lattice momentum $p$. Then
for $b\mid L$ and every integer $j$,
$$
 N_p(u)\le N_{p+2\pi j/b}(u+C e^{-\gamma L}),
                    \qquad 0\le u\le c_1                         \tag{6}
$$
for some $c_1,\gamma>0$. These estimates allow an
interacting payload with unknown infrared behaviour.

## Local estimates

Apply the [pattern proof](../small_marker_order_20261219/ORDER.md)
to the exact conjugated interaction of [the full-space
comparison](BLOCKS.md), subtracting $a+\lambda j_1/b$
per site. For precision, keep the small remaining
coefficients from the second order onwards as errors
here. The local lower and absolute hypotheses hold
with error $C\epsilon$ and fixed support and incidence
constants. The construction is as follows.

* Group the [high pieces](LOCAL.md#spin-labels-and-local-payments)
  with their residuals and the [spacing
  pieces](CELLS.md#good-cells-and-diagonal-costs) with
  the bounded invalid terms. Keep positive fractions at
  their own centers. The high prices are $U q_j$ and the
  other failed tests have unit price, including long sites.
* A first-order residual in (4) of the comparison costs
  $C\lambda$ times nearby unit or higher prices in absolute
  form. Donate a fixed small fraction of the corresponding
  positive pieces to each such residual. This works at
  small $\lambda$ by bounded incidence. The remaining
  pieces have unit-price lower bounds up to fixed factors,
  and the pieces receiving donations have lower bounds
  $-C\epsilon$ or better. Group all pieces with their
  prices by center, adding zero prices as needed.
* All the other terms have the local matrix bounds with
  error $C\epsilon$, by fixed range. All zero-price
  intervals have perfect interiors, with arbitrary suffix
  bits. Greedy completion of the gate schedules is valid
  layer by layer. The thermodynamic energy density exists
  by the bounded boundary cost of cutting the fixed
  microscopic interaction into open chains.

The binary wall indicator has range two. The pattern
argument works directly with it. Use a one-site larger
buffer when inferring phases from zero prices, and allow
a changed letter to affect both consecutive indicators
in each Hamming estimate. Cuts still use zero-price
buffers, with the full absolute bounds just established.
There is no need to infer the internal path state from the
indicator. This proves (5) and the common-phase conclusion
in the circuit frame. In particular the proof bounds the
probability of a wrong letter pattern outside the allowed
decorations on any prescribed fixed window by $C\epsilon$
relative to that common phase.

Only the initial gates within $C\sqrt{\lambda/U}$ of
identity can change wall indicators in undoing the circuit.
The union of the $k$ measured bonds meets $O(k)$ such
gates in their past cone. Telescoping the conjugation
of any projection of the joint measurement gives error
$C k\sqrt{\lambda/U}$ in expectation. In a physical
translation-invariant state the phase weights can be
made uniform by averaging the estimate over all translates
of the sample. The phase law in the rotated frame is one
law for the whole ring before averaging. This proves the
claimed total variation bound. In the thermodynamic limit
the two-point errors are uniform in distance. Their
modulated Cesàro averages at $2\pi j/b$ therefore give
the stated mass estimates, by bounded convergence applied
to the spectral measure of translations.

## Momentum replication

Take the exact rotated Hamiltonian above its minimum.
Equation (4) of the [pattern proof](../small_marker_order_20261219/ORDER.md#1-local-bulk-subtraction-with-auxiliary-colours)
on a union of intervals, together with (5) here, bounds
the nearby price sum by
$C(E(v)+\epsilon(|U'|+k)\|v\|^2)$ for $k$ intervals
of union $U'$, where $E(v)$ now denotes energy above
the minimum. Applied to the enlarged union, the local
absolute bound gives the [required matrix
estimate](../marker_exponential_20261219/README.md#statement).
For disjoint bad intervals in the base range $[r,4r)$
of that theorem, each has a positive price inside,
since otherwise its interior is perfect and the end
fraction is less than the specified distance at large
fixed $r$. Thus the same price sum bound gives a
simultaneous cost $c k$ by taking $\epsilon$ small after
fixing $r$. All constants used to choose $r$ can be
fixed first. Every move changes wall indicators in a
bounded interval.

Consequently the [exponential localization and momentum
proof](../marker_exponential_20261219/MOMENTA.md) applies.
Each Hamming distance now counts the interval of bond
starts and each changed region includes its left neighbour.
In the transfer to physical momentum the large spin, cell
and pair gates preserve every wall projector, hence
commute with all Hamming balls. Only the first small circuit
enters the gate-difference bound, with total size at most
$C L\sqrt{\lambda/U}$. This verifies (6) even though
individual gate schedules need not be translation invariant.

Codex GPT-6, 2026-12-19. No independent review.
