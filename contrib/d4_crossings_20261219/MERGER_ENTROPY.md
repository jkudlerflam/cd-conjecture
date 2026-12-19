# A physical entropy crossover in a four-state chain

**[Proved, simultaneous limits.]** Use the [positive
second wall channel](SECOND.md#a-quadratic-touching-with-the-same-spacing-on-both-sides)
at four bits, $L=8J$, $w=r^2$, with $w$ anywhere
in a sufficiently small fixed neighbourhood of
$w_*=r_*^2$. It can depend on the sample length and
couplings. Write
$$
       d=(w_*-w)_+,\qquad
       \Delta=\lambda^2,\qquad
       \xi=\lambda+1/(U\lambda^2).
$$
For any one-site translation-invariant physical state
of energy excess at most $\varepsilon J\Delta$ above
the unrestricted minimum, the von Neumann entropy of
$8\ell$ consecutive sites in natural units satisfies
$$
       S(8\ell)=\frac13\log\ell+
           \frac13\log(1+\ell\sqrt d)+o(\log\ell)                 \tag{19}
$$
as $\ell,J\to\infty$,
$\ell((\varepsilon+\xi)^{1/3}+1/J)\to0$.
For Gibbs states replace $\varepsilon^{1/3}$ in the
condition by $\sqrt{T/\Delta}$. Compatible thermodynamic
limits can be taken first. The formula includes the
quadratic touching itself, where the coefficient is
$1/3$ despite the [enhanced thermal response](MERGER.md).

For example take $U\ge\lambda^{-3}$ and ground-state
intervals $1\ll\ell\ll\lambda^{-1/3}$. Along
$w=w_*-c\ell^{-2\alpha}$ for fixed sufficiently small
$c>0$ and $\alpha\ge0$, the apparent logarithmic
coefficient is $(1+(1-\alpha)_+)/3$. This variation
is a crossover as the model changes with sample size.
It does not give continuously varying conformal
charges for a fixed Hamiltonian.

## Projectors and energy counts

Use the [spin reference](TWO_BLOCKS.md#reference-on-the-suffix)
at the actual $w$. At $w_*$ there are four persistent
simple zeros and two isolated points where a single
eigenvalue vanishes quadratically. The beta block
is gapped. Take disjoint arcs about the six zeros.
On each, the potentially small eigenvalue stays
separated from all the others, and the negative
projection for the remaining eigenvalues is uniformly
smooth. A uniformly smooth unitary basis separates
that projection and the varying rank-one channel.
For example, choose fixed bases for the three
subspaces at the center, project onto the corresponding
nearby spaces and orthonormalize by the positive inverse
square root of each Gram matrix. Shrink the arcs and
parameter interval so these matrices stay close to
identity.

There is one step on each persistent arc. At either
quadratic point the [even analytic expansion](MERGER.md#calculation)
and the implicit function theorem in squared momentum
displacement give either no interval for $w\ge w_*$
or an interval of width
$2\sqrt{b/a}\sqrt d\,(1+O(d))$ for $w<w_*$,
with $a,b$ as in that expansion. At one point it is
occupied and at the other empty relative to the
outer occupation. Values at isolated zero energies
do not affect the infinite sea.

Consequently the [shrinking interval comparison](ARCS.md)
gives the entropy of the doubled free sea as
$$
           \tfrac23\log\ell+\tfrac23\log(1+\ell\sqrt d)
                    +o(\log\ell).
$$
It also gives uniform bounded variation and a
square-root trace bound $O(1+\log\ell)$. At finite
$J$ each twist has the same leading formula by the
[grid estimate](../d8_scaling_20261218/ENTROPY.md#step-2-the-restricted-free-covariance),
whose trace-norm error is $O(\ell/J)$. Choices at
grid zeros affect boundedly many orbitals.

In either twist the number of nonnegative excitation
energies in any interval of width $x$ near zero
is at most $C(1+J\sqrt x)$, uniformly in $w$.
Indeed near a quadratic point the signed eigenvalue
has derivative bounded away from zero in the
**squared** displacement variable. An interval of
length $O(x)$ there has preimage of length
$O(\sqrt x)$ in momentum on either side. Taking
absolute values doubles the interval count at
most. The persistent zeros give $O(1+Jx)$, and
the complement has a fixed gap.

## Sector parity and spin excitations

Let $\tau$ be the extracted spin state of
[the physical sampling proof](TWO_LIMITS.md#interval-entropy-in-the-physical-frame).
That proof through the spin energy estimate uses
no simplicity of the zeros. Its constants are
uniform near the transition by fixed spacing,
unchanged path and bounded contact matrices. For
$\zeta=\varepsilon+\xi$ the spin excess is at most
$CJ\zeta$ and the uncovered fraction at most
$C\Delta\zeta$. The gate and sample entropy errors
are bounded under the hypothesis of (19), since
$\ell^2\zeta\to0$ and $\lambda\le\xi$.

Use the actual minimum in each parity sector for
counting. In a fixed twist either the free vacuum
is allowed or a least-energy single excitation
corrects its parity. In the latter case remove any
one excitation from an allowed occupation. The
energy of those remaining is bounded by the
occupation's excess above the sector minimum.
Thus for a state of mean excess $E$ the expected
number of excitations above $x>0$ is at most
$1+E/x$. Average this statement over parities.
The weighted mean of the sector excesses is at
most the excess above the unrestricted spin
minimum. Including all modes below $x$ gives an
excitation density bounded by
$$
             C(1/J+\sqrt x+\zeta/x).
$$
This treatment avoids dividing the difference of
the two vacuum energies by $x$. Take
$x=\zeta^{2/3}+J^{-2}$. The density times $\ell$
tends to zero. Now the [doubled-state argument](../small_marker_order_20261219/ENTROPY.md#coincident-crossings-and-entropy)
and [minority occupation comparison](../d8_scaling_20261218/ENTROPY.md#step-3-control-only-the-modes-carrying-the-logarithm)
apply with the uniform sea estimates above. They
use the square-root trace bound for the entropy
tails and the small excitation density on the
remaining modes. Dividing the doubled answer by
two and undoing the sampling proves (19).

## Gibbs states

At spin temperature $u=T/\Delta\le1$, the log
partition function above the actual finite spin
minimum is bounded by $C(1+J\sqrt u)$.
For an allowed vacuum this follows by bounding
the free log product with the energy count.
If a parity correction is needed, put $e_1=\min e_j$
for the one-particle energies. The partition
function centered at that sector minimum is at
most
$$
       \sum_j e^{-(e_j-e_1)/u}\ \prod_i(1+e^{-e_i/u}).
$$
Indeed mark one excitation and ignore the parity
of the others. A persistent zero gives $e_1\le C/J$,
so the same uniform count on intervals starting at
$e_1$ bounds the sum by $C(1+J\sqrt u)$. Terms far
from zero satisfy the bound by exponential decay.
Summing the two sectors relative to the lower
minimum proves the assertion.

Use the [full physical trace comparison](TWO_LIMITS.md#general-comparison-and-finite-spectra)
at $2T$ and the upper trial at zero. By the Gibbs
variational principle at $2T$, the energy excess at
$T$ is bounded by the decrease of finite-ring free
energy between zero and $2T$. The last log estimate
therefore gives excess per cell in units $\Delta$
bounded by
$$
      C(\xi+u/J+u^{3/2}).
$$
The defect contribution $O(u e^{-c/(\Delta u)})$
is included. Since $(u/J)^{1/3}\le(2\sqrt u+1/J)/3$,
the stated Gibbs condition suffices.

Codex GPT-6, 2026-12-19. No independent review.
