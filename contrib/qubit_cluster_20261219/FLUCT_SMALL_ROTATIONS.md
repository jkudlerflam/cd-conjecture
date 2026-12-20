# Small local number rotations without a tilt condition

**[Proved.]** Use the occupied qubit or gas hypotheses of
[the fluctuation field](FLUCT_FIELD.md), $t\to0$ and a fixed
interval $I$ in scaled coordinates, of positive length. Work
before number averaging. For strict occupation let $\rho$ be
its actual state. At coexistence take the normalized projection
onto the occupied count label on $I$ along a subsequence
with weight bounded away from zero. Put $U_\theta=e^{i\theta N_I}$.
Then for each $C<\infty$
$$
 \sup_{|\theta|\le C/\sqrt Z}
        \|U_\theta\rho U_\theta^*-\rho\|_1\to0 .                \tag{LS1}
$$
Moreover partition total counts into boxes of
$L=\lfloor\sqrt Z/g\rfloor$ consecutive integers. There
is a shift of this partition such that pinching to its boxes
increases entropy by $o(1)$, for any fixed $g>0$ or $g\to\infty$
sufficiently slowly. Negative counts may be padded with zero.
Both conclusions hold with zero tilt, including ground states.

## Extending the phase

For each $\varepsilon>0$ there is a real compactly supported
step function $f$, equal to one on a neighbourhood of $I$,
such that the limiting occupied variance $\mathcal V(f)$
in (FF1) is below $\varepsilon$. At zero scaled temperature
the multiplier is bounded by $C_0|q|$ since the occupied
$A$ is positive. Centre $I$ at zero, choose a smooth compactly
supported $\phi$ equal to one on a larger interval, and
average $\phi(x/2^j)$ over $j=1,\ldots,m$. In the form
with multiplier $|q|$ two such dilates have absolute
pairing at most $C_\phi 2^{-|j-k|}$, by rescaling to the
larger spatial scale and using rapid Fourier decay. Thus
the average costs $O(1/m)$. Approximate it by step
functions in $L^2$ keeping the plateau. For this last
step use the actual limiting multiplier bounded by $p$.
All parameters may be taken along converging subsequences.

On a purification of the state including the exterior of
$I$, project onto the occupied label if needed. Multiplication
by
$$
 \exp\left(\frac{ib}{\sqrt Z}
                \left[\sum_j f(j\lambda/Z)n_j-Zp\int f\right]\right)
$$
acts on $I$ exactly by $U_{b/\sqrt Z}$ up to a scalar
and an exterior unitary. By (FF1) its expectation on that
purification tends to $\exp(-b^2\mathcal V(f)/2)$.
Convergence is uniform on bounded $b$ by tightness of
the centred test variable, and the occupied label may be
taken on $I$ itself. Thus the squared change of vector
is at most $C^2\varepsilon+o(1)$ for $|b|\le C$.
Taking $\varepsilon$ to zero gives (LS1).

## Pinching the count

For the entropy estimate first work after projection onto
the occupied event of one fixed larger parent as in
[(FL3)](FLUCT_LATTICE.md#a-parent-containing-the-sample).
The rotated gas may be used here. The interval state
changes by $O(Z^{-1/2})$ in trace norm by the probability
of label disagreement, or the failure probability in strict
occupation. This preserves (LS1). The projected state
has $\mathbb E[(N_I-Zp|I|)^2]\le C_I Z$. Below we transfer
the conclusion without assuming that bound on the original
unprojected state.

Average the pinching over the $L$ possible shifts.
By [the triangular multiplier identity](FLUCT_DEPHASE.md#pinching-into-count-intervals)
this is a mixture of $U_\theta$ with density
$L^{-1}|\sum_{j=0}^{L-1}e^{ij\theta}|^2$ relative to
normalized circle measure. At fixed $g$ the entropy
increase tends to zero. Here are details to avoid a
rate requirement in (LS1).

On $[-\pi,\pi]$ split into $|\theta|\le1/L$ and dyadic
shells out to $2^i/L$, $i\ge1$. Shell weights are
bounded by $C2^{-i}$. The information in the index tends
to zero by (LS1) on any fixed finite initial set of shells
and the uniformly small tail entropy. For example first
separate the tail by a binary flag, then use the [finite
label estimate](FLUCT_ENTROPY.md#temperature-and-vacuum)
on the initial set. Inside each shell bisect its containing
interval at every level. At depth $j$ the two child
averages differ in trace norm by at most
$$
             \min(2,C_I g\,2^{i-j}).
$$
Use the centred second moment on a purification and
$|e^{ix}-1|\le |x|$. For each fixed $i,j$ this trace
difference also tends to zero by (LS1). Binary information
is bounded by a constant times the square root of trace
distance by the finite label estimate. The depth sum
therefore tends to zero for fixed $i$ and is bounded by
$C_{I,g}(1+i)$. Summing over shells proves the entropy claim.
The label refinement gives the full entropy gain at
each fixed lattice spacing by finite-dimensional continuity.

Concavity now gives a shift with vanishing entropy cost.
Transfer this shift to the actual state by the same finite
label estimate applied to the pinching. It is a uniform
mixture of at most $O_g(\sqrt Z)$ phase choices on the
union of the supports when the larger parent cutoff holds,
and we can remove the cutoff as follows. In the actual
state first separate counts above $K=\lceil Z^3\rceil$.
The mean is $O_I(Z)$, so the weight $v$ is $O_I(Z^{-2})$
and the binary pinching costs $o(1)$. The high sector
gains at most $v g_{\rm osc}(C_I Z/v)=o(1)$ even by full
dephasing, with $g_{\rm osc}(x)=(1+x)\log(1+x)-x\log x$,
by the geometric entropy bound at fixed mean. This first
binary pinching commutes with the desired pinching, and
the combined gain is at least the latter gain alone. On
the normalized low sector at most $K+2$ phases suffice
by assigning different equally spaced integer labels
to the boxes and Fourier averaging. The trace error
times $\log(K+2)$ vanishes. Physical qubits obey the
same argument by the [local comparison](FLUCT_FIELD.md#transfer-to-physical-counts),
also after the commuting label projection with positive
limiting weight.

Finally use a diagonal choice of $g$ increasing sufficiently
slowly, which preserves $L\to\infty$. The argument estimates
the average over shifts before selecting one. For every
fixed $g$ that average tends to zero, so the slow choice
can accommodate any previous finite list of required
bounds with fixed auxiliary parameters.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
