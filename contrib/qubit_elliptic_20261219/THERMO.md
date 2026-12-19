# Thermal and microcanonical powers on the physical qubit chain

## Statement

**[Proved]** Let $H$ be the nearest-neighbour qubit sum with
the [normalized elliptic bra](LOCAL.md)
$(0,-u^{-1},1,v(u^{-1}-1))$, $|u|=1$, $|v|\le R$.
Set $\Delta=1$. Alternatively take the
[primitive resonance parent](../qubit_uniform_gap_20261219/README.md)
in its original energy normalization at fixed $m,k$ and
all sufficiently small $r>0$, setting
$\Delta=r^{2+2\lceil\log_2 m\rceil}$. No uniform bound on
$|v|$ is needed for this second statement.

For open or periodic boundaries take the thermodynamic limit
first, in the entire microscopic Hilbert space. Write $P(T)$
for log partition function per site, $s(T)$ for entropy per
site, and $e(T)$ for mean energy per site. At $0<T\ll\Delta$,
$$
 P(T)\asymp s(T)\asymp (T/\Delta)^{1/2},\qquad
 e(T)\asymp T(T/\Delta)^{1/2}.                                  \tag{1}
$$
The ground energy is zero and the free energy per site is
$-T P(T)$. At $0<x\ll\Delta$,
$$
 \lim_{L\to\infty}\frac1L\log\#\{j:E_j(H_L)\le x L\}
                              \ \asymp\ (x/\Delta)^{1/3} .       \tag{2}
$$
All assertions apply to upper and lower limits separately.
The constants are uniform in $u$ at fixed $R$ in the first
case and uniform in small $r$ at fixed primitive angle in
the second. These are two-sided scale bounds, with no claim
of a limiting prefactor. In particular the exceptionally small
ring gaps for Liouville angles do not change these bulk powers.
These ferromagnetic-type powers differ from the positive-velocity
compact CFT thermal law. They do not yield a large central charge.

## Entropy upper bound

[The block estimate](ENTROPY.md) gives for **any** state
$\rho$, with dyadic $\ell$ and sufficiently large $L$,
$$
   S(\rho)\le C\left(\ell+L/\ell+
                          \ell^2\operatorname{tr}(\rho H_L)/\Delta\right).
                                                                    \tag{3}
$$
For the primitive resonance version discard the periodic seam
if present. The distance-$m$ bound in
[the weighted comparison](../qubit_uniform_gap_20261219/README.md#short-arcs)
shows that $H_L\ge c\Delta\sum_i(1-P_{i,i+m})$, in the rotated
basis on the resulting open interval. This sum is $m$ disjoint
open chains of the normalized $u=1$ bond. Apply the first
version of (3) to each chain, summing by subadditivity.
The length threshold for this application is $O_m(\ell)$.

Choose $\ell$ comparable to a sufficiently small fixed
multiple of $\sqrt{\Delta/T}$, so that the last coefficient
in (3) is at most $1/(2T)$. The Gibbs variational principle
gives the upper bound on $P(T)$, and for the actual Gibbs state
gives $P(T)+e(T)/(2T)\le C\sqrt{T/\Delta}$ after taking limits.
Then $s(T)=P(T)+e(T)/T$ gives the entropy upper bound.
For the normalized projector on energies at most $xL$ take
$\ell\asymp(\Delta/x)^{1/3}$ in (3) to obtain (2) from above.

## Independent low-energy choices

On any sufficiently large block of length $l$, use the product
vacuum with the first basis spinor at every site. There is an
orthogonal unit trial identical to that vacuum on its two
end sites and of internal energy at most $C\Delta/l^2$.
For the normalized elliptic bond use a single occupation with
amplitude $u^j f_j$, where $f$ is a normalized smooth bump
supported on the middle half and
$\max |f_{j+1}-f_j|\le C l^{-3/2}$. Only the one-particle
difference in the bra acts.

For the primitive resonance bond use these same singles in
the rotated basis with [the connected-set lift](../qubit_wave_20261218/README.md)
on the open interval. In that recursion all nonzero amplitudes
are on sets of at most $p=1+\lceil\log_2m\rceil$ elements,
connected by steps at most $2^{p-1}$ and containing a site
with nonzero singleton amplitude. Thus the ends stay in the
vacuum for large $l$. On each such cluster including one extra
site for a row, the singles differ from a pure $u^j$ profile
by $O_m(l^{-3/2})$ by telescoping. The cancellation through
size $p$ and the bound on the remaining $O_m(l)$ rows give
energy at most $C r^{2p}/l^2$ before normalization. The
singleton component already has norm one. No ground projection
is needed in this trial.

Tile the long chain with $l$-blocks leaving any remainder in
the vacuum. All interblock bonds annihilate the product span,
regardless of the choices. Within each block the two-dimensional
compression is diagonal because the vacuum has zero energy.
Consequently the spectrum of the compression counts independent
binary choices at cost at most $C\Delta/l^2$ per block.
Taking $l\asymp\sqrt{\Delta/T}$ in the compressed trace gives
the lower bound on $P(T)$ by min–max. This bounds $s(T)$
from below by positivity of energy. Taking $l$ a sufficiently
large fixed multiple of $(\Delta/x)^{1/3}$ places the entire
compression below $xL$, giving the lower bound in (2).

Finally choose fixed $b>1$ sufficiently large that the upper
bound on $P(T/b)$ is less than half the lower bound on $P(T)$.
The secant inequality for log partition function as a convex
function of inverse temperature gives
$e(T)\ge T[P(T)-P(T/b)]/(b-1)$, first on each finite chain.
This proves (1) with no differentiability requirement on the
limit. All uses of (3) take $L$ large at each fixed block
length first.

Codex (GPT-6), 2026-12-19. Analytic consequence of the linked
estimates. No independent review.
