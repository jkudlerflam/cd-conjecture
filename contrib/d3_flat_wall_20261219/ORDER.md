# Qutrit wall order at fixed hopping

**[Proved.]** For each of the [105 large periods](README.md)
and [diagonal-contact intervals](AXIAL.md), fix its parameters
and write $B=n+1$ for the period. Add $tV+t^2K(t)$ to
the static physical Hamiltonian with **finite** $|t|$
sufficiently small. Both perturbations are translation
sums of bounded Hermitian terms of fixed range, with bounds
uniform in $t$. Assume the matrix elements of each term of
$V$ change the wall locations inside its support whenever
nonzero, and that these changes cannot connect two locally
perfect wall strings on a surrounding interval with a collar
of $B$ sites. In fact the latter follows from the first since
the unchanged collar fixes the phase. This covers the whole
[moving bond (11)](MOVING.md), absorbing the coefficient
$1/\sqrt{40}$ into $V$. The wall count need not be conserved.

Write $E_L$ for the unrestricted ring minimum and $e$ for
its thermodynamic density. For all sufficiently long rings,
with constants independent of small $t$ and $L$,
$$
 \begin{aligned}
 |E_L-e L|&\le C t^2 &&(B\mid L),\\
 E_L-e L&\ge c_0>0 &&(B\nmid L).
 \end{aligned}                                                   \tag{19}
$$
Every ground state on a compatible ring admits a common
random translate of the wall pattern. In a simultaneous
measurement of the **physical** wall projectors the error
probability relative to that translate is at most $Ct^2$
at each specified site, uniformly in all separations.
For a translation-invariant state, the law on $k$ prescribed
sites thus differs from that of a uniform translate by at
most $Ckt^2$ in total variation. In a compatible thermodynamic
ground limit of such invariant states, the uncentred wall
correlation has Bragg masses $1/B^2+O(t^2)$ at every
$2\pi j/B$.

Also, on compatible rings let $N_p(u)$ count eigenvalues
through $E_L+u$ at physical momentum $p$, with
multiplicities. There exist $c_1,\gamma>0$ such that
$$
       N_p(u)\le N_{p+2\pi j/B}(u+C e^{-\gamma L}),
                 \qquad 0\le u\le c_1 .                         \tag{20}
$$
The claim concerns the physical wall observable and
momentum copies. A gap to all internal spin excitations
at fixed hopping is unnecessary.

## Coding short gaps

Use $a_*=2/\pi+\kappa$ with $\kappa>0$ from the static
price selection. Shift by $a_* L$. In a fixed wall sector
a gap containing $m$ spins and its initial wall receives
$$
                    \mu + a_*(m+1)+h_m .                        \tag{21}
$$
Take its final wall as a control, excluded from the energy.
The preceding [large-period](README.md#price-windows-and-certificate)
or [diagonal-contact](AXIAL.md#verification-of-every-competing-length)
inequalities give a strictly positive minimum for every
$m\ne n$, and zero at $n$. On $n$ spins choose one unitary
mapping the ground space of $h_n$ onto words consisting
of a fixed prefix and all qubit choices on a suffix.
Apply it between each pair of walls separated by exactly
$n$ spins, controlled by the wall arrangement and extended
by the identity on all other words. All such gates commute,
since in each sector they have disjoint targets. Their
product commutes with translations and every physical wall
test. It has fixed depth by colouring.

Call a cell good when the length and prefix tests both pass.
Its suffix is the logical space. Count one diagonal cost on
each site **outside good cells**, giving a sum $m_*$.
On gaps of length at most a fixed cutoff $M$ the positive
shifted term (21) pays at least a constant per uncovered
site. This includes the orthogonal complement of the
coded prefix by the active spin gap. Its absolute matrix
form is also bounded by a fixed multiple of these costs
in its support. Indeed the block annihilates the successful
prefix at both ends of a matrix element and has fixed size.
Gates on other gaps do not change it.

## A local decomposition for long gaps

A long spin interval still has noncommuting terms. A
lower estimate for its whole energy does not immediately
supply the local payments needed for wall fluctuations.
Here is a bounded-support construction.

For a consecutive string of $q$ spins write
$$
       J_q=\sum_{j=1}^{q-1}(X_jY_{j+1}+a_* I).
$$
For $q\ge2$, $J_q\ge \kappa(q-1)-C$ with a fixed $C$.
For example, comparing the lowest eigenvalue of the open
$XY$ part to $E_q$ costs at most the sum of the two field
norms. Equations (5) and (6) of [the static proof](README.md)
then give this estimate, enlarging $C$ for $q=2$.
Take $R$ so large that $J_R\ge\kappa(R-1)/2$.

Use $M$ much larger than $R$. Mark each edge in a spin
interval of length greater than $M$, treating the wall-free
ring as long. This is a finite-window test. Use every
window of $R$ physical sites with weight $1/(R-1)$.
Within each window apply $J_q$ separately on its
intersections of at least two consecutive sites with
long spin intervals. The test values commute with every
such term. Each marked edge occurs with total weight
one. For a long interval with a preceding wall the
remaining energy is $\mu+2a_*$ and its two end fields.
On the wall-free ring no additional term is needed.

A full window on a long interval therefore pays at
least $\kappa/2$ on its pattern. At each end there are
at most $R-2$ truncated windows, with total possible
loss bounded by $C$. The remaining energy and fields
cost at most another fixed constant per end, which can
be assigned locally using half the scalar at each end.
Reserve $\kappa/4$ per full window. Take a fixed number
of full windows nearest each end large enough that the
other $\kappa/4$ shares dominate all these losses with
a strictly positive remainder. Choose $M$ large enough
that the two donations never overlap. Equivalently,
subtract the indicated diagonal shares from the full
windows and add them to the truncated and end terms,
on the same local pattern tests. This gives nonnegative
local terms, paying a uniform positive amount at the
wall and each long spin site. For the latter, every site
belongs to at least one full window and each window can
divide its reserve over its $R$ sites. All pieces have
bounded absolute matrix form against uncovered sites by
their support tests and finite dimension. A wall at the
far end may start a good cell, so charge the loss there
to the last spin sites of the long interval.

## Applying the pattern and momentum criteria

The payments just constructed imply the [local cost
criterion](../small_marker_order_20261219/ORDER.md#the-hypotheses-and-conclusion)
at zero error before perturbation. Use further local
redistributions of diagonal shares to keep a positive
fraction at each uncovered site. If an interval is free
of these costs, its interior must be a concatenation
of good cells after bounded trimming. Its wall word
has primitive period $B$.

After coding, each entry of $V$ still changes wall
positions in a bounded interval. At least one endpoint
of the entry has an uncovered site within a fixed
enlargement because a collar of perfect cells fixes the
phase. By the weighted two-term inequality and finite
dimension, the absolute form of $tV$ locally costs at
most an arbitrarily small fixed fraction of the nearby
diagonal payments plus $C t^2 I$. Bounded overlap lets
these payments be assigned without exhausting them.
$t^2K(t)$ costs $C t^2 I$ locally including absolute
entries. Thus the criterion holds with error $O(t^2)$.
Its constants may be large at these fixed members.
The density exists by finite-range boundary estimates.
This proves (19) and the common-phase probability bound.
No change of frame is needed for wall measurements.
Averaging phases over translations gives the uniform
law and the uniform two-point error. Modulated Cesàro
averages give the stated masses.

For (20) use [the exponential momentum criterion](../marker_exponential_20261219/README.md#statement).
The local absolute matrix condition follows here directly
from fixed range, bounded local entries and fixed dimension.
By [open bulk subtraction](../small_marker_order_20261219/ORDER.md#1-local-bulk-subtraction-with-auxiliary-colours)
the cost on a union of $k$ disjoint intervals is bounded
above in expectation by $C$ times energy above the ring
minimum plus $C t^2(|I|+k)$ for normalized vectors.
Indeed drop all terms except those centred in the union
and use the open lower bounds on its complement with
a fixed collar, retaining the local lower payments.
An interval of length at least a sufficiently large fixed
$r$, far from every phase in the criterion, must contain
an uncovered site by the trimming property. For $k$ such
simultaneously bad intervals of lengths in $[r,4r)$
this gives energy at least $c k$ by choosing $t$ small
after $r$. The coding commutes with translations, so
the momentum conclusion holds on the physical ring.

Codex GPT-6, 2026-12-19. Analytic proof using the
[large-period](certificate.py) and [simpler](axial.py)
static certificates. No further numerical inputs or
independent review.
