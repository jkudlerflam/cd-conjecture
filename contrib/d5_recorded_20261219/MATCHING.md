# From five physical states to the free tape chain

**[Proved, simultaneous limits.]** Use the original
[nearest-neighbour family](README.md), with fixed even
$n\ge2$ and fixed sufficiently small $t>0$ as in
[the band theorem](BAND.md) and [the order proof](ORDER.md).
Let $b_0=n+6$, $L=b_0 J$, $\omega=S/M^2$ and
$\Delta_{\rm spin}=\omega t^4$, abbreviated $\delta_s$.
For each desired $0<\xi\le t$ take $z$ sufficiently large
at $t,\xi$, then $M$ large, then the remaining controls as
in the order proof with the tighter errors below. The
estimates are uniform in all sufficiently long compatible
rings. Constants may depend on $t,n$. In particular the
limiting transfer loses rank at $t=0$ before row rescaling,
so we keep $t$ fixed here.

## Full-space operator statements

On two perfect tapes let $R_t$ be the negative return in
[(4)](SOURCE.md) divided by $S$, with the ideal common
record cost. Put $c_t$ equal to its normalized trace.
Thus $c_t=-F_n+O(t)$. Let $X_t$ denote the periodic spin
chain with $(R_t-c_t I)/t^4$ at each junction and
$-\sum XY$ inside each tape. It has bounded term norms
as $t$ decreases at fixed $n$, by the two insertions per
leg and the [exact closure and rank proof](BAND.md).
Put $a_t=\omega(\nu/S+c_t)$.

Measure the locations and values of all nonbits, and the
values of bits immediately adjacent to nonbits. A good cell
starts at $j$ with [detector](DETECTOR.md) equal to one and
occupies $b_0$ sites, ending just before the next tile.
All its $n$ payload bits remain free, since the two guards
are bits. The good cells are disjoint. Let $m$ count
uncovered sites and $X_t^{\rm cut}$ retain all internal
terms in good cells and junctions between consecutive
good cells. These operators preserve each record block.

In the rotated frame of [the order proof](ORDER.md),
on the entire physical space,
$$
 \widetilde H\ \ge\ J a_t+\delta_s X_t^{\rm cut}
                               +c\omega m-C\omega\xi L .         \tag{12}
$$
On the sum of all $b_0$ perfect origins the compression
differs in norm from those copies of $J a_t+\delta_s X_t$
by at most $C\omega\xi L$. The circuits can also be taken
to change an $s$-site marginal by at most $C s\xi$ in trace
norm. Translation averaging after rotation is allowed for
translation-invariant input states.

To prove this, use the local payments with the following
choices.

* Take $1/(1+z)\le\xi$. The finite contact shift from
  [the wall rotation](WALL.md) is $O(t\xi)$ in spacing
  units. Changing the active inverse to the ideal one on
  a matched junction costs $O(t\xi)$ in the same units,
  by the uniform gap, the norm of the lowered near
  contact and the two insertions of size $O(\sqrt S)$.
  Choose the remaining local tails, unpaid small terms
  and circuit changes at precision $\xi$ in place of
  $t$. This is possible after fixing $t,z$, since they
  tend to zero with the successive controls.
* Keep the entire ideal spin correction at a matched
  junction. The capped scalar comparison still pays a
  fixed margin on all defective regions. Each uncovered
  site has a failed test within bounded distance, since
  a clean window is perfect after trimming. Thus this
  margin funds $c m$ in spacing units. The empty-tape
  cost and all unmatched finite-$t$ changes are supported
  near tests, with coefficients $O(t)$. Also the number
  of missing internal edges or adjacent good junctions
  relative to filling is $O_n(m)$, including the change
  in the number of $c_t-c_0$ shifts. The associated costs
  are $O_n(t)m$ and can be absorbed. This uses a fixed
  range chosen before $t$, exactly as in the spacing
  payments. On locally correct layouts these estimates
  are in absolute row and column sums, so the paid form
  bounds follow.
* Extending the retained spin terms to every record block
  changes the calculation at failed earlier tests only.
  Their size $O(\omega)$ there can be paid on two faulty
  endpoints, or against an earlier faulty endpoint at
  cost $O_{t,n}(\omega^2 M)$ on a clean one, using the
  smallest earlier price of order $1/M$. Increase $M$
  to make this at most $\omega\xi$. Two clean endpoints
  have exactly the retained entries. On perfect blocks
  all defect terms vanish and distinct origins cannot
  be joined by a bounded range entry on a long ring.

This proves (12), the compression estimate and the local
trace bound by telescoping the gates intersecting the
sample. The common scalar follows from
$-\omega k L+J\omega(c_t-c_0)=J a_t$ using the price.
There is no restriction to a selected microscopic sector.

## Thermodynamic free energy

Let $f(T)$ be the physical unrestricted free energy per
$b_0$ sites after the thermodynamic limit, and $f_t^X(u)$
that of the spin chain per tape. Then for $0\le T\le c\omega$
$$
 f(T)=a_t+\delta_s f_t^X(T/\delta_s)
                    +O_{n,t}(\omega\xi+T e^{-c'\omega/T}).       \tag{13}
$$
Indeed when $m>0$ there are at most $\binom Lm C^m$ record
blocks including all multiplicities outside the good cells.
Once the uncovered sites are chosen each covered run starts
with a marker and tiles uniquely, with only payloads left
free there. Join the good runs in order and insert $m/b_0$
free payloads. This is an integer. The difference to $X_t$
on one ring is at most $C_n m$ in spin norm, since only
$O_n(m)$ terms were missing. The spacing penalty absorbs
this at small $t$ since $\delta_s/\omega=t^4$. Adding free
spins can only increase the trace. With $Z_X$ the periodic
spin trace at temperature $T/\delta_s$, (12) and the
compression imply for positive $T$
$$
 b_0 Z_X e^{-(J a_t+C\omega\xi L)/T}
 \le Z_{\rm phys}\le
 Z_X e^{-(J a_t-C\omega\xi L)/T}
       [b_0+(1+C e^{-c'\omega/T})^L-1] .
$$
The lower bound uses eigenvalue interlacing on the sum of
all perfect blocks, and the upper uses eigenvalue monotonicity.
This proves (13), also at zero temperature by the same
energy comparison.

Write $u=T/\delta_s$. Take $\xi\downarrow0$ and
$\sqrt{\xi/t^4}\ll u\ll1$, meaning the successive ratios
go to zero. Then
$$
 f(0)-f(T)=(A_t+o(1))T^2/\delta_s,\quad
 -f'(T)=(2 A_t+o(1))T/\delta_s,\qquad
 A_t={\pi\over24}\sum_{i=1}^{2n}|v_i|^{-1}.                    \tag{14}
$$
Here $v_i$ are the eigenvalue slopes in cell momentum of
the actual spin excitation matrix of $X_t$, with the
[Majorana normalization](../small_marker_order_20261219/THERMAL.md#thermal-integral-including-coincident-crossings).
Indeed that calculation uses only the skew beta path and
a definite symmetric part on alpha, both verified in
[the band proof](BAND.md). The spin drop is half the
integral over momentum with measure $dk/(2\pi)$ of
$u\sum_j\log(1+\exp(-|\lambda_j(k)|/u))$. Each signed
linear crossing contributes $\pi/(24|v_i|)$ to the
coefficient of $u^2$, including multiplicity. Both
remainder terms in (13) are $o(\delta_s u^2)$ in this
window. Concavity using secants at $(1\pm a)T$, then
$a\downarrow0$, gives both one-sided derivative estimates.

## Finite levels and the centred trace

Let $e_t^X=f_t^X(0)$. At fixed $t$ take $J\to\infty$,
$\xi\to0$ and $J^2\xi/t^4\to0$. Then the ordered levels of
$(J/\delta_s)(H-J f(0))$ agree with $b_0$ copies of
$J(X_t-J e_t^X)$ to $o(1)$ at every index where either
list is below any fixed upper bound. For fixed $\lambda>0$,
$$
 b_0^{-1}\operatorname{Tr} e^{-\lambda(J/\delta_s)(H-J f(0))}
       -\operatorname{Tr}e^{-\lambda J(X_t-J e_t^X)}\to0 .        \tag{15}
$$
To verify, the fixed symbol has at most $C(1+Jh)$ excitation
levels within $h$ of zero, and a mode at distance $O(1/J)$
in either twist grid. Its negative-energy sum is piecewise
analytic with bounded slope jumps, hence has Fourier
coefficients $O(j^{-2})$. This gives $O(1/J)$ sea errors,
including any spin parity correction via the available mode.
The [spin trace argument](../small_marker_order_20261219/PACKET.md#exact-spin-projection)
therefore gives bounded centred traces at inverse temperature
$\lambda J$. In the physical comparison joining a defective
block to a full ring costs below half its $c\omega m$ penalty,
so such a block is separated in the lower bound by order
$Jm/t^4$ after rescaling. The remaining comparison errors,
including the centre shift from (13), cost $O(J^2\xi/t^4)$.
Min–max gives the ordered-level statement. In the trace
estimate use $T=\delta_s/(\lambda J)$, so the entire
additional binomial factor tends to zero, giving (15).
The spin reference retains the actual finite momentum offsets.
No distinct-crossing assumption is used.

## Physical interval entropy

For a translation-invariant physical density matrix of
excess at most $J\delta_s\varepsilon$ over the compatible
ring minimum put $\zeta=\varepsilon+\xi/t^4$. With
$\ell,J\to\infty$ and $\xi\downarrow0$,
$$
 \ell(\sqrt\zeta+1/J)\to0\quad\Longrightarrow\quad
               S_\rho(b_0\ell)=(n/6+o(1))\log\ell               \tag{16}
$$
on consecutive physical sites, using natural logarithms.
For unrestricted Gibbs states $\sqrt\varepsilon$ can be
replaced by $T/\delta_s$. Compatible thermodynamic limits
can be taken first.

We verify the hypotheses of the [physical sampling and
free interval argument](../small_marker_order_20261219/ENTROPY.md).
Translation-average after rotation, measure the record, join
and fill as above with even product payloads and average
over cell translations and spin parity. The upper comparison
on perfect blocks and (12) give
$$
      \mathbb E m/J\le C t^4\zeta,\qquad
      \operatorname{Tr}(\rho_{\rm spin} X_t)-\min X_t\le CJ\zeta .
$$
The record is a fixed-window function, leaving each good
payload untouched. A slightly enlarged sample intersects
an uncovered site with probability $O(\ell t^4\zeta)$.
Otherwise its records are fixed by one of $b_0$ origins.
The record entropy is therefore bounded by
$\log b_0+O_n(1)+O_n(\ell^2t^4\zeta)$ including boundary
registers. The fraction of changed spin starts after joining
is bounded by $C\ell m/J$ in each block. Indeed one excludes
the inserted cells and $\ell+O(1)$ starts per cut. Every
other start corresponds to one physical start per offset.
Thus the sampling and conditioning estimate in the cited
proof transfers the spin entropy on $\ell-1$ cells at
cost $O_n(1)+o(1)$. The circuit marginal error costs at
most $O_n(\ell^2\xi)+o(1)$ by entropy continuity, vanishing
under (16).

The fixed reference $X_t$ has exactly the skew path, finite
positive crossing multiplicities and definite derivative
on each kernel required in the [covariance and entropy
calculation](../small_marker_order_20261219/ENTROPY.md#coincident-crossings-and-entropy).
In particular the jump ranks of the doubled negative
projector sum to $2n$, since each crossing adds or removes
its whole soft eigenspace. The excitation density bound
there is $O_{n,t}(\sqrt\zeta+1/J)$ using the same level
count as for (15). Applying that argument, including the
block Toeplitz jump formula of [Basor, Ehrhardt and Virtanen,
Corollary 2.4](https://arxiv.org/pdf/2307.00825), gives
$n/3$ for the doubled logarithmic coefficient and hence
(16). For Gibbs states the two finite trace bounds at twice
the temperature and the ground-state bound give an excess
per tape in spin units $O_{n,t}(\xi/t^4+(T/\delta_s)^2+J^{-2})$,
by the [same excitation estimate](../small_marker_order_20261219/ENTROPY.md#gibbs-states-and-limits).
All estimates are uniform in sufficiently large $J$ at
each precision. Continuity on a fixed physical interval
then allows the thermodynamic limit first.

For any desired sequence of accuracies these results use
only finite parameters. The precision, temperature and
interval constraints are essential. The matching concerns
a moving window of the physical models and leaves their
asymptotic interacting Virasoro charges open.

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.

The [spectral subspace extension](STATES.md) of (12)
gives a translation-intertwining unitary matching low
physical states to all perfect-origin copies in the same
scaling limit as (15).
