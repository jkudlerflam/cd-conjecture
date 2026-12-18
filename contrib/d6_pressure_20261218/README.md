# Six-state pressure and the physical thermal coefficient

## Claim and status

**[Proved]** Use the [six-state trimer](../d6_trimer_20261218/README.md),
one-site translation invariant, Hermitian and nearest-neighbour,
with fixed even $n\ge2$, its strict
[spacing inequalities](../d6_trimer_20261218/SELECTION.md),
and $2n$ simple Majorana crossings of the
[leading spin operator](../d6_trimer_20261218/BAND.md) with the
beta block gapped. These hypotheses hold for every even size by
parameter choice and at the three explicit rational centers.
Write $b=n+3$, $\tau=h^2t^{20}$ and $\Delta=h^2t^{25}$.
Use energies per $b$ physical sites and natural logarithms.

Take the thermodynamic limit at fixed $t,T$ first, in the **full
physical chain**. For all sufficiently small $t>0$ and $0\le T\le c\tau$,
$$
 f_6(t,T)=a(t)+\Delta f_{\rm spin}(T/\Delta)
                +O(\Delta t+T e^{-c'\tau/T}).                     \tag{1}
$$
Here $a(t)$ is the [one-junction scalar](../d6_packet_20261218/PACKET.md)
and $f_{\rm spin}$ the free leading spin density per cell. Write
$e_6(t)=f_6(t,0)$. For $\sqrt t\ll T/\Delta\ll1$, with the two
ratios tending to zero, the full thermal response is
$$
 e_6(t)-f_6(t,T)=(A+o(1))T^2/\Delta,\qquad
 s_6(t,T)=(2A+o(1))T/\Delta,\qquad
 A=\frac{\pi}{24}\sum_{i=1}^{2n}|v_i|^{-1}.                       \tag{2}
$$
The $v_i$ are signed slopes of the excitation symbol
$2i\,\operatorname{diag}(zT_0-z^{-1}T_0^t+uJ_0,uJ_0)$ with
transfer $T_0$ and skew path $J_0$, in cell momenta.
No common velocity is required. At fixed sufficiently small $t$
the physical ground density of local departures from the periodic
marker pattern is $O(t^6)$, as detailed below.

The leading chiral Virasoro charges are $n/2$. The thermal window
moves with $t$ and does not identify the fixed-coupling interacting
charge. A dilute gas of defects need not preserve marker order.

## From the form to the partition function

The [uniform carrier estimate](../d6_uniform_20261218/README.md)
first reduces the problem to the neutral space with error per
site $O(t^{27}+T e^{-c_0/T})$. Apply the
[neutral comparison](COMPARISON.md) there, on $L=bJ$ sites.
Its lower operator is block diagonal in the marker mask, even
though the actual neutral operator permits motion. Each block
has the leading spin chain on good cells cut at marked sites.

For a given mask fill the marked length $m$, divisible by $b$,
by $m/b$ additional spin cells, keeping all good runs in order.
For a nonperfect mask the number of good runs is at most $m$.
Cutting the added cells into isolated sites and removing the
junctions changes the periodic spin energy by at most $C\Delta m$
in norm. Dropping all terms on the added cells costs the same
order. Returning to the original marked Hilbert spaces costs at
most $C T m$ in free energy by their dimensions. Thus relative
to the periodic spin free energy, the comparison loses at most
$C(\Delta+T)m$ on this mask. This fits inside half the spacing
surplus for $T\le c\tau$ by choosing $c$ small. Perfect masks
require no cuts.

There are $b$ perfect masks. For $m>0$ at most
$\binom Lm 2^m$ masks have that marked length. Choose the marked
sites and their marker indicators. Each remaining interval tiles
from its first site by the prescribed cells. The count includes
the fully marked case. Thus the partition sum relative to one
perfect periodic spin trace, after the common scalar and the
$O(\Delta tL)$ error are removed, is bounded by
$$
 b+(1+2e^{-c'\tau/T})^L .
$$
For the other direction use the state on one perfect origin with
the spin Gibbs density, by the upper compression bound. Dividing
the log partition functions by $J$ and taking the limit proves
(1), also at $T=0$ by the ground variational principle. Surface
terms are bounded at fixed parameters so compatible rings give
the ordinary thermodynamic limit.

The free spin low-temperature coefficient is the
[Majorana trace calculation](../d7_scaling_20261218/README.md):
two copies combine to one complex symbol, parity restrictions
do not change the thermodynamic density, and each simple
complex crossing gives $\pi/(12|v_i|)$ in band units. Divide
by two. The error in (1) is $o(T^2/\Delta)$ under the stated
lower bound on $T/\Delta$. Taking secants at $(1\pm\epsilon)T$
and then $\epsilon\downarrow0$ bounds both one-sided thermal
derivatives by concavity. This proves (2).

## Defects in the physical ground state

Call a site bad when the interval of $2b+1$ sites centered
there contains any carrier or its marker indicators fail to
match any translate of $(1110^n)^\infty$. Here 1 denotes a
marker indicator only. The bad-site count on neutral words is
at most $C_b D_{\rm err}$, since a window avoiding all marks
is correctly tiled. The proof of (1) at $T=0$, retaining half
the residual spacing cost, gives for the neutral operator a
lower bound by the perfect reference ground energy minus
$C\Delta tL$ plus $c\tau$ times this bad-site count.

This inequality lifts through the
[carrier rotation](../d6_uniform_20261218/README.md). On any
set of carrier sites fill the holes by data zero as in the
pressure proof. The physical bad count differs from the
filled count by at most $(2b+1)$ per hole, payable from the
positive carrier energy, retaining a positive fraction of that
energy. The opposite bound is the perfect trial. Hence in the
rotated ground state the bad density is $O(\Delta t/\tau)=O(t^6)$.
Undoing the rotation costs $O(t^{10})$ in each local expectation
by integrating the commutator with its exponentially local
generator. This proves the stated density estimate on compatible
rings and their ground-state limits. No conclusion about
long-distance Bragg weight at fixed $t$ follows from this
estimate.

## Provenance

Codex (GPT-6), 2026-12-18. Derived and self-checked the form and
pressure comparisons. This is an analytic result. Reproduce the
finite controls with the [existing checks](../d6_trimer_20261218/FINITE.md).
The new input is the cost of transitions between marker layouts,
which permits the thermodynamic limit first. No independent human
review is claimed.
