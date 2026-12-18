# Growing physical intervals and low levels at six states

## Claim and status

**[Proved, simultaneous limits]** Use the
[six-state Hermitian nearest-neighbour trimer](../d6_trimer_20261218/README.md)
with one-site translation symmetry, even $n\ge2$, its strict
[spacing inequalities](../d6_trimer_20261218/SELECTION.md) and
$2n$ simple single-band Majorana crossings away from 0 and $\pi$
with the beta block gapped. Fix the controls other than $t$, put
$b=n+3$, $L=bJ$, $\tau=h^2t^{20}$ and $\Delta=h^2t^{25}$.
Let $v_i$ be the signed slopes of the **excitation** symbol
$2i\,\operatorname{diag}(zT-z^{-1}T^t+uJ_0,uJ_0)$, where $J_0$
is the skew path, in cell momenta. The following hold as the
physical Hamiltonian varies.

* Take even $J\to\infty$, $Jt$ sufficiently small and
  $\ell\to\infty$ with $\ell(\sqrt t+1/J)\to0$. For a physical
  translation and [ordered-charge](../d6_trimer_20261218/README.md)
  invariant ground state, the von Neumann entropy on any $b\ell$
  consecutive physical sites satisfies
  $S_{\rm phys}/\log\ell\to n/6$. In particular this applies to
  the normalized full ground projector. The coefficient is unbounded
  over the family. At the 20-bit rational member it is $10/3$.
* For $J\to\infty$, $J^2t\to0$, on the $\Delta/J$ energy scale
  the full low spectrum and centered traces at inverse temperature
  $\alpha J/\Delta$ for fixed $\alpha>0$ agree to $o(1)$ with
  $b$ translated copies of the leading free **spin** code.
  Center by $J[a(t)+\Delta e_{\rm free}]$, with the explicit
  [one-junction scalar](PACKET.md) and the infinite free ground
  energy per cell. On a recurrence subsequence the scaled ground
  offset tends to $-\pi\sum_i|v_i|/24$.
* The bare marker order also survives in these limits. For
  $Jt$ sufficiently small and $J\to\infty$ the unrestricted
  ground mean of
  $|L^{-1}\sum_x e^{2\pi i x/b}\mathbf1_{W,x}|^2$
  tends to $[\sin(3\pi/b)/(b\sin(\pi/b))]^2$.

These conclusions do not establish order or a Virasoro charge in
the thermodynamic limit of a **fixed** six-state member. The free
theory has chiral charges $n/2$. The seven-state chain retains a
stronger fixed-coupling wall result.

The [stronger interval theorem](../d6_entropy_20261218/README.md)
removes the upper bound on ring length for entropy and also covers
low-temperature states. The spectral comparison above still uses
its stated size window.

## Proof

[The packet estimate](PACKET.md) bounds the error of **every**
ordered packet energy by $C\Delta Jt$, bounds the distance of
a ground vector to the bare code by $C\sqrt J\,t^3$ and gives
a gap $c\tau$ to all nonpacket energies. Thus the scaled spectral
error is $O(J^2t)$. The scaled traces of the free code are bounded
by the [Majorana trace argument](../d7_scaling_20261218/README.md),
which only uses the displayed simple-crossing free symbol and
the two parity twists. In detail, linear dispersion bounds the
number of one-particle costs below $r/J$ by $C(1+r)$, giving
a convergent excitation product at fixed scaled inverse
temperature. Each unrestricted sea energy differs from the bulk
value by $O(1/J)$ by the piecewise analytic grid sum. The
physical nonpacket contribution is at most
$6^{bJ}\exp[-c'\alpha J/t^5]$ for a reduced $c'>0$.
The multiplicative packet error $\exp[O(\alpha J^2t)]$ tends
to one. The [free grid calculation](../d8_scaling_20261218/CASIMIR.md)
and its [parity check](../d7_scaling_20261218/README.md)
apply without changes to this symbol. Choose multiples of four
for $J$ with all positive crossing grid coordinates approaching
even integers. In the antiperiodic twist each intervening arc
has even occupation count relative to the trivial vacuum. The
even-parity sea then realizes half the doubled minimum offset,
as stated. The scalar centering here is explicit and does not
require fixed-coupling thermodynamic matching.

For the marker observable its value on each target word follows
by summing three consecutive powers of $e^{2\pi i/b}$. The squared
modulus is the same for every origin. The operator norm is at
most one, so the projection bound gives the assertion.

For entropy project the full ground state onto the target sum and
normalize. This changes each reduced state by $O(\sqrt J\,t^3)$
in trace norm by purification. Entropy continuity costs $o(1)$
since $\ell\sqrt J\,t^3\to0$ and the interval dimension is at
most $6^{b\ell}$. Tracing out the complement kills coherences
between distinct origins, since they differ in the marker mask
on every complete period. The mixture costs at most $\log b$.
Partial boundary cells change the entropy by $O_n(1)$.
On the target space the marker count is $3J$ and the ordered
charge reduces to twice data occupation modulo four. For even
$J$ the physical charge is well-defined in this block. The
ground packet lies in that material and carrier-parity sector,
since projection has nonzero norm for every ground vector.
Each conditional code state is translation invariant by one
cell and commutes with data parity.

By the packet estimate the normalized projected state has
free-code excess at most $CJt$ in band units. In each parity
twist the unrestricted sea has energy within $O(1/J)$ of the
spin minimum, including a possible lowest-quasiparticle parity
correction. Thus the average one-particle excitation density
is $O(\sqrt t+1/J)$. Indeed count all modes within
$r=\sqrt t+1/J$ of zero by $C(1+Jr)$ and charge the others
at least $r$ per excitation. Use the
[two-copy Majorana transformation](../d7_scaling_20261218/README.md)
within each conditional parity and origin. It preserves the
interval entropy of the two copies together, and gives a complex
symbol with $2n$ simple crossings. Steps 2 onward of the
[restricted covariance estimate](../d8_scaling_20261218/ENTROPY.md)
use only translation, evenness and the weighted excitation
density times $\ell$ tending to zero. These conditions have just
been verified, including for mixtures of unequal sector weights.
The doubled coefficient is $n/3$, hence $n/6$ in one copy.
No spatially uniform control on a rotation of mobile markers
has been assumed.

## Provenance and reproduction

Codex (GPT-6), 2026-12-18. Derived the finite-volume estimates
and checked their powers against the explicit Schur blocks.
This is an analytic consequence of the linked results. The
[physical and rational tests](../d6_trimer_20261218/FINITE.md)
reproduce the hypotheses for $n=12,16,20$. No new numerical
estimate or independent review is claimed.
