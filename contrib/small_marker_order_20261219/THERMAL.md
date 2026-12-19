# Unrestricted thermal response on four and five physical states

**[Proved]** Use the [two range-three chains](README.md) with
the parameters of their leading-band theorems. In particular
fix even $n$ and require definiteness of the symmetric part of
$T(0)$ in [the full comparison](COMPARISON.md). This holds with
the stated parameter choices at every even $n$. The explicit
four-state certificates reach $n=16$. Let
$$
 \omega=t^4,\qquad \Delta=t^4 g^4,\qquad
 \xi=t(1+|\log t|)^p
$$
with the fixed power from that comparison. Take the thermodynamic
limit first in the **entire physical Hilbert space**, at fixed
sufficiently small $t,g>0$. Denote the free energy per $b$ physical
sites by $f(t,g,T)$, and that of the exact quadratic spin reference
per payload by $f_g^{\rm spin}(x)$ at temperature $x$.
For $0\le T\le c\omega$,
$$
 f(t,g,T)=a_g+\Delta f_g^{\rm spin}(T/\Delta)
              +O\!\left(\omega\xi + T e^{-c'\omega/T}\right).    \tag{1}
$$
Constants may depend on $n$ and the fixed path controls.

Write $E=f(t,g,0)$ and $x=T/\Delta$. In each of the following
two windows the physical thermal coefficient is determined by
$2n$ real linear branches, counted with multiplicity.

* Hold sufficiently small $g>0$ fixed, take $t\downarrow0$
  and $\sqrt{\xi}/g^2\ll x\ll 1$. Use the slopes at this $g$.
* Use the original $g=t^{1/5}$ and
  $t^{1/10}(1+|\log t|)^{p/2}\ll x\ll1$. Use the limiting
  slopes at $g=0$.

The ratios in the double inequalities tend to zero. For the
appropriate slopes $v_i$ in cell momentum, the result is
$$
 E-f(t,g,T)=(A+o(1))T^2/\Delta,\qquad
 s(t,g,T)=(2A+o(1))T/\Delta,\qquad
 A={\pi\over24}\sum_{i=1}^{2n}|v_i|^{-1}.                         \tag{2}
$$
Entropy uses natural logarithms and the same cell units.
The free theory has $c_L=c_R=n/2$. The temperature window
moves with the Hamiltonian, so this does not determine the
fixed-coupling interacting charge.

## Trace comparison

Work on $L=bJ$ with the inequalities of
[COMPARISON.md](COMPARISON.md). Let $Z_g$ be the periodic spin trace
at temperature $T/\Delta$ with $J$ payloads. The physical trace
is bounded below by $Z_g\exp(-(J a_g+C\omega\xi L)/T)$,
using one perfect block in the Gibbs variational principle.
For the upper bound use eigenvalue monotonicity on the lower
comparison operator. If $m=m_{\rm bad}>0$, there are at most
$\binom Lm C^m$ choices of blocks, including multiplicities
from unretained letters. Indeed choose the uncovered sites.
Every remaining interval must start with a good cell and tile
by those cells. All recorded letters inside each are fixed,
and its $n$ payload bits are unrecorded. Outside the cells,
recording or leaving a single letter free costs a bounded
factor in the dimension count. If every site is uncovered
this estimate still holds. The case $m=0$ consists of $b$
perfect origins.

Fill the uncovered length by $m/b$ free spin cells, an integer
since all retained cells have length $b$. Join the retained
runs and fill around one ring. The missing terms in
$X_g^{\rm cut}$ relative to that periodic chain have norm at
most $C m$, by the bounded cell norm and at most $m$ run
boundaries. Adding free spins can only increase the trace.
Consequently, restoring the common scalar and error, the
upper trace bound divided by $Z_g$ is at most
$$
 e^{-(J a_g-C\omega\xi L)/T}
       \left[b+(1+C e^{-c'\omega/T})^L-1\right] .
$$
Here $C\Delta m$ is smaller than half of the defect gain for
small enough $g$. Taking logs and the limit proves (1).
The zero-temperature bound follows by the same variational
and spectral comparisons, or by continuity at zero. The
compatible subsequence gives the full thermodynamic limit
by finite range at each fixed choice of couplings.

## Thermal integral including coincident crossings

Let $J_0$ be the upper shift minus its transpose on each beta
path. Use the **excitation** symbol of the global Majoranas
with the parity convention of the [two-rail proof](../two_rail_turn_20261219/README.md),
$$
 h_g(k)=2i\,\operatorname{diag}
      \big(e^{ik}T(g)-e^{-ik}T(g)^\mathsf{T},J_0\big).
$$
The signed slopes in (2) are eigenvalue slopes of this symbol.
The beta path is invertible for even $n$. By the
[definite symmetric-part argument](../two_rail_turn_20261219/EXACT.md),
the alpha block has $n$ crossings of each orientation with
multiplicity. To see transversality even at coincident momenta,
write $S=\pm(T+T^\mathsf{T})/2>0$ with the appropriate sign.
Congruence with $S^{-1/2}$ reduces the block up to a nonzero
factor to $\sin k\,I-D_*\cos k$ with $D_*$ Hermitian. At each
root the derivative on the kernel is definite because
$\cos k\ne0$ and its restricted value is $1/\cos k$ in those
coordinates. In the original coordinates the eigenvalues of
the restricted derivative give the actual slopes by first-order
Hermitian perturbation. Congruence is used only to count crossings.

For completeness the thermodynamic spin free-energy drop is
$$
 {x\over2}\int_{-\pi}^{\pi}\sum_j
           \log(1+e^{-|\lambda_j(h_g(k))|/x})\,{dk\over2\pi}.
$$
One can use an open spin chain to remove the parity seam, then
close its quadratic fermion representative with a fixed sign.
Both changes have bounded norm at fixed controls. A real skew
quadratic form has one excitation for each positive and negative
pair of eigenvalues of its Hermitian excitation matrix, accounting
for the factor $1/2$. Linearization at the zeros, using
$\int_0^\infty\log(1+e^{-u})\,du=\pi^2/12$, gives $A x^2+o(x^2)$
for fixed $g$, including $g=0$ for the reference with limiting
$T(0)$. For the moving schedule the reference free energy and
ground energy differ from their $g=0$ values by at most
$C g^2$ per payload by operator norm. This is $o(x^2)$
in that window.

In (1), $\omega\xi=o(\Delta x^2)$ under either lower cutoff.
Also $T e^{-c'\omega/T}/(\Delta x^2)=x^{-1}e^{-c'/(g^4 x)}\to0$.
This proves the first formula in (2). Taking secants at
$(1\pm a)T$ for fixed $a>0$, and then sending $a$ to zero,
bounds both one-sided thermal derivatives by concavity.

## Provenance

Codex GPT-6, 2026-12-19. Analytic result. The trace proof
adapts the [six-state pressure comparison](../d6_pressure_20261218/README.md)
to a different mask definition and return, with the length
limit taken before the temperature window. No independent review.
