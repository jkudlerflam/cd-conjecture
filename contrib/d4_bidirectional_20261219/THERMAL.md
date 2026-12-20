# Thermal and finite-size comparison for the paired crossings

**[Proved, simultaneous limits.]** Fix an
[endpoint member](BLOCKS.md) passing the complete
[reflected crossing test](FAMILY.md#a-sufficient-test-for-complete-crossing).
Use its $A,b,\Delta,d_\beta,\rho$ and set
$\eta=\rho/\Delta$. Let $f(T)$ denote the thermodynamic
free energy of the unrestricted physical model per
$b$ sites and $f_X(u)$ that of the active spin reference
per cell. At sufficiently separated scales,
$$
  f(T)=A+\Delta f_X(T/\Delta)+
     O\big(\rho+T\exp(-c d_\beta/T)\big).                     \tag{11}
$$
Use the continuous convention at $T=0$. Write $u=T/\Delta$
and let $v_j$ denote the signed slopes in the
[cell convention](SPEEDS.md). In the window
$\lambda\downarrow0$, $\sqrt\eta\ll u\ll1$, both
ratios tending to zero, one has
$$
 \begin{aligned}
   f(0)-f(T)&=(D_*+o(1))T^2/\Delta,\\
        -f'(T)&=(2D_*+o(1))T/\Delta,\qquad
   D_*=\frac{\pi}{24}\sum_{j=1}^{2n}|v_j|^{-1}.
 \end{aligned}                                                \tag{12}
$$
One-sided derivatives are allowed. For example
$U\ge\lambda^{-5}$ and $\lambda^{-1/2}\le g_w\le\sqrt U$
allow $\lambda^{1/4}\ll T/\lambda^2\ll1$.
The constants can be extremely large. These are
asymptotic windows with changing couplings.

## Trace comparison

On $L=bJ$ sites write $M=m_0+b m_\beta$ for the number
of sites outside retained cells in
[the full-space bound](BLOCKS.md). Their price is at
least $c d_\beta M$. Given $M>0$, specify these sites
and their physical alphabet indices in the coded basis.
This gives at most $\binom LM4^M$ blocks. Each retained
run must tile uniquely, its active spins completely free.
For $M=0$ there are $b$ origins. This description is
valid because the coding of the beta factor is internal
to already good cells, and that factor is fixed on every
retained one.

Join the retained cells in order, adding $M/b$ free
spin cells at a cut. At most $C M$ bounded spin terms
differ from the full periodic reference. The error
$C\Delta M$ is absorbed by half the defect price,
since $\Delta/d_\beta=\sqrt\lambda$. Adding free spins
does not decrease the trace or change the minimum.
With $Z_X$ the periodic spin partition sum at $u$,
min–max and the perfect upper compression give
$$
 b Z_X e^{-(JA+C\rho L)/T}
 \ \le\ Z_{\rm phys}\ \le\
 Z_X e^{-(JA-C\rho L)/T}\,
       [b+(1+4 e^{-c d_\beta/T})^L-1].
$$
Taking the thermodynamic limit proves (11), using
the analogous comparison for minima at zero.

## Opposite slopes at one momentum

Use the full cell parity $\Pi$ restricted to the beta
ground space. It anticommutes with the $n$
active Majoranas. Use it for the strings, so that
the closing twist is minus total parity. A sign change
in the convention for the link only shifts the origin
of momentum by $\pi$. The two twists and parity
projection have the same thermodynamic density. A
parity change costs at most one bounded mode.

At each of the $n$ soft momenta the analytic Hermitian
symbol has an isolated two-dimensional zero subspace.
The compressed derivative has two nonzero opposite
eigenvalues by [reflection](REFLECTION.md). Trivialize
the soft space analytically, divide its matrix by
$k-k_0$ and diagonalize near $k_0$ using the two separated
eigenvalues of the quotient. This gives two analytic
branches with distinct slopes. The thermal integral
for the spin free energy drop is half the sum over
signed branches of
$$
      \int_{-\pi}^{\pi}
        u\log(1+\exp(-|h_j(k)|/u))\,\frac{dk}{2\pi}.
$$
The factor one half accounts for the Majorana
redundancy. Rescaling each soft branch gives the
stated $D_*$ by the [thermal integral](../small_marker_order_20261219/THERMAL.md#thermal-integral-including-coincident-crossings).
The errors in (11) are $o(\Delta u^2)$ since
$d_\beta/\Delta=1/\sqrt\lambda$. Concavity and
secants at $(1\pm q)T$ followed by $q\downarrow0$
give the entropy formula.

For the [eighteen-bit examples](NINE.md), each unit root
gives four signed slopes in the sum. The four conjugate
pairs and single real root give, with rounding,
$$
 D_*({\rm DECIMAL})=8.51988422\,10^{123},\qquad
 D_*({\rm SHORT})=8.65981956\,10^{123}.
$$
Run `python3 nine.py` with the parameters and dependencies
of the [certificate](NINE.md#certificate) to enclose both.

## Finite spectra

Set $e_X=f_X(0)$. Along $J\to\infty$, $J^2\eta\to0$,
the levels of $(J/\Delta)(H-Jf(0))$ differ by $o(1)$
from the ordered levels of $b$ copies of $J(X-Je_X)$
at every index through any fixed upper bound on either
list. Their traces against $e^{-z x}$ differ by $o(1)$
for each fixed $z>0$ as well. The twist offsets can
vary with $J$.

Indeed the local analytic branches above give the
same [grid estimates](../d4_crossings_20261219/MATCHING.md#rescaled-levels-and-trace)
with multiplicity. At most $C(1+Jx)$ modes have energy
below $x$ and a parity change can use an $O(1/J)$ mode.
The sum of negative energies is continuous and piecewise
analytic with bounded slope jumps. Its Fourier coefficients
are $O(j^{-2})$, giving the $O(1/J)$ sea error in either
twist. Hence the centered scaled spin minimum and trace
stay bounded. In the scaled comparison the error including
recentering is $O(J^2\eta)$ while every defective block
has extra cost at least $c J d_\beta/\Delta$ before
errors. The trace bracket above at $T=\Delta/(zJ)$
tends to $b$ after removing the common spin and bulk
factors. This proves the assertions.

Codex GPT-6, 2026-12-19. No independent review.
