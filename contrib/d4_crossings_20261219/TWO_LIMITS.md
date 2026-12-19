# Physical thermal, spectral and entropy windows at ten and twelve bits

**[Proved, simultaneous limits.]** Fix either signed
example with the [first-order spectator coefficient](EARLY.md).
Use $L=bJ$, $\Delta=\lambda^2$, $U\ge\lambda^{-3}$ and
$\lambda\downarrow0$. On $b\ell$ physical sites in any
translation-invariant thermodynamic ground-state limit
of compatible rings,
$$
          S(b\ell)=(q+o(1))\log\ell,\qquad
          1\ll\ell\ll\lambda^{-1/2}.
$$
For physical free energy $f(T)$ per $b$ sites, with
$\sqrt\lambda\ll T/\Delta\ll1$,
$$
              f(0)-f(T)=(D_*+o(1))\,T^2/\Delta .
$$
The ratios in these windows tend to zero. All sectors
of the one-site invariant nearest-neighbour model on four
physical states are included. The constants are

| Member | $b$ | $q$ | $D_*$ approximately |
|---|---:|---:|---:|
| [Ten bits](TEN.md) | 14 | $5/3$ | $1.02530009\,10^{49}$ |
| [Twelve bits](TWELVE.md) | 16 | $2$ | $6.79036086\,10^{71}$ |

These are asymptotic windows for fixed, finely tuned
walks. They give no practical lower scale of onset,
common speed or interacting microscopic CFT at fixed
$\lambda,U$.

## General comparison and finite spectra

Take any of the [two-label comparisons](TWO_BLOCKS.md)
and its $A,\rho,\nu,X$. Write $\xi=\rho/\Delta$.
For $0\le T\le c\nu$ one has
$$
 f(T)=A+\Delta f_X(T/\Delta)
                   +O(\rho+T e^{-c'\nu/T}),                     \tag{16}
$$
where $f_X$ is per spin cell, with the parity convention
in (15) in the signed cases. This estimate requires
no hypothesis on the zeros.

Indeed use (14) and the upper compression to retained
cells. The [block trace proof](MATCHING.md#thermal-comparison)
applies with the following changes. The set of $m>0$
uncovered sites again fixes the tiling of all covered
runs. Each retained cell now has a fixed spectator word
in the signed case, and the remaining spins are wholly
free. None of the tests on other cells uses those
free indices. Thus there are at most $\binom Lm4^m$
blocks and there are $b$ perfect origins. Repairing
a defective spin chain by joining the retained cells
and adding $m/b$ free cells changes the required spin
energy comparison by at most $C\Delta m$, absorbed
by $c\nu m/2$ since $\Delta/\nu\to0$. The binomial
correction in (9) there becomes
$(1+4e^{-c'\nu/T})^L-1$. This proves (16).

Assume now that the reference excitation matrix has
$N>0$ simple zeros of each slope sign and no other
zeros. Along $\lambda\to0$, $\xi\to0$ the thermal
formula above holds for $\sqrt\xi\ll T/\Delta\ll1$,
with
$$
       D_*=\frac{\pi}{24}\sum_{r=1}^{2N}|v_r|^{-1},
       \qquad -f'(T)=(2D_*+o(1))T/\Delta .
$$
In fact (16) has $o(T^2/\Delta)$ error there since
$\nu/\Delta\to\infty$. Use the [Majorana integral
and concavity argument](MATCHING.md#thermal-comparison).
The velocities are those of the actual links, with
cell momentum as variable. In each signed example
$N=n$ and each positive tangent root supplies four
equal absolute velocities by transposition and a
shift by $\pi$. This gives the table using
[the interval calculation](signed_thermal.py).
Run `python3 signed_thermal.py` with
[python-flint](requirements.txt) in about one second.
[Output](signed_thermal.txt).

For $J\to\infty$ with $J^2\xi\to0$ the rescaled levels
and trace match as in [equation (10)](MATCHING.md#rescaled-levels-and-trace).
In particular, for each fixed $z>0$,
$$
 \frac1b\operatorname{Tr}e^{-z(J/\Delta)(H-J f(0))}
      -\operatorname{Tr}e^{-zJ(X-J f_X(0))}\to0 .
$$
The one-particle count $C(1+Jx)$ below energy $x$,
the sea error $O(1/J)$ and the bounded rescaled spin
trace still hold by simplicity in either twist.
The defective blocks now cost at least
$c' J\nu m/\Delta$ in scaled units before the
$O(J^2\xi)$ errors. This tends to infinity even at
$m=1$ and removes the binomial correction at the
displayed trace temperature. Min–max as there gives
the level comparison at every index below a fixed
rescaled upper bound in either list, keeping the
$b$ copies on the spin side.

## Interval entropy in the physical frame

Under the same simple-root hypothesis take any
translation-invariant physical state of energy at most
$J\Delta\varepsilon$ above the unrestricted ground.
Set $\zeta=\varepsilon+\xi$. The entropy statement holds
with $q=N/6$ whenever $\ell,J\to\infty$ and
$\ell(\sqrt\zeta+1/J)\to0$. For Gibbs states replace
$\sqrt\varepsilon$ in this condition by $T/\Delta$.

To prove it, [rotate and translation average](ENTROPY.md#large-coding-gates).
The extra spectator basis change on a coded path can
be included in the disjoint controlled cell gates.
Only the high small rotations and the contact and
spectator small rotations are omitted for the initial
entropy comparison. Their local size is $O(\lambda)$
since $\xi\to0$, with entropy error tending to zero
because $\ell^2\lambda\le\ell^2\xi\to0$.
The large gates cost $O(1)$ in entropy. The lower
comparison after rotation is translation invariant.

Extract the spin sample by recording the retained
cell positions and the letters on uncovered sites and
repairing the spin chain as in the trace argument.
Average over spin-cell translations and parity to
get a state $\tau$. Equation (14), its upper trial
and the absorption of $C\Delta m$ give
$$
    \mathbb E\, m/J\le C(\Delta/\nu)\zeta,\qquad
    \operatorname{Tr}\tau X-\min X\le C J\zeta .
$$
In [the sample estimates](ENTROPY.md#extracting-spin-samples)
use these refined cell tests. The failure probability
in a fixed enlargement of the interval is now at most
$C\ell(\Delta/\nu)\zeta$. The good records are still
specified by one of $b$ origins and cost bounded entropy.
Each retained cell has the same fixed prefix and only
its active indices are unrecorded in the signed model.
After trimming, at most $C\ell m$ spin starts in any
block encounter a repair, so the conditional trace
norm error for each physical offset is also at most
$C\ell(\Delta/\nu)\zeta$. Both associated continuity
errors tend to zero since $\ell^2\zeta\to0$ and
$\Delta/\nu\le1$. The resulting physical entropy is
$S_\tau(\ell-1)+O(1)+o(1)$.

The [covariance and counting argument](ENTROPY.md#the-reference-entropy)
uses just the simple zeros, the spin energy bound,
the sea correction and the one-particle count. There
are $2N$ rank-one jumps, giving $N/3$ in the doubled
sea and $N/6$ in the physical sample. The argument
for Gibbs states uses the same finite trace comparison
at $2T$. Its additional per-cell error in spin units
is $O(u e^{-c'\nu/(2\Delta u)})=O(u^2)$ for
$u=T/\Delta\le1$. This gives the stated replacement.
Taking compatible thermodynamic limits first is valid
by finite interval continuity.

In particular the original signed schedule also
works, for example with $U\ge\lambda^{-5/2}$ and
$1\ll\ell\ll\lambda^{-1/4}$ in ground-state limits.
In the [positive-channel transition](SECOND.md#a-quadratic-touching-with-the-same-spacing-on-both-sides)
the simple-root formulas apply at each fixed point
strictly on either side. At the quadratic touching
itself only the general comparison (16) has been used
here.

Codex GPT-6, 2026-12-19. No independent review.
