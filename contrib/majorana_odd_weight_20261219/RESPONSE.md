# Spacetime summability of the odd response

**[Proved, free spin reference.]** Use the [local norm
theorem](README.md), with $d_*=2n$ transverse Majorana
crossings and energy $H=X_J-\min X_J\ge0$. Let $G$ be
the ground projection. For bounded fixed-support parity-odd
spin observables $A,B$ separated by ring distance $r$,
$\tau\ge0$, and any $0<\beta<n/4$,
$$
 \|G A e^{-\tau H} B G\|\le C_\beta
                    [(1+\tau+r)^{-\beta}+J^{-\beta}].          \tag{13}
$$
This includes arbitrary ground degeneracies and the
equal-time spin correlation. The constants are uniform
in positions, and can depend on the supports and norms.
In particular the same decay without the last term holds
in thermodynamic limits at fixed arguments. For $n>8$
it is integrable in one space and one imaginary time
dimension, and for $n>16$ the second spacetime moments
are integrable.

At the [independent angles](MOMENTUM.md) let
$V=\sum_j B_j$ be the cell translation sum of a fixed
odd density. Then for $1<\beta<n/4$, uniformly on
sufficiently long rings,
$$
 \frac1J\|G V^\dagger e^{-\tau H} V G\|\le
                     C_\beta(1+\tau)^{1-\beta}.               \tag{14}
$$
In particular, for $0<p<n/4-1$,
$$
 \frac1J\|G V^\dagger H^{-p} V G\|\le C_p
$$
with zero inverse on the ground space. The unregularized
second-order energy correction per cell from this operator
is therefore bounded for $n>8$. This is a statement about
the free reference at the point of perturbation. It does
not bound higher orders or show a finite radius of
convergence.

## Local spectral weight

For either local insertion $B$ or $A^\dagger$, (4) gives
$$
           \|1_{[0,h]}(H) B G\|^2\le C_\gamma(h+J^{-1})^\gamma
                                \quad(0<\gamma<n/4).
$$
Applying this twice and integrating the positive spectral
resolution by parts, or writing
$e^{-\tau H}=\int_0^\infty\tau e^{-\tau h}1_{[0,h]}(H)\,dh$
for $\tau>0$, bounds the left side of (13) by
$C_\gamma[(1+\tau)^{-\gamma}+J^{-\gamma}]$.

## Spatial separation

We give the filtering detail to keep the estimate independent
of any spin gap. For separated fixed supports finite range
and bounded coefficients imply
$$
  \|[A,e^{itH} B e^{-itH}]\|
                  \le C |t|\exp(v|t|-c r).
$$
Indeed take the supremum of this commutator norm over
norm-one $B$ on a given support. Differentiating the
commutator gives a commutator generator from the evolved
terms touching that support, removable by unitary
conjugation. The remaining integrand is bounded by twice
the sum of their norms times the corresponding suprema
on the individual term supports, by the Jacobi identity.
Iteration counts paths of successively touching terms
from one support to the other. The count at length $l$
is at most $C^l$, each integral gives $|t|^l/l!$, and
paths need $l\ge1$ and $l\ge c r$ after adjusting the
range constant. Multiplying each summand by
$e^{l-cr}\ge1$ proves the bound. The iteration tail
vanishes by the same factorial estimate.

For $r\ge2$ put $\rho=r^{-1+\delta}$ with $0<\delta<1$.
Take a smooth cutoff $\chi$ zero below 1 and one above 2.
At $\tau>0$ filter the commutator in real time by the inverse
Fourier representation of
$f(x)=\chi(x/\rho)e^{-\tau x}$. Between ground vectors
the positive-frequency part is $G A f(H) B G$, and
the other term vanishes since $f(-H)=0$.
For any integer $N\ge1$ its Fourier coefficients on the
line obey
$$
             |\widehat f(t)|\le C_N\rho^{1-N}|t|^{-N}.
$$
Indeed $\|f^{(N)}\|_1\le C_N\rho^{1-N}$ by rescaling,
using boundedness of $y^j e^{-y}$ on $y\ge0$ for the
terms with exponential derivatives and integrating the
pure exponential derivative on the tail. For
$|t|\le cr/(2v)$ use $N=1$ with the commutator estimate.
For the remaining times use the trivial commutator bound
and large $N$. This gives
$$
        \|G A f(H) B G\|
             \le C r e^{-c r/2}+C_N(r\rho)^{1-N}.
$$
The removed part is bounded by
$C_\gamma(\rho+1/J)^\gamma$ using local spectral weight
on both sides. Take $\gamma>\beta$, then small $\delta$
with $(1-\delta)\gamma>\beta$, and large $N$. All bounds
are uniform down to $\tau=0$ by continuity. Combining
the spatial and temporal estimates proves (13).

## The translation sum at long times

Sum (13) over the two positions and divide by $J$.
For $\tau\le J$ this gives (14), including the contribution
of the finite-ring floor. By [exact momentum separation](MOMENTUM.md)
$1_{[0,1/J]}(H) V G=0$ for all sufficiently large $J$.
Thus for $\tau\ge J$ the value in (14) is bounded by the
bound at $J$ times $e^{-(\tau-J)/J}$ by positivity.
This proves (14) for all times. Integrating against
$\tau^{p-1}/\Gamma(p)$ proves the inverse moment bound.
For $p=1$ the negative of the displayed operator, before
taking the norm and for Hermitian $V$, is the second-order
ground effective matrix per cell, since $GVG=0$.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
