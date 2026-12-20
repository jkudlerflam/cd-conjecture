# Simultaneous physical interval states at and near coexistence

**[Proved.]** Use [the unrestricted physical qubit parameters
(29)](ANGULAR_SPIN.md) in the moving gauge with $|k|\le C\lambda$,
bounded $\epsilon^2/e$ and bounded $\beta,w,t$ with $t\ge0$.
Take translation-invariant equilibrium, thermodynamic limit first.
Use the **actual** shifted chemical potential in (29).
Write $B=\log(1/\lambda)$ and take
$$
  R_0=B^{1/7},\qquad 1\ll R\ll R_0,\qquad J=\lfloor R/\lambda\rfloor .
$$
Use the following parameters from [the detuned estimate](DETUNED_BOX.md).

* On $\Delta\ge c>0$ take the positive maximizer $p$ and $a=1$.
* On $\beta\le-c<0$ and $|\Delta|\le c'$ sufficiently small,
  take the larger stationary point $p$, even on the vacuum side.
  With $\rho_{\rm spin}$ the physical mean count per site take
  $a=\min(1,\rho_{\rm spin}/(\lambda p))$.

Both $a$ and $p$ may vary along the limit. For the count $N_I$
on $J$ **physical sites** put $Q=(1-a)\delta_0+a\,{\rm Pois}(pR)$.
Then
$$
 d_{\rm TV}(N_I,Q)=o(1),\qquad
 H(N_I)=H_2(a)+\frac a2\log(2\pi e_{\rm nat}pR)+o(1).           \tag{MT1}
$$
Here $H_2$ is binary entropy, with natural logs. In the on-site
zero-or-one boson embedding the number-averaged physical interval
state is at trace norm distance $o(1)$ from
$$
           \sum_j Q(j)|j_0\rangle\langle j_0|,                 \tag{MT2}
$$
where $|j_0\rangle$ puts $j$ bosons in the normalized constant
mode of these sites and none elsewhere in the interval. Its
entropy is given by (MT1). The same trace and entropy claims
hold **without** number averaging under either condition of
[the symmetric thinning theorem](THIN.md),
$t\ge\lambda^\eta$ for sufficiently small fixed $\eta>0$ or
$|k|\ge\lambda B^{-2/5}$. No mixture fraction is predicted
from the coexistence parameters alone.

In the strict vacuum region $\Delta\le-c$ the physical interval
state converges to vacuum with entropy $o(1)$ unconditionally.
At $\beta\ge0$, $w=0$ this last conclusion holds on the smaller
window $1\ll R\ll R_0^{1/3}$, or up to $R\ll R_0^{1/2}$ for
$\beta\ge c>0$.

## From the physical chain to a thinned count

Use the gas state after [the quartet rotation](FOUR_RATE.md).
The [microscopic precision estimate](THERMAL_PHASE.md#enough-precision-on-the-microscopic-chain)
applies throughout these detuned regimes. As in
[the larger box comparison](THIN.md#a-larger-box-at-the-same-parameters)
one may replace its comparison gas by the symmetric one.
The terms $\beta\lambda d/B$ agree exactly. The real and
imaginary errors $O(k^2d+|k|\sqrt{md})$ are smaller than
$\lambda^3 B^{-8/7}$ by (Q) and (30).
The scaled density changes by at most a power of $\lambda$
in passing to this gas state. Indeed the earlier rotations
and erasure change the square root of the density by
$O(|\epsilon|+\sqrt{f_{\rm fail}})$ by the
[annihilation-vector comparison](GROWING.md#transporting-the-annihilation-vectors).
The quartet rotation costs $O(e P(\lceil\lambda^{-\nu}\rceil))$
in density with the polynomial and sufficiently small $\nu$
of [the rotation proof](FOUR_RATE.md), which is
$O(\lambda^{1+\xi})$ for some $\xi>0$.

Let $L$ be the count in $J_0=\lfloor R_0/\lambda\rfloor$
gas sites. By the constant-mode substitution and physical
trace cost in [the thinning proof](THIN.md), the physical
law is within $O(B^{-2/7})$ in variation of
$$
          Y\mid L\ \sim\ {\rm Bin}(L,r),\qquad r=J/J_0 .
$$
This changes entropy by $o(1)$ by the same mean bound and
entropy continuity. On the positive phase let $D$ be certain.
Near coexistence put $D=\{L>p_0 R_0/2\}$ as in (DB1).
Writing $a_0=\Pr(D)$, the detuned bounds give
$$
 \mathbb E[L;D^c]\le C,\qquad
 \mathbb E[(L-pR_0)^2;D]\le C R_0,\qquad
             |a-a_0|\le C/\sqrt{R_0}.
$$
For the last estimate take first moments and use $p$
bounded away from zero. The physical density comparison
and rounding costs fit within the error.

## Entropy with a varying mixture weight

On $D^c$ the weighted mean of $Y$ is $O(r)$. Thus its
conditional law weighted by $1-a_0$ can be replaced by
the same mass at zero at cost $O(r)$ in variation. Its
weighted entropy is $o(1)$ by concavity of the geometric
entropy bound at this weighted mean. On $D$ the
[binomial divergence estimate](THIN.md#thinning-and-entropy)
and convexity give
$$
 a_0 D_{\rm KL}({\cal L}(Y\mid D)\Vert{\rm Pois}(pR))
 \le a_0\frac{r^2}{2(1-r)}+
            \frac{\mathbb E[(Lr-pR)^2;D]}{pR}=O(R/R_0).
$$
Zero-weight terms are omitted. Pinsker gives the weighted
variation claim. For entropy apply the same centered log-loss
bound as in that estimate, multiplying throughout by $a_0$.
For $0<s\le1/4$ the weighted absolute entropy error is
bounded by $C(R/R_0)(1+1/s)+Cs$. This vanishes with
$s=\sqrt{R/R_0}$.

The event $Y>0$ reconstructs $D$ up to probability $o(1)$
since $pR$ diverges. Consequently the entropy of $D$ given
$Y$ is $o(1)$ by the binary error bound. The chain rule
now gives (MT1) with $a_0$. Replacing it by $a$ costs
$o(1)$ even in the factor multiplying $\log R$.

## States and adjacent intervals

By [the growing-mode theorem](GROWING.md) the probability
of occupying orthogonal modes is $o(1)$. Projecting onto their
vacuum costs $o(1)$ in trace norm. After phase averaging the
projection is diagonal in constant-mode occupation, with
weights differing from the full count law by at most the
discarded mass in total absolute error. This proves (MT2).
The same theorem gives entropy equality to count entropy
up to $o(1)$. The rotation and one-mode entropy estimates
of [the automatic averaging argument](THIN.md#when-phase-averaging-is-automatic)
use only (30), the power comparison and the indicated thermal
or displacement hypotheses, so apply at the stated detunings.
For the vacuum conclusions, use the remaining estimates of
[the detuned theorem](DETUNED_BOX.md) at $R_0$. The physical
mean count on $J$ sites tends to zero in each indicated range,
which bounds the nonvacuum probability and gives vanishing
count entropy. The physical entropy upper bound then suffices.

For example, in the automatic averaging regime take three
consecutive intervals $A,B',C$ of scaled lengths $x,y,z$
diverging in fixed positive ratios, with sum $o(R_0)$.
The physical conditional mutual information is
$$
 I(A:C\mid B')=
     \frac a2\log\frac{(x+y)(y+z)}{y(x+y+z)}+o(1).
$$
Indeed the same density determines $a$ for all four contiguous
entropies, and the binary contributions cancel. Integer rounding
is harmless by using the actual site lengths times $\lambda$.
These logarithms describe counting and phase fluctuations in
a joint limit. They do not identify a conformal charge.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
