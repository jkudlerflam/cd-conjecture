# A simultaneous Poisson and entropy limit in the physical qubit

**[Proved.]** Use [the physical angular regime
(29)](ANGULAR_SPIN.md) with the thermodynamic limit
first, $\beta=0$, $|k|\le C\lambda$ and $w$ in a
compact subinterval of $(0,\infty)$. Use translation-invariant
equilibrium, arbitrary bounded $t\ge0$, the actual shifted
chemical potential and bounded $\epsilon^2/e$. Put
$$
 B=\log(1/\lambda),\qquad p=\sqrt{w/(3C_3)},\qquad
 1\ll R\ll B^{1/7},\qquad J=\lfloor R/\lambda\rfloor .
$$
Here $p$ uses the actual $w$, allowed to vary with
$\lambda$. On $J$ consecutive physical sites,
$$
 \begin{aligned}
  d_{\rm TV}\big(N_I,\operatorname{Pois}(pR)\big)&=o(1),\\
  H(N_I)&=\tfrac12\log(2\pi e_{\rm nat}pR)+o(1).
 \end{aligned}                                                    \tag{TH1}
$$
The von Neumann entropy of this interval equals
the same expression up to $o(1)$ if **either**

* $t\ge\lambda^\eta$ for a fixed sufficiently small
  $\eta>0$, including any positive limiting scaled
  temperature, or
* $|k|\ge\lambda B^{-2/5}$, including at zero temperature.

The number-averaged physical state always has this
entropy to $o(1)$. The varying length and density
limits are simultaneous. The logarithm here arises
from count fluctuations. There is no identification
with a central charge.

## A larger box at the same parameters

Take the gas state after [the quantitative quartet
rotation](FOUR_RATE.md), with the microscopic comparison
of [the thermal twist proof](THERMAL_PHASE.md#enough-precision-on-the-microscopic-chain).
Before number averaging it is within
$O((\lambda^3/B)\lambda^\alpha)$ per site of the
actual number-conserving gas optimum for some
$\alpha>0$. Its per-site estimates are (30).
One can replace the gas by its symmetric version at
$u_c$ with the same excess and temperature. Indeed the
real energy change costs $O(k^2 d)$ by the analytic
matrix of [the resonance curve](RESONANT_ANGLE.md),
and the imaginary change is $O(|k|\sqrt{md})$ by (U).
These estimates apply in either direction, using
(Q) on the symmetric optimizer. The symmetric and
angle-dependent real critical forms differ by
$O(k^2d)$, so either can be used here. These errors
are smaller than the tolerance in [the box estimate](BOX.md).

Take $R_0=B^{1/7}$ and $J_0=\lfloor R_0/\lambda\rfloor$.
For the count $L$ in $J_0$ sites, (BX1) gives
$\mathbb E(L-pR_0)^2\le C R_0$. The expected
population outside the constant mode of this box
is $O(R_0^3/B+R_0\lambda)$ by [the mode bound](GROWING.md)
directly in the gas. In each count sector substitute
the normalized constant-mode occupation state,
retaining the full probability of that sector.
After number averaging, the trace norm error is at
most twice the square root of the mean orthogonal
population, by the pure-state overlap bound and
Cauchy-Schwarz. Thus for the count on $J$ sites
the error in total variation is $O(B^{-2/7})$.
The substituted count law is the mixture
$$
                      Y\mid L\ \sim\ {\rm Bin}(L,a),\qquad
                             a=J/J_0 ,
$$
by the orthogonal split of the constant mode over
the interval and complement.

## Thinning and entropy

For $0<a<1$ and integer $l\ge0$,
$$
 D({\rm Bin}(l,a)\Vert{\rm Pois}(la))
                     \le \frac{a^2}{2(1-a)} .
$$
For $l>0$ take the expected log likelihood ratio
under the binomial count $Z$. It is
$$
 l((1-a)\log(1-a)+a)
             +\mathbb E\sum_{j=0}^{Z-1}\log(1-j/l).
$$
In the negative power series use
$j^r\ge(j)_r$ with falling factorials and
$\mathbb E\sum_{j<Z}(j)_r=(l)_{r+1}a^{r+1}/(r+1)$.
The remaining coefficient of $a^{r+1}$ is at most
$1/2$, since
$1-(l)_{r+1}/l^{r+1}\le r(r+1)/(2l)$
by a union bound for repeated draws. The $l=0$
case is immediate.

When the comparison mean is changed to $m_*=pR$,
the relative entropy increases by exactly the
Poisson divergence of the two means, at most
$(la-m_*)^2/m_*$ by $\log x\le x-1$.
Thus by convexity and (BX1),
$$
 D(Y\Vert{\rm Pois}(m_*))
       \le a^2/(2(1-a))+\mathbb E(La-m_*)^2/m_*
       = O(R/R_0)=o(1).
$$
In particular total variation goes to zero.

For the entropy error one must handle the growing
mean. Write $Q={\rm Pois}(m_*)$ and
$f(j)=-\log Q(j)-\tfrac12\log m_*$. Under $Q$
the exponential moment of $|f|/2$ is bounded uniformly
for $m_*\ge1$. For one sign use
$\max Q(j)\le C/\sqrt{m_*}$ by Stirling. For the other
use $\sum_j\sqrt{Q(j)}\le C m_*^{1/4}$ by
Cauchy-Schwarz with weight $1+(j-m_*)^2/m_*$
and the Poisson variance. Consequently the centered
log moment generating function is bounded by $C s^2$
for $|s|\le1/4$ by Taylor expansion. The entropy
inequality applied to both signs bounds the expectation
difference of $f$ by
$D(Y\Vert Q)/s+C s$ for $0<s\le1/4$. This proves
$H(Y)=H(Q)+o(1)$, giving the stated asymptote by
[the Poisson entropy estimate](SLIDING.md#sliding-the-interval).

The larger-box projection error and the local physical
comparison do not affect this entropy conclusion.
For two count laws of means at most $M$ and distance
$d$ in total variation, split off their common part.
The entropy difference is at most
$H_2(d)+d g(M/d)$ by the geometric entropy bound of
[the one-mode estimate](GROWING.md). All means here
are $O(R)$ and all remaining changes of law cost at
most $O(B^{-2/7})$ in variation. In detail the
[quartet rotation](FOUR_RATE.md) costs a power of
$\lambda$ times $O(R+1)$ on $J$ sites. For the
[earlier rotations](ATOM_STATES.md#rotations-on-intervals-longer-than-the-inverse-pairing)
the corresponding errors are bounded by
$$
 C\big(|\epsilon|\sqrt{J(1+R)}
            +J\epsilon^2+\sqrt{(J+1)f_{\rm fail}}+|\epsilon|\big),
 \qquad f_{\rm fail}=o(\epsilon^2\lambda^3/B) .
$$
They vanish faster than powers of $1/B$. This proves
(TH1) for actual physical counts.

## When phase averaging is automatic

Use the constant-mode reduction of [the physical
entropy](GROWING.md) on the original interval.
For the first temperature regime, the uniform
[twist estimate (38)](THERMAL_PHASE.md) works unchanged
since $3J$ fits inside the chosen twist length
$\lceil\lambda^{-1-\alpha/2}\rceil$. Thus the trace
distance of the marginal from each of its number
rotations is bounded by a power of $\lambda$ for
sufficiently small fixed $\eta>0$. The physical
comparison costs listed above preserve this estimate.

For the second regime use [the displacement and swap
bound (SW2)](SWAP.md) for the
gas after quartet rotation, with displacement a
multiple of four from $J$ through $J+8+2\pi/|k|$.
For any requested angle the squared trace norm
cost of the nearby rotation is at most
$$
       C R\big(\lambda+R^2/B+B^{-1/5}\big)=O(B^{-2/35}).
$$
The leftover angle is at most $4|k|$. Its trace
cost is $O(\sqrt{|k| R})$ by purification and
$1-\cos x\le 2|x|$ using the mean count. Transfer
back to the physical interval. In both regimes the
constant-mode marginal therefore differs from its
phase average in trace distance by $O(B^{-1/35})$.

For completeness, to compare the one-mode entropies
truncate counts above $B^2$. The tail probability
is at most $O(R/B^2)$ and its entropy contribution
is bounded by this probability times the geometric
bound at the conditional mean, hence $o(1)$.
Pinching into these two sectors costs at most the
binary entropy of the tail probability, by adjoining
the sector flag. The low sector has dimension
$O(B^2)$ so ordinary entropy continuity gives
$o(1)$ there. This proves the physical von Neumann
entropy claim.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
