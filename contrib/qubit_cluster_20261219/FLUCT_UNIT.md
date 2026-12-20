# Separating the sharp kinetic and three-body costs

**[Proved.]** Keep the [two-projection hypotheses and notation](FLUCT_PAIR.md).
Tile by units of $J$ sites. Let $D_*$ count the same squared
differences per site as $D_o$, **except** those in tagged
intervals [assigned](INTERIOR.md#energy-reserved-for-interior-tags)
to counts above $H=\lceil C_0 K\rceil$ in their unit.
The assignment requires both neighbours to be in that unit.
For sufficiently large fixed $C_0$, with the function $f$
of [the split proof](SPLIT_BOX.md#the-function-to-refine),
$$
 Bm/\lambda^3+\beta d/\lambda^2
     \ge h B D_*/\lambda^3+\mathbb E f(N)-o(1/Z).                \tag{FU2}
$$
In particular the full coefficient $h$ is available on these
edges. For dyadic $1\le s\le Z$, write $N_s$ for the count
on $sJ$ sites, $f_s(n)=s\mathbb E f({\rm Bin}(n,1/s))$.
Then
$$
 Bm/\lambda^3+\beta d/\lambda^2
 \ge h B D_*/\lambda^3+\mathbb E f_s(N_s)/s
     -\frac C Z\left(\sqrt{s/Z}+(s/Z)^2\right)-o(1/Z).          \tag{FU3}
$$
The constant and little-oh are uniform over this range.
This permits first looking at cells of length $aZJ$, then
sending $a$ to zero.

## Allocation of the critical form

Use [the adaptive radial proof](UNIT_BOX.md#energy-allocation-for-the-triple-term)
and its [inner reserve](ROOT_UNIT.md#the-triple-term) with
$$
   D=Z^{9/8},\qquad T=B^4,\qquad
   Z^{-2}<\theta<\pi/3-Z^{-2}.
$$
For each set of spectators write $d(z)$ for the distance
of the mean $z$ of the three moving coordinates to them
or to a unit end. Use $d(z)\ge J/D$, $\eta=d(z)/(40J)$.
The inner and outer averages use the same radii $[T,2T]$
and $[\eta J,2\eta J]$ as in that proof, with normalized
$r\,dr$. Only $3\le n\le H$ contribute. The geometry and
non-overlap hold unchanged. Retained lattice edges are at
least $cB^3$ from insertion ends, enough to suppress all
profile errors even after multiplication by powers of $J$.

Retain the same small fixed multiple of the inner cost $W_i$
of SU1, including on the high-count assigned intervals.
Those assigned intervals still pay the absolute tail cost
$c_*\mathbb E[N^3;N>H]$. Additionally on all other intervals
keep $(h-O(Z^{-1/4}))B D_*/\lambda^3$. To verify simultaneous
payment use (8) of [the contact proof](CONTACT.md) as follows.

* Any interval having an outer edge has insertion parameter
  greater than $J/Z^6$, so the prefix argument of SU1
  for $W_i$ uses disjoint edges and a negligible overlap.
  On shorter intervals use precisely that proof for the inner
  reserve, including its separate case at length $3B^6$.
* Through radial distance $B^8$ use available coefficient
  $h/3$. Above it all participating edges are off the inner
  prefixes since their spacings are at least $c B^8/Z^2$.
  From $B^8$
  through $J/(10 Z^6)$ use $h-O(Z^{-2})$, since no
  edge there is outer. Above this range allow just
  $c Z^{-1/4}$ for the radial cost. There is room for
  that coefficient on every edge after the outer reservation,
  including across interpolation boundaries. The replacement
  of residual by filled differences on outer edges costs
  exponentially little as in [the far estimate](RESERVE.md).
* Integrating the inverse coefficient against $dr/r$ gives
  at most $B/h+O(Z^{1/4}\log B+1)$, a relative
  $o(1/Z)$ error. The loss $O(Z^{-1/4})B D_*/\lambda^3$
  is itself $o(1/Z)$ by (FP2).

In particular besides the reserves the radial contribution
in scaled units is at least
$h\sqrt3(1-o(1/Z))J^2\|A_{\rm out}-A_{\rm in}\|^2-o(1/Z)$,
using the measure of the adaptive radial proof. Expand from
the constant-mode amplitude $A_0$ by the tangent inequality
for the square. Its inner cross term costs at most
$C\sqrt{W_i\log B/B}$, paid by the inner reserve with
remainder $O(\log B/B)$. The main term is
$$
 J^2\|A_0\|^2=\frac\pi3\,\mathbb E[(N)_3;N\le H]+o(1/Z)
$$
by the spectator and angular volume counts in that proof.
The excluded fraction at count $n$ is
$O(n/D+n^2/J+Z^{-2})$ and the weight replacement
cost is $O(H^4 Z^{-3})$ by (FP3). We use
[IM2](INTERIOR.md) at fixed powers throughout.

## The outer average at finer precision

Apply $A_{\rm out}$ as a linear map on each of the two
error vectors from (FP3). As in [the outer cross estimate](UNIT_BOX.md#comparing-the-outer-values),
the cross cost with the part off $P_q$ is bounded by
$$
 C\sum_{n\le H}\sqrt{D n^5 p_n\epsilon_n}
                \le C\sqrt{D q^2 Z^{-3}}=o(1/Z).
$$
For the part $v$ in $P_q-P$ at count $n$, use instead
$$
       J^2\|A_{\rm out}(v)\|^2\le C n^3 q^{-2}\|v\|^2 .          \tag{FU4}
$$
Here the norm on the left includes all allowed spectator
positions. We give the geometric details as this bound
avoids losing a factor $D$ at a short radius.

Use Jensen on the average and multilinear interpolation.
In symmetric labelled coordinates, squared amplitudes are
constant on each product of pieces. At distinct ordered
sites multiply by $n!$ for the conversion to ordered
amplitudes. The $n-3$ spectator sites can then be summed
as labelled with division by $(n-3)!$, dropping restrictions
for the upper bound. Indeed the retained geometry is symmetric
in those sites and $z$ prescribes the slots uniquely. This
leaves the factor $(n)_3$. For fixed spectator sites, angle
and $r/(\eta J)\in[1,2]$, each moving position before rounding
is of the form $z+c\,d(z)$ with $|c|\le1/20$. The measure
on this rescaled radius is fixed. Since $d$ is 1-Lipschitz,
the first such position is strictly increasing with inverse
Lipschitz constant at most $20/19$. Even allowing both
roundings in the interpolation, the set of $z$ giving
any particular three pieces has length at most $CqJ$.
The normalized site mass in those three pieces is at most
$C/(qJ)^3$ per triple of positions. After multiplying
by $J^2$ and integrating this gives $C/q^2$ for any
piece assignment. Summing with their squared weights
proves (FU4).

The resulting scaled squared norm is
$O(q^{-2}H^4 Z^{-3})=o(Z^{-2})$. Cauchy-Schwarz against
$A_0$ gives the required $o(1/Z)$ cross error. This
finishes the triple bound. Insert (FP1) and use exactly
the [truncated cubic comparison](SPLIT_BOX.md#the-function-to-refine)
on the tail to prove (FU2).

## Merging the units

Use [the SQ1 split estimate](ROOT_PRESSURE.md#summing-the-errors)
on the original state, now with $U=O(1/Z)$ already known.
For dyadic splits through size $s$ the total cost there is
$$
 C\big(\sqrt\lambda+\lambda\log(2s)
                  +\sqrt{s U/B}+s^2 U/B\big).
$$
Here $e_j=j\lambda+j^3 U/B$ is bounded up to $j=Z$.
No term needs to be absorbed. Keep the kinetic contribution
of (FU2) unchanged. Substitution gives (FU3).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
