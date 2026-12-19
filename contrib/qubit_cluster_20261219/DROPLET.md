# Exact dilute equation of state at and across unbinding

**[Proved.]** Use the [symmetric effective qubit gas](README.md).
Put $B=\log(1/\lambda)$, $\lambda\downarrow0$,
$u=u_c+\beta\lambda/B$, and use $h,b$ of
[the pair resonance](CONTACT.md). Define
$$
 C_3=\pi h/\sqrt3,\qquad Q_\beta(p)=C_3 p^3+2b\beta p^2 .
$$
For $\rho/\lambda\to p\ge0$, $z=w\lambda^2/B$, in
[the thermodynamic conventions](DENSITY.md),
$$
 \begin{aligned}
  B F(\rho,u)/\lambda^3&\longrightarrow
                             (\operatorname{co}Q_\beta)(p),\\
  B P(z,u)/\lambda^3&\longrightarrow
             \sup_{p\ge0}\{w p-Q_\beta(p)\}=:p_\beta(w).
 \end{aligned}                                                     \tag{L}
$$
Here the convex envelope uses $p\ge0$. Parameters $\beta,w$
may converge to the stated finite values. In particular
at unbinding
$$
  F(\rho,u_c)\sim C_3\frac{\rho^3}{\log(1/\rho)},\qquad
  \rho_{\rm gs}\sim\sqrt{\frac{z\log(1/z)}{6C_3}},\qquad
  P(z,u_c)\sim\frac23 z\sqrt{\frac{z\log(1/z)}{6C_3}} .
$$
For $\delta=u_c-u\downarrow0$ the vacuum threshold of
[all clusters](PACKETS.md) is
$$
          \mu_*=E_1(u)-\left(\frac{b^2}{C_3}+o(1)\right)
                                  \delta^2\log(1/\delta).
                                                                    \tag{M}
$$
The limiting pressure has a corner for $\beta<0$.
This does not establish a density jump at any fixed
$\delta>0$. The microscopic qubit consequence is
specified below.

## A trial packet with the angular coefficient

Take density $\nu\downarrow0$, $A=\log(1/\nu)$,
$n=\lceil A\rceil$, and an integer interval length
$D_0\sim n/\nu$. We construct normalized $n$-particle
states on the line, supported in this interval, with
$$
  \mathcal M/n\le(C_3+o(1))\nu^2/A,\qquad
  \mathcal D/n=(2b+o(1))\nu .                                    \tag{N}
$$
Use a nonnegative, normalized one-particle envelope $g$
which is constant except for linear ramps down to zero
at the two outside sites over a fraction $A^{-1/2}$
of the length at each end. Then
$$
   \|g\|_\infty^2\le(1+o(1))/D_0,\qquad
   \|\nabla g\|^2=O(\sqrt A/D_0^2).
$$
On ordered allowed physical positions $x$ put
$$
 Z(x)=\sqrt{n!}\prod_i g(x_i),\qquad
 f=Z\prod_i\omega_{x_{i+1}-x_i-1}\prod_t\phi(r_t).
$$
The last product runs over consecutive triples $t$.
Use their Euclidean distance to the triple diagonal,
$r_t^2=2(a^2+ac+c^2)/3$ for the two physical spacings
$a,c$. Set
$$
         T=A^4,\qquad R=1/(\nu A^4),\qquad K=\log(R/T)\sim A.
$$
Take $\phi$ zero up to $T$ and one from $R$ on. Between
these radii take derivative proportional to
$r^{-1}\chi(\log(r/T))\chi(\log(R/r))$, with $\chi$
a fixed smooth increasing cutoff from zero to one on
$[0,1]$. The normalizing integral is $K+O(1)$, so
$$
   |\phi'|\le (1+o(1))/(Kr),\quad
   |\phi''|\le C/(Kr^2),\quad \int|\phi'|^2 r\,dr\sim 1/A .
$$
The squared norm of $f$ is $1-o(1)$. For independent
samples from $g^2$ the chance of any pair within $10R$
is at most $C n^2 R/D_0=o(1)$. Else all cutoffs are
one and the product of profiles is $1-o(1)$. The
ordering factor cancels the number of permutations.

### Weight and differences of the radial factors

Write $E=n\nu^2/A$ and use the direct sum over moving
indices, ordered positions and backgrounds. Define
$$
       H_i(x)=Z(x)\sum_{t\ni i}\partial_{x_i}\phi(r_t).
$$
View it as an array on edges ending at the indicated
position, zero on a final edge with forbidden destination.
The following estimates keep the leading constant.
$$
        \|H\|^2\le(\pi/\sqrt3+o(1))E,\qquad
        \|\nabla_i H_i\|_{\rm sum}^2=o(E).                       \tag{O}
$$
The second expression sums the next differences along
each insertion interval over all moving indices.

Here are the counting details. A bound for either a
derivative or a unit difference of one cutoff, allowing
bounded shifts of any position, is
$$
        D(r)=\frac C{K r}\mathbf1_{T/2<r<2R}.
$$
Squared sums with weight $Z^2$ over all triples are
$O(E)$. In fact, for prescribed positive spacings $a,c$
sum first over the left position, bounding two of the
three one-particle probabilities by the sup norm. After
undoing the ordering there are at most $n(n-1)(n-2)$
choices of labelled samples in spatial order. This gives
the bound $(1+o(1))n(n-1)(n-2)/D_0^2$ per spacing pair.
Also $\sum_{a,c\ge1}D(r)^2=O(1/K)$ by annular summation.

Two exceptions together cost $o(E)$ in these squared
sums. We can exclude triples with either spacing below
$2A^2$, since summing over such spacings costs at most
$C A^2/(K^2 T)$. We can also exclude any pair involving
an additional sample at separation below $10R$. Conditional
on the three fixed samples this costs a factor at most
$C n^2 R/D_0=o(1)$, after dropping all other ordering
constraints. The estimates still hold with fixed additive
margins, or if one of the one-body probabilities is
shifted by one site. On the remaining configurations
a moving particle belongs to at most one active triple,
all other cutoffs are one and all profiles are
$1-O(r_0^{A^2})$, where $r_0<1$ is the decay parameter
of (6). There are at most three potentially changing
cutoffs per moving coordinate even in the exceptions,
so bounded-factor estimates suffice on them.

For one triple the three squared partial derivatives
sum to $|\phi'(r)|^2$. In the spacing sum,
$$
  \sum_{a,c\ge1}|\phi'(r)|^2
      =\frac{\pi}{\sqrt3}\int|\phi'(r)|^2 r\,dr
                                      +O(1/(K^2 T)).
$$
Indeed $da\,dc=\sqrt3\,r\,dr\,d\theta$ in the ordered
wedge of angle $\pi/3$. Unit-cell errors are bounded
by integrating $C/(K^2 r^3)$ over the enlarged annulus,
and the missing axis strips have the same order. This
proves the first part of (O). For the second, variation
of a derivative over one step is bounded by $C D(r)/T$.
The change of the envelope alone in all directions
costs $O(n\|\nabla g\|^2)=o(E)$ by undoing the ordering
as in [the packet proof](PACKETS.md). Edges beside
forbidden destinations are included in the exceptional
estimates whenever the derivative is nonzero. These
observations prove (O).
### Returning to the tagged forms

On one insertion interval write $f_j=\omega_j\omega_{m-j}W_j$
as in [the fixed-count trial](CLUSTERS.md), omitting any
missing profile. Use the contact notation $m,q,z'$ with
$z'$ the residual in (7). Extend $W$ constantly across
end edges. Every finite interval with nonzero $f$ has
$m\ge cT$ because its middle triple passed the inner
cutoff. In the summed squared norm we have
$$
       \|\nabla W-H\|^2=o(E).
$$
Indeed the remaining profiles are fixed during the move.
Differences of the envelope alone cost $o(E)$, and
unit differences of $\phi$ differ from the corresponding
derivatives by at most $C D(r)/T$. The exceptional
estimates just proved allow all other multipliers to
be replaced by one on the derivative terms. They also
show that restricting $H$ to edges within $A^2$ of an
insertion end costs $o(E)$ in squared norm. Here a close
neighbour either belongs to the triple or is an additional
sample.

In particular the squared differences of $W$ with any
fixed exponential weight from either end sum to $o(E)$.
Telescoping as in [(13)](CLUSTERS.md) gives the same
bound for $W_j-W_2$ with left exponential weight, and
for the right analogue. In the exact product difference
of the same proof the two terms differentiating a
profile therefore agree with the two subtracted end
profiles up to $o(\sqrt E)$ in norm. The opposite-end
overlaps are exponentially small in $T$ times at most
polynomial factors in $n$, since $\|W\|^2$ summed over
tags is $O(n)$ and $m\ge cT$. The remaining term
$\omega_{j-1}\omega_{m-j}\nabla W$ differs from $H$
by $o(\sqrt E)$ by the same weighted bounds. Hence
$$
          \|z'-H\|^2=o(E),\qquad
          \|\nabla z'\|^2=o(E)
$$
using (O) and boundedness of the difference operator.
Equation (8) now gives
$\mathcal M\le (h\pi/\sqrt3+o(1))E$.

For the end amplitude sum in (7) retain a pair of
physical separation three and divide out its $\omega_2$.
The spatially ordered pair weight before the other
multipliers is
$$
     n(n-1)\sum_x g(x)^2g(x+3)^2=(1+o(1))n\nu .
$$
The upper bound follows by dropping restrictions, and
for the lower bound exclude any further close pair
as above, at relative cost $o(1)$. On the retained
event the pair is consecutive. Both oriented ends
are counted. Equation (7) thus gives
$\mathcal D=(2b+o(1))n\nu$. Normalizing proves (N).

## Matching the bulk bounds

The [lower estimate](CAPACITY.md#lower-bound-at-fixed-density-and-at-the-vacuum-boundary)
already gives the convex envelope in (L). For positive
$p$ repeat (N) with three-site padding and $\nu=\rho$.
Use adjacent integer lengths for the padded block,
mixing to attain the density. As $B/\log(1/\rho)\to1$
this gives the upper value $Q_\beta(p)$. Convexity
of $F$ and the empty state give the upper envelope
bound in (L) by mixing. At $p=0$ mix vacuum with any
fixed positive scaled density. For $\beta\ge0$ the
polynomial is convex. At $\beta<0$ its convex envelope
joins the origin by a straight line to
$p_0=-b\beta/C_3$, then follows the polynomial.

To pass to the pressure, maximizing densities are
$O(\lambda)$. For negative detuning the [uniform energy
bound](DENSITY.md#proof-of-22) gives
$$
   F(\rho,u)\ge c\rho^3/\log(e/\rho)-C\lambda^2\rho/B .
$$
The factor is uniform on bounded $\beta$ since
$\delta^2\log(1/\delta)=O(\lambda^2/B)$ there. For
nonnegative detuning use the critical lower bound.
Comparison with zero pressure proves the assertion.
Maximizing along converging subsequences and testing
each fixed scaled density proves the second line of (L).

Put $\beta_-=\max(-\beta,0)$ and $w_*=-b^2\beta_-^2/C_3$.
For $w<w_*$ the limiting density divided by $\lambda$
is zero, and for $w>w_*$ it is
$$
         p(w)=\frac{-2b\beta+
                       \sqrt{4b^2\beta^2+3C_3 w}}{3C_3}.
$$
These follow by maximizing the cubic. At $w=w_*$ use
zero for $\beta\ge0$ and the interval $[0,p_0]$ of
possible limiting slopes for $\beta<0$. Setting
$\beta=0$ and $z=\lambda^2/B$ yields the critical laws
in the introduction, since $B\sim\log(1/z)/2$.

For $\beta=-1$ the uniform per-particle part of the
lower estimate also excludes more favourable packets
of arbitrarily low density, which pressure convergence
alone would not do. The trial at $p=b/C_3$ attains the
matching slope. Take $\delta=\lambda/B$, so
$B\sim\log(1/\delta)$. This proves (M).

## Physical qubits

Use the [subtracted vacuum pressure](SOURCE.md) at zero
temperature and the unrestricted microscopic
[bond (23)](REDUCTION.md). For
$0<|\epsilon|=o(\lambda/\sqrt B)$ the pressure limit
in (L) holds also for $P_{\rm spin}$ and the same
density conclusions hold at all differentiability
points, with the slope interval at the corner.

Indeed $G=\mathcal M+\beta\lambda\mathcal D/B$
satisfies $\mathcal M\le 2G+C\lambda^2 N/B$ by the
[uniform binding estimate with half the form reserved](EXCLUSION.md).
For positive detuning this is immediate. In (27) take
$\eta=|\epsilon|\sqrt B/\lambda\to0$. Rescaling $G$
by $1\pm 2\eta$ and changing the chemical offset by at
most $C(\eta\lambda^2/B+\epsilon^2/\eta)$ therefore
bounds the rotated pressure on both sides, up to
$O(\epsilon^4/\eta)=o(\lambda^3/B)$ in the bulk.
Use (L) and continuity of $p_\beta$. The derivative
of the subtraction is $O(\epsilon^2)=o(\lambda)$,
so physical density secants give the stated conclusion.
In particular the critical coefficient holds for
$\epsilon^2\ll z\ll1$ on the physical chain. Formula
(M) itself is a number-conserving gas threshold.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
For a numerical check run `python3 capacity_check.py` with
[these packages](requirements.txt) here in a few seconds.
The [script](capacity_check.py) sums the three actual
one-step changes of a radial log ramp at increasing radii
and fixed radius ratio 32. Its [output](capacity_check.txt)
also gives $C_3\simeq0.81155419$ and
$b^2/C_3=0.08415080$ to eight decimal places. The
proof uses no finite-radius extrapolation.
