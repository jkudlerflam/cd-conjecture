# The binding curve at every particle count

**[Proved.]** In the [symmetric effective qubit gas](README.md)
on the line take $u=u_c-\delta_u$, $\delta_u\downarrow0$,
$\Lambda=\log(1/\delta_u)$ and define
$$
  v=b^2/C_3,\qquad \kappa=\sqrt{C_3/h},\qquad
  G(a)=1-\frac{\tanh(\kappa a)}{\kappa a}.
$$
Use the [resonance constants](CONTACT.md), so
$C_3=\pi h/\sqrt3$. For the bottom $E_N$ with $N$ particles
and $E_1=2-2u$,
$$
 \boxed{\displaystyle
 E_1-E_N/N=(1+o(1))\,v\delta_u^2\Lambda
           (1-N^{-2})\,G(N/\sqrt\Lambda) }                       \tag{PC1}
$$
with relative error uniform over **all integers $N\ge2$**.
This sharpens [the uniform order estimate (19)](PACKETS.md).
The written $1-N^{-2}$ is a convenient way to include
bounded counts. It is not a subleading expansion at growing
counts. [The all-count infimum](PARTICLE_EDGE.md) has a
separate second-order result.

For example at $N/\sqrt\Lambda\to a\in(0,\infty)$ the
fraction of the optimal binding per particle tends to
$G(a)$. It increases strictly from zero to one because
$\sinh z\cosh z>z$ for $z>0$. In particular capturing
$1-o(1)$ of the optimal gain is equivalent to
$N/\sqrt\Lambda\to\infty$.

## Lower bound on energy at the crossover

Let $\delta_u=\lambda/B$, $B=\log(1/\lambda)$, $Z=\sqrt B$
as in [the rank bound](PARTICLE_RANK.md). Then
$\Lambda=B+\log B$. Put $a=N/Z$ with $a$ in a compact
subset of $(0,\infty)$. Use
$$
  p(y)=p_0\left(1-\frac{\cosh(2\kappa(y-a/2))}
                                {\cosh(\kappa a)}\right),
 \quad 0\le y\le a,\qquad p_0=b/C_3 .
$$
It has $p(0)=p(a)=0$, $p>0$ inside, and
$h p''/2=2 C_3 p-2b$. Thus $\xi=p'/2$ gives
$2b+h\xi'=2 C_3 p$. In (PR1) the Riemann sum yields
$$
 \frac{B(E_N/N-E_1)}{\lambda^2}
   \ge -\frac1a\int_0^a(h p'^2/4+C_3 p^2)\,dy-o(1)
   =-v G(a)-o(1).
$$
The equality follows by multiplying the equation by $p$
and integrating by parts. For the energy infimum one
may use compact packets with scaled energy bounded above
by one, by separation of arbitrarily broad individual
particles. All errors just used are uniform on the given
compact set of $a$.

## Smooth product tests at growing counts

Here and below suppose $N\to\infty$, $N\le C\sqrt\Lambda$.
Let $d>0$ be an inverse packet length with
$\log(1/d)=\Lambda+O(\log\Lambda)$. For any fixed real
smooth compactly supported $g$ of unit $L^2(\mathbb R)$
norm there is a lattice trial with
$$
\begin{aligned}
 \mathcal M/N &\le h d^2\int |g'|^2+
             (C_3+o(1))N^2 d^2\Lambda^{-1}\int g^6+o(d^2),\\
 \mathcal D/N &= (2b+o(1))N d\int g^4 .                         \tag{PC2}
\end{aligned}
$$
We give details of the change of scales in the filtered
trial to ensure the coefficient of the gradient.

Take the normalized lattice orbital proportional to
$\sqrt d\,g(dx)$ and put all $N$ particles in it.
Apply the constraint and the two cutoff products of
[the packet calculation](FLUCT_TRIAL.md) with
$\nu=Nd$, $T=\Lambda^6$ and $R_*=1/(\nu\Lambda^7)$.
The logarithm of their ratio is $\Lambda+O(\log\Lambda)$.
Use a support of length $L\asymp1/d$. The input has
annihilation bounds $C_j\nu^{j/2}$ for $j$ annihilations
and $C_j d\sqrt\nu\,\nu^{j/2}$ for one first difference
in addition. Both follow by multiplying the orbital
coefficients with the falling factorial square root.
The second difference squared cost per particle is $O(d^4)$.
The chance of an extra close pair in these bounds is
$O(LR_*\nu^2+R_*\nu)=O((N+1)\Lambda^{-7})$.

Consequently the [tagged proof of (FT3)](FLUCT_TRIAL.md#the-tagged-estimates)
applies with smooth squared cost per site $O(\nu d^2)$
and radial squared cost $O(\nu^3/\Lambda)=O(\nu d^2)$.
In detail the smooth cost restricted to close pairs gains
the extra-pair factor. The radial small-spacing strips
gain $O(\Lambda^2/(\Lambda T))$ and the other radial
exceptions gain the extra-pair factor. Replacing the
three active amplitudes by the coincident value in the
squared sum has relative scale $O(d R_*)$. The next
differences of the radial factors have the same $O(1/T)$
gain as in (FT3). Thus the residual error and all cross
terms with radial factors are $o(\nu d^2)$ in the energy
per site, keeping the primary radial square itself.
Exponential errors from the two insertion ends are still
negligible, and normalization costs $1+o(1)$.
The contact error relative to the pair term from (7)
is $O(d^2/\nu+d/\sqrt\nu)=o(1)$. The unfiltered
coincident sums of orders two and three are
$(N)_2 d(\int g^4+o(1))$ and
$(N)_3 d^2(\int g^6+o(1))$, respectively. The ordinary
difference sum is $N d^2(\int|g'|^2+o(1))$. These give
(PC2), including when $N/\sqrt\Lambda\to0$.

## Matching the rank bound

Take $N/Z\to a$ positive finite, $d=\lambda/Z$.
Equation (PC2) bounds the scaled excess from above by
$$
                  h\int |g'|^2+C_3 a^2\int g^6-2ba\int g^4
$$
in the limit. Take $x(y)=\int_{a/2}^y p(z)^{-1}\,dz$
with the profile above. Its image is the real line since
both zeros are simple. Define $g(x(y))=\sqrt{p(y)/a}$.
The norm is one and the displayed functional is
$$
 \frac1a\int_0^a(h p'^2/4+C_3p^2-2bp)\,dy=-v G(a).
$$
Indeed $dy/dx=p$. The function is smooth and decays
exponentially, so take normalized smooth cutoffs of this
test after passing to the limit with each fixed cutoff.
This proves the crossover formula.

## Smaller counts

For $N=o(\sqrt\Lambda)$, the
[contact lower bound](CONTACT.md#reassembling-the-ordered-particles)
extends with the sharp coefficient. To verify uniformity
take excess energy at most zero. In that proof's notation,
$\mathcal U\le C N$ by the two end amplitudes per tag.
The weighted identity with $\theta_i=N+1-2i$ gives
$\mathcal U\le C N^{3/2}\sqrt{\mathcal M}$ by (7).
Consequently $\mathcal M\le C\delta_u^2 N^3$ and
$\mathcal U\le C\delta_u N^3$ by absorbing the error in
$\mathcal D=b\mathcal U+O(\mathcal M+\sqrt{\mathcal M\mathcal U})$.
For any fixed $\eta>0$ the short intervals excluded for
$M\ge(h-\eta)\|z\|^2$ cost at most $C_\eta N\mathcal M$
in the weighted identity by positivity at each fixed
length. The weighted error from (7) is at most
$C N\sqrt{\mathcal M\mathcal U}$. Both are
$o(\delta_u N^3)$ in this range. Completing the square
as in (5) and sending $\eta\downarrow0$ proves
$$
 (E_N/N-E_1)\ge
             -\frac{b^2\delta_u^2(N^2-1)}{3h}
                                      -o(\delta_u^2 N^2).
$$
At bounded counts the matching trial is [the fixed-count
theorem](CLUSTERS.md). For $N\to\infty$ in this range
use (PC2) at $d=N\delta_u$ and divide by $d^2$.
The sextic cost vanishes. The normalized function
$g(x)=\sqrt{b/(2h)}\,\operatorname{sech}(b x/h)$
gives $h\int |g'|^2-2b\int g^4=-b^2/(3h)$ by direct
integration. Again use compact cutoffs. These values agree
with (PC1) since $G(a)\sim\kappa^2 a^2/3$ at zero.

## Larger counts

For $N/Z\to\infty$ use the threshold (PE1) as a lower
energy bound. For the upper energy bound tile the count
by packets of $\lfloor a Z\rfloor$ particles for fixed
$a>0$, putting the remainder into free atoms. The unused
fraction tends to zero. Separation and the crossover
formula yield at least the fraction $G(a)$ of the optimal
leading gain. Let $a\to\infty$. All three ranges together
give uniform relative convergence by subsequences.

## Numerical checks

[The quadrature check](binding_curve.py) evaluates both
variational expressions and inverts the curve for fixed
fractions. Run `python3 binding_curve.py` here (SciPy,
under a second). [Output](binding_curve.txt) gives the
half-gain and 90% counts as asymptotically 1.42192 and
7.42515 times $\sqrt\Lambda$. These decimals are numerical
checks of the limiting formula.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
