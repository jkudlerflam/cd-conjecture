# Concentration across the detuned vacuum transition

**[Proved.]** Use the symmetric staggered gas of
[the thermal pressure theorem](CRITICAL_HEAT.md). Write
$$
 B=\log(1/\lambda),\quad u=u_c+\beta\lambda/B,\qquad
 z=w\lambda^2/B,\quad \tau=t\lambda^2/B,\quad
 P=\max_{x\ge0}(wx-2b\beta x^2-C_3 x^3).
$$
Take bounded $\beta,w,t$ with $t\ge0$, thermodynamic limit
first, translation invariance up to a number phase and pressure
deficit at most $O(\lambda^3 B^{-8/7})$ per site. Put
$$
 w_*=-b^2\max(0,-\beta)^2/C_3,\qquad \Delta=w-w_* .
$$
For $1\le R\le B^{1/7}$ let $X=N/R$ on $\lfloor R/\lambda\rfloor$
sites. The following estimates are uniform in the indicated
regimes, for fixed $c>0$.

* On $\Delta\ge c$, write
  $p=(-2b\beta+\sqrt{4b^2\beta^2+3C_3 w})/(3C_3)$.
  Then $\mathbb E(X-p)^2=O(1/R)$.
* On $\Delta\le-c$, $\mathbb E(X+X^2)=O(1/R)$.
* On $\beta\le-c$, $|\Delta|\le c'$ with $c'>0$ sufficiently
  small depending on $c$, use the same formula for $p$ on
  **both** sides. Define $p_0=-b\beta/C_3$ and the event
  $D=\{X>p_0/2\}$. Then
  $$
    \mathbb E[X;D^c]+\mathbb E[(X-p)^2;D]
       +\Delta_+\Pr(D^c)+(-\Delta)_+\Pr(D)=O(1/R).             \tag{DB1}
  $$
  Here $a_+=\max(a,0)$. Thus the low-count component has
  bounded unconditional first moment in particle units, even
  at coexistence. No choice of a mixing fraction is imposed.
* On $\beta\ge0$, $w=0$, one has $\mathbb E X=O(R^{-1/3})$,
  improved to $O(R^{-1/2})$ for $\beta\ge c$.

In all four regimes the equilibrium pressure is
$\Pi_u(z,\tau)=(\lambda^3/B)(P+O(B^{-1/7}))$.
The error bounds use the actual parameters and require
no convergence rate to a limiting point.

## Comparison on a box

The assumed deficit implies [the bounds (Q)](CRITICAL_HEAT.md)
by testing vacuum. Number averaging is allowed in these
estimates since it preserves all number-conserving observables
and increases entropy. As in [the critical box proof](BOX.md#energy-precision),
subadditivity with a box of scaled length $B^{1/4}$ bounds
the thermal term in scaled pressure by $O(B^{-1/4}\log B)$.

For the pressure lower bound use vacuum whenever optimal.
Otherwise use [the trial packet (N)](DROPLET.md) at the maximizing
density $p\lambda$, with $p$ bounded above and away from zero
in the regimes requiring this test. With $A=\log(1/(p\lambda))$
the critical form upper estimate has relative error $O(A^{-1/4})$
by the rate calculation in the box proof. The detuning estimate
there can be obtained to the same accuracy. Indeed the envelope
sum $\sum g(x)^2g(x+3)^2$ is $(1+O(A^{-1/2}))/D_0$ by its
constant interior and sup norm on a box of length $D_0$.
Conditional on the ordered gap-three pair, the chance of any
other close pair (including one using one of the fixed points)
is $O(A^{-3})$ by the same union bound as for normalization.
Upon retaining only this event's complement the pair factor
is exactly $\omega_2$ and all remaining factors are one up
to exponential tails. Dropping restrictions gives the matching
upper bound after removing $\omega_2$. The two choices of end
and (7) give
$\mathcal D/n=2bp\lambda(1+O(A^{-1/2}))$, since the relative
error from (7) is $O(\sqrt{\lambda/A})$. Integer rounding,
the factor $(n-1)/n$ and the padding fit within this error.
Thus the lower pressure comparison is uniform also for
negative detuning.

Let $M_0$ be a sufficiently large constant and put
$$
 G(x)=P-wx+2b\beta x^2+C_3x^3 .
$$
Replace the cubic coefficient by $C_3/2$ on $x>M_0$ and
call the resulting function $G_0$. It is nonnegative and
dominates a constant times $x^2+x$ there. The
[cubic bound (BX3)](BOX.md#a-cubic-lower-bound-on-one-box)
and [pair estimate (BP1)](BOX_PAIRS.md) imply
$$
 \mathbb E[G_0(X);\,N\le R^2] \le C/R .                         \tag{DB2}
$$
Indeed the scaled critical energy is at least the truncated
cubic expectation minus $O(1/R)$ since $J\lambda=R+O(\lambda)$.
The scaled detuning is $2b\beta\mathbb E X^2+O(1/R)$.
Both $X$ and $X^2$ have tail expectations $O(1/R)$ above
the cutoff by the box bounds, and $\rho/\lambda$ can be
replaced by $\mathbb E X$ to this accuracy. The errors from
the entropy, packet and deficit are $O(1/R)$ as well.
The same energy and entropy inequalities at $R=B^{1/7}$
give the pressure upper bound by $G_0\ge0$.

## The two minima

On a compact part of the positive phase, $G$ has a unique
minimum at $p>0$ with strictly positive second derivative,
so $G_0(x)\ge c_1(x-p)^2$ uniformly. In the strict vacuum
region $P=0$ and $G(x)/x$ for $x>0$ is bounded below by
$-\Delta$. The tail and (DB2) give both conclusions.
At $\beta\ge0$, $w=0$, use the cubic or quadratic term
on the truncated range and Hölder's inequality.

For $\beta\le-c$ the polynomial at coexistence is
$C_3 x(x-p_0)^2$. For small $|\Delta|$ the stationary
point $p$ remains close to $p_0$. On $x>p_0/2$ up to
$M_0$ one has exactly
$$
 G(x)-G(p)=(x-p)^2\big(C_3(x+2p)+2b\beta\big),
$$
whose last factor is uniformly positive. By differentiating
the value at the stationary point, $G(p)$ for $\Delta<0$
is at least a fixed positive multiple of $|\Delta|$.
On $0\le x\le p_0/2$ use
$G(x)=P+x(C_3(x-p_0)^2-\Delta)$, where $P\ge p_0\Delta_+$.
These bounds still hold with possibly smaller constants
for $G_0$ at large $x$. With (DB2) and the second-moment
tail this proves (DB1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
