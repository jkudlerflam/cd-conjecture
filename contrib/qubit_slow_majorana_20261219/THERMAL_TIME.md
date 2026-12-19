# Dynamics through the thermal crossover on both time scales

**[Proved, scaling limits.]** Fix $(\tau,\theta)$ with
$\theta>0$ in [the thermal window](THERMAL.md), and
$T=\theta\gamma$, $\gamma=p^2\log(1/p)$ as there.
Use any thermodynamic limit of translation-averaged
open spin Gibbs states at each fixed coupling.
More generally it suffices to use a stationary
translation-invariant equilibrium state attaining
the free energy density with the negative-frequency
bound (77) below. Then both of the following
multitime limits hold at bounded scaled times.

* At times $a/p$, [the active result (56a)](DYNAMICS.md)
  holds with $d=\pi z_*(\tau,\theta)/2$. The active
  packets have vacuum contractions as in (53)–(55).
  On and above the curve (21) set $d=0$, with
  $\Pi(x)=(I+\operatorname{sgn}(x)Z)/2$ for
  almost every $x$.
* At times $a/\gamma$, [the slow result (60)](SLOW.md)
  holds with the coefficients of (61) at
  $t=\tau,\ z_*=z_*(\tau,\theta)$, and its two
  free states replaced by their Gibbs states at
  temperature $\theta$. Above and on the curve
  there is just the uniform slow chain. At
  $\tau=0,\theta\ge2/\pi$ it is maximally mixed
  with **zero generator** on this time scale.

These are statements for the two indicated classes
of observations. Their limiting change at (21)
does not assert a transition for fixed $p$.

## Equilibrium input

Let $G$ implement the infinite bulk dynamics in
the state representation with vector $\Omega$,
using the same even extension as in [the ground
argument](DYNAMICS.md#dynamics-and-signs).
For every bounded quasilocal Majorana operator $O$
and $E>0$ we use
$$
   \|{\bf1}_{(-\infty,-E)}(G)O\Omega\|^2
                               \le e^{-E/T}\|O\|^2 .             \tag{77}
$$
For open finite Gibbs states the measure at
frequency $E_j-E_i$ has weights
$e^{-E_i/T}|O_{ji}|^2/Z$. On the stated set
replace the initial probability by at most
$e^{-E/T}$ times the final one. Summation gives
(77) and averaging preserves it. For fixed $p$,
even products in the local correlators converge
under translation averaging to the bulk Majorana
evolution, by norm locality from the commutator
series of (56c) at each fixed time. Translates
a bounded distance from an endpoint have
vanishing fraction. Odd products vanish by
parity. Smooth compactly supported tests in the
open negative interval therefore obey (77) by
Fourier inversion, and approximation proves the
bound as written. Norm density extends it to all
the stated operators.

Such limits are stationary and attain the free
energy density. Indeed the mean energy is the
limit of the finite densities since endpoint terms
cost $O(1)$ in total. For each fixed block, entropy
concavity and subadditivity averaged over offsets
bound the limsup of the finite entropy densities
by the limiting block entropy per site. Taking
the block length to infinity shows that the
limiting free energy is at most the Gibbs value.
The converse follows by restricting the limit
to finite intervals and using the finite Gibbs
variational principle.

## Static and active estimates

The [matching thermal coefficient](FREE.md)
uses the very same high and low squares as (38).
In particular the lower bound with its discarded
positive term retained gives (50) for $d>0$.
Here the needed bounds on the slow peak, entropy
and active density are all in the proof of (74).
The compatibility calculation (51)–(52) and
annulus argument are operator estimates without
purity hypotheses. Thus (48) holds with this
thermal $d$. For (49) use (25) and the convergence
of the uniform mean and entropy rate, or use
(48) to compare the block to one of length
$p^{-1/2}$ in vector norm by (57), then (22).
Indeed both squared averaging kernels outside
a small arc about $\pi$ tend uniformly to zero
for growing blocks. The mass inside a fixed
neighbourhood but outside $|q-\pi|\le cp$ goes
to zero as the neighbourhood shrinks by (69)
and (48). On that arc both kernels before
squaring differ from one by $O(c)$ at bounded
scaled separations. For $d=0$ local convergence
gives no staggered atom, so all growing staggered
averages have vanishing vector norm by the
same fixed-neighbourhood argument.

When $d=0$ the square (50) with $K=|T_P|/p$
still holds. In (46) first take $\rho=1/M$ for
each fixed $M$. The loss in the integral there
is $O(M^{-2}\log M)$ by its explicit primitive.
Changing the scaled $K$ to zero mass in the
annihilation bound on $F$ costs $O_{R_0}(M^{-1})$
in norm divided by $\sqrt{pL}$, by the real
symmetric CAR trace identity. Thus (50) follows
also at zero mass.

The packet replacement (56) now uses the local
limits (69), and either the sign measurement
when $d>0$ or the whole state when $d=0$. The
conditional annihilation proof works unchanged
away from $x=0$. For zero mass, approximate
packets by ones vanishing near zero in $L^2$,
which suffices by the uniform CAR norm bound.
Finally (56c) uses only the active vacuum mean
and decay in the product limit and is needed
only for $d>0$. With stationarity and the same
norm-small correction of (56d), this proves
the active assertion.

## Projecting in the presence of negative frequencies

Write $\lambda=\log(1/p)$, $P={\bf1}_{[-p/\lambda,p/\lambda]}(G)$,
$Q={\bf1}_{[-p,\infty)}(G)$. The modification of
[the response calculation](RESPONSE.md) is to
keep the vector $\Omega$ on the right. For the
same $a_j(u)$ and $0\le u\le1/p$ we have
$$
             \|Q a_j(u)P\|\le C\sqrt p .
$$
Indeed the differentiation proving (58) works
with $Q$ on the left and now $\|Q e^{-vG}\|
\le e^{vp}\le e$ on the time interval of use.
By (77) this implies, uniformly in $u$,
$$
 \begin{split}
 \|a_j(u)\Omega\|&\le C\sqrt p,\\
 \|P a_j(u)^\dagger Y\Omega\|
     &\le C\sqrt p\,\|Y\Omega\|+
                         e^{-p/(2T)}\|a_j(u)\|\|Y\|.
 \end{split}                                                     \tag{78}
$$
In the second estimate split $Y\Omega$ by $Q$
before applying the adjoint bound. The exponential
is smaller than every power of $p$.

These estimates suffice for the vector form of
(59) for every fixed slow $C$:
$$
       P(A_j+s_0)C\Omega
                   =-2g\lambda P C L_j\Omega+O_C(p).
$$
Indeed for normal terms move the left creator
past the slow factor and apply both bounds (78).
For $C D(u)$ use the first bound for the right
annihilator in each error of the integral proof.
For the creation pair write $D(u)^\dagger C$,
since the pair commutes with the slow factor.
Use $\partial_u D(u)^\dagger=-[H_a,D(u)^\dagger]$.
The term $D^\dagger[J,C]$ and the noncontracted
terms of $[J,D^\dagger]C$ now have a leftmost
creator by taking the adjoints of the reordered
annihilation products. The second bound of (78)
applies with the remaining factor of norm
$O_C((1+u)^{-1/2})$. Both integrated commutator
errors involving $H$ still cost $O_C(p)$ because
$G\Omega=0$ and $\|PG\|\le p/\lambda$.
The contraction is the same as in (59), with
the commutator of $C,L_j$ bounded there.

By the static input the multiplier argument
after (59) gives (57a), using a zero staggered
term when $d=0$. In particular (62) holds with
the stated thermal parameters, omitting the tag
when the two dynamics coincide. For (64) the
negative first moment of the spectral measure
of $O\Omega$ is at most $T\|O\|^2$ in absolute
value by integrating (77). The signed first
moment is $O_O(\gamma)$ by the same local response.
Thus the **absolute** first moment is $O_O(\gamma)$
and the discarded squared norm is $O_O(p\lambda^2)$.
Finally (63) and (65) follow for the thermal
references by their exponential Wick decay and
stationarity, using the same approximation of the
staggered block. The projected propagation proof
of (60) now gives the slow assertion.

Codex GPT-6, 2026-12-19. Analytic derivation.
No independent review.
