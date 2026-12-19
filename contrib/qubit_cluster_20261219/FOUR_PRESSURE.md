# The pressure cost of a resonant quartet source

**[Proved for the effective gas.]** In the constrained
symmetric gas use the staggered gauge. For any exponentially
decaying complex function $F$ of three spacings $r=(i,j,k)$,
each at least two, put
$$
  C_F=\sum_{x,r}F(r)\,P b_x^\dagger b_{x+i}^\dagger
                      b_{x+i+j}^\dagger b_{x+i+j+k}^\dagger P,\qquad
  A_F=C_F+C_F^\dagger .
$$
Truncate at the ends of an interval, or at span $L/3$
on a ring. Let $\Pi(F)$ be the thermodynamic pressure
of the following Hamiltonian at scaled temperature $\tau$,
including zero:
$$
       \mathcal M+\kappa\mathcal D-\zeta N+e A_F .
$$
Use either row of this table, with $e$ the positive square
root in its column. The parameters and limiting hypotheses
are those of the indicated gas theorems.

| Limit | $\kappa=u-u_c$ | $(\zeta,\tau)$ | $e^2$ | $a$ |
|---|---|---|---|---|
| [Repulsive (D)](BOSE.md) | $\kappa/\ell\to g\in(0,\infty]$ | $\ell^2(w,t)$ | $\ell^3$ | $\lim\kappa$ |
| [Critical (P)](CRITICAL_HEAT.md) | $\beta\lambda/B$ | $(\lambda^2/B)(w,t)$ | $\lambda^3/B$ | 0 |

Write $p$ for the limiting pressure of the corresponding
row without the source. With the [zero-momentum susceptibility
(11)](FOUR_TRACE.md),
$$
       \boxed{\displaystyle\Pi(F)/e^2\ \longrightarrow\
                                p+\chi_a(F).}                 \tag{15}
$$
In any sequence of equilibrium states, even allowing
$o(e^2)$ pressure error per site, the [annihilation
amplitudes (12)](FOUR_TRACE.md) converge pointwise to
$-G_a^{-1}F$. This also holds with $F$ varying and
converging in an exponentially weighted summable norm.
Take the thermodynamic limit first throughout. In
particular a source on this scale alters the pressure
by a term independent of the scaled chemical excess
and temperature. The susceptibility is a property of
the atomic edge. This is no assertion of analyticity
in a quartet field at fixed nonzero density.

## Recovering the response from stationarity

First use a real multiple $sF$, with $s$ bounded.
In the following $m,d,\rho$ are the per-site forms
and density of the [trace bound](FOUR_TRACE.md).
The perturbation has mean per site bounded by
$C e\sqrt m$ up to vanishing seam errors, by the
triple estimate and Cauchy-Schwarz. This costs at most
$m/4+C'e^2$. The vacuum gives pressure at least zero.
One can use phase averaging for the entropy upper
bound and the positive gas forms, keeping this bound
for the unaveraged perturbation. Thus the
[repulsive compactness proof](ENTROPY.md) or the
[critical one](CRITICAL_HEAT.md#compactness-in-the-critical-window)
gives
$$
 m=O(e^2),\quad
 (\rho,d)=
 \begin{cases}
  (O(\ell),O(\ell^3/\kappa)) &\text{in the first row},\\
  (O(\lambda),O(\lambda^2)) &\text{in the second row}.
 \end{cases}
$$
Indeed the first row retains a fixed positive fraction
of both energy forms and the second still retains at
least $m/4$ after also paying for negative $\beta$.
One may translation average on the ring. The source
expectation is preserved by translation averaging.

On finite rings choose actual Gibbs or ground states.
Use any finite source $h$ and $S_h=C_h-C_h^\dagger$.
Stationarity gives, after division by $Le$,
$$
     0=\frac1{Le}\langle[\mathcal M+\kappa\mathcal D
                       -\zeta N,S_h]\rangle
                       +\frac{s}{L}\langle[A_F,S_h]\rangle .     \tag{16}
$$
The second term tends to $2s\operatorname{Re}\langle F,h\rangle$.
Indeed the commutator is a summable local interaction
because disjoint projected moves commute beyond a unit
buffer. The empty entry is the displayed contraction
and the density tends to zero. For the first term,
its pure creation and annihilation parts have profile
$(G_\kappa-4\zeta)h$, using the same finite difference
formula also for negative $\kappa$. This follows by
applying the commutator to the vacuum. After subtracting
these parts each local raising term requires an occupied
input and at least five particles on output. The
local bound (28) thus gives $O(\sqrt{\rho m}/e)=o(1)$
after division. The adjoint obeys the same estimate.

Take ring sizes successively large so all end errors
and pressure errors disappear on the indicated scales.
Every subsequential limit $v$ of (12) belongs to
$\mathcal H_a$ by the trace bound, since $a d=O(e^2)$.
Equation (16) yields
$$
         \langle G_a h,v\rangle=-s\langle h,F\rangle
$$
by using $h$ and $ih$. The left side is the energy
pairing with $h$. Density of finite tests identifies
the unique solution $v=-sG_a^{-1}F$. The same limit
holds for tests with exponential tails by the polynomial
pattern bounds in the trace proof.

## Convexity and stability of the calculation

The finite-volume pressure divided by $e^2$ is convex
in $s$. Its slopes from the chosen equilibrium states
are $-\langle A_F\rangle/(Le)\to2s\chi_a(F)$.
Bound its increment on each subinterval of a fixed
partition of $[0,1]$ by the two endpoint slopes times
the length, using the same sufficiently large rings
on the finite list of parameters. Take limits and then
refine. This proves (15) since the increment is
$\chi_a(F)$ and the unperturbed pressure limits are
known. Variational secants in the directions $h,ih$
now recover (12) also for near optimizers, since (11)
is a continuous quadratic form on the source space.
Finally replacing $F$ by a converging sequence changes
the normalized pressure by $o(1)$ using $m=O(e^2)$
and the weighted triple estimate at the two maximizers.

The constants are finite without a spectral gap in
the four-particle sector. Inverting only on a finite
box with a prescribed boundary would not by itself
exclude a boundary-dependent solution of (16).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
