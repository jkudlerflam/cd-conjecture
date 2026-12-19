# Thermal phase averaging at zero tilt

**[Proved.]** In the full [physical angular window (29)](ANGULAR_SPIN.md),
including $k=0$, take positive scaled temperature
$t\to t_0>0$. Then every limiting physical interval state
in the moving gauge is **number diagonal**. One can even
allow $t\to0$ with $t\ge\lambda^\eta$ for some fixed
$\eta>0$ given by the proof. The pairing ratio
$\epsilon^2/e$ need only be bounded. Require
translation-invariant thermal equilibrium and take
the thermodynamic limit first.

In particular, at each fixed scaled length $R$ along
any subsequence with converging scaled density,
the entire physical state in [the chamber embedding](SPIN_COUNTS.md)
converges in trace norm to
$$
       \mathbb E\sum_{j\ge0} e^{-RX}\frac{(RX)^j}{j!}
                          |v_{j,R}\rangle\langle v_{j,R}|,
           \qquad v_{j,R}=\sqrt{j!/R^j}.
$$
The intensities $X$ are given by [the interval theorem](DRESS_STATES.md),
including the common random intensity at coexistence.
The interval entropy converges to the count entropy.
For deterministic $X=p>0$ this gives
$\frac12\log(2\pi e_{\rm nat}pR)+o(1)$ as $R\to\infty$
**after** the interval limit, as in [the tilted case](SLIDING.md).
It comes from the Poisson law. Neither a fixed-coupling
conformal charge nor zero-temperature phase averaging
is inferred.

## A near-optimizer test with independent twists

Consider a number-conserving nearest- and next-nearest-hop
gas $K_0$ as in [the power comparison](FOUR_RATE.md).
Its diagonal terms and the blockade commute with all
local number phases. Let $\Gamma$ have density $\rho$
and be translation invariant up to number rotations,
with pressure error per site at most $d_0$ at scaled
temperature $\tau>0$. On an interval $I$ of length
at most $J/3$ and any $|\phi|\le 2\pi$, we have in
the bulk
$$
 \left\|\Gamma_I-e^{i\phi N_I}\Gamma_I e^{-i\phi N_I}\right\|_1^2
          \le \frac C\tau \left(Jd_0+\rho/J\right).             \tag{38}
$$
Here $J$ is an integer chosen large enough and fixed
before sending the chain length to infinity.

Tile a long ring by disjoint blocks of length $J$,
leaving a possible remainder fixed. In each block
choose a site phase profile equal to $\phi/2$ on
the central third, ramping to zero at each endpoint
with slopes $O(1/J)$. Independently choose the sign
of each profile with equal probabilities and average
the conjugations by these local unitaries. The mean
change of each hopping multiplier has magnitude
$O(J^{-2})$ because the phase difference is $O(1/J)$
and its law is symmetric, including across the ends.
The absolute expectation of a hop is bounded by the
arithmetic mean of the two occupation probabilities
by Cauchy-Schwarz. The energy increase per site is
therefore at most $C\rho/J^2$.

The entropy gain is at least the sum over blocks
of the entropy gains on copies of $I$ placed in
their plateaus. Indeed average one sign at a time.
The full entropy gain is the mutual information of
the sign with the resulting system. Discarding
everything outside the chosen interval can only
decrease this by strong subadditivity. Earlier
averages do not change this interval marginal.
For each sign pair this local gain is at least
one eighth of the squared trace norm on the left
of (38), since the two interval states differ by
the relative phase $\phi$. To see the constant,
measure the positive spectral projector of their
difference. The outcome probabilities differ by
half the trace norm. Mutual information can only
decrease under this measurement by an isometry
and partial trace, and the binary entropy has
second derivative at most $-4$ in natural units.
The local norms agree by covariance. The averaged
state cannot exceed the equilibrium pressure, so
multiplying the per-site comparison by $J$ proves
(38). No exact Gibbs property of $\Gamma$ was used.

## Enough precision on the microscopic chain

It suffices to treat $|k|\le C\lambda$. Every sequence
has a subsequence with this property or with
$|k|/\lambda\to\infty$, already covered by sliding.
Apply the rotations and erasure used for
[(29)–(31)](DRESS_STATES.md) **without** number
averaging. The resulting state is within
$O(e^2\lambda^{1/5})$ per site of the gas optimum
for $K_U$ with $U=(\epsilon^2/e)F_0$. Here is the
rate check. Both optimizing sequences obey (30).
After dividing (27) by $e^2$, the first and third
terms cost $O(\lambda^{1/4} B^{1/4})$, the second
$O(\lambda^{1/2}(1+\sqrt B))$, and the last two
$O(\sqrt\lambda+\sqrt e)$. The row replacement costs
$O(\rho)$ in these units and $F-F_0=O(\lambda)$ in
the weighted norm by analyticity. The actual scalar
is common to both tests and cancels. The entropy
expense of the erased failures net of their penalty
is exponentially small. These estimates compare
directly to the gas at the same parameters.

Now apply (34)–(37), taking $0<\alpha\le1/5$ small
enough. The rotated state has $d_0=O(e^2\lambda^\alpha)$
in (38) and $\rho=O(\lambda)$ by (30). The rotation
respects the translation and number covariance and
has vanishing trace cost on $I$ of length
$\lfloor R/\lambda\rfloor$, as do the earlier
rotations and erasure. Choose
$J=\lceil\lambda^{-1-\alpha/2}\rceil$. With
$\tau=t\lambda^2/B$ the right side of (38) is
$$
                   O\big((1+B)\lambda^{\alpha/2}/t\big).
$$
It vanishes, for example, with $t\ge\lambda^{\alpha/4}$.
Thus every fixed number rotation preserves every limit.
The step embedding intertwines the rotations, and
the number average of (T) is precisely the state in
the claim. The entropy conclusion follows from the
already established subsequential entropy convergence
in [the interval theorem](DRESS_STATES.md). There is
no need for a power error in that entropy convergence.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
