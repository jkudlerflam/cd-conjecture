# A bounded primitive of the pure cubic and linear fields

**[Proved.]** With the notation of [(145)](BALANCED.md)
and $L=1+\log\lambda$, the entire residual
$C_f=\sum_j f_{j-1}\{x_j,R_j\}$ of (128) satisfies
$$
        \|P_b Z C_f\psi_\sigma\|\le
                         C(b+L/\lambda+|\tau|L)               \tag{161}
$$
for $\|f\|_2\le1$ supported in $|j|\le N+2$,
$1/\lambda\le b\le1$ and any left factor allowed
in (145). This saves a logarithm in (151). The
improvement uses both antisymmetry in a pair of
columns and the energy denominator on a linear field.

## Integration before estimating the response

Use $U_\eta(t),V_\eta(t)$ of the
[Wick separation](BALANCED.md#smooth-separation-and-a-finite-ring)
at a given $2\le l\le\lambda$. In either triple
of $Y_{j,l}$ one of the last two sites has the
same parity as the first. Replace the column
there by its difference from the first column.
The value is unchanged, since two identical fields
in a pure creation or pure annihilation product
give zero. For an even offset $r$, $|r|\le l$,
this change inserts the scalar multiplier
$e^{irk}-1$ on the two-site block. Its modulus
is at most $\min(2,l|\sin k|)$, using the
integer sine inequality. The synthesis and
individual column bounds of (148) on this slot
therefore both gain a factor $C\min(1,l/(1+t))$.
The same anticommutator proof yields
$$
         \|U_\eta(t)\|\le
                \frac C{1+t}\min\left(1,\frac l{1+t}\right).
$$
For the linear field $V_\eta$ integrate the multiplier
first. The norm on the one-particle space, including
the opposite-offset coefficient, is at most
$C|\sin k|\int_0^\lambda e^{-tE(k)}dt\le C'$ on
each block. This argument uses the Euclidean packet
norm and is uniform also at the two nodes.

Consequently, for
$$
      J_\eta=\int_0^\lambda (U_\eta(t)+V_\eta(t))\,dt
$$
we have
$$
 \|J_\eta\|\le C(1+\log l),\qquad
 \|\mathscr D_\sigma J_\eta+\eta (U_\eta(0)+V_\eta(0))\|
                                                     \le C/\lambda .
                                                                    \tag{162}
$$
The second bound follows from the evolution equation
and endpoint estimates in (148). The same truncations
as in (146) apply after the integration. These
primitives are slow polynomials of bounded degree
up to negligible errors.

Apply [(142)](BANDWIDTH.md) once to $ZJ_\eta$.
After projection and evaluation on $\psi_\sigma$,
the microscopic commutator in slow units has norm
$O((b+\lambda^{-2})\|ZJ_\eta\|)$ by the two spectral
cutoffs. Replace $L_0$ on the right using (143) on
$\delta(ZJ_\eta)$ and the [improved sign error](CUTOFFS.md).
The term $\mathscr D_\sigma Z$ costs $O(1/\lambda)$
times the primitive norm. This gives
$$
        \|P_b Z\mathscr D_\sigma J_\eta\psi_\sigma\|
                      \le C(b+L/\lambda)(1+\log l).
$$
Equations (146), (154), (162) and the linear remainder
bound therefore give
$$
       \|P_b ZY_l(c)\psi_\sigma\|
          \le C\left((b+L/\lambda)(1+\log l)+|\tau|L\right)
$$
for the coefficients of (145). Sum with (90).
By [(150)](RESOLVENT.md) the logarithmic moment
$\sum_{l\ge2}(1+\log l)|r_l|$ is finite, and the
tail beyond $\lambda$ costs $O(1/\lambda)$ directly.
This proves (161).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
