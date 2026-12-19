# The second-order and crossover results for arbitrary spin bonds

**[Proved.]** Assume $d_*>16$ in the [free hypotheses](README.md).
Choose
$$
   0<\eta<\min(1,d_*/16-1),\qquad
                      \sigma=\eta/50 .
$$
Take fixed finite-range Hermitian translation sums $V,Z$
of **arbitrary parity** and
$$
     K=X+t V+t^2 Z+R_J,\qquad \|R_J\|\le C J |t|^{2+\sigma}.
$$
As in [the first-order extension](ARBITRARY.md), form the
scalar and Wick quadratic symbol only from $V_{\rm ev}$.
Write $Y=X+t A$ for this affine quadratic reference,
$W_e=V_{\rm ev}-A$, $W_o=V_{\rm odd}$ and $p=|t|+1/J$.

There is a translation-invariant spin unitary $U$ and a
number $B_2$ such that for every state
$$
 {1\over J}|\langle UKU^\dagger-Y-J t^2 B_2\rangle|
                   \le C p^\sigma(\mathcal E+p^2).              \tag{29}
$$
In particular the thermodynamic ground density is
$e_Y+t^2 B_2+O(|t|^{2+\sigma})$ when defined. All of
[the thermal and spectral crossover](CROSSOVER.md) and
[the interacting interval result](INTERACTING.md) hold
with exponent $11/10$ replaced throughout the scale
conditions by $1+\sigma/2$, keeping the requirements on
the pencils as stated there. For example a purely odd
$V$ leaves the full original spin reference in (23)
even at diverging $J|t|$ provided $J|t|^{1+\sigma/2}\to0$.
There is no rational-independence hypothesis.

## Proof

Use [the rotation (12)](FREQUENCY.md) with
$p^{1/50}\le \rho\le2p^{1/50}$. Make the generator the
sum of two terms, $S_e$ filtering $W_e$ with $Y$, and
$S_o$ filtering $W_o$ with **$X$**. Write $S=S_e+S_o$,
$W=W_e+W_o$, and $L=L_e+L_o$ for the corresponding low
filters. Then
$$
 [S,Y]=-W+L+t[S_o,A].
$$
Thus $U=e^{tS}$ gives
$$
 UKU^\dagger=Y+t L+
 t^2\left(Z+[S_o,A]+\tfrac12[S,W+L]\right)
              +O_{\rm norm}\!\left(J(p^{2+\sigma}+p^3\rho^{-4})\right).
$$
The extra double commutator with $A$ fits the same
remainder by (13). The unitary may mix parity sectors.

By [(19)](SECOND.md#the-residual-at-low-energy-transfer)
and [the low-transfer odd bound](../majorana_odd_weight_20261219/FILTER.md),
the expectation of $t L$ per cell fits the right hand
side of (29). To verify the powers, put
$r=p+\sqrt{\mathcal E}$. Divide by $r^2$ and use $r\ge p$.
For the odd terms in order the bounds are
$C(\rho^\eta+\rho^{-9}p^{1/4}+\rho^{-20}p^{1/2}
+p\rho^{-2})$. The even terms give $C(\rho+p^{1/5})$.

The parenthesis at second order can be replaced by its
infinite sea expectation with $Y$ set to $X$. By (13)
and the [general probe estimate (11)](SEA.md), the error
per cell before the $t^2$ factor is bounded by
$$
          C\left(p\rho^{-4}+\rho^{-3}\sqrt r+\rho^{-5}/J\right).
$$
It too fits (29) after multiplication. In that expectation
$[S_o,A]$ and the other odd terms vanish. The result is
$$
 C_\rho=\Omega_X\left(Z+\tfrac12
    [g_\rho({\rm ad}_X)W,W+b({\rm ad}_X/\rho)W]\right).          \tag{30}
$$

## Convergence of the scalar

The estimate so far proves (29) with $C_\rho$ in place
of $B_2$, uniformly on the given factor-two interval.
To prove convergence, use the exact finite-range family
with $R_J=0$ and its thermodynamic minimum. This limit
exists by cutting at bounded boundary cost, or by tiling
with long intervals and then sending their length to
infinity. Use the sea lower bound and a physical mesh
minimum for an upper trial in the rotated frame. Thus at
any fixed small $t\ne0$, uniformly for
$|t|^{1/50}<\rho<2|t|^{1/50}$,
$$
              |e_K-e_Y-t^2 C_\rho|\le C|t|^{2+\sigma}.
$$
In particular two cutoffs of ratio between one and $3/2$
give scalars differing by at most $C\rho^\eta$ at the
smaller cutoff $\rho$, choosing the same $|t|^{1/50}$
just below it. Summing on geometric scales proves the
existence of $B_2=\lim_{\rho\downarrow0} C_\rho$ with
error $O(\rho^\eta)$, proving (29). This argument uses
only the exact family to identify the scalar. An allowed
remainder changes no conclusion.

The even contribution is (17). The odd correction is
nonpositive and has an intrinsic spectral expression.
For $X$ take a physical translation and parity eigenstate
$\Omega_J$ at the unrestricted minimum, and put $\mu_{o,J}$
equal to the squared matrix elements of $W_o$ out of
that state per cell at excitation energy $\omega$.
Then
$$
 B_2-\Omega_X(Z)+\int {d\mu_e(\omega)\over\omega}
  =-\lim_{\rho\downarrow0}\lim_{J\to\infty}
     \int {1-b(\omega/\rho)^2\over\omega}\,d\mu_{o,J}(\omega)
$$
with the integrand zero at zero and $\mu_e$ from (17)
for $W_e$. This follows by evaluating the commutator
in (30) on $\Omega_J$ as for the even case, now on the
spin ring. The fixed-cutoff local limit follows by (11)
since the free spin ground state has excitation number
density $O(1/J)$. The formula takes the limits in the
displayed order.
## Applying the comparison

Equation (24) now holds for $\theta\ge C p^\sigma$
with $B=C(Jp^{2+\sigma}+\theta/J)$. This gives (21)–(23)
in the asserted ranges by the same temperature and mesh
counts. In (27) the energy term $u^{11/5}$ becomes
$u^{2+\sigma}$. The resulting bound on the mean
quasiparticle density again controls the interval,
dephasing only **after** measuring the excitation energy
in the rotated state. No conservation of parity by the
rotation is needed. The rotation at the two boundaries
has the same estimates as before with the larger cutoff
$\rho\asymp p^{1/50}$. Hence (26) holds with the indicated
scale change.

All estimates are uniform for bounded $V,Z$ on a fixed
range at fixed $X,\eta$. In particular one can substitute
bounded perturbation directions depending on $t$ into
(29). Spectral and thermal limits with varying directions
require the relevant uniformity of the pencil estimates.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
