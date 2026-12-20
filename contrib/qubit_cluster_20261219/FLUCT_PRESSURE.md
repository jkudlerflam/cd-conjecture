# The first correction to the resonant qubit pressure

**[Proved.]** In the symmetric staggered qubit gas take the
thermodynamic limit first. Write
$$
 B=\log(1/\lambda),\quad Z=\sqrt B,\qquad
 u=u_c+\beta\lambda/B,\quad z=w\lambda^2/B,\quad
 \tau=t\lambda^2/B.
$$
These are detuning, chemical potential **above** $2-2u$ and
temperature. For bounded $\beta,w,t$, $t\ge0$, use any of
the four [detuned regimes](DETUNED_BOX.md) with fixed separation
constants. Set
$$
 Q(x)=C_3x^3+2b\beta x^2,\qquad
 P_i=w p_i-Q(p_i),\quad m_i=Q'(p_i)-w,\quad A_i=p_i Q''(p_i).
$$
Use the [branches](FLUCT_CELLS.md) $p_i$ at the actual
parameters. They are the positive maximizing density in
the strict occupied regime, zero on the strict vacuum side
and at $w=0,\beta\ge0$, and **both** local maximizers in
the indicated neighbourhood of attractive coexistence.
With $F$ of [FB1](FLUCT_BAND.md),
$$
 \boxed{\displaystyle
 \frac B{\lambda^3}\Pi_u(z,\tau)
     =\max_i\left(P_i+\frac{F(m_i,A_i,t)}Z\right)+o(1/Z).}       \tag{FC4}
$$
The error is uniform on these sets. In particular this gives
the full first correction at zero and positive scaled temperature.
For a translation-invariant state up to a number phase with
pressure deficit $o(\lambda^3/(BZ))$, every subsequential
density limit $\rho/\lambda$ is a mixture of the limiting
branch densities. Only branches within $o(1/Z)$ of the
**corrected** maximum can carry nonvanishing weight, in
the subsequence sense made precise below.

The correction has dispersion
$\sqrt{(hq^2+m_i)(hq^2+m_i+2A_i)}$ inside the pressure
integral. The argument does not infer the spectrum of a
fixed microscopic chain from this formula.

## One block, all dyadic resolutions

The lower bound is [FB2](FLUCT_BAND.md). For the upper
bound take equilibrium or the near-equilibria specified
above. In the variational argument one can use bulk
limits of arbitrarily long rings as in
[the first-order pressure proof](CRITICAL_HEAT.md).
Averaging the number phase leaves the cost unchanged and
can only increase entropy. Take a subsequence on which all
parameters converge and
$$
    D=\lim Z\big(B\Pi_u/\lambda^3-P\big),\qquad
    d_i=\lim Z(P-P_i),\qquad P=\max_i P_i
$$
exist, allowing $d_i=+\infty$. The first limit is bounded
by [SQ1](ROOT_PRESSURE.md). Also take a limit of the
scaled density.

Fix $R_0\ge1$. Choose dyadic $S$ with
$R_0\le S/Z<2R_0$ and pass to a further subsequence with
$R_\lambda=S/Z\to R$. Apply [FM1–FM2](FLUCT_MODES.md)
and [FC1–FC2](FLUCT_CELLS.md) on the same $SJ$ sites,
$J=\lfloor1/\lambda\rfloor$. Write $\Gamma=\sum_i\gamma_i$
for the limiting excitation state, $a_i$ for the branch
weights, $\sigma_i=\gamma_i/a_i$ when $a_i>0$. Omit
zero-weight branches. All retained $d_i$ are finite.
The weights are fixed by the scaled density limit in
(FC1), **independently of** $R_0$ and further subselection,
since two distinct branches are separated by a fixed gap.

For each fixed dyadic $M>2R$ apply
[FU3](FLUCT_UNIT.md) at $s=S/M$. Multiply by $S$.
The pressure functional after subtraction of $SP$ now
has kinetic cost $h S B D_*/\lambda^3$ and potential
cost $\mathbb E\sum_l V_s(j_l)$, to the one-sided error
given there. The chemical and entropy terms use $J\lambda=1+O(\lambda)$.
The entropy multiplier on the block is $t$ up to $o(1)$.
Decomposing the entropy in (FM1) by the two branches costs
at most $\log 2$ by the mixing inequality. With stars
denoting parameter limits, this gives
$$
 \begin{aligned}
 R D\le \sum_i a_i\left[
      -R d_i+t^*\mathcal S(\sigma_i)
                   -\operatorname{Tr}(\sigma_i H_{i,M})\right]
  + C\log(2+R)+C R(\sqrt{R/M}+(R/M)^2),\\
 H_{i,M}=h\mathcal K_R + m_i^*\mathcal N+
     \tfrac{A_i^*}2\left(\sum_{v\in\mathcal B_M}X(v)^2-M\right).
 \end{aligned}                                                  \tag{FC5}
$$
All tests use the **same** $\sigma_i$ at fixed $R$ for
every $M$. The constants outside the sum are independent of
$R_0$ and $M$.

## Removing the resolution cutoff

For each such state let $e_j$ be the positive Neumann
cosines, $n_j=\langle b^\dagger(e_j)b(e_j)\rangle$.
By (FM2), $\sum j^2 n_j<\infty$ at fixed $R$, hence
$\sum\sqrt{n_j}<\infty$. Let $P_M$ be the real one-body
projection onto the step contrasts. Then
$$
 \lim_{M\to\infty}
 \left(\sum_{v\in\mathcal B_M}\langle X(v)^2\rangle-M\right)
       = -1+\sum_{j\ge1}(\langle X(e_j)^2\rangle-1).
$$
The number terms converge by increasing projections.
For the anomalous terms, the sum of $\langle b(v)^2\rangle$
equals $\sum_j\langle b(P_M e_j)b(e_j)\rangle$ by expansion
in the real basis. Its summands are bounded by
$\sqrt{1+\langle\mathcal N\rangle}\sqrt{n_j}$
by Cauchy-Schwarz, which justifies the expansion and
dominated convergence. The extra $-1$ comes from
$\dim P_M=M-1$.

It follows that after $M\to\infty$ the energy expectation
is the sum of the single oscillator energies in
[the trial calculation](FLUCT_BAND.md#optimizing-the-finite-mode-trial)
at $q_j=j\pi/R$, less $A_i^*/2$. Subadditivity bounds
entropy by the sum of the one-mode entropies. This step
with infinitely many modes follows by first taking finitely
many. The remaining entropy tends to zero by comparison
with the weights $\exp(-\sum_{j>k} j^2 N_j)$ on the tail,
using $\sum j^2 n_j<\infty$ and the convergent product
of geometric sums. The oscillator Gibbs inequality applies
mode by mode also at $t^*=0$, using the ground energy.
Thus
$$
 t^*\mathcal S(\sigma_i)-\lim_M\langle H_{i,M}\rangle
    \le A_i^*/2+ R F(m_i^*,A_i^*,t^*).
$$
Here the positive decreasing integrand bounds its
right-endpoint sums on the half-line.

Divide (FC5) by $R$ and send $R_0\to\infty$. We get
$$
 D\le\sum_i a_i\big(F(m_i^*,A_i^*,t^*)-d_i\big)
     \le\max_i\big(F(m_i^*,A_i^*,t^*)-d_i\big)\le D .
$$
The last inequality is the lower bound and continuity
of $F$. Equality proves (FC4) and shows that every
$a_i>0$ attains this last maximum. That is the claimed
selection rule. Since the argument works on all such
subsequences it also proves the stated uniformity.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
