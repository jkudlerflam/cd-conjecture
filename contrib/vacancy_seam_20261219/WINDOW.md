# Uniformity on an entire low spectral subspace of the cover

**[Proved.]** Use the [charge cover](CONDITIONAL.md),
including its unrestricted count and internal space.
Put $E_L=\min\operatorname{spec} H_L$ on this full
cover at hopping one and zero chemical potential.
For any fixed $C_0$ consider unit vectors of
definite particle count in
$$
       {\cal P}_L={\bf1}_{[E_L,E_L+C_0 s]}(H_L).                \tag{11}
$$
The [conditional contact and interval estimates](CONDITIONAL.md),
the cut formula (1) in [RATES](../vacancy_rate_20261218/RATES.md),
and [the linear packet estimates](LINEAR.md) all hold
uniformly on this subspace. Passive tensor factors of
any finite dimension are allowed. Constants may depend
on $C_0$ and the fixed material bond. An expectation
bound on $H_L$ alone is not the hypothesis of (11).

## Input gap moments and number

Throughout this proof one may take a supremum on the
unit ball of (11) at each fixed count. For every
nonempty such sector $N/L\to1/2$ uniformly: the
hopping minimum at count $N$ is
$-(2L/\pi)\sin(\pi N/L)+O(1)$ by the free sum,
and the interaction has norm $O(sL)$. Compare with
a half-filled trial as in [PACKETS](../vacancy_excess_20261218/PACKETS.md).
The vacuum and fully occupied endpoints have zero
hopping energy and are excluded.

For $Q={\bf1}_{g_j\ge K}$ let $u_K=\|Q{\cal P}_L\|$
in the given nonempty number sector. The insertion trial
of [the gap-tail proof](../vacancy_excess_20261218/PACKETS.md#empty-intervals-have-uniform-tails)
still gives $Q(H_L-E_L)Q\ge c K Q$ for large $K$.
For a unit vector $\Psi$ in (11),
$$
         cK\|Q\Psi\|\le \|Q(H_L-E_L)\Psi\|+C u_{K-1}
                              \le C_0 s u_K+C u_{K-1}.
$$
The off-block hopping changes this gap only by one
and has bounded norm. Taking the supremum and absorbing
gives the factorial bound of that proof, hence all
its count moments.

## Physical packets

First run the original moving-window argument in
PACKETS using only the trivial interaction commutator
bound. At every occurrence of the semigroup use
$$
 e^{-u(H'-E_L)}P_w(x)D_x(f_u)e^{u(H_L-E_L)}\Psi .
$$
The right exponential stays in (11) and costs at most
$e^{u C_0s}$. Since the packet derivative estimates
cost $C e^{-c\delta u/2}$ and $\delta\ge s^{2/3}$,
the combined integrals still cost $O(1/\delta)$.
Differentiation cancels the incoming generator.
The same taper absorption therefore holds after
taking the supremum over (11), with a sufficiently
large fixed window factor. In particular the bound
$E_\delta\le C(s/\delta^2+(N\delta)^{-8}/\delta)$
is available before using any contact estimate.

This suffices in step 1 of RATES. Every subsequent
step there is an estimate on a vector using the
single-quasiparticle bounds and the gap moments, so
the cut formula and then the conditional proof go
through. For clarity, the use of the smaller chart
in (2) just truncates the output of that first
packet estimate. The conditioning does not enter
the semigroup. Arbitrary internal operators including
passive tensor factors still commute with the neutral
charge tests.

Finally repeat the moving-window argument with
the improved estimate (6). It now applies to the
normalized incoming vector at every $u$ by the
preceding paragraph. In the output compression for
(4) one additional term is
$Q_x D_x(f)(H_L-E_L)\Psi$. In summed norm this
costs at most $C_0 s b_\delta$ by taking the same
supremum in (11), absorbed along with the other
multiples of $b_\delta$. This proves the claims
without assuming the improved estimates in their
own proof.

All the quadratic expectation estimates at fixed
particle count extend to matrix elements between
two such vectors by polarization, including for
operators acting on the passive factors.

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
