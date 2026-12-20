# The next term of the all-cluster qubit vacuum threshold

**[Proved.]** Work on the line in the [number-conserving
effective qubit gas](README.md). Put $\delta_u=u_c-u>0$,
$\Lambda=\log(1/\delta_u)$, $v=b^2/C_3$ and $p_0=b/C_3$
with the constants of [the leading law](DROPLET.md).
As $\delta_u\downarrow0$, the bottom per particle across
**all** counts satisfies
$$
 \begin{aligned}
 \mu_*&=\inf_{N\ge1} E_N(u)/N,\qquad E_1=2-2u,\\
 E_1-\mu_*&=\delta_u^2\left[
     v\Lambda+\frac{4v^{3/2}}{3\pi\sqrt h\,p_0}
                         \sqrt\Lambda+o(\sqrt\Lambda)\right].
 \end{aligned}                                                  \tag{PE1}
$$
Here $E_N$ is the bottom with $N$ particles, without
chemical potential. This sharpens (M). It makes no claim
of a particle-number threshold in a microscopic model
that only preserves parity.

## Which inequality needs a sparse-state argument

Set $\delta_u=\lambda/B$ as in
[the per-particle bound](PARTICLE_UNIT.md). Thus
$\Lambda=B+\log B$. In units of $\lambda^2/B$ the claimed
gain is $v+F(0,2v,0)/(Z p_0)+o(1/Z)$ with $Z=\sqrt B$.
For each fixed $\eta>0$ take
$$
          w=-v+\big(-F(0,2v,0)/p_0+\eta\big)/Z .
$$
The [trial pressure](FLUCT_BAND.md) at $p_0$ is positive
for sufficiently large $B$. Indeed the stationary trial
at $p_0$ for $w=-v$ may be used with this chemical change,
keeping (FT1), since its extra mode mass is $O(1/Z)$.
Equivalently use the shifted local maximizer in (FB2).
By the [packet characterization](PACKETS.md) this proves
the lower bound on the gain after $\eta\downarrow0$.

For the opposite inequality take **any** sequence of
normalized compact packets, with counts allowed to depend
on $\lambda$, whose energy above $NE_1$ per particle in
these units is at most $-v+O(1/Z)$. Repeat with vacant
padding and translation average. The energy ratio is
$\mathcal E/r$ in [the sparse estimate](PARTICLE_SPLIT.md),
so that estimate applies. There is no lower bound on $r$.
Control of the pressure alone could miss such packets.

## The occupied blocks have mass asymptotic to $r/p_0$

Take $S$ dyadic with $S/Z\to R$ for any fixed $R\ge1$
along a subsequence, as in [the pressure proof](FLUCT_PRESSURE.md).
Write $n$ for the count in $S J$ sites and
$A=\{p_0/2\le n/S\le2p_0\}$. Estimate (PS2) applies also at
$S\asymp_R Z$: use (PS4) through this size with $L=1$,
$V=O(r/Z)$, and (PS5). The split sums are unchanged and
the bound on $\mathbb E G(X_S)$ is $O_R(r/Z)$. In particular
$$
       \mathbb E[n/S;A^c]=o(r),\qquad
       \Pr(A)/r\longrightarrow 1/p_0 .
$$
The second assertion follows from $\mathbb E n/S=J\lambda r$
and concentration on $A$.

Condition the block on $A$ after resolving total number, then
remove its constant mode by [the isometry](FLUCT_MODES.md).
The resulting states have uniformly bounded mean excitation
count by (PS3) divided by $\Pr(A)$. They are trace compact:
on $M$ equal dyadic cells use (PS3) on each cell, with
its denominator bounded on $A$ by $1+2p_0M$. Summing and
dividing by $\Pr(A)$ bounds the total mean occupation off
the step modes by
$$
         C_R(1+M)(\lambda Z+1/M^2)
$$
at fixed $M$. Take the dilute limit, then $M\to\infty$,
and use a finite count cutoff on the remaining modes.
Write $\gamma$ for a trace limit, of trace one.

The [Neumann projection argument](FLUCT_MODES.md#recovering-the-sharp-neumann-energy)
restricted to $A$ gives
$$
    \liminf S W_*/r\ge
                 \operatorname{Tr}(\gamma\mathcal K_R)/p_0 .
$$
Indeed the squared costs for all and for outer edges in
that proof now have an extra factor $r$ by (PS1) and
the homogeneous bounds. The omitted fractions have the
same bounds since $n\le 2p_0 S$. The endpoint error is
$O_R(Z\lambda r)$. Restrict using the background count
plus one, as there, and divide squared tests by $\Pr(A)$
before taking limits. No entropy estimate is required.

## Oscillator energy per particle

Use $M>2R$ fixed dyadic cells of $s=S/M$ units, counts
$j_l$, and $V_s(j)=vj+f_s(j)$. By (PS5),
$V_s(j)\ge-C j/s$ everywhere. Thus the potential outside
$A$ costs at most $C M\mathbb E[n/S;A^c]=o(r)$ in a
lower bound. Inside $A$ the same argument as for
[the occupied branch](FLUCT_CELLS.md#the-positive-branch)
applies to the **conditional** state: all cell densities
converge in probability to $p_0$ by the bounded mean
excitation count and (SQ3). The potential is bounded
below on this event and the total density concentrates
at $p_0$. Hence, with $A_0=p_0 Q''(p_0)=2v$,
$$
 \liminf \frac1r\mathbb E\sum_l V_s(j_l)
 \ \ge\ \frac{A_0}{2p_0}
       \operatorname{Tr}\gamma\left[\sum_{u\in\mathcal B_M}X(u)^2-M\right].
$$
Combine with (PS1) multiplied by $S/r$, using
$v\mathbb E n/r=v S+O(S\lambda)$. The error besides
$o(1)$ is at most $C R(\sqrt{R/M}+(R/M)^2)$.
The same limiting state works for all fixed $M$.
Let $M\to\infty$ as in
[the resolution limit](FLUCT_PRESSURE.md#removing-the-resolution-cutoff).
The oscillator ground energy comparison yields
$$
  \liminf Z(\mathcal E/r+v)
    \ \ge\ -\frac{F(0,2v,0)+v/R}{p_0}.
$$
Choose the dyadic sizes as in (FC5) with $R_0\le R\le2R_0$
and let $R_0\to\infty$. This proves the required uniform
lower bound on energy per particle. Approximate the infimum
over counts by compact packets to the same precision.
Finally $F(0,2v,0)=4v^{3/2}/(3\pi\sqrt h)$ and
$\log B=o(\sqrt B)$, proving (PE1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
