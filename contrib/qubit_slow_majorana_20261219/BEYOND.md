# Staggered qubit order beyond the inverse coupling length

**[Proved.]** For the physical nearest-neighbour qubit chain
$$
 H=\sum_j[X_jY_{j+1}+((2/\pi)g+h)Y_jX_{j+1}+gZ_jZ_{j+1}],
 \quad p=|g|\to0,\quad\lambda=\log(1/p),\quad h=\tau p^2\lambda ,
$$
take $\tau$ in any fixed compact set and any invariant
thermodynamic ground state. Use the positive $d=d_*(\tau)$
of [(14)](DETUNING.md). On $R$ consecutive bonds let
$$
       D_R(x)=\frac1R\sum_{j=x}^{x+R-1}(-1)^jY_jX_{j+1}.
$$
Uniformly in $x$ and $R\ge1$,
$$
 \left\langle (|D_R(x)|-d)^2\right\rangle
      \le C\left(R^{-2/3}+\frac{1+pR}{\lambda}\right).       \tag{187}
$$
Consequently the two signs have equal limiting weights
and asymptotically sharp magnitudes throughout
$$
                       1\ll R\ll \frac{\log(1/p)}p .            \tag{188}
$$
This extends the distance in [(49)](SCALE.md) for
ground states. The earlier qualitative result also
allowed certain approximate minimizers. The new
argument uses the ground-state response, and leaves
spontaneous order at fixed $g$ open.

## Up to the inverse coupling

Use $W,w_*,v$ and $m=p^{7/8}$ of
[(182)](MOMENT.md). The squared block multiplier
$|f_R(v)|^2$ with
$f_R(v)=R^{-1}\sum_{j=0}^{R-1} e^{ijv}$
is at least $1-C\min(1,R^2v^2)$. For $v\le p$ the
resulting loss is at most $C(pR)^2/\lambda$ by
(182). On $p<v\le m/2$ the total mass is bounded by
$C/\lambda$. Therefore
$$
          \langle D_R(x)^2\rangle\ge w_*-C/\lambda
                                      \qquad (R\le1/p).
$$
Insert this in the physical block inequality
[(15)](DETUNING.md) as in (105), using
$w_*=\pi(\tau\langle B_0\rangle-E(\tau))$.
This gives (187) in that range.

## Passing between distant blocks

Take $s$ even of order $\lambda^6$. The square
of the $s$-block multiplier on $v\le m/2$ is
$1-O((sm)^2)$. Thus its second moment is at
least $w_*-O(\lambda^{-2})$ by (182), and at
most $w_*+O(s^{-2/3})$ by (15). It follows that
$$
  \int_{v>m/2}|f_s(v)|^2\,d\nu\le C/\lambda^2,\qquad
      \left\langle (|D_s(x)|-d)^2\right\rangle\le C/\lambda^2.
                                                                    \tag{189}
$$
For $|x-y|\le1/p$ the squared vector difference
of $D_s(x),D_s(y)$ has multiplier
$|f_s(v)|^2 |1-e^{iv(x-y)}|^2$. Its expectation
is $O(1/\lambda)$ by (182) and (189).
Let $S_x$ be the spectral sign of $D_s(x)$, with
either fixed choice at zero. By (189) and the
positive lower bound on $d$, disjoint such blocks
at distance at most $1/p$ between starts obey
$$
                      \Pr(S_x\ne S_y)\le C/\lambda.             \tag{190}
$$
Indeed $S_x,S_y$ commute then, their squared
difference is four times the disagreement projector,
and each $d S_x$ differs from $D_s(x)$ by
$O(1/\lambda)$ in ground-vector norm.

For $r=|x-y|>1/p$, use $\lceil2pr\rceil$ nearly
equal integer steps along the interval. Each
length lies between $1/(3p)-1$ and $1/p$ for
small $p$. In particular all selected blocks are
pairwise disjoint including the bond endpoints.
Their signs have a joint probability distribution.
A union bound on the steps shows that the endpoints
disagree with probability at most $C pr/\lambda$.
This step uses the discrete signs to obtain a
bound **linear** in distance. Returning by (189)
to the block variables gives for all $x,y$
$$
        \|(D_s(x)-D_s(y))\Omega\|^2
                          \le C(1+p|x-y|)/\lambda .             \tag{191}
$$
At short distances the earlier vector estimate
works also for overlapping blocks.

For $R>1/p$ the average of $D_s(x+i)$ over
$0\le i<R$ differs from $D_R(x)$ in operator
norm by $O(s/R)$. The squared norm of the average
applied to $\Omega$ is the mean of the squared
norms minus half the mean of the squared pair
differences. By (189), (191) and the second
moment lower bound preceding (189), this yields
$$
            \langle D_R(x)^2\rangle\ge w_*-C(1+pR)/\lambda.
$$
Here $s/R=O(p\lambda^6)$ is negligible. Apply
(15) once more to prove (187). Finally
$|\langle D_R(x)\rangle|\le1/R$ by translation
invariance, and $d$ is bounded away from zero.
This gives both sign probabilities tending to
one half in (188).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
