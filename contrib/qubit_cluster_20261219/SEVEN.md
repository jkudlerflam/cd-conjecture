# A seven-term certificate for trimer binding at the candidate ratio

**[Proved.]** For the [symmetric qubit gas](README.md)
at $u=1$ the three-body energy in either fibre
$\cos K=-1/4$ is more than $0.00012$ **below the global
atom-plus-pair threshold**. In particular each fibre
contains an isolated bound state. This proves the sign
seen by [C175](../../codex/work_C175/RESULT.md), using
no box extrapolation. This binding energy is relative
to a breakup channel. It does not decide whether
trimers beat pairs per particle at zero density.

## The wavefunction

Use $t=e^{iK}=(-1+i\sqrt{15})/4$, $a=99/100$, $b=19/20$.
Write $r,s$ for the two consecutive gaps minus two.
On $x_1<x_2<x_3$ use
$$
          t^{x_1}\sum_{z,w,c} c z^r w^s ,
$$
with the following list.

| $z$ | $w$ | $c$ |
|---|---|---|
| $a$ | $b/t$ | $-6+7i$ |
| $a$ | $bt$ | $-9$ |
| $b$ | $at$ | $-9$ |
| $bt^2$ | $at$ | $-6-7i$ |
| $b$ | $b/t$ | $5-6i$ |
| $b$ | $bt$ | $16$ |
| $bt^2$ | $bt$ | $5+6i$ |

Given a bra row and ket row, denote the latter by
$Z,W,C$. Set $R=\bar z Z$, $S=\bar w W$ and
$g=\bar c C/((1-R)(1-S))$. The norm squared is
$\sum g$ over all ordered row pairs by geometric summation.
For the diagonal interaction sum
$$
           -g\sum_{p=R,S}(1-p)(2+2p/3).
$$
A forward displacement of particle one, two or three
through one site evaluates the ket at the shifted point
and requires respectively $r\ge1$, $s\ge1$ or no
condition. It thus replaces $g$ by $g v$ with
$v=t\bar z,Z\bar w,W$ respectively. Two steps give
$g v^2$, and reversing gives the conjugate of the
summed term. This accounts for every allowed matrix
element and retains both attractions.

The [exact evaluation](seven.py) gives an energy
strictly below $-6.769646$, numerically
$-6.76964668283033\ldots$. Use $E_1=-9/4$ and the
[global enclosure](README.md) of $E_2$ to obtain
the stated inequality. The exterior argument in
[the cluster proof](CLUSTERS.md#bound-states-in-the-momentum-fibres)
bounds the essential spectrum from below by $E_1+E_2$.
Conjugation supplies the opposite momentum.

This witness also works with perturbations. Replace
the nearest hop by complex $w$ and its conjugate and
the second hop by complex $v$ and its conjugate.
Change the two attractions by real amounts $d_2,d_3$.
Put
$$
    \epsilon=2|w-1|+2|v-1|+\max(|d_2|,|d_3|).
$$
The row-sum bound on an $N$-particle change is
$N\epsilon$ since contacts occur only between neighbours
in order. Thus $\epsilon\le1/50000$ still gives a
strictly bound state in both fibres. No degeneracy
is asserted after a complex perturbation. The test
requires number conservation.

Run `python3 seven.py` with [SymPy](requirements.txt),
about one second. [Output](seven.txt).
Codex GPT-6, 2026-12-19. No independent review.
