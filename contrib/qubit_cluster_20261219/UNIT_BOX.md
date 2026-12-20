# Factorial energy bounds at one scaled unit

**[Proved.]** Use the [nested moment hypotheses (IM2)](INTERIOR.md).
Write $J=J_1$, $N=N_1$, $A=B^{1/3}$, $K=\lceil\log B\rceil$
and $(n)_j=n(n-1)\cdots(n-j+1)$. Let $H=\lceil C_0 K\rceil$
with any fixed $C_0>0$. At this length
$$
 \begin{aligned}
   d/(2b\lambda^2)&=\mathbb E(N)_2+O(1/A),\\
   Bm/\lambda^3 &\ge C_3\mathbb E[(N)_3; N\le H]
                       +c_*\mathbb E[N^3; N>H]-O(1/A).         \tag{FU1}
 \end{aligned}
$$
Here $c_*>0$ is absolute, in particular independent of $C_0$.
The implicit error constants may depend on $C_0$.
The cutoff is on the **count**, not on the distances in the
energy. The main point in the second estimate is to use a
radius depending on the spectator configuration.

## The pair term

Use [the pair argument](BOX_PAIRS.md) at separation scale
$S=\lfloor J/A\rfloor$. In (BP2) its errors are
$O(Sm+\sqrt{Sm u_0}+S\log(e_{\rm nat}S)m+r^{S-2}u_0)
=O(\lambda^2/A)$, since $Sm=O(\lambda^2/(AB))$.
Let $Q$ be the same count of consecutive pairs at
separations $S,\ldots,2S-1$. Then
$$
        A\,\mathbb E Q=d/(2b\lambda^2)+O(1/A),
$$
including the end loss $2S/J$, the contact identity (7)
and the rounding in $S,J$.

Project onto the normalized constant mode in the $J$ sites
as in [the cubic box proof](BOX.md#a-cubic-lower-bound-on-one-box).
At count $n$ let $p_n$ be the probability, $\delta_n$
the squared projection error and $p_n-\delta_n$ the projected
weight. Write $\delta=\sum\delta_n=O(1/B)$ by [the mode bound](GROWING.md).
On the normalized projected state at count $n$, the expected
$Q$, extended by zero on illegal words, equals
$$
     (n)_2 S/J + O\big((S/J)n^2(nS/J+n^2/J)\big)
$$
by the independent-site comparison in (BP2)'s proof.
It is also at most $(n)_2 S/J$, so the error for $n>A$
can simply be bounded by this leading term.
Using $\mathbb E N^3=O(1)$ from (IM1), the averaged error
is $O(A^{-2})$. Replacing the projected weights by $p_n$
in the leading term costs at most
$C A^{-1}\sum n^2\delta_n\le C A^{-1}\delta^{1/3}$ by Hölder.
Finally $Q\le n$ costs $\sum n\delta_n\le C\delta^{2/3}$
on the squared error alone. Its cross term with the projected
vector is bounded by
$$
     C\sum_n\sqrt{n\delta_n\,p_n n^2/A}
                \le C\sqrt{\delta/A}=O(A^{-2}).
$$
This proves the first assertion.

## Energy allocation for the triple term

Tile by $J$-site boxes. Reserve the interior tags assigned
in [the proof of (IM1)](INTERIOR.md#energy-reserved-for-interior-tags)
to counts $n>H$. These tags pay $c_*\mathbb E[N^3; N>H]$
in the scaled bound since $\log(e_{\rm nat}J)\sim B$.
Every legal interpolation edge below moves a particle inside
a box with count $n\le H$. Its insertion interval either stays
in that box or has no assignment to any box. Thus we use no
reserved cost twice.

Use (BX3)'s multilinear interpolation and wedge of the three
ordered moving particles for $3\le n\le H$, with
$T=B^4$ and angles $A^{-1}<\theta<\pi/3-A^{-1}$.
For fixed allowed spectators in the box let $D(z)$ be the
distance of the triple mean $z$ to the nearest spectator or
box end. Integrate only at $D(z)\ge J/A$ and use
$$
              \eta(z)=D(z)/(40J).
$$
Take inner and outer averages at $[T,2T]$ and
$[\eta(z)J,2\eta(z)J]$ with normalized $r\,dr$.
All spectator sites are padded as in (BX3).
The rank of the moving triple is determined by $z$.
No edge is used by different triples, even with varying radii.
Indeed the two partners are the two closest other particles
to the moving tag by the isolation factor, including at the
unit cube vertices. The three-coordinate interpolation
multiplicity is therefore unchanged. All retained differences
are at least a constant times $T/A$ away from either end of
the insertion interval. As in (BX3), (8) gives the radial
coefficient up to $O(1/A)$ relative error. The exponential
tails in $T/A$ dominate all box factors. The radial logarithm
is at most $B+O(1)$. The unreserved energy thus contributes
at least
$$
   h\sqrt3(1-O(1/A)) J^2\|A_{\rm out}-A_{\rm in}\|^2-o(1/A)
$$
in the scaled units, with the same measure $dz\,d\theta$
and sums over spectators and counts as in (BX3).
Here $h=u_c-4$. The factor $(J\lambda)^{-3}$ differs
from one by $O(\lambda)$. The squared inner norm times $J^2$
is $O(J^3m\log T)=O(\log B/B)$ by (15).
This last **error bound** may use the full critical energy.

## Comparing the outer values

Let $A_0$ be the constant-mode amplitude at the given count.
On legal ordered positions the amplitude is
$\sqrt{n!/J^n}\,v_n$ with $\|v_n\|^2=p_n-\delta_n$.
Use the inequality
$$
 \|A_{\rm out}-A_{\rm in}\|^2\ge
 \|A_0\|^2+2\operatorname{Re}
     \langle A_0,A_{\rm out}-A_0-A_{\rm in}\rangle .
$$
The constant term satisfies
$$
 J^2\|A_0\|^2=\frac\pi3\mathbb E[(N)_3;N\le H]+O(1/A).
$$
Indeed the spectator volume loss is $O(n^2/J)$, the excluded
fraction of $z$ is $O(n/A)$ and the angular loss is $O(1/A)$.
These costs use (IM2) up to the fourth power. Weight replacement
costs $O(H^3\delta)$. The inner cross term now costs
$O(\sqrt{\log B/B})=O(1/A)$.

For the outer cross term keep the radius in the norm estimates.
At count $n$ Jensen interpolation as in (BX3) gives
$$
   J^2\|\eta(A_{\rm out}-A_0)\|_n^2\le C n\delta_n .
$$
Indeed $\eta^2$ cancels the normalization by the area of
the outer annulus after the factor $J^2$. Each cube value
can participate in at most $n$ consecutive triples, each
with bounded interpolation multiplicity. On the other side,
for every fixed spectator choice,
$$
         J^{-1}\int_{D\ge J/A}\eta(z)^{-2} dz\le C n A
$$
by integrating inverse squared distance from each of the
at most $n$ obstacles. Thus $J^2\|A_0/\eta\|_n^2\le C n^4 A p_n$.
Cauchy-Schwarz gives the total scaled outer cross error
$$
       C\sum_{n\le H}\sqrt{n^5 A p_n\delta_n}
              \le C\sqrt{A\delta}=O(1/A)
$$
using (IM2) at power five. Since $h\sqrt3\pi/3=C_3$,
this proves the second bound of (FU1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
