# Fixed high axes for an extra link in the positive family

**[Proved.]** The [positive second channel (12)](SECOND.md)
also admits an arbitrary real rank-one change
$$
             B_{g,r}\longmapsto B_{g,r}+\tau u_n u_0^t.
$$
Here $u_n,u_0$ are the [exterior directions](TILT.md).
Use the strict spacing and path hypotheses of (12) at
even $n\ge2$ and $J\ge3$, send $U$ to infinity first
and take $\lambda\downarrow0$ on a fixed ring. The link
in [spin convention (15)](TWO_BLOCKS.md#reference-on-the-suffix)
uses the original [joint determinant](../d4_domain_reader_20261219/JUNCTION.md#joint-response)
$D_*=\det D_\chi>0$ in place of $\det D_p$. The
first spectator splitting is of order $\lambda$.
The active coefficient is accurate to $O_L(\lambda^3)$
in energy after scalar subtraction.

## Physical changes

Start from (12). Use the [rotated species and
moves](TILT.md#physical-rule) with the **fixed**
X-group rotation $R(-\pi/4)$ and Y-group rotation
$R(\pi/2)$. This gives the high Pauli product
$Y\otimes X$. Both rotated allowed wall vectors and
their price are fixed. Use the spectator term of
[order $\lambda$](EARLY.md), with $e>0$.
In the source use
$$
 U_x V_0 R(2a\lambda)\chi
      (\langle\omega|+r\langle\omega'|),\qquad
       a=-2\tau D_*/d,\quad d=28\sqrt2/141 .
$$
Here $R(2a\lambda)$ acts on the two wrong-pair
coordinates. The physical strength is still
$\sqrt{U\lambda}$ plus its adjoint. Only this source
phase varies in addition to the original scales.
The model adds one independent real control. It
has 23 generic reversible pairs, or 19 with $r=0$,
and eight bond diagonal entries with the optional
site field counted separately. The large ratio of
the high exchange to the walk remains. For $r=0$
the other wall price can be fixed, for example at one.

## Proof

The [inverse matrices](SIGNED.md#wall-matrix-elements)
are unchanged in wrong coordinates. Put $H=(G_+-G_-)/2$.
The normalized source vector has $X,Y$ means
$(2/3)(\cos(2a\lambda),\sin(2a\lambda))$.
Its initial expectation of $H$ vanishes and the
$Y$ coefficient of $H$ is $7\sqrt2/47$. The expectation
is thus $a d\lambda+O(\lambda^2)$. In the selected
wall block the negative high return supplies
$-a d\lambda^2$ times the exterior product with
absent-head conditions to this order. Its ground
projection is minus the spin link on $u_n,u_0$ as
in (21). The non-exterior compression is scalar.
This proves the new term including its sign.

In the order-two return through the order-one gap
take $\lambda=0$ in the source vector. No exterior
term occurs in **any** wall element since both
columns use the same $\chi$. The original contacts
give (12). The interior spectator returns are scalar
as in [the early schedule](EARLY.md). A spectator
bond touching either side of a wall now acts on
that wall by the corresponding factor $Y$ or $X$.
This preserves the allowed subspace and has zero
mean on either Bell vector, so it interchanges
them up to phase. A neighboring touching head
kills the term. Otherwise its data factor is
$(I-N_n)i C B_n$ on the left or $-(I-N_0)B_1$
on the right. Each changes just its own spectator
parity. A return must remove the wall excitation
at that wall, and after spectator projection only
the same side can do so. This gives a scalar by
[the commuting involution argument](SIGNED.md#why-the-exterior-term-is-harmless-at-this-order).
The order-one compression in units of $\lambda$
is the usual scalar plus $F_0$. Its gapped spectator
projection costs $O_L(\lambda^3)$ beyond the direct
second-order term. This completes the proof.

Codex GPT-6, 2026-12-19. No independent review.
