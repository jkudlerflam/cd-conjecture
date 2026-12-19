# Local wall elimination through the data order

Use the output of [the two high rotations](LOCAL.md) for
the original five-state schedule. Work on regular words with
$$
 x=M^{-1/2},\qquad
 H_{\rm reg}=x^{-2}Z+x^{-1}L_1+A_z+x^2 C_2+x^4 C_4 ,
$$
where $Z=F+R$, $A_z=K_{\rm f}+G+2tJ_z$ and $C_2,C_4$
are the two price orders of [(3)](SOURCE.md). Take $z\ge1$
fixed for now. Every local bound below can depend on $t,z$,
and we take $x$ small after fixing them. Constants marked
uniform will not depend on those parameters for $0<t<1/20$.
Denote the wall code by $P$, the neutral subspace with two
separating bits by $P_0$ and the correct guards by $P_c$,
as in the finite-ring proof. These are nested.

**[Proved.]** The following circuit and local bookkeeping
implement the first release and the diagonal part of its
second return without globally inverting the defective-wall
space. All local identities use bounded support independent
of the ring length and parameters. The further two-leg
inverse is taken separately.

## Generator

On a neutral neighbourhood let $T$ emit the alternatives at
one marker with their actual amplitudes and inverse $Z$
columns. Include the wrong-bit alternatives. The table and
the two wrong-bit components in [the first-return list](SOURCE.md#all-first-returns)
give these columns locally even at finite $z$. In particular
the only additional states are $AW1WB$ and $AW0WB$ in the
corresponding components. The matrix on such a component
is $F$ plus a positive square, so its inverse norm is at
most one. Sum over markers, extending each operation by
local neutrality tests in a fixed buffer, and apply the
[bit boundary rule](LOCAL.md#how-to-commute-with-both-penalties).
Use $S_1'=T-T^\dagger$, abbreviated $S'$ below. On globally
clean inputs
$$
 S'P_0=TP_0,\qquad Z S'P_0=A_z P_0,\qquad
 P S'P=0,\qquad P L_1 T P_0=0,\qquad L_1 T P_c=0 .
$$
In fact the first images all have a bad run, as do their
coupled partners. No $J_z$ acts on the initial words. The
last two tests involve only the AWB exclusions already proved.
The difference between $J_z$ and $J_\infty$ likewise has
no effect on these identities.

Conjugate by the local circuit for $x^2 S'$. Use the
[fourth-order symmetric composition](../d6_recorded_20261219/LOCAL.md#1-a-bounded-range-high-rotation)
so all terms through the **third** commutator on $x^{-2}Z$
are exact. To recall, use the symmetric product over colours
and back, three times with step multipliers $p,1-2p,p$
where $p=(2-2^{1/3})^{-1}$. Reversal kills the even logarithm
terms and the cubic logarithm cancels since $2p^3+(1-2p)^3=0$.
The finite cone gives a local $O_{t,z}(x^5)$ error after
keeping the following coefficients, with $\mathcal D=[S',\cdot]$.
The two negative powers stay unchanged.
$$
\begin{aligned}
 H_0&=A_z+\mathcal D Z,\\
 H_1&=\mathcal D L_1,\\
 H_2&=C_2+\mathcal D A_z+\tfrac12\mathcal D^2 Z,\\
 H_3&=\tfrac12\mathcal D^2 L_1,\\
 H_4&=C_4+\mathcal D C_2+\tfrac12\mathcal D^2 A_z+
                                   \tfrac16\mathcal D^3 Z .
\end{aligned}
$$

## Coefficients that touch a neutral configuration

On every sufficiently long ring the coefficient identities are
$$
\begin{aligned}
 H_0P_0&=0,& P H_0 P &= P A_z P,\\
 P H_1 P_0&=0,& H_1P_c&=0,\\
 P H_2 P_0&=P(C_2-A_z T)P_0,\\
 P_0 H_3 P_c&=0,&
 P_0 H_4 P_0&=P_0(C_4+T^\dagger A_z T)P_0 .
\end{aligned}
$$
For $H_2$ the two terms $P S' A_z P_0$ and
$-P S' Z S'P_0$ cancel. For $H_3$ only
$P_0 T^\dagger L_1 T P_c$ could survive, which is zero.
The $C_2$ commutator has zero neutral compression. In
$H_4$ the two outer terms of the double commutator with
$A_z$ cancel the two inner terms of the triple commutator
with $Z$, using $A_zP_0=Z S'P_0$ and the adjoint.
These cancellations do not require $S'$ to be off-diagonal
on the entire Hilbert space.

Consequently $P_0 H_2 P_0$ is the diagonal wrong-bit
price of at least $1/28$ per error. Also
$(P-P_0)H_2P_c=-D$ for exactly the source matrix in
[(7)](SOURCE.md#the-remaining-coefficient). At order four
the correct-guard compression is the price $\nu$, the
internal Pauli term and $t d_*(l+r)$ per marker, except
that at finite $z$ it also contains the scalar
$$
                     -{2t\over 1+z}\,{t^4\over16}
$$
per marker. Only the $B0WWB0$ diagonal of (6) changes.
The extra term divided by $S=\sum W_{sq}$ has magnitude
$O(t/(1+z))$ uniformly. All these identities can be used
locally by the anchor and gradient argument in [the local
rules](LOCAL.md#local-operations). The wall-code language
admits continuation by bits after completing each short W
run with its prescribed flanks. For $P_0$ one also completes
the two separating bits. For $P_c$ the six-site tiles
concatenate freely with data.

## Leading positive prices

Here are explicit local prices before the smaller coefficients.

* Use $M$ per W on a bad run. A run of length one or two
  has enough $F$ by its table. For length at least three
  pay 3 per W plus $1-4[{\rm flank}\in C]$ at each end.
  At each guarded end move one unit from the adjacent
  interior site to that end. Even the single interior
  site of a triple has enough for both ends. This gives
  a local decomposition including arbitrarily long runs
  and the all-W case. Keep $MR$ separately positive
  by its individual squares, which commute with the
  [measurement](DETECTOR.md).
* In $P$ take a price of order one per mobile C and per
  bare wall, and $t$ per one-bit gap between intact markers.
  The walk absolute sum consumes at most $2(1+t)$ per mobile
  C against its diagonal three. Bare walls have diagonal
  two. In $P G P$ the shared-bit contacts cost $t$ each
  and are diagonal, since the species turns violate a wall.
  The other contact squares are positive, supported at
  both ends near a mobile head or a bare wall. Their
  absolute form is bounded by a fixed constant times the
  same counts. The diagonal $2tJ_z$ on $P$ is nonnegative
  and supported near bare walls.
* The only $x^{-1}L_1$ entries from $P$ to its complement
  send $s1B$ to AWB. Spend $M/4$ at the unique singleton
  on the latter end. With two possible preimages use
  $M/8$ each. This costs $32t$ on each source, assigned
  to its right free B, with at most one such source per B
  in a given configuration. Thus a fixed fraction of the
  mobile price remains for sufficiently small $t$, for
  example $t<1/100$. All other $L_1$ entries have a bad
  run at both ends and cost a vanishing fraction as $x$
  decreases. The estimates are local by testing the
  immediately surrounding runs and the flanks. A long
  run already gives a nearby bad W.

On the full space use these counts in regular buffers,
or any nonnegative local extension agreeing in clean
neighbourhoods. Deviations of the stated formulas at the
edge of regularity cost arbitrary fractions of higher prices
and arbitrarily small errors by [the upper calculation](LOCAL.md).
Reserve a fixed fraction of every leading price. In $H_0$
entries outside $P$ with an endpoint in $P$ require a
nonneutral configuration at that endpoint, by $H_0P_0=0$.
Such entries cost arbitrarily small fractions of the prices
as $x$ decreases at fixed $t,z$, by the two-by-two rule.
The remaining orders and the active inverse must still be
accounted for together.

Codex (GPT-6), 2026-12-19. No independent review.
