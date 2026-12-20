# A unit interval estimate with a square-root logarithmic error

**[Proved.]** Take the [detuned regimes](DETUNED_BOX.md)
with scaled deficit $O(1/Z)$, where $B=\log(1/\lambda)$
and $Z=\sqrt B$. Use the [weighted estimate (WT1)](WEIGHTED.md),
in particular its far cost $W_Z$ and cutoff $J_1/Z$.
Use $K=\lceil\log B\rceil$ and the same function $f$ of
integer count as in [the split argument](SPLIT_BOX.md#the-function-to-refine).
There exist fixed $\kappa,c>0$ and a large fixed $C_0$
such that, writing $N=N_1$ on $J=J_1$ sites,
$$
 Bm/\lambda^3+\beta d/\lambda^2
 \ \ge\ \mathbb E f(N)+\kappa W_Z+c M_3-O(1/Z),\qquad
 M_3=\mathbb E[N^3;N>C_0K].                                   \tag{SU1}
$$
Also $M_3=O(B^{-1/3})$ from the previous scale. These two
statements will be used separately.

## A tail from the cube-root bound

Take $C_0$ large enough that the truncated cubic part of
$f(n)$ on $n>C_0K$ costs at most half the reserved high-count
coefficient times $n^3$. Indeed it is at most $3 C_3 K n^2$.
In [the earlier unit comparison](UNIT_BOX.md) with [the
reserve](RESERVE.md) leave that remaining half on the right
as an extra $c M_3$. The argument from (DS3) to (DS1)
can keep this term unchanged, since it refines only the
expectation of $f$. The [pressure comparison at the largest
dyadic size](CUBE_ROOT.md#closing-the-estimate) now gives
$M_3\le C B^{-1/3}$ using its original deficit tolerance.
This tail bound holds for any larger fixed $C_0$ as well.

## The triple term

Repeat [the unit triple estimate](UNIT_BOX.md#energy-allocation-for-the-triple-term)
with $Z$ in place of $A$, stopping at $n\le C_0K$.
Subtract $\kappa_1 W_Z$ by [the far-gradient argument](RESERVE.md#the-cost-of-reserving-far-differences).
The logarithm of the extra radial range with half coefficient
is $O(\log Z)$ and the transverse separation $B^4/Z$ still
suffices. The coefficient on $M_3$ is absolute and may be
chosen the same as for the earlier reserve by fixing a small
enough $\kappa_1>0$ simultaneously. The angular and spectator
losses are $O(1/Z)$ using (IM2), and the inner error is
$O(\sqrt{\log B/B})$ if estimated as in (FU1).
We first remove the square root of the logarithm in this
last error.

Define $W_i$ in the same units as $W_Z$ using the squared
internal differences of $G$ from (18) within $B^6$ edges of
either insertion end, plus the anchor masses at insertion
parameter two. This includes every edge and anchor in the
[local exclusion proof](EXCLUSION.md#a-local-three-particle-inequality)
for triples of span at most $6B^4$. Indeed those cubes keep
all three particles within $O(B^4)$ of one another, so a moving
tag has a neighbour this close. Hence the squared inner norm
times $J^2$ is at most $C W_i\log B/B$ by that local proof
and the inner annulus normalization.

We can subtract a fixed small $\kappa_2 W_i$ together with
$\kappa_1 W_Z$. Here are the energy details.

* On intervals not needed for sharp radial estimates, including
  all assigned high-count intervals, leave half the cost by
  (18) and the anchor bound.
* On a radial interval write $l$ for the insertion parameter.
  If $l\le 3B^6$ keep half the energy by the same argument
  and use (8) with a reduced coefficient. Otherwise (18)'s
  [profile proof](EXCLUSION.md#local-comparison-after-removing-the-pair-profiles)
  on the first $b_0=\lceil B^6\rceil+2$ edges gives
  $$
    \sum_{2\le j\le b_0}|\nabla G_j|^2
       \le C\sum_{j\le b_0}|z_j|^2+
                    C l r^{2(l-b_0)} U .
  $$
  Indeed telescope from the left using only that prefix of
  the residual $z$. The other profile contributes at most
  $C r^{l-b_0}\sqrt U$ at each step, with $r<1$ of (6).
  For the term multiplying $G_{j-1}$ use the same left
  telescope to bound it by $C(\sqrt U+\sqrt j\,\|z_{\rm prefix}\|)$.
  The exponential factor on this term absorbs the polynomial
  in $j$. The right prefix has the reflected bound. Thus (8)
  pays the reservation with its residual coefficients on these
  prefixes and its $r^l U$ term. The far edges lie outside
  both prefixes.
* The reduced coefficient, say $h/3$, suffices up to radial
  distance $B^7$. Indeed above it all retained edges are
  farther than $b_0$ from either insertion end by the angular
  cutoff $1/Z$ and the isolation condition. Between $B^7$
  and $J/(10Z)$ keep $h-O(1/Z)$. Above that use $h/3$
  for the far reservation. The two regions at reduced
  coefficient add only $O(\log B)$ to the inverse-coefficient
  integral. As before, exponentially small profile errors
  are negligible.

The inner cross error $C\sqrt{W_i\log B/B}$ now consumes
at most the reserved $\kappa_2 W_i$ plus $O(\log B/B)$.
For the outer comparison set $V=W_Z+1/Z$. With $\delta_n$
the squared projection errors at count $n$, (WT1) gives
$$
           \sum_n\frac{\delta_n}{1+n}\le C V/B .
$$
In the [weighted outer cross term](UNIT_BOX.md#comparing-the-outer-values)
the error is therefore at most
$$
   C\sum_{n\le C_0K}\sqrt{n^5 Z p_n\delta_n}
          \le C\sqrt{Z V/B}
          \le \xi W_Z+C_\xi/Z
$$
for any fixed $\xi>0$, using (IM2) at power six and $Z^2=B$.
The term replacing projected probabilities still costs
$O(K^3/B)$ by the unweighted bound. This proves the needed
triple estimate with a positive far reserve and an absolute
high-count coefficient.

## The signed pair term

We show for every fixed $\xi>0$ that
$$
 \left|d/(2b\lambda^2)-\mathbb E(N)_2\right|
           \le \xi(W_Z+M_3)+C_\xi/Z .                            \tag{SU2}
$$
Repeat [the unit pair comparison](UNIT_BOX.md#the-pair-term)
at $S=\lfloor L J/Z\rfloor$ with a large fixed $L$.
Now $(Z/L)\mathbb E Q=d/(2b\lambda^2)+O_L(1/Z)$ by
the short-interval and telescoping errors there. For counts
$n\le C_0K$, the constant-mode pair calculation still has
scaled error $O_L(1/Z)$, since the third moment is bounded
and the rounding and illegal-word losses at these counts
are negligible. Replacing sector probabilities there costs
$O(K^2/B)$. The scaled cross term is bounded by
$$
 C\sqrt{Z/L}\sum_{n\le C_0K}\sqrt{n^3 p_n\delta_n}
       \le C\sqrt{Z V/(LB)}
$$
by (IM2) and (WT1). The scaled error vector square on these
counts is at most $C Z K^2 V/(LB)=o(1)V$.

For $n>C_0K$ both the scaled projected expectation and
the corresponding unscaled factorial moment cost at most
$C M_3/K$. Bound the contribution of $Q$ on this part
by twice the projected term plus twice the error square.
By $Q\le n$ the latter scaled cost is at most
$$
     C(Z/L)\sum_{n>C_0K} n\delta_n
        \le C(Z/L)\sqrt{M_3 V/B}
        \le (C/L)(M_3+V).
$$
Choose $L$ sufficiently large and then $B$ sufficiently
large. This proves (SU2). Choose $\xi$ small relative to
the two retained coefficients and the bound on $2b|\beta|$.
Keeping half the high-count cost available after paying
the truncated cubic, increasing $C_0$ if needed, proves (SU1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
