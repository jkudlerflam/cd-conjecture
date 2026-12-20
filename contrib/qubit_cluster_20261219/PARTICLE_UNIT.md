# An energy separation proportional to density

**[Proved.]** Consider the number-conserving symmetric
[effective qubit gas](README.md) at
$$
 u=u_c-\lambda/B,\qquad B=\log(1/\lambda),\quad Z=\sqrt B,
 \quad J=\lfloor1/\lambda\rfloor,\qquad
 p_0=b/C_3,\quad v=b^2/C_3 .
$$
Use translation-averaged means $\rho,m,d$ of the count,
critical form and Dirichlet form. Write
$$
       r=\rho/\lambda,\qquad
       \mathcal E=Bm/\lambda^3-d/\lambda^2.
$$
Suppose only $0<r$ and $\mathcal E\le C r$, with **no**
positive lower bound on $r$. In particular one can repeat
any compact particle packet with vacant padding and average
translations. Use bulk limits first. Define
$$
 W=B D_o/\lambda^3,\qquad W_*=B D_*/\lambda^3,\qquad
 T_3=\mathbb E[N^3;N>H]
$$
for [the outer edges](FLUCT_PAIR.md), [retained edges](FLUCT_UNIT.md)
and unit count $N$, with $K=\lceil\log B\rceil$ and $H=\lceil C_0 K\rceil$
for a sufficiently large fixed $C_0$. In particular $W\ge W_*$.
With $f_s$ as in (FU3) for $\beta=-1$, one has
$$
 \mathcal E\ge h W_*+\mathbb E f_1(N)-o(1)(r/Z+W+T_3)+cT_3 .
                                                                    \tag{PU1}
$$
With a smaller coefficient $\kappa W$ in place of $hW_*$
this bound controls **all** outer edges. Both statements
hold with a constant $c>0$.

## Bounds homogeneous in the density

By [(15)](EXCLUSION.md) with length a sufficiently small fixed
multiple of $J$, the detuning can be absorbed at cost
$\mathcal E\ge Bm/(2\lambda^3)-C r$. Thus
$$
   Bm/\lambda^3+d/\lambda^2+W\le C r .
$$
Here use the full gradient comparison [SW1](SWAP.md)
for $W$. By [interior exclusion (IM1)](INTERIOR.md),
$\mathbb E N^3\le C r$, bounding low counts by their
first moment. Jensen implies $r\le C$. All estimates
below allow arbitrarily small positive $r$ and constants
independent of the spatial period.

We give the error details, since using an additive error
uniform in the density would not suffice. With $V=W+r/Z$,
$q=Z^{-1/4}$ and $D=Z^{9/8}$, the two [projection bounds](FLUCT_PAIR.md#two-projections-in-one-unit)
become
$$
  \sum_n\delta_n/(1+n)\le C V/B,\qquad
  \sum_n\epsilon_n/(1+n)\le C q^2 V/B .                         \tag{PU2}
$$
Indeed use the outer cutoff $J/Z^6$ for both telescopes,
so the single-piece error is at most
$C(\lambda r+(W+r/Z^6)/B)$ and the small-piece bound
is $C(\lambda r+(q^2 W+q r/Z^6)/B)$. We do not assume
a pressure deficit bound or (FP2) here.

## Signed detuning

In [the pair argument](FLUCT_PAIR.md#the-pair-comparison)
the comparison at separation $J/D$ has error
$O(r/D+r/\sqrt{D B})$ up to negligible relative rounding.
This uses linear bounds on $m,d$ and hence on the end
weights by (7). The independent comparison on $n\le H$
costs $O(r/D+H^3 r/J)$ and replacing the projected
probability costs $O(H^3 V/B)$. The high constant part
and the high factorial moment are $O(T_3/H)$.
For the other two vectors their scaled squared costs
on the low counts are bounded respectively by
$$
 C q^{-1} H^3 V/B,\qquad C D H^2 q^2 V/B .
$$
Their cross costs with the constant part are at most
the square roots of these times $C\sqrt r$. Both are
$o(V)$, since $r\le ZV$, $q^{-1} Z/B=Z^{-3/4}$
and $D q^2 Z/B=Z^{-3/8}$. Their scaled squared costs
on the high counts are at most
$$
 C q^{-1} T_3^{3/4}(V/B)^{1/4},\qquad
 C D q\sqrt{T_3 V/B},
$$
both $o(V+T_3)$ since $Dq/Z=Z^{-1/8}$.
The high-count cross terms obey the same little-oh bound.
Consequently
$$
           d/(2b\lambda^2)=\mathbb E(N)_2+o(V+T_3).             \tag{PU3}
$$

## Triple and kinetic terms

Use precisely [the radial allocation](FLUCT_UNIT.md#allocation-of-the-critical-form)
with the outer and inner reserves. To keep $\kappa W$
instead, take $\kappa$ sufficiently small using the
profile comparison on assigned high-count intervals as in
[the reserve proof](RESERVE.md). Keep an absolute positive
tail coefficient in both cases. On unassigned intervals the
loss from using the full coefficient $h$ instead of
$h-O(Z^{-1/4})$ on retained edges is $o(W)$.
All exponentially small replacement errors carry a factor
$r$ since they multiply the tagged squared mass or end
weights, bounded per site by $C(\rho+d)$ before scaling.
The radial relative error $O(Z^{1/4}\log B/B)$ multiplies
a main term $O(r)$. In fact the constant angular and
spectator computation uses at most $\mathbb E N^3=O(r)$,
and its volume losses are
$O(r(H/D+H^2/J+Z^{-2}))=o(r/Z)$. Replacing the projected
weights costs $O(H^4 V/B)$. The inner cross cost is
$C\sqrt{r W_i\log B/B}$ with the inner reserve of
[SU1](ROOT_UNIT.md), so absorbs into that reserve plus
$O(r\log B/B)$.

For the two outer cross costs use (FU4) and the weighted
radius calculation preceding it. They give at most
$$
 C\sqrt{r q^{-2} H^4 V/B}
      + C\sqrt{D H^3 r q^2 V/B}=o(V).
$$
Indeed $\mathbb E[N^6;N\le H]\le H^3\mathbb E N^3$.
This proves the triple bound with $C_3(N)_3$ through
$H$ and an absolute multiple of $T_3$ above it. Combine
with (PU3) and choose $C_0$ so only half that multiple
is needed for the [truncated cubic](SPLIT_BOX.md#the-function-to-refine).
This proves (PU1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
