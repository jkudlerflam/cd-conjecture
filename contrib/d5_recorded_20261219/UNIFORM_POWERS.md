# Polynomial scales for the alternating five-state thermodynamic limits

**[Proved.]** Use either bond in the
[alternating order and matching theorem](ALTERNATING_LIMITS.md)
with its hypotheses on $n$ and the fixed spin parameters.
For $0<s\le1/2$ take
$$
  H=M^{3+s},\qquad N=M^{4+2s},\qquad T_0=M^{5+3s}.
$$
There are two choices for the last scale.

* Keep the bond unchanged and take $U=M^{7+3s}$.
* Take $U=M^{6+5s}$ and add $16MN/U$ to the existing
  coefficient of $N_{WW}$, in physical energy units.

Then for all sufficiently large $M$ the same fixed-coupling
order and simultaneous spin conclusions hold. In the latter
take $\xi=C M^{-s}$, with a constant depending on $n,s$
and the fixed spin parameters. This gives ground intervals
and ring level comparisons for $\ell,J=o(M^{s/2})$ in the
respective tests, with the thermodynamic limit permitted
first for intervals. The thermal window is
$M^{-s/2}\ll T/\delta_s\ll1$ at fixed $t$. For example
$s=1/2$ needs just $U=M^{17/2}$ without a price adjustment.
At small $s$ the second choice brings the largest exponent
arbitrarily close to six at the cost of slower convergence.
The hierarchy still diverges. No lower bound on the
best possible exponents is claimed.

There are no additional matrix elements. At fixed $s$
these choices leave $t,M$ free after fixing $n$ and the
spin schedule, for example [(34)](ALL_EVEN.md). In the
37-pair version the ratio of the entries $BW,WA$ and
$00,11$ is $U M^2/(2S u)$. Both change both sites.
All power bounds below concern fixed $t>0$ and may have
large constants.

## Normalizations and the boundary of a gate

Use the [uniform high construction](ALTERNATING_LOCAL.md),
with the same fixed large cutoff $K$. In this proof absorb
all powers into the terms. Write
$$
 D=\sum_i p_i D_i,\quad V=\sum_i\sqrt{p_i} V_i,\quad
 p=(U,T_0,N,H),\qquad {\cal H}=D+B+C_0,\quad B=V+V^\dagger.
$$
Thus $C_0$ has local size $O(M)$ and includes the price
adjustment if present. A high test is AB at price $U$,
a CC at $N$ or BW, WA at $H$. Their fixed fractions are
available by the bond inequalities, in addition to the
triple squares for long runs. The high generator now is
$S=A-A^\dagger$ with
$$
 A=A_s+A_l=D^+V_s+U^{-1/2}D_1^+ V_{1,l}.
$$
Subscripts $s,l$ on emissions or generators distinguish
short and long output blocks. Choose the following
extensions on irregular words.

* For a short output use exactly its two bounding bits
  and the intervening sites. Require regularity there on
  the input. An exterior term of $D$ commutes with these
  unchanged bits. The inverse output is irregular inside,
  and the interior penalty annihilates the input. Hence
  $[A_s,D]$ is precisely minus the corresponding forward
  emissions with these input tests.
* For a long first emission, go at least four sites
  beyond the bond in each direction and stop at the first
  bit or W, allowing one extra step on each side. Require
  regularity through these endpoints. At a W endpoint
  require also the immediate left neighbour to be different
  from B and the right one different from A. On regular
  words the cut always exists. The length test uses only the
  exterior bit mask. A W boundary is unchanged by the
  inverse column. The exclusion of B to its left commutes
  with a switch still farther left since the right site of
  that switch takes values W,A. The exclusion of A to its
  right likewise commutes with the next switch to the right.
  A switch across the W itself annihilates both endpoints.
  The near choices of where to stop use only unchanged
  letters. Thus the same commutator identity holds for
  $[A_l,U D_1]$ on the full space. This avoids a large
  uncontrolled switch at an artificial cut.

Consequently
$$
                 [S,D]=-B_*+E,\qquad
 E=[A_l-A_l^\dagger,T_0D_2+N D_3+H D_4],
$$
where $B_*$ contains the tested short emissions and tested
long first emissions, with adjoints. At degree zero in
the remaining expansion $B-B_*$ consists of the long
third and fourth terms treated in the [long-run
proof](ALTERNATING_LOCAL.md#why-long-interiors-are-inexpensive)
and missed emissions having a local high fault already
on the input. The latter have a marked output test of
price $p_i$ and coefficient $O(\sqrt{M p_i})$. Using
$H$ on the other end therefore costs vanishing fractions.
These statements concern local forms, with one larger
buffer wherever the endpoint is classified.
## Size of the local columns

Put $\alpha=H^{-1/2}$, $\beta=\sqrt{M/N}$ and
$\gamma=\sqrt{MN}/U$. Then every gate generator is
$O(\alpha)$ locally. Its entries incident to a high test
of price $p$ **which the gate removes or creates** are
$O(\sqrt{M/p})$. On neutral inputs $P_0$ in
[the wall notation](SOURCE.md) only short columns occur.
They are the following sums per marker.
$$
 A P_0=C/\sqrt N+R_A,\qquad
 C:\ \begin{cases}
 AW\to BA &2\sqrt M,\\
 0A\to BA &\sqrt t,\\
 B1\to BA &\sqrt t,
 \end{cases}
 \qquad R_A=O(\gamma).
$$

For the general bounds use the [short block congruence](POWERS.md#all-regular-inputs)
on the penalty $D$ alone with $W_b=\sum p_i^{-1/2}E_i$.
The scaled penalty has a uniformly bounded inverse at
fixed $K$, and the scaled forward columns are $O(\sqrt M)$.
This proves the tested estimate by the diagonal lower
bounds on $D$. Only tests interior to a short gate can
change. For a long first gate the estimate is immediate
from its norm $O(\sqrt{M/U})$. In the short inverse the
scaled fourth component has size $O(1)$ since its source
is $O(1)$ and its coupling to preceding components is
$O(\sqrt{H/N})$. The remaining components after undoing
the scaling have size $O(\beta)$. This proves the
$\alpha$ bound.

For neutral columns use the [complete list](POWERS.md#neutral-columns).
The three BA outputs are isolated eigenwords of energy
$N$. The only other output, from WW, belongs to the
four-word component
$$
              {\cal F}=\{AAAB,BBAB,ABBB,ABAA\}
$$
between bits. Every word has just one AB, no W, and the
two AA,BB switches stay inside the list. On it the
penalty is $U I+O(T_0+N)$. Thus $R_A$ has the stated
size. No regular first emission reaches this component,
since replacing its AB leaves two adjacent C's. A fourth
emission would require W. The only large third emission
into the component from a regular input is $WW\to AA$
on AWWB. Indeed replacing BA by AW in BBAB or ABAA
leaves a CC, and the only interior AA in the list is
in AAAB. Replacing an end AA also leaves a CC.
These tests hold with any unchanged bounding bits.

It follows that the finite regular return
$-V_s^\dagger D^+ V_s$ differs from the sequential one,
including the price adjustment on the finite side, by
at most the following orders in local size, after one
explicit payment for bare runs of length at least four:
$$
\begin{array}{c|ccc}
 &\text{all regular}&\text{one neutral endpoint}
                          &\text{both neutral}\\\hline
 \text{difference}&M^{-s}&M^{-1-s}&M^{-2-s}.
\end{array}                                                     \tag{A}
$$
For all regular words expand the inverse of the congruence
about its block diagonal limit. Its perturbation is
$O(M^{-(1+s)/2})$, so the quadratic error costs
$O(M^{-s})$. In the linear term block two has no leading
source. The diagonals cost at most $O(M N/T_0+M T_0/U+M H/N)$,
and the off-diagonals at most
$O(M\sqrt{N/U})$. Indeed $E_3 D_4 E_4=0$. In the joint
kernel of the switches and AB, step three removes the
signed components containing a CC and step four acts on
the remaining ones. A diagonal operator cannot connect
the two lists. The scaled source error
on block two is $O(\sqrt{MN/T_0}+\sqrt{H/T_0})$ and enters
only quadratically or with another perturbation. On blocks
one and three it is $O(\sqrt{MN/U}+\sqrt{H/N})$ and on
four it is zero. All contributions fit the first column
except possibly the linear cross of $E_3 V_3$ with
$\sqrt{H/N} E_3 V_4$, of size $O(\sqrt{MH/N})=O(M^{-s/2})$.

In this cross the inverse of the compressed $D_3$ also
respects each signed component. The [component list](ALTERNATING.md#the-middle-return-and-destructive-interference)
shows that a surviving BA image is isolated with no BW.
A WW emission has a surviving sum only on a bare even run,
and at length two the component AA,BB has no BW either.
Thus the cross has a bare run of length at least four at
one endpoint, with a bad W price of order $M$. Its other
endpoint has a fourth trigger and so is nonneutral. Use a
small fixed bad W fraction and $O(M^{-1-s})$ at the other
end. This is the exceptional payment in (A). The two later
generators preserve every such run since they exclude four
consecutive W's in their bit-bounded interiors.

With a neutral endpoint the BA columns cancel the full
$v$ square exactly. The other component contributes at
most $O(MN/U)$ even against arbitrary regular inputs
by exclusion of the first and fourth emissions. Between
neutral words it gives just
$$
 -{16MN\over U}
   \left(1+O((T_0+N)/U)\right)
$$
per marker. Only the AAAB coordinate within the component
can be emitted by a neutral word, at a unique marker.
The sequential contribution is zero. For the larger $U$
this entire shift fits in the last column of (A).
For the smaller $U$ the adjustment cancels the leading
part since every neutral WW is at an intact marker.
The remainder has size $O(M^{-2-5s})$ or smaller. This
proves (A).
## Counting products in the rotation

Use a symmetric local product matching sufficiently many
commutators, for example through degree eight in $S$.
Starting from the symmetric second-order product, if the
order is $2j$ compose three copies with steps
$p,1-2p,p$ for $p=(2-2^{1/(2j+1)})^{-1}$. This cancels
the leading odd logarithm error and preserves reversal
symmetry. The fixed-cone remainder is $O(U\alpha^9)$,
smaller than $M^{-2-s}$. In every retained commutator
on $D$ use $[S,D]=-B_*+E$ first. This leaves products
with one of $B,B_*,E,C_0$ and some number $k$ of generators.
All constants for individual entries, supports and
incidences are fixed at the chosen $K$ and spin parameters.

For a term from $B$ or $B_*$ mark the test on its emitted
side, following it outwards in the product. Read the
product backwards for a reverse emission. If no gate
removes that test, an exterior endpoint has price $p$
and the amplitude is at most $C\sqrt{M p}\,\alpha^k$.
For $k\ge1$ its opposite payment is $O(M\alpha^2)=
O(M^{-2-s})$. Otherwise the gate first removing the
test contributes at most $C\sqrt{M/p}$. The product
then costs $O(M\alpha^{k-1})$ in absolute size.
Thus $k\ge3$ is harmless. For $C_0$ the same conclusion
holds at $k\ge2$ using $M\alpha^k$.

For $E$ the marked test is CC or BW, on the side of
the corresponding penalty. Its coefficient divided by
the square root of the test price is bounded by
$$
 C\left(T_0\sqrt{M/(UN)}+\sqrt{MH/U}\right)
                     = O(M^{(1-s)/2}).
$$
At $k=0$ this costs $O(M^{1-s})$ on the other endpoint.
If removed by a gate at $k\ge1$ the absolute cost is
$O(M^{1-s/2})$ or less. A surviving mark obeys the
same payment bound as at degree zero. All these products
have a long trigger. Whenever an endpoint is locally
regular it has a bad W in the enlarged window. Indeed
in the long block a bounded number of moves can change
only a bounded number of **bit positions**, since the
inverses preserve bit sites after each two-site emission.
Take $K$ large compared with the number of moves. A
long consecutive nonbit portion survives, forcing a long
W run on regularity. Thus these sublinear costs can use
vanishing fractions of bad W or high prices. The leading
long terms of $B-B_*$ still use the triple and end
payments of the high proof, since $N/T_0\to0$.

## Entries with a high endpoint

It remains to treat the orders $k=1,2$ from $B,B_*$ and
$k=0,1$ from $C_0$. With high faults at both endpoints
the bounds for removed marks and $C_0$ cost at most
$O(M)$ and hence negligible fractions. With just one
high endpoint the same bounds cost at most
$O(M^2/H)=O(M^{-1-s})$ on a regular end. At $k=2$
from $B,B_*$ or $k=1$ from $C_0$, the sharper bound
$O(M\alpha)$ gives an opposite payment below $M^{-2-s}$.
For the two remaining orders a **neutral** endpoint
requires a check.

* In $C_0$ all order-$M$ entries on neutral input are
  diagonal. Hence the off-diagonal size is $O(\sqrt M)$.
* Start a one-generator product on a neutral input.
  If the bare emission acts first, its charged block
  is one of the four neutral outputs above. A generator
  removing the marked pair must reverse a short column
  on that entire block, giving a regular endpoint. If
  the generator acts first, a forward emission at the
  end has a surviving mark. A reverse one acts only
  on the BA images or on $\mathcal F$. In the first case
  the only order-$M$ result restores AW from the leading
  BAWB, giving a regular endpoint. All other coefficients
  are $O(\sqrt M)$. In the second case the bound is
  $O(\gamma\sqrt{MU})=O(M\sqrt{N/U})$.

This gives $O(M/H)=O(M^{-2-s})$ payments at neutral
endpoints. The same arguments apply with emission tests
imposed, since those only delete paths.
## Regular entries through the required order

The leading regular compression from $C_0$ and the
one-generator terms of $B,B_*$ is
$$
 C_0+[S,B]-\tfrac12[S,B_*].
$$
For short outputs this gives (A) with the sequential
terms. Long first outputs give exactly the long part
of the first return. Crosses with the long third and
fourth emissions have size $O(M\sqrt{N/U})=O(M^{-s})$
and require long runs. The omitted long cancellations
are paid as in the [high proof](ALTERNATING_LOCAL.md#end-payments-and-stability).
The term $[S,E]/2$ was already paid.

We verify (A) for the remaining products $SC_0,C_0S$
and the two-generator terms of $B,B_*$. The first column
follows from $M\alpha=O(M^{-s})$. Long triggers cannot
occur close to a neutral endpoint at these orders.

For $SC_0$ starting on a neutral word the intermediate
must be irregular for a regular return, so the bound
is $O(\sqrt M\alpha)=O(M^{-1-s/2})$. For $C_0S$ the
order-$M$ diagonal cannot remove a fault, and the
order-$M$ record counterterm has no trigger on the BA
images. The bound is $O(\sqrt M\beta+M\gamma)$.
Between two neutral words the terms with $C$ vanish by
$C^\dagger C_0 P_0=0$ from the [neutral check](POWERS.md#neutral-columns).
The $R_A$ terms cost at most $O(M\gamma)$.

In a two-generator product starting on a neutral word,
the outer placements $S^2 B$ and $B S^2$ give zero
on regular return. In fact after one emission or
one generator there is exactly one charged block.
A further generator can undo it, in which case the
last factor cannot return to regularity, or create a
second charged block separated by a bit. The forward
gate requires a regular interior between bits, so it
cannot use even the bounding bit on the faulty side
to merge across that block. A reverse gate must clear
the entire block. A remaining single reverse emission
can touch only one of two separated faults. The same
argument works with $B_*$.

In $S B S$ start with the following three cases.

1. On the leading BAWB column of size $O(\beta)$, a
   reverse BA emission of size $O(\sqrt{NM})$ restores
   AW and leaves no fault for the last generator. Other
   reverse emissions cost $O(\sqrt N)$ before that
   generator. Their product is $O(\sqrt M\alpha)$.
   No first or fourth trigger is present. A forward third
   emission must affect this same block or the two
   faults cannot both be removed. A small-row emission
   of size $O(\sqrt N)$ again suffices. The only large
   possibility is AW to BA inside BAWB, giving BBAB.
   There the last inverse column costs $O(\gamma)$
   by the component calculation, giving $O(M\gamma)$.
2. On the other BA columns the first size is
   $O(1/\sqrt N)$. Reverse emissions cost at most
   $O(\sqrt{NM})$, giving $O(\sqrt M\alpha)$ overall.
   Forward ones use the marked test on the last generator,
   giving $O(M/\sqrt N)$.
3. On $R_A$ use $O(\gamma\sqrt{MU}\alpha)$, which fits
   the mixed estimate.

Between two neutral endpoints $C^\dagger B C=0$. There
are no first or fourth moves on these words and the
single-BA check excludes the third. A cross with $R_A$
can only use a third move since first and fourth terms
annihilate $C$. Its size is at most $O(\beta\sqrt{MN}\gamma)
=O(M\gamma)$. For two $R_A$ columns even
$O(\gamma^2\sqrt{MU})$ suffices. These exclusions hold
also with tests. We have proved for all regular errors
the three respective bounds
$$
        O(M^{-s}),\qquad O(M^{-1-s/2}),\qquad O(M^{-2-s}).
                                                               \tag{B}
$$
The middle bound here is deliberately weaker than (A).
## Correct endpoints and the two later rotations

When the neutral endpoint is **correct** ($P_c$), the
mixed bound of (B) improves to $O(M^{-1-s})$. Here
are the extra details needed because one subsequent
rotation costs only $M^{-1}$.

The loss in $S C_0$ comes from an order-$\sqrt M$
off-diagonal entry requiring an irregular intermediate.
At correct guards the only such moves are AW to the
$u$ row. In AWWB the only replacement giving a fault
is $0B$, which gives $0BWB$. Its BWB block switches
to WAB. Thus it has zero projection on the kernel
through step three, because AB is forbidden there.
On that coordinate every short inverse column costs
$O(\beta)$ by the first three components of the scaled
inverse estimate. Hence this term costs $O(\sqrt M\beta)
=O(M^{-1-s})$. Order-one moves already suffice by the
$\alpha$ estimate.

In $S B S$ only BAWB and the four-word component can
start at a correct guard. The same $0BWB$ test treats
the small reverse entries from BAWB. Small forward
third emissions have a CC at the last gate and so cost
$O(\beta\sqrt N\beta)=O(M^{-1-s})$. The other
products already obey the sharper estimate.

These calculations are local at both ends. For diagonal
identities one may also use the [gradient
convention](LOCAL.md#local-operations). The regular
inverse entries above are grouped by their charged
block. The neutral diagonal exception, the return on
$\mathcal F$, was assigned to its own marker. In using
(B) after grouping, extend a local clean endpoint by
bits beyond the buffer, completing the last intact
marker and the separating bits where needed.

Apply the two later circuits of [the transfer
proof](ALTERNATING_LIMITS.md) at size $O(M^{-1})$.
All high tests are preserved. Under the absolute gate
product a diagonal payment $O(M^{-1-s})$ on nonneutral
words uses only $O(M^{-3-s})$ on neutral words, by
squaring the off-block norm and using the two-term
inequality. Long payments use the stability argument of
the high proof. For the sublinear payments from $E$ one
can require the surviving long nonbit portion to exceed
the range of every later gate by taking $K$ sufficiently
large. Thus those payments likewise stay on bad or
high tests. The $O(M^{-s})$ regular errors stay small
on two nonneutral ends. With one neutral end the
$O(M^{-1-s/2})$ estimate persists. Between neutral
words the new bound is $O(M^{-2-s/2})$ in general
and $O(M^{-2-s})$ when both are correct. Indeed one
factor from changing an endpoint multiplies the mixed
bound at the other, and two changes cost
$O(M^{-2}M^{-s})$.

A nonneutral end costs at least a fixed positive amount
at fixed $t$. Using it against a neutral end costs
$O(M^{-2-s})$ there. Within the neutral space one wrong
end has price of order $1/M$, hence suffices even for
the weaker bound there, costing $O(M^{-3-s})$ on
a correct end. All high and regular errors thus fit
in the reserved local prices plus $O(M^{-2-s})$ per
centre. The lower circuit tails are $O(M^{-5/2})$,
and the local changes of all gates together are
$O(M^{-1})$. At fixed spin parameters these are the
precision and circuit requirements of the [matching
comparison](MATCHING.md) with $\xi=C M^{-s}$. Taking
$M$ sufficiently large also meets the order requirements.
This proves the assertions.

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.
Run `python3 power_checks.py` here with NumPy, about a second.
The [check](power_checks.py) uses exact rational exponents at
the two endpoints of the affine inequalities, including
$s=0$ for arithmetic only. It enumerates nonvanishing
overlaps for the exceptional cross on single blocks through
length 14. See [output](power_checks.txt).
