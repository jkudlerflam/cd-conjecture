# Local elimination for all three recorded nearest-neighbour schedules

**[Proved]** The fixed-ring calculations can be implemented
through the necessary orders by circuits of bounded depth and
range independent of the ring size and of $t,g$, at fixed
target length and path controls. We give the local estimates
needed for [physical order](ORDER.md). Use the [original
bond](README.md) or the [two shorter schedules](HIERARCHY.md).
Write $t^{-2a}$ for the soft penalty, $-u t^k\mathcal S$ for
the leading sources and $\omega=u^2t^{2k}$ for the spacing unit.

| Schedule | $a$ | $k$ | $u$ |
|---|---:|---:|---:|
| Original | 6 | 7 | 1 |
| Short | 2 | 2 | $1/4$ |
| Matched | 1 | 1 | $1/2$ |

In all three $2a>k$ and $5a>2k+2a$. A local size bound below
uses the maximum absolute row and column sums at a given centre.
It bounds operator norm, is submultiplicative and passes to
entry restrictions. All bounds can include constants for a
fixed finite number of shifted centres.

## 1. A bounded-range high rotation

In the two shorter schedules let $D$ count soft violations
plus twice hard violations. In the original schedule let $D$
count soft violations only. In this last case temporarily set
aside the diagonal $t^{-36}N_{\rm hard}$ and every transition
having a hard pair on any affected edge at either end. All
retained operations then preserve each hard-pair indicator.
We reinstate the set-aside terms below. Write $P$ for the
space with **all** high tests zero, including the hard tests.
Within it write $Z$ for the code space.

Multiply the retained Hamiltonian by $t^{2a}$. The leading
matrix is $D$ with integer diagonal and the perturbation starts
in order $a$. Up to degree $2a+2k$, eliminate transitions
changing the value of $D$, successively in increasing degree.
At degree $j$ with current coefficient $B$, use conjugation
by $\exp(t^j S)$ where
$$
       S_{yx}=B_{yx}/(D_y-D_x)
$$
if the denominator is nonzero and take zero otherwise. This
is anti-Hermitian and $[S,D]$ cancels exactly the designated
entries. For each local summand split by the changes of the
affected pair tests only. The denominators are then local,
of magnitude at least one. Commutators join only overlapping
supports, so the finite number of coefficients has bounded
range, bounded local size and translation-invariant rules.
Every generator in the original model preserves each hard
indicator.

Here is a circuit implementation retaining these very same
Taylor coefficients, including at fourth order in the largest
generator. Colour centres to separate overlapping supports.
Let $B_2(x)$ be the symmetric half-step product by colours
and back, for the local summands of $S$. In the formal logarithm
its first term is $xS$ and the even terms vanish by reversal.
With $p=1/(2-2^{1/3})$, use
$$
          B_2(px)\,B_2((1-2p)x)\,B_2(px).
$$
Its logarithm is again odd. The linear part is $xS$ and the
cubic coefficient vanishes since $2p^3+(1-2p)^3=0$ and
the leading exponents commute. This proves agreement through
degree four by formal expansion on each finite ring. Because
$5a>2a+2k$, this is enough. The causal cone of each initial
summand contains a bounded number of gates. Bounding the
series there by products of scalar exponentials gives a
local remainder $O(t^{2k+1})$ after undoing the common
normalization. Each gate differs from identity by $O(t^a)$.
Use a fixed proper colouring per stage with more colours
than the maximum degree, so schedules can be patched at
cuts. All stated Taylor coefficients through the retained
order are independent of the schedules.

## 2. Why the Schur calculation gives the circuit coefficients

Temporarily work on each fixed long ring, in the no-hard
space for the original. Let $H$ be the unscaled retained
Hamiltonian, $Q=1-P$ there, and $U$ the first circuit. Put
$W=PU^\dagger P$, $R=QU^\dagger P$, $H_Q=QHQ$ on $Q$.
Then $W=P+O_L(t^{2a})$ since individual generators have
zero $P$ compression, and $R=O_L(t^a)$. The diagonalization
gives
$$
 QUHU^\dagger P=O_L(t^{2k+1}),\qquad
 H_P'=PUHU^\dagger P=O_L(1).
$$
The latter follows from the two factors $O_L(t^a)$ needed
to compress the high diagonal, and the vanishing of all
negative-power transition compressions before rotating.
Thus
$$
 H_Q R+QHP W=R H_P'+O_L(t^{2k+1}) .
$$
The inverse $H_Q^{-1}$ is $O_L(t^{2a})$. Completing the
square gives
$$
 H_P'=W^\dagger F(0)W+
      (R+H_Q^{-1}QHPW)^\dagger H_Q(R+H_Q^{-1}QHPW)
           = W^\dagger F(0)W+O_L(t^{4a}),
$$
where $F(0)=PHP-PHQH_Q^{-1}QHP$. These identities are used
**only to identify coefficients**, never to bound a uniform
remainder.

Use [the original Schur identities](REDUCTION.md) or
[the short and matched identities](HIERARCHY.md). In the
original, omitted hard moves do not occur through the needed
orders. In all three $F(0)Z=O_L(t^k)$, so on both code ends
the difference from inserting $W$ is of order at least
$\min(2a+k,4a)>2k$. On a single code end it is of order
at least $2a>k$. We therefore have the following identities
for the high-rotated coefficients on $P$ in **unscaled**
units, writing $H_j$ for degree $j$.
$$
\begin{split}
 H_0 &=K',\qquad K'Z=0,\qquad H_jZ=0\quad(0<j<k),\\
 H_k Z&=-u\mathcal S Z,\qquad ZH_jZ=0\quad(k<j<2k),\\
 ZH_{2k}Z&=u^2 Z(\nu m+g^4E_\beta)Z .
\end{split}                                                     \tag{1}
$$
Here $K'$ is the original $K$ in that schedule. It includes
the bounded $PB$ move in the two shorter schedules.

## 3. Local use of the identities

Clean input and output tests are local. A finite word with no
high violations extends to an arbitrarily long admissible
ring by following allowed edges. The directed pair graph is
strongly connected. One can reach and leave P via $AP,PB$,
and reach and leave Q via $0Q,Q0$. A code fragment satisfying
the medium tests below can also be completed after trimming
a fixed buffer. Keep whole markers and use data elsewhere,
including arbitrarily many extra markers with nonempty gaps
far outside. Consequently an off-diagonal coefficient
identity in (1) applies to the **sum** of all local entries
with the same changed sites in such a neighbourhood. Group
by the leftmost change in a lifted local interval. This uses
only boundedly many neighbouring summands. Coefficients
preserving $D$ but touching a changed nonzero high test
have a high fault at each endpoint within that support.

For the diagonal there is a useful general argument. If a
translation-invariant finite-range difference has zero sum
on every sufficiently long periodic admissible word, it is
a telescoping difference on the clean language. Use as vertices
allowed overlapping words longer than the defining memory
and as edges the one-site extensions, centring the difference
on each edge. Both the high-clean and the code languages are
irreducible shifts of finite type. For the code this follows
by joining completed markers with data and the finite tests
below. Every cycle sum is zero, repeating short cycles if
necessary. On the strongly connected word graph, integrating
from a fixed vertex gives a path-independent potential, by
closing any two paths with the same return path. Its edge
difference is the given function. Extend the potential by
zero outside its language and subtract its telescoping
difference on **all** configurations. This preserves the
Hamiltonian and enforces the local diagonal identity, up to
bounded discrepancies where a defining test fails. Use this
first on high-clean words for $K'$, then on code words at
positive degrees. The constants are bounded at fixed memory
by finite path lengths. This step avoids inferring per-site
diagonal equalities from a global energy cancellation.

The order-zero diagonal run costs can be written locally
without testing an entire run. In the three schedules they
are
$$
    \lambda N_{APB}+\gamma N_{PPP},\qquad
    (\lambda,\gamma)=(1/2,1/2),\ (1/2,1/6),\ (1,1/3)
$$
in table order, including the all-P ring. Use as medium
tests $M_j$ the counts anchored at $j$ of these two patterns,
Q, $CC$, and mobile carriers (A without a following P, B
without a preceding P). Each term uses its usual indicator
even on high-fault words. The diagonal also has $2N_Q$,
three units per mobile letter and $\eta(N_{CC}+2N_{CQ})$.
The compressed walks, reads and turns require a changed
mobile letter and cost at most $2+3g$ there. The forward
bounded $PB$ move costs $u$ per singleton and the reverse
costs $u$ per changed mobile A in the two shorter schedules.
Thus the diagonal less absolute outgoing entries pays
$c\sum M_j$ with $c>0$ independent of $t,g,L$ at fixed
$\eta$. The zero tests in a high-clean region leave precisely
data and $APPB$ with nonempty data gaps in its interior.

For the original schedule the set-aside high diagonal is
unchanged. Each set-aside transition has local size at most
$C t^{-6}$ with a hard endpoint. This property persists in
the enlarged circuit cone since every hard test is preserved.
A payment $c_0 t^{-36}$ there requires at most $C t^{24}$
on the other endpoint. Here and below the elementary rule
is that two diagonal payments with product at least the
squared modulus of a transition control its absolute form.
Use row and column sums and a sufficiently small $c_0$ for
the bounded incidence of centres. The leftover $t^{24}$
is below the local error budget. All other high-changing
entries retained by the rotation have nearby high defects
on both ends, cost at most $C t^{-a}$ and are paid at both
ends by a vanishing fraction of $t^{-2a}D$. Bounded diagonal
discrepancies near high defects are covered in the same way.

Codex (GPT-6), 2026-12-19. Analytic proof. No independent review.
