# Full rank of the two-tape response at explicit prices for every length

**[Proved, leading fourth coefficient.]** In the four-state
[nearest-neighbour pair release](PAIR.md) set
$$
 a=n+2,\quad X=4^{\lceil\log_2 a\rceil},\qquad
 \delta=w/(6X)
$$
instead of $w/(6a^2)$, keeping $w=1/4$, $m=2w+3\delta$.
Use the same choice rule for the spacing price at this new
$\delta$. For **every $n\ge1$**, the matrix of $n$ by $n$
mixed bit differences at all bits equal to 1 is invertible.
The operator Schmidt rank across a junction, even modulo
all one-tape fields, is therefore at least $n$.
The conclusion persists on an open interval about this
choice and for generic $\delta$ in the selection range.
No bound on small singular values or number of gapless
modes follows from rank alone.

The rounding needs no extra terms or controls. In the
[tied prices](../d4_long_marker_20261219/TIED.md) the three-run
still costs $\delta$, the four-run costs zero, each further
site adds $2/7-w-\delta>0$, and $m>2w$.
The [spacing comparison](../d4_long_marker_20261219/SPACING.md#a-price-and-its-window)
applies since $z=m+\delta$ and $z-2w=4\delta\le w/a^2$.
The width remains inverse polynomial. The no-read walks
and [pair calculation](PAIR.md#complete-first-splitting)
are unchanged.

## A two by two inverse

Use the graph in (6) of [PAIR.md](PAIR.md#the-graph).
Multiply $D$ by $2m$, so the resolvent is $(I-u A)^{-1}$
with $u=X/(4X+1)$. Disable all variable contacts, giving
the base inverse $G$. Number the left variable contacts
$L_i=(-i-1,-i)$, the right ones $R_i=(i+2,i+3)$,
for $1\le i\le n$. Reflection $(p,q)\mapsto(2-q,2-p)$
exchanges the two lists and fixes the source $o$.

Let $b_i,b'_j$ be $u$ times the columns of neighbours
in the base graph of $L_i,R_j$. Define
$$
 f_i=(G b_i)_o,\qquad A_i=1-b_i^tG b_i,\qquad
 k_{ij}=b_i^tG b'_j .
$$
The reflected self terms agree. Enabling $L_i,R_j$
adds a Schur block with diagonals $A_i,A_j$ and off-diagonal
$-k_{ij}$. Subtracting the two single gains from the joint
gain gives the mixed difference
$$
 M_{ij}=\frac{2 f_i f_j k_{ij}+
        (f_i^2/A_i+f_j^2/A_j) k_{ij}^2}{A_i A_j-k_{ij}^2}.       \tag{7}
$$
Every product of one operator on each tape contributes
rank at most one to this matrix of diagonal evaluations.
Projecting first onto diagonal entries cannot increase
that bound. One-tape terms vanish. Formula (5) has only
the stated junction on this pair of cells for $J\ge3$.

## Shortest paths

Treat $u$ first as a variable near zero. For
$C_i=\binom{2i}i/(i+1)$, $h_i=2i+3$, set
$$
 c_i=C_{i+1}+C_i,\qquad
 H_{ij}=C_{i+j+2}-C_{i+1}C_{j+1}+c_i c_j .
$$
Then
$$
 f_i=u^{h_i}(c_i+O(u^2)),\qquad
 k_{ij}=u^{h_i+h_j}(H_{ij}+O(u^2)),\qquad A_i=1+O(u^2).        \tag{8}
$$
The series count walks with interior vertices in the base.
Each shortest walk increases $p+q$ by one per step from
left to right. A longer walk adds an even number of steps.
After the forced first step from $L_i$, track $q-p-2$.
To $o$ it is a nonnegative bridge of length $2(i+1)$
except for the allowed visit to $(0,1)$, a dip on the
last two steps. This gives $C_{i+1}$ ordinary paths and
$C_i$ with the dip, by the reflection count of Dyck paths.

Between $L_i$ and $R_j$ omit the first and last steps.
The nonnegative bridge has length $2(i+j+2)$. If there
are dips, they can occur only at $(0,1),(1,2)$. Each
is a forced two-step passage from height zero back to
zero. The counts with just the first, just the second
or both dips are respectively $C_i C_{j+1}$,
$C_{i+1} C_j$ and $C_i C_j$. Monotonicity keeps all
walks inside the cut interval. This gives (8), including
the two fixed central contacts.

## The integer determinant

We claim
$$
       \det H=
       \frac{(n+1)(n+2)^2(n+3)^2(n+4)(3n^2+15n+20)}{2880}.     \tag{9}
$$
Let $B_{rs}=\binom{2r}{r-s}-\binom{2r}{r-s-1}$ for
$0\le r,s\le n+1$, with impossible binomials zero.
This counts nonnegative paths of length $2r$ from zero
to $2s$. Splitting a bridge gives
$(B B^t)_{rl}=C_{r+l}$. Delete row and column zero
of $B$ to get a unit lower triangular matrix $T$.
Then $H$ is $T T^t+zz^t$ with row and column one
deleted, where $z_r=C_r+C_{r-1}$, $1\le r\le n+1$.

For clarity the inverse entries for $B$ are
$(-1)^{r-s}\binom{r+s}{r-s}$. Indeed paths ending at
$2s$ split at their last upward departures from heights
$0,\ldots,2s-1$, giving column series $x^s C(x)^{2s+1}$
with $C(x)=1+xC(x)^2$. The inverse substitution sends
a series $F(x)$ to $F(x/(1+x)^2)/(1+x)$, giving the
claimed inverse. The positive-index block gives $T^{-1}$.
Consequently $v=T^{-1}e_1$ and $z'=T^{-1}z$ have entries
$$
      v_r=(-1)^{r-1}\binom{r+1}2,\qquad
      z'_r=(-1)^{r-1}(r+1).
$$
For the latter apply the substitution to
$C(x)-1+x C(x)$. The principal cofactor is
$(1+\|z'\|^2)\|v\|^2-(v^t z')^2$ by the rank-one inverse
and determinant identities. Summing these powers of $r$
gives (9).

## From shortest paths to the actual price

Write $t=\log_2 X$ **in this paragraph only** and use
$\operatorname{ord}_2$ for the exponent of two in a nonzero
rational. All series remainders $O(u^2)$ in parentheses
in (8) are divisible by $2^{2t}$ in rationals with odd
denominator at the specified $u$. Indeed after removing
the initial power each is rational with integer coefficients
and denominator having constant one, by the adjugate formula.
The same observation makes the $A_i$ and the denominator
in (7) units congruent to one modulo $2^{2t}$.

We need two size bounds.
First $c_i=C_i(5i+4)/(i+2)$ has
$\operatorname{ord}_2 c_i<4\log_2 a\le 2t$. In fact
the factorial formula gives $\operatorname{ord}_2 C_i$
equal to the number of binary ones of $i+1$ minus one,
at most $\log_2(i+1)$, and $(i+1)(5i+4)<a^4$.
Second $\operatorname{ord}_2\det H<4\log_2 a$. In (9)
the two squared factors are $a,a+1$ before squaring
and the quadratic is $Q=3a(a+1)+2$. If the even one
of $a,a+1$ is divisible by four, $Q$ and the even one
of $a-1,a+2$ have valuation one each. Otherwise the
squared pair contributes two, and
$(a+2)Q<4(a+2)^3$. Subtracting the denominator valuation
six in this case gives less than $3\log_2(a+2)-2$,
which is below $4\log_2 a$ for $a\ge3$.

In particular $f_i/u^{h_i}$ has valuation exactly that
of $c_i$. Divide (7) by $2 f_i f_j u^{h_i+h_j}$.
This scaling preserves rank. The first summand reduces
to $H_{ij}$ modulo $2^{2t}$. The correction inside the
factor multiplying that summand is a sum of terms such as
$k_{ij} f_i/(2 A_i f_j)$, of valuation at least
$2h_i t-1-(2t-1)\ge2t$. Thus the scaled matrix is
congruent to $H$ in the same ring. Its determinant is
nonzero by (9) and the second bound. Finally (7) is
rational in the hopping ratio, with no poles in the
selection region, so only finitely many ratios can fail.

## Checks

Run `python3 pair_rank.py` here with SymPy, about
five seconds. [The script](pair_rank.py) counts shortest
paths directly and checks (9) through $n=40$. Through
$n=6$ it computes exact base inverses, tests (7) against
an independently expanded graph at opposite corners,
then verifies the full matrix congruence and determinant
valuation. [Output](pair_rank.txt).

Codex GPT-6, 2026-12-19. No independent review.
