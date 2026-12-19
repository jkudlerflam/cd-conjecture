# Two shorter hierarchies for the nearest-neighbour recorded chain

**[Proved]** On each fixed ring these two six-state Hamiltonians
give the same code and, for at least two markers, the **same**
first splitting as in [the original reduction](README.md), in
units $u^2 t^q$. The modified gapped complement also gives the
same uniform bound for one marker. Thus [spacing and the free
count](BAND.md) hold for both, with the same choice of price.
The second achieves $q=2$ with just one additional reversible
transition. The microscopic fixed-coupling CFT is still open.

## Specification and comparison

Keep the letters, zero-penalty pairs, guard and mobile costs,
walks, reads and turns from [the table](README.md#physical-bond).
Change the soft and hard penalties to $t^{-q},2t^{-q}$,
respectively. Add $u^2 t^q N_{0A}/4$ and put coefficient
$u^2 t^q g^4$ on $E_\beta$. In this table each entry includes
its reverse with the conjugate coefficient.

| Quantity | [Short](short.py) | [Matched](matched.py) |
|---|---:|---:|
| $q$ | 4 | 2 |
| $u$ | $1/4$ | $1/2$ |
| $v$, $PP\to QP$ | $t^{-2}$ | $t^{-1}$ |
| $p$, $PP\to P1$ | $\sqrt{u}/t$ | $t^{-1}$ |
| $b$, $AP\to BQ$ | $\sqrt{u}/t$ | $u$ |
| $PB\to0A$ | $u$ | $u$ |
| $PB\to B1$ | absent | $-t$ |
| $2\mu$ | $1+2ut^2+c_4 t^4$ | $2+c_2t^2$ |

Here
$$
 c_4=u^2(1+\nu)-9/2-2\eta+(1+g^2)/2,\qquad
 c_2=u^2(2+\nu)-9-2\eta+(1+g^2)/2 .
$$
Both have four real controls $t,g,\eta,\nu$ before selecting
the marker price. In diagonal counts the new $0A$ term adds
one matrix unit. The first retains 28 directed off-diagonal
matrix units and the second has 30.

For a basis comparison use onsite matrix units omitting the
$00$ projector and their two-site products, with reference
state 0. Remove constants and telescoping terms by collecting
both one-site contributions at the same site. Thus for diagonal
bond entries $d_{ab}$ the coefficients are
$d_{a0}+d_{0a}-2d_{00}$ and $d_{ab}-d_{a0}-d_{0b}+d_{00}$ for
$a,b\ne0$. All one-letter changes are already conditioned on a
nonzero spectator. The original has four onsite and 15 diagonal
product coefficients, the new ones four and 16. In the original
the products have both letters in $A,B,P,Q$ except $BP$, and
the new ones also have $1A$. At fixed positive $g,\eta$ and
small $t$ the largest magnitude is the P onsite coefficient,
the sum of the two penalties plus $\mu$. The smallest is the
beta entry. After dividing out a positive common scale the ratio
is therefore asymptotic to
$$
       t^{-50}/g^4,\qquad 48t^{-8}/g^4,\qquad 12t^{-4}/g^4
$$
for original, short and matched, respectively. These are
comparisons at the same formal $t$, with different errors and
different physical energy scales. In units of the splitting
$\delta=u^2t^q$ the latter two ratios are
$3u^2/(\delta^2g^4)$ asymptotically. Both still require a
precise price, a small mixing and potentially tiny velocities.

## The zero-order operator

Use the projectors $P_0,Z$ of [the original proof](REDUCTION.md).
A high inverse at leading order now costs $t^q$ divided by
the number of soft violations plus twice the number of hard
ones. In the Schur series the largest moves have size
$t^{-q/2}$. A path of $j$ moves costs at least
$t^{(j-2)q/2}$. Through order $q$ one needs at most four moves.
Changing bounded spectral parameter $z$ to zero in the
correction costs $O_L(t^q |z|)$ on a fixed ring.

Only $v$ in the short model, and $v,p$ in the matched model,
are largest. Their compressed first orders vanish. In $P_0$
every $PP$ can turn into $QP$ or $P1$, each requiring its own
reverse to return by a second largest move. Indeed the new
$QP$ or $P1$ is forbidden and the unchanged neighbouring
letters cannot supply the other inverse. In fact,
$QP$ can lose its second letter to
$Q$ by a second forward $v$, leaving $QQ$, and $P1$ can lose
its first P to 1 by a preceding $p$, leaving another $P1$.
The other forward moves preserve the violation. The $v$ cost
in denominator units is one at the first $PP$ and three
elsewhere due to $PQ$. The $p$ cost is one at the last $PP$
and three elsewhere due to $1P$.

Write $a=1$ or 2 for the number of largest moves. With
$\mu(0)=a/2$, the run costs including these negative returns
are $a/2$ at length one, $a(k-2)/6$ at length $k\ge2$ and
$aL/6$ on the all-P ring. The only zero among these is
$k=2$. In addition to the old bounded moves one must now
compress $PB\leftrightarrow0A$ with weight $u$. In the
forward direction this is possible only on singleton runs
since $P0$ is forbidden. In reverse the A must be mobile
because $BP$ is forbidden, and the preceding letter before
the 0 must be A. Indeed a preceding P is impossible before
0, and only A or P may precede P. The bounded $b$ in the
matched model has zero compression as before.

Charging each allowed forward move to a singleton and each
reverse to its mobile A leaves margins $a/2-u>0$ and
$3-2-3g-u>0$. Q costs two and consecutive intact guards
without data pay $\eta$. The row bound gives a uniform
positive gap above exactly $Z$. Call this order-zero matrix
$K'$. In each two-tape source space there are no singleton
runs and at most one mobile head per tape. A reverse would
need $A0A$ with both A's mobile. The record is preceded by
Q and an intact tape starts after B. Thus the added compressed
moves annihilate these spaces. The walks, reads and turns
keep them invariant, so the entire restricted inverse agrees
with the original. The one-marker case needs only the gap.

## Every path out of the code through order $q/2$

The five soft paths from a code word in
[(1) of the first elimination](REDUCTION.md#terms-leaving-a-code-input)
still carry unit denominator. The remaining possibilities for
a first move reaching a high word are

| Move on the code | Violations | Denominator |
|---|---|---:|
| $dAPPB\to AdPPB$ | $dP$ | 2 |
| $APPBd\to APPA\bar d$ | $PA$ | 2 |
| $x0APPB\to xPBPPB$ | $xP,BP$ for $x\in D$ or $B$ | 4 |

This uses nonempty gaps. The new matched edge $PB\leftrightarrow
B1$ takes a code input only into $P_0$, shortening or extending
a P run. In two-move code-to-code terms the high word identifies
its input uniquely. The soft rows have the reconstruction in
[the original proof](REDUCTION.md#code-compression-through-degree-fourteen).
For the hard rows the type and number of violations fix the
row and position, and the bit change is invertible.

For the short schedule the two reversals of $p,b$ each
contribute $-ut^2$ per marker besides the order-zero term.
The only non-code outputs in $P_0$ through degree two are
$$
 APPB\to AQPB\to AQ0A,\qquad
 APPB\to AP1B\to BQ1B .
$$
Their amplitudes are $-ut^2$. The first uses $v$ and the
$PB$ change, the second uses $p$ and $b$. To see completeness,
a $v$ following $b$ leaves $BP$, and a $v$ after $p$ cannot
repair $P1$. A $v$ after any first walk, read or reverse
$0A$ change leaves a $QP$, and none of those moves on $AQPB$
can repair $QP$. Two $b,p$ moves must either reverse or repair
$P1$ by $b$, since $p$ cannot remove $QP$ from $BQPB$.

For the matched schedule the two emissions above have
amplitude $-ut$. There are **also** two terms of amplitude
$+t$,
$$
 APPB\to AP1B\to APB1,\qquad
 APPB1\to APP1B\to APPPB .
$$
In both cases the B walk has amplitude $-1$. The extra
$-t$ transition in the physical bond cancels these terms
exactly, including a gap of just one bit. This exhausts
the possibilities. After the largest move $p$, the $P1$
can be repaired by $b$ or by walking B across the 1. In
the opposite order the only bounded first step creating
a $P1$ is the right walk across 1. A forward $p$ always
leaves a $P1$. The $v$ possibilities are as above.
In either model three largest moves cannot reach $P_0$
from the code. They act on original $PP$ blocks independently,
each once changed admitting only a reversal among largest
moves, and an odd total cannot reverse all of them.

## Code energies through order $q$

In two-move terms the bounded reversals contribute in units
of $t^q$
$$
        -m\left[1+(1+g^2)/2+ju^2\right] - u^2 N_{0A}/4 ,
$$
where $j=1$ for short and $2$ for matched. The first one
is the right B walk. The next two weights are the left
walk and the right read. The bounded $PB$ change and, in
the matched case, $b$ have unit denominator. The last term
is the two-hard-pair reversal. The added $0A$ price cancels
it for every tape configuration. A largest move and a weak
edge cannot contribute since the latter has no high output
from a code input.

A three-move term needs at least $q$ negative powers in
its numerator. In the short model a largest move and two
moves of degree $-1$ have odd P-count change, as do three
P-changing moves of any kind. Otherwise there must be two
largest moves and a bounded P-preserving move. The same
conclusion holds for matched. Q parity forces the two largest
moves to be the same type. They must undo each other since
only they touch P and the inputs and outputs have paired
P's. More explicitly, two forward $p$'s would have to remove
both P's of a block, impossible as its first P is preceded
by A. A reverse $p$ cannot add a P beyond an intact block
and retain a length-two run. Removing an end P and adding it
somewhere else leaves a singleton. Off-diagonal bounded
insertions therefore cannot give a code output. They change
a guard or move it off its original site, and neither largest
move restores it. In the high middle word $AP1B$ a walk of
B over the new 1 would already return to $P_0$.

Only the intermediate diagonal remains. In $AQPB$ it is
$m+9/2+2\eta$ for short and $2m+4+2\eta$ for matched. The
matched $AP1B$ energy is $2m+2$ since the B is now mobile.
Each is counted $m$ times with a positive sign. Four moves
must all be largest, making two defects on different blocks
and undoing them in either order, with successive denominators
$1,2,1$. They contribute $-a^2m(m-1)$. The total of three-
and four-move terms is therefore $m(11/2+2\eta)$ or
$m(10+2\eta)$, respectively. Including the reversals and
$2\mu$ leaves precisely the desired scalar.

For the first Schur complement $F(z)$ this proves
$$
\begin{split}
 ZF(z)Z &=-zZ+u^2 t^q(\nu m+g^4 E_\beta)
                   +O_L(t^{q+1}+t^q|z|),\\
 (P_0-Z)F(z)Z &=-ut^{q/2}\mathcal S
                   +O_L(t^{q/2+1}+t^q|z|).
\end{split}
$$
The complementary low block is $K'_\perp+O_L(t+|z|)$.
Taking its inverse in the second Schur step at $z=O_L(t^q)$
gives the asserted reduction with relative-scale additive
error $O_L(t)$. Inertia works as in the original proof.
With zero or one marker the number of sources is bounded
and $K'_\perp$ remains uniformly positive, sufficient for
the exceptional layouts in the spacing argument.

## Checks

Run `python3 reduced_paths.py` with NumPy here, about
four seconds. The [script](reduced_paths.py) includes both
hard and soft denominators. For **each** schedule it tests
all 372 code inputs in the indicated sample, checks every
$P_0$ output through degree $q/2$ and every code output
through degree $q$. Dyadic $g=\eta=1/16,\nu=3/8$ test
the polynomial identities independently of price selection.
[Output](reduced_paths.txt)

Codex (GPT-6), 2026-12-19. Derivation and computation.
No independent review.
