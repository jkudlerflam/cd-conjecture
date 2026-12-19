# Cancellation and the two physical records

Use the [physical table](README.md). All estimates are in
operator norm on any fixed ring $L\ge5$ with the finite
controls held fixed. Denote the zero-penalty projector by
$P_0$ and the code projector by $Z$.

## The first Schur complement

Outside $P_0$ the diagonal high term $D_{\rm high}$ is at
least $t^{-12}$ and the remaining matrix has norm $O_L(t^{-6})$.
In a fixed bounded spectral window at parameter $z$, expand
the high inverse by a Neumann series. Include the two outside
couplings in each path and count a diagonal insertion as a
move. A path of $j\ge2$ moves contributes with sign
$(-1)^{j-1}$ and $j-1$ high denominators. Its smallest
possible order is $6j-12$. Thus only $j=2,3,4$ are needed
through degree 14. Visiting any hard pair gives at least
24 additional powers and can be omitted. At all remaining
intermediates the inverse is $t^{12}$ divided by the number
of $QP,P0,P1$ violations. Replacing $z$ by zero in the
correction costs $O_L(t^{12}|z|)$ by the resolvent identity.
The nonconstant part of $\mu$ in an intermediate diagonal
costs at least six extra powers on a path with a bounded
middle insertion and so is immaterial here.

Denote the four special reversible moves by $v,b,p,u$ in
table order (powers $-6,-3,-2,1$). None of $v,b,p$ connects
two words in $P_0$. In fact $QP,P1$ always violate, and
on replacing $AP$ by $BQ$ the next letter must be $P$ or
$B$, both forbidden after Q. At order one the only virtual
term is $v$ twice. In $P_0$ a maximal run $P^k$ in a word
not all P has a left guard A and a right guard B. The pair
$PP$ can become $QP$ without a hard pair only at the start
of a run of length $k\ge2$, because $PQ$ is hard. It must
be reversed at that same place to get back to $P_0$.
This gives minus one per such run.

It follows that, apart from $-zP_0$, the reduced matrix is
$K+O_L(t)$ where $K$ is as follows. Inside $P_0$ keep
the bounded diagonal at $\mu=1/2$, subtract one per run
of length at least two (nothing on the all-P ring), and
keep the bounded walks, reads and turns. All guards are
fixed under these compressed moves. Indeed changing either
guard by a walk or a flip violates the adjacent P condition.
A Q must be followed by a bit. That bit cannot be read
from its left, and swapping it with a head would put a
head immediately after Q. Thus it too is fixed.

Call an unguarded A or B mobile. $K$ has the following
positive costs.

* The run cost is $k/2-1_{k\ge2}$, zero only at $k=2$,
  and $L/2$ in total on an all-P ring.
* Q pays two. Every mobile carrier pays three against at
  most two walks, one read and two turns of total modulus
  at most $2+3g$. A turn counts here at its changed letter.
  All $CC$ and $CQ$ diagonal contacts are nonnegative.
* Without Q or mobile carriers, adjacent guards of consecutive
  runs cost $\eta$ on their $BA$ contact. Neither can turn.

Hence $K\ge c(P_0-Z)$ with $c>0$ independent of length, and
its kernel is precisely the code. All-data words are included.

## Terms leaving a code input

Write $m$ for the number of $APPB$ blocks. All gaps in a
code word are nonempty. Inside $P_0$ the only direct actions
on it are diagonal and the beta exchange. The bounded
walk and read on a guard violate a P constraint, and a
turn needs two adjacent carrier letters. Acting backwards
by $0A\to PB$ at a left guard creates $BP$, a hard pair.
The complete first-step list from a code input into the
soft high space is
$$
\begin{array}{c|c|c}
 \text{move}&\text{local change}&\text{violation}\\\hline
 v & APPB\to AQPB &QP\\
 b & APPB\to BQPB &QP\\
 p & APPB\to AP1B &P1\\
 u & APPB\to AP0A &P0\\
 \text{walk}& APPB d\to APP d B,\quad d=0,1 &P d .
\end{array}                                                     \tag{1}
$$
Walking the left guard would put data before P. Reading
on the right guard would put A after P. Both are hard.
All rows of (1) have exactly one violation, regardless of
the other bits.

Through degree seven the returns to $P_0$ of two moves
are the respective $v,v$ and $b,b$ reversals of weights
$-1,-t^6$ and the following two departures:
$$
 \begin{array}{ccccc}
 APPB&\to&AQPB&\to&AQ0A,\\
 APPB&\to&AP1B&\to&BQ1B .
 \end{array}
$$
Each has amplitude $-t^7$. To check completeness, a $QP$
cannot be removed by a bounded walk, read or turn. The
reverse $b$ needs $BQ$ and reverse $v$ on $BQPB$ would
create $BP$. Forward $p$ needs two P's. A new $v$ at the
end of $QP$ cannot help since its P is followed by B.
A $P1$ in $AP1B$ can be repaired at these powers by $b$
but has no adjacent pair of P's. A $P0$ after $u$ cannot
be repaired by $v$. The additional $P d$ in the last
row of (1) has two preceding P's including the one in
the violation. Changing the first one by $v$ leaves the
violation. Disjoint moves cannot remove it either.
Three moves through degree seven would have to be three
$v$'s, each changing a P into Q or conversely. On $P_0$
words the right neighbour of the new Q must be a bit,
which $v$ alone cannot supply from an initial P. Indeed
the first changed P is followed by a P or Q throughout
unless itself restored. Thus no Q can survive and three
moves cannot return.

## Code compression through degree fourteen

For a two-move contribution between code words the intermediate
must occur in the list (1) from **both** ends. At a $QP$ the
preceding letter distinguishes the two rows. At $P d$ the
preceding letter (A or P) distinguishes the walk from rows
$p,u$, and the bit distinguishes those rows. The location
and type reconstruct the original word uniquely. This gives
the diagonal per block
$$
                   -1-t^6-t^8-t^{14}-t^{12} .
$$
The walk contributes $-t^{12}$ for either data bit. Assigning
different costs to $P0,P1$ here would have introduced an
earlier data field.

For three moves require at least ten negative powers in
the numerator. The number of $v,b$ moves must be even since
only these change the Q count. The total number of
$v,b,p,u$ must be even too since each changes the parity
of the number of P letters. A single such move cannot supply
ten powers. The only remaining possibility is two $v$'s
and a bounded order-zero insertion. For a code-to-code path
this insertion must be between the two $v$'s: otherwise
both changes of P to Q and back would cancel without fixing
a changed guard. A bounded off-diagonal insertion in the
middle cannot restore the code either. In $AQPB$ the first
A cannot walk away or change species and still serve as
the left guard after $QP\to PP$. There is no mobile letter
away from the guards. The only term is therefore the
intermediate diagonal, with positive sign. The word after
the first $v$ has energy apart from the high term
$$
             (m-1)+3+2+1/2+2\eta=m+9/2+2\eta.
$$
Here the A next to Q is mobile and the other guard is still
next to P. This contributes $m(m+9/2+2\eta)t^{12}$.

For four moves all must be $v$. Each can only toggle the
first P of an original block, since the second P is followed
by B. Staying in the high space in the middle requires two
different toggles. There are $2m(m-1)$ paths with successive
violation counts $1,2,1$. Their net term is
$-m(m-1)t^{12}$. Together with the walk the degree-twelve
coefficient is $m(9/2+2\eta)$. The squared dependence on
the ring size has cancelled.

Adding $2\mu$ per marker leaves exactly $\nu m t^{14}$
plus the weak data exchange. These estimates apply also to
one marker and to an empty list of markers. Let $F(z)$ denote
the first Schur complement, including spectral subtraction.
We have proved
$$
\begin{split}
 ZF(z)Z &= -zZ+t^{14}(\nu m+g^4 E_\beta)
                        +O_L(t^{15}+t^{12}|z|),\\
 (P_0-Z)F(z)Z &=-t^7\mathcal S+O_L(t^8+t^{12}|z|).
\end{split}
$$
The remaining block on $P_0-Z$ is $K_\perp+O_L(t+|z|)$.
For a small fixed window it is positive and its inverse
differs from $K_\perp^{-1}$ by $O_L(t+|z|)$. Taking its
Schur complement proves (1) of [the statement](README.md)
at $z=O_L(t^{14})$ with unscaled error $O_L(t^{15})$.
Inertia at bounded multiples of $t^{14}$ brackets all
ordered code eigenvalues, and positivity of both eliminated
blocks excludes further low levels. The eliminated components
of eigenvectors tend to zero by back-substitution, of orders
at most $O_L(t^7)$ on $P_0-Z$ and $O_L(t^6)$ outside $P_0$.

## Identification on separated tapes

In the second inverse the positions of P and Q and all
guards are fixed. No Q can disappear. To return by
$\mathcal S^\dagger$ the same Q has to be used, with its
fixed next bit. When at least one other intact marker is
present the left and right intervals are distinct and each
contains one mobile head. Their ordered bits include exactly
the original data gap, because the record is fixed behind
the right head. The $BA\leftrightarrow BB$ flip against a
left B guard acts as $X_c$, while $AA\to BA$ with coefficient
$i$ against a right A guard gives $Y_c$. A turn changing
a guard instead is forbidden. The two allowed contacts
cost $\eta$ on either far end. The left head at Q pays
$2\eta$, and each mobile head costs three. All other intact
markers have zero leading energy. This proves the stated
two independent legs, summing to eight before the contact
and kinetic terms. The two $t^7$ emissions are real with
the same sign. The negative return uses the **sum**, twice
the average in the [two-species calculation](../two_rail_turn_20261219/README.md).

Proof by Codex (GPT-6), 2026-12-19. No independent review.
