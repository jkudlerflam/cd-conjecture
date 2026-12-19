# Using the bit after a moving letter as its memory

## Claim and scope

**[Proved, fixed-length high-energy reduction and two open
legs.]** A uniform Hermitian nearest-neighbour bond on
four physical states implements a conditional three-site
hop with just one low transport letter. Either end of the
resulting path sees a full set of anticommuting strings.
The paired response below has full rank for every length.
It is reflected. There is no assertion of many crossings,
a physical pair source or marker spacing, or any microscopic
Virasoro charge.

## Bond

Use data $0,1$, a letter $C$ and a high letter $W$.
All Pauli matrices are ordinary in the bit basis and
vanish elsewhere. Let $N$ count occurrences, and sum all
bond expressions over translates, sharing site prices
evenly. For $w>0$ set
$$
 v_s=(|0\rangle+i(-1)^s|1\rangle)/\sqrt2,\qquad
 F=|v_1 W\rangle\langle C1|,\qquad
 J=\sum_x |W x\rangle\langle C,1-x|.
$$
Take the bond sum
$$
 \begin{split}
 & U N_W+\sqrt{Uw}(F+J+\mathrm{h.c.})
   +w(2N_{C1}+N_{C0})\\
 &\quad-w(|v_0 C\rangle\langle C0|+\mathrm{h.c.})
   +m N_C+h|C\rangle\langle C|\otimes Y .                 \tag{1}
 \end{split}
$$
This conserves $N_C+N_W$. There are seven reversible
matrix-unit pairs, two diagonal contacts and two site
prices. Four real parameters including scale occur.
The ratio of the $F$ to ordinary hop matrix elements is
$\sqrt{U/w}$, which survives shifts and bond gradients.

Take $U\to\infty$ first on any fixed ring of length
at least four or on a fixed line with the site prices
also charged at its ends. The bounded spectrum comes
from no $W$. A first virtual move creates exactly one
$W$, so the Schur correction is minus $w$ times the
Gram operator of the summed $F+J$ on this space. Higher
returns are $O_L(U^{-1/2})$ by finite matrix inversion
at bounded energy. The same-bond correction cancels
the two contacts. The only different-bond pair creating
the same high site uses $F$ to its left and $J$ to its
right. Thus one adds exactly
$$
 -w\sum_x |v_1 C,1-x\rangle\langle C1x| +\mathrm{h.c.}
$$
to the second line of (1), with no restriction on other
$C$ letters. In particular the direct $C0$ hop still
works without a following bit.

## Leg calculation

Use one $C$ on an open line with $n+1$ spins, with
the position after the last spin removed by a further
infinite price on the last site for $C$. Positions
$j=0,\ldots,n$ have $j$ spins to their left. A forward
step across spin $j$ acts on spins $j,j+1$ by $-wG_j$,
where
$$
 G|s x\rangle=|v_s\rangle\otimes X^s|x\rangle .
$$
The read at $j$ is $hY_{j+1}$. At the start of a leg
call the spin immediately after $C$ its memory. Number
the other spins $1,\ldots,n$ in their physical order.
For these data write $P=\prod Z_i$, $\beta_i=Z_{<i}Y_i$.
Use $m>2w+|h|,\ h\ne0$.

From position zero identify the spin coordinates at $j$
by $G_j\cdots G_1$, and from position $n$ by
$G_{j+1}^\dagger\cdots G_n^\dagger$. The hop in those
coordinates is $-wI$. In each gauge the read is
$hY_c$ at the start, with $c$ the memory, and at
distance $r=1,\ldots,n$ it is respectively
$$
 h Z_c\beta_r,\qquad h X_c\, iP\beta_{n+1-r}.                 \tag{2}
$$
Indeed conjugating second-spin $Y,Z$ by $G^\dagger$
puts $Z$ on the first and retains the second operator.
Conjugating first-spin $Y,X$ by $G$ yields $X\otimes X$
and $Z\otimes X$. Use $iP\beta_i=X_i Z_{>i}$.

In each list the $n+1$ operators after dividing by $h$
are pairwise anticommuting Hermitian involutions.
At every time $t$ the starting block of the heat
operator is a scalar plus a real linear combination
of the list with coefficients $f_0(t),\ldots,f_n(t)$,
identical in distance order for both gauges.
In fact eliminate from the opposite end in the shifted
inverse. The inverse of a scalar plus a Clifford vector
negates the vector and divides by scalar squared less
squared vector norm. The hop transmits this form to the
next step. Expansion at large shift gives the statement
for each power and hence the heat operator. Each $f_r$
starts with $-hw^{2r} t^{2r+1}/(2r+1)!$ from the unique
shortest round trip reading at distance $r$.
Thus $G_*=\int_0^\infty f f^t\,dt>0$ on the $n$ data
coordinates, deleting $f_0$. Convergence uses the
strict lower bound on the two legs.

Pair the backwards leg on the left and the forward leg
on the right. Evaluate the negative inverse of the sum
of the two leg operators at their starts, tracing the
memories against $(I+\rho X_c\otimes Z_c)/4$,
$0<|\rho|\le1$. Heat integration and (2) give, up to
a scalar,
$$
 -\rho\sum_{ij}(R G_*)_{ij}\,iP\beta_i\otimes\beta_j ,
 \qquad R_{ij}=[i+j=n+1].
$$
The reflection matters. By the [crossing criterion](../d4_domain_reader_20261219/PAYLOAD.md#crossing-criterion)
the active Bloch kernel at $0,\pi$ has dimension
$n-2\operatorname{rank}(G_*)_{+-}$ in the two reflection
spaces. Full transfer rank alone gives no large charge.

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 relay.py` with NumPy and SciPy here in
about one second. The [script](relay.py) tests the virtual
correction on all $3240$ columns of rings of length four
through seven. It also assembles both physical leg matrices
at $n=1,\ldots,5$ and tests gauges, anticommutation
and a heat block at $w=1,h=0.71,m=3.2,t=1.17$.
[Output](relay.txt).

## Follow-up

A [second bond](EDGE.md) implements the two-species
edge walk on every allowed tiling. It gives the
unbounded leading count under the recorded-source
and endpoint hypotheses of the edge theorem.

The [guarded bond](WALL.md) also selects fixed
walls with no restriction on the sector. On the
intervening tapes the very same edge walk is available.

A [nine-pair variant](RELEASE.md) has a virtual
emission from the left of an intact dimer with
an exact finite-ring reduction.

The [spacing proof](SELECTION.md) selects
$n$ traversed bits and one unused bit in period
$n+7$ for every $n\ge1$ with these nine pairs.
It includes a polynomial price margin in the
leading coefficient.
