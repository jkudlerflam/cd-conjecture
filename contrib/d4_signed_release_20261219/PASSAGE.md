# An interaction across arbitrarily long four-state tapes

**[Proved, first data order.]** Take the [scaled reads](DOUBLE.md)
with $n\ge3$, $J\ge3$ and either set of upper penalties. On the
uniformly selected layout, the first non-scalar coefficient,
at order $\epsilon^6$, is a sum of one-tape operators and a
**diagonal nearest-tape interaction**. The latter has nonzero
mixed differences between *every* bit of the left tape and the
first $n-2$ bits of the right tape. In fact it has a nonzero
term involving all $2n-2$ of these bits at once. This holds
even without the stationary reads, thus with nine reversible
pairs for the tied bond. All these bits are physical data sites
in the fixed-ring high and weak limits of the selector.

The interaction below depends on whether a moving A may
sit next to a moving B across a given bit. The original
four-run temporarily dissolves. This gives a coupling of the
data across a marker at $d=4$. It is a classical part of the
coefficient and does not itself establish quantum transport,
a quadratic band or a growing central charge.

## A four-particle Green function

Put $d=n+2$. In the [cut notation](DOUBLE.md#organizing-the-excursions)
put the central marker at 0 and its neighbours at $-d,d$.
The intervening bits in order are
$$
            1\,y_1\cdots y_n\,1\quad 1\,x_1\cdots x_n\,1 .
$$
Use the binary variables
$$
       a_{j-d}=1-y_j\quad(1\le j\le n),\qquad
       a_{-1}=0,\quad a_0=1,\quad a_j=x_j\quad(1\le j\le n-2).
$$
Form the graph of four ordered cuts
$$
    -d<p<q<r<s<d,\qquad q=p+1\ \Longrightarrow\ a_p=1 .
$$
Edges move one coordinate by one, subject to the displayed
conditions. Call the adjacency matrix $A(a)$.

On $1,\ldots,n+1$ let $G_1$ be the inverse of the path with
diagonal $m+f(3)$ and hop $-w$. Let $G_2$ be the inverse
on two different ordered cuts there, with diagonal $2m+f(2)$
and hop $-w$ in either coordinate. The function $f$ is the
carrier run price before release. Define
$$
      v_{ij}=\mathbf1_{i=1}(G_1)_{j1},\qquad
      u_{pqrs}=\mathbf1_{p=0,q=1}(G_2 v)_{rs} .
$$
In the second formula evaluate the subscript on the right
only for nonzero indicator. The entire contribution of this
dissolution to the coefficient on a fixed layout is
$$
             -D(y,x)=-u^t(4m I-w A(a))^{-1}u .                  \tag{5}
$$
All inverses exist by $m>2w$, the positive shortened prices
and the degree bounds 2, 4 and 8. Every indicated nonzero
source entry is positive by connectedness of the first two
path graphs.

## Which paths enter

Use the zero-layout Schur complement. Energy and price
insertions count at least two weak powers each and cannot
open a marker. As long as every original run has at least
two sites left, its left edge and the intervening guards
are fixed in the following sense. It can lose or regain
sites only on the right by exchanging a carrier with the
gap immediately on its right. The neighbouring gap on its
left still ends at the same guard. All Hamiltonian terms
with these boundaries fixed act separately in the resulting
cells, even when several cells are excited.

More explicitly, at six weak operations split the path
after three and consider the states reachable from each
end. Through three operations there can be no newly
assembled run elsewhere. Two free carriers require at
least two emissions, producing two B's. A single further
operation cannot fuse these two into a long run. Only
a reversed emission can grow an existing stack at that
stage. A stack can first dissolve at operation three,
by three releases from the very same four-run. All
other stacks are then intact. At the central inverse
the zero-order operator preserves the remaining long
runs and the singleton order. Thus both sides must
have dissolved a marker in the same gap of the remaining
layout. On uniform layouts its original position is fixed
by those other markers. A change to another spacing can
affect eigenvalues only beyond this order, because the
spacing gap is of order $\epsilon^2$ and the earlier
terms preserve layouts.

For paths with no dissolution, a gap active on both
sides of a surviving stack has no effect on its opposite
gap. If multiple gaps contribute, each has at least two
operations and hence at most four. Their product returns
are scalar on the bits even with interleaved time intervals.
Indeed the [single-head closure](README.md#scalar-one-head-inverse-with-1)
also holds for heat kernels by spectral calculus. During
an excursion one retains the internal weak single-head
terms, expands the heat kernel and sums their possible
positions in time. The leading two-head excursion through
four operations uses only B's, independently of the bits.
Equivalently restrict to no dissolution by disallowing
the last step out of two-run stacks in each cell. This
is a tensor sum on the corresponding cell spaces at fixed
left edges, so its effective energies and eigenstates
can be obtained cell by cell. The zero space there has
one chosen stack per cell through the orders used here.
Any further four-run in a cell would require extra
carriers, and the cell contains exactly four. Thus the
only possibly non-scalar terms without dissolution are
one-cell operators. Energy dependence and normalization
corrections from lower orders are scalar on the chosen
layouts.

## Deriving (5)

The first two releases and their intervening inverse
steps give $G_2v$ by [(4)](DOUBLE.md). The third release
leaves an A at 0 and a B at 1 with the other B's to their
right. It requires the first cut to be free beforehand.
All three releases have sign $+1$ across a guard 1.
Neither a stationary read nor an internal species-changing
hop has an available weak power on either side. The
overall sign is negative by the Schur complement.

In the middle inverse the four singletons are therefore
A,B,B,B in that order. The B's cross a bit unchanged.
The A flips each bit it crosses, so at position $p$
the flipped bits are exactly those on the segment from
0 to $p$. This is independent of the path history.
In particular if the first two cuts are neighbours,
their intervening bit is flipped from its original value
precisely when $p<0$. It must now be 1 to avoid $A0B$.
This is exactly $a_p=1$. Two B's across either bit are
allowed. The two flanking stacks cannot be entered.
The middle inverse is consequently the one in (5).
Returning to $p=0$ restores every bit. There is no
off-diagonal data operation from this channel.

## Strict mixed differences

Expand the inverse in walks, with coefficient
$w^k/(4m)^{k+1}$ at length $k$. Each walk contributes
the product of all switches it visits in an adjacent
first-pair configuration. Replace repeated switches by
a single copy. The resulting multilinear polynomial for
$D$ has nonnegative coefficients. The constant forbidden
switch at $-1$ kills a walk and the switch at 0 costs
nothing.

Every subset of variable switches can be visited in a
single returning walk from $(0,1,2,3)$ without visiting
other variable switches. To see this, first move the
last three particles to the rightmost cuts, rightmost
first. This can meet only the contact at 0. Move the
first particle to any prescribed $p$ with
$-d+1\le p\le n-2$. For the maximal $p$ its contact is
already present. Otherwise move the second particle left
to $p+1$ to create that contact. Retrace the path.
Concatenate these excursions for the prescribed subset.
In particular no forbidden contact at $-1$ is needed.
The source includes $(0,1,2,3)$ with positive weight.

It follows that **every** multilinear coefficient in
the active switches is strictly positive, even the one
of degree $2n-2$. A mixed difference in any chosen
switches is positive with all the other variables
arbitrarily fixed. For the *energy* the sign is reversed
in the switch variables. In the original bits a single
left and right mixed difference of the energy is
strictly positive. No one-cell term can cancel it.

Run `OPENBLAS_NUM_THREADS=1 python3 passage.py` with NumPy
and SciPy in a few seconds. The [physical-word checks](passage.py)
test the full graph and moves on all 64 pairs of three-bit
words and four pairs each at lengths four and five.
The [mixed gains](passage.txt) illustrate the small size
of the interaction. Strictness follows from the walk proof.
Codex GPT-6, 2026-12-19. No independent review.
