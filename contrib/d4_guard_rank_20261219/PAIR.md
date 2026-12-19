# A two-carrier release reads every bit of both tapes at fourth order

**[Proved, unrestricted fixed-ring successive limits.]** For every
$n\ge1$, $L=(n+6)J$, $J\ge3$, a nearest-neighbour chain on four
physical letters selects the translates of
$$
                1AAAA1\,x_1\cdots x_n
$$
with all bits free, at second order. At fourth order a
two-carrier Green function couples every bit of each tape to
every bit of its neighbour. Even the product of all $2n$
occupation variables occurs with strictly nonzero coefficient.
There is an optional transverse field on all data bits at this
same order. This is a different perturbation from the
[sixth-order passage](../d4_signed_release_20261219/PASSAGE.md).
The interaction alone gives no growing central charge.

## Physical interaction

Use the [tied bond (31)](../d4_long_marker_20261219/TIED.md)
with $w=1/4$, $\delta=w/[6(n+2)^2]$, $m=2w+3\delta$,
no stationary reads and the
[signed release](../d4_signed_release_20261219/README.md).
Use its [spacing price](../d4_long_marker_20261219/SPACING.md#a-price-and-its-window)
with $z=m+\delta$ and $h=l=0$. Change only the **second** square,
by using the vector
$$
         \sqrt U|BA\rangle-t|A0\rangle-\epsilon^2|11\rangle .
                                                               \tag{3}
$$
Optionally add $-\epsilon^4 g\sum_i X_{D,i}$ with $X_D$ the
exchange of 0 and 1, zero on the two carriers, $g\ge0$ fixed.
Take $U$, then $t$ to infinity, then $\epsilon\downarrow0$
at fixed length. With site terms separate there are eleven
reversible bond pairs, seven diagonal entries, two equal
carrier prices and the optional site exchange. Relative to the
nine-pair no-read model (3) adds $BA\leftrightarrow 11$
and $A0\leftrightarrow 11$, one diagonal, no parameter.
After fixing units and $n$ the continuous inputs are
$U,t,\epsilon,\nu$ and optionally $g$. The magnitude ratio
$\sqrt U t/w$ between $0A\leftrightarrow BB$ and
$A0\leftrightarrow1A$ is invariant under gradients and
constant shifts. There is still a large hierarchy.

## A column which vanishes in only one direction

In the two high limits the square is the Gram matrix of
$R+\epsilon^2 S$ on [guarded words](../d4_long_marker_20261219/GUARDS.md#whole-finite-energy-operator).
Here $R$ is the projected $AA\to-AB$ target, $S$ the projected
$11\to BA$ target. Project off the same high word and fast
columns as in the [tied calculation](../d4_long_marker_20261219/TIED.md#the-simultaneous-minimum).
On every uniformly spaced zero word $v$,
$$
       S v=0,\qquad S^\dagger Rv=\tfrac14
             \sum_{\text{markers of }v}|v[AAAA\to A11A]\rangle .       \tag{4}
$$
Indeed the $BA$ emission from two bits has a single charge
unless a carrier precedes them. In that case it follows a
four-run, and there is another bit after the two emitted
sites because $n\ge1$. The fast column with this $11$ replaced
by $A0$ reproduces the target exactly and has no other
multi-charge outputs.

For the reverse pairing the old residual is orthogonal to all
fast columns, so pair it against the raw new target. On the
four-run its one nontrivial minimized mismatch in (32) of the
tied calculation has a single B at site 2 and a double B
on sites 3 and 4. The latter cannot come from the new target.
In the former word the BA edge starts at site 2. Its old
target is $-1$ at the preceding AB and $-1/2$ at BA from the
minimizing hole. Subtraction of the two-edge mean gives
$+1/4$ at BA. An exterior BA in any other region cannot
pair there. The preimage $A11A$ is legal. This proves (4).

## Complete first splitting

The unperturbed zero layouts consist of four-runs with two
1 guards, possibly shared, and otherwise arbitrary bits.
The new cross term changes the carrier count by $\pm2$,
since the projected targets retain their output carrier
count in the high quotient and each fast column adds one.
Every zero layout has count divisible by four. The old walks
and signed releases preserve that count. Thus one cross term
cannot join any zero layouts even with arbitrary old
insertions. This leaves the full second-order spacing and
the scalar third order unchanged. The [signed fourth-order
calculation](../d4_signed_release_20261219/DOUBLE.md) with
zero reads makes the old terms scalar on the selected layouts.
There is no third-order mixing which could pay the
second-order spacing denominator.

In the new fourth-order terms $S^\dagger S$ vanishes there.
The negative second return of the cross term is therefore
the entire addition besides the field. From either selected
endpoint, (4) leaves every other marker fixed, and exactly
two A singletons. Their unperturbed motion cannot change
the remaining markers, fuse the pair, or cross another
marker by [the guarded walk](../d4_long_marker_20261219/WALKS.md#invariance-and-energy-bound).
The remaining $J-1$ markers fix the original translate and
the missing position. Only restoration at the same position
can finish a selected return. The two walkers must then
be at their starting cuts. The field projects only onto
the free bits, since it cannot change a required guard.

Write $y,x$ for the two tapes from left to right. Up to a
scalar, the fourth coefficient in each translate is
$$
        -\tfrac1{16}\sum_{\text{junctions}}D(y,x)
                        -g\sum_{\text{free bits}}X_D .             \tag{5}
$$
These coefficient calculations use finite-dimensional
complement inverses. First the order-one gap separates
all nonzero layouts, then the $O(\epsilon^2)$ spacing gap
separates wrong layouts. Terms beyond fourth order and
the second return across that last gap of fourth-order
matrix elements are $o_L(\epsilon^4)$.

## The graph

Set $d=n+2$. Number the surviving marker cuts $-d,2+d$,
with the two new bits at indices 0 and 1, a bit $b_i$
lying between cuts $i,i+1$. In increasing order the bits
are
$$
              1\,y_1\ldots y_n\,1\quad11\quad1\,x_1\ldots x_n\,1 .
$$
Take all vertices $-d<p<q<2+d$ with unit coordinate moves,
**except** that $(i,i+1)$ is present according to
$$
 a_i=\begin{cases}
    1&i=0,1,\\
    0&i=-1,2,\\
    1-b_i&\text{otherwise}.
 \end{cases}
$$
With adjacency $A$ and $o=(0,2)$ put
$$
                     D(y,x)=[(2m I-w A)^{-1}]_{oo}.               \tag{6}
$$
Each A crosses a bit by flipping it. The bit at $i$ has
therefore flipped by the change modulo two in the number
of walkers at cuts at most $i$. In an adjacent pair the
latter number is one, initially one for $i=0,1$ and
even otherwise. The test is precisely the exclusion of
$A0A$. These flips depend only on the current cuts, so
the return is diagonal in the initial bits. Each walker
costs $m$, and $2m>4w$ makes the positive walk expansion
absolutely convergent.

In the unique multilinear expansion in the switches
$1-y_j,1-x_i$, a monomial coefficient sums precisely
the closed walks from $o$ visiting that set of variable
contacts and no others. The graph of nonadjacent pairs
is connected, and each variable contact attaches to it.
Thus **every** monomial coefficient is strictly positive,
even for all $2n$ bits at once. In particular all cross
second differences are positive at every setting of the
other bits.

## Check

Run `python3 pair_check.py 10` with standard Python,
about ten seconds on one CPU. [This check](pair_check.py)
uses the complete cyclic regular-word and fast-column
enumeration from [rods.py](rods.py). At lengths 7–10
it checks (4) wherever four-runs have no gap of exactly
two bits, including nonuniform data words and shared
guards. [Output](pair_check.txt).

Codex GPT-6, 2026-12-19. No independent review.
