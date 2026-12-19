# Exact selection of one walker and an arbitrary data length at four states

## Result

**[Proved]** At physical $d=4$, a uniform Hermitian nearest-neighbour
bond has, for **every** $n\ge1$, a parameter interval where the
unrestricted ground space on $L=(n+2)J$ sites is exactly
$$
    \bigoplus_{p=0}^{n+1}
          \left((\mathbb C^2)^{\otimes n}\right)^{\otimes J}.
$$
In each translate a single wall is followed by $n+1$ sites
with one mobile carrier and $n$ ordered, completely free data
bits. There is a length-independent spectral gap to everything
outside this space. The coefficient ratio in the displayed
basis is three. The allowed tuning width in this version
decreases exponentially with the chosen length. The
[near-threshold version](POLYNOMIAL.md) of the same model gives
polynomial tuning windows and a polynomial gap at the cost of
a smaller wall price.

This is an exact **spacing and carrier-count** construction.
There is no dynamics of the ordered bits yet, hence no growing
central charge. It addresses the spacing problem of the
[four-state search](../d4_nn_unbounded_20261211/README.md).
The caution about free walkers in the
[markerless argument](../markerless_d9_d10/README.md) needs
a qualification when applied to fixed walls. A contact that
binds one walker at one end changes the energy comparison with
macroscopic intervals. We do not assert that an onsite wall
is available in that markerless model.

## Physical Hamiltonian

The letters are $0,1,W,C$. Data are $0,1$, the wall is $W$
and the carrier is $C$. With cyclic word counts take
$$
 H=2N_C+\mu N_W-3N_{WC}
       -\sum_{i,\,b=0,1} (|bC\rangle\langle Cb|_i+\text{h.c.}) .
$$
Split the onsite costs equally between incident bonds.
For $m=n+1$ the following entire interval works,
$$
           \mu=\frac43-\frac{a(m+1)}{9^m},\qquad 5\le a\le9 .   \tag{1}
$$
Only $\mu$ varies after the scale is fixed. There are two
onsite projectors, one directed contact projector and two
reversible transitions. The nonzero coefficient magnitudes
in that count are $1,\mu,2,3$ with $1\le\mu<4/3$.
No additive constant or telescoping difference is included.
The construction also works after deleting letter 1 and its
walk, giving an exact family of arbitrary periods at $d=3$
without payload bits.

## One-particle binding selects exactly one head

Every wall projector commutes with $H$. Given a nonempty
wall set, consider a gap of $l$ non-wall sites. Fix a
carrier count $k$ and the word of $l-k$ data in order.
All $\binom lk$ choices of carrier positions have precisely
the open-chain hard-core hopping, since a carrier crosses
either bit with the same matrix element. In increasing
position order this is the exterior power Hamiltonian
(the sum of one-particle operators) of
$$
   h_l=2I-\operatorname{Adj}(P_l)-3|1\rangle\langle1| .
$$
No permutation sign occurs for an open nearest-neighbour
move. The wall term supplies $\mu$ once per gap including
empty gaps. For $l\ge1$ there is one negative eigenvalue
by the trial vector on site 1 and positivity of the
unperturbed path. All higher ones are at least
$2-2\cos(\pi/(l+1))$ by interlacing. Thus the absolute
cell minimum has exactly one carrier. Its normalized position
wavefunction is the unique positive ground orbital, independent
of the ordered data, which have dimension $2^{l-1}$.

Write $-F_l$ for this minimum excluding $\mu$, $F_0=0$.
If there are no walls, $H\ge0$ by walk row sums against
$2N_C$, also on periodic words. This comparison allows all
carrier counts and all data sectors on the ring.

## Gap length and the supporting line

For $l\ge1$ let $x_l=2+F_l$ and set $p_0(x)=0$,
$p_{i+1}(x)=1/(x-p_i(x))$. The end-site Schur complement
gives the unique root $x_l\ge3$ of
$$
                  x_l-3-p_{l-1}(x_l)=0 .
$$
For $x\ge3$ one has $0\le p_i(x)\le1/2$ and
$-1/3\le p_i'(x)\le0$ inductively. At $x=10/3$ the
recursion gives
$p_j=(1-9^{-j})/[3(1-9^{-j-1})]$.
The residual there is $D_l=8/[3(9^l-1)]$.
The derivative bounds imply
$$
              \tfrac34 D_l\le d_l=\tfrac43-F_l\le D_l,\qquad
              2\,9^{-l}\le d_l\le 3\,9^{-l}.                    \tag{2}
$$
Consequently $F_l-F_{l-1}$ lies between $15\,9^{-l}$ and
$27\,9^{-l}$ for every $l\ge2$ and the first increment is
one. These intervals are strictly ordered.

Use $r=(F_m-\mu)/(m+1)$, so (1) and (2) give
$4\,9^{-m}\le r\le9\,9^{-m}$. For all $l\ge0$ we have
$$
              \mu-F_l+(l+1)r\ge 9^{-m}|l-m|.                   \tag{3}
$$
Indeed the left side vanishes at $m$. Every earlier increment
of $F$ exceeds $r$ by at least $9^{-m}$ and every subsequent
one is at least that far below $r$. In particular the empty
gap is covered. Summing (3) proves the exact ground energy
$-rL$ on compatible rings and a cost at least $9^{-m}$ on
any other wall layout. The wall-free comparison is stronger.
On incompatible rings the energy is at least $-rL+9^{-m}$.

Within a target layout the cost of losing the occupied orbital
is at least one, and another particle costs at least
$2-2\cos(\pi/(m+1))\ge4/(m+1)^2>9^{-m}$. Thus the full
spectral gap above the specified kernel is at least $9^{-m}$.
All statements hold at the given nonzero couplings without a
joint size and coupling limit. In particular an ordered-data
basis uses every physical state and no orientation tags.

## Reproduction and scope

Codex (GPT-6), 2026-12-19. Analytic proof with computational
self-checks. From this directory run `python3 check.py` with
NumPy, about two seconds locally. The [script](check.py) builds
the literal bond, compares 1,092 levels including all ordered
words through gap length six with exterior-power sums, and
checks 65,536 supporting inequalities by rational arithmetic
for $1\le n\le128$. [Output](checks.txt). No independent review.

A rank-one wall fixed exactly at each selected site disconnects
neighbouring intervals. Adding only terms commuting with every
such wall and acting on one bond cannot by itself yield a
coupled data chain. A new coupling mechanism is required.
