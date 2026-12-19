# Four physical states on three consecutive sites

## Result

**[Proved, finite-ring reduction]** For every even $n\ge2$
there is a one-site translation-invariant Hermitian interaction
on **four physical states**, supported on **three consecutive
sites**, with the following properties. Choose $\eta>0$
sufficiently small at fixed $n$ and the price $\nu$ given
in [the band proof](BAND.md). On sufficiently long fixed
rings with $L=(n+6)J$ take $t\downarrow0$.

* If $g=t^{1/5}$, the lowest $(n+6)2^{nJ}$ states converge
  as a subspace to all translated concatenations
  $0 A A B B 1\, b_1\cdots b_n$, with arbitrary data bits in
  each cell. This comparison includes every sector of the
  physical Hamiltonian. The spacing cost is at order $t^4$.
  At order $t^4g^4$ the first data-dependent term is a free
  Majorana chain with $n$ nonzero slopes of each sign, counted
  with multiplicity. Its chiral Virasoro charges are
  $c_L=c_R=n/2$.
* Alternatively take sufficiently small fixed $g>0$ after
  choosing $n,\eta$, before choosing the ring size. The same
  layouts minimize the whole order-$t^4$ coefficient, and
  that coefficient on the uniform layouts remains quadratic
  with the same count. This compares sector minima. A wide
  data band can overlap the other sectors in this limit.

**[Computer-assisted examples]** For each even $n$ from 2
through 16 the explicit $\eta=2^{-3n-2}$ passes the
[positive symmetric-part test](certificates.txt). Thus the
leading free charges include 4, 5, 6, 7 and 8 on four-state
sites. The hierarchy is severe. At $n=16$ the spacing slack
per wrong bit in the leading comparison is about
$4.38\,10^{-27}$. No fixed-coupling microscopic CFT, separation
of multiple crossings or stability under interactions is proved.

**[Proved, fixed-coupling marker order]** The [uniform argument](../small_marker_order_20261219/README.md)
gives a physical marker Bragg peak, including marker fluctuations.
The fixed-ring restriction above still applies to the entire payload packet.

## What changes with four letters

The [five-state model](../d5_range3_20261219/README.md) has a
dedicated wall. Here the **same** letters A and B make markers
when adjacent and signed or unsigned walkers when isolated.
A long marker between two guards can shorten to a dimer in
two steps, releasing two heads and leaving two classical
records. The four histories have equal one-side marginals
but nonzero correlation. This realizes a variant of the
[two-species return](../two_rail_turn_20261219/README.md).
Two extra virtual moves give opposite far-end potentials.
A rescaling of the reflected pairs of profiles is essential
for proving an unbounded rank. The range is longer than the
[six-state nearest-neighbour construction](../d6_trimer_20261218/README.md).
The [four-state nearest-neighbour bound walker](../d4_boundary_20261219/README.md)
has exact spacing but no such data dynamics.

## Literal specification

Use $D_0=\{0,1\}, C=\{A,B\}$. All pattern counts $N_x$
are cyclic. Define $Q$ as the number of triples breaking any
of the following rules, counting a failed triple only once.

* Three C's must be $AAB$ or $ABB$.
* A bit followed by two C's must be $0AA$ or a bit followed
  by $BA$.
* Two C's followed by a bit must be $BB1$ or $BA$ followed
  by a bit.

All other triples pass. Define a second diagonal cost
$$
 \begin{split}
 D={}&N_{AAA}+N_{BBB}+N_{BBA}+N_{ABA}\\
    &+\sum_{d=0,1}\left[N_{dAB}+(1+2d)(N_{dBB}+N_{AAd})\right].
 \end{split}
$$
Write $m=N_{AA}$, $a=N_{BA}$, $h=N_C-4m-2a$.
These last counts have their intended meaning on $Q=0$.
There is no restriction on the physical Hilbert space.
Take the Hamiltonian
$$
 H=t^{-12}D+t^{-7}Q+3h+2a+(3\eta+2t^2+\nu t^4)m
 +J+g F+\sqrt{2\eta}\,t^{-6}U+t^{-5}V+t^4g^4 E_\beta .
$$

In the following entries sum over every lattice position
and include the Hermitian conjugate. Let $b,d=0,1$,
$s=A,B$, $\sigma_A(b)=(-1)^b,\ \sigma_B(b)=1$ and
$s_0=A,s_1=B,\ r_0=1,r_1=\sqrt2$.

| Operator | Input | Output | Amplitude in that operator |
|---|---|---|---:|
| $J$ | $s b$ | $b s$ | $-\sigma_s(b)(1-c_L-c_R)$ |
| $F$ | $A b d$ | $B(1-b)d$ | $1$ |
| $F$ | $B1A$ | $B1B$ | $1$ |
| $F$ | $A0A$ | $B0A$ | $i$ |
| $U$ | $0AA$ | $ABA$ | $1$ |
| $U$ | $BB1$ | $BBB$ | $1$ |
| $V$ | $0AA$ | $s_d d B$ | $r_d$ |
| $V$ | $BB1$ | $A d s_d$ | $r_d$ |

Here $c_L,c_R$ in the walk row are the indicators that
the immediate exterior letters are in $C$. The coefficient
is the sum of **two** three-site terms with spectator factors
$1/2-c_L$ and $1/2-c_R$, with no product of exterior
indicators. To avoid confusion with the chiral charges these
indicators occur only in this row. Finally
$E_\beta=-\sum_j X_jY_{j+1}$ with data Pauli matrices
extended by zero on C.

[Physical 64-by-64 matrix](model.py). With the scale fixed
the real inputs before price and schedule selection are
$t,g,\eta,\nu$. In the literal three-site matrix-unit
expansion with these spectator assignments there are 37
diagonal entries and 52 reversible pairs (104 directed)
at generic controls. For example the $0AA\to B1B$ transition
has magnitude $\sqrt2\,t^{-5}$ and the two-data exchange
$t^4g^4$. The former changes all three letters and the latter
changes both data letters. Their ratio $\sqrt2\,t^{-9}g^{-4}$
persists on long rings after removing constants, telescoping
terms and a common scale. The penalties are larger still.

## Proof and checks

1. [Local grammar, two high moves and the mobile paths](REDUCTION.md).
   In particular the record is stored on physical sites, and
   crossed source paths do not spoil the scalar comparison.
2. [Strict spacing, exact quadratic return and all-size rank](BAND.md).
   In the moving schedule the fixed-ring energy error
   $O_L(t^5+t^4g^6)$ is smaller than the leading $t^4g^4$
   spin scale. The spectral subspace conclusion follows using
   the order-$t^4$ gap at zero mixing and the eliminated
   block equations.

Codex (GPT-6), 2026-12-19. Analytic reasoning, exhaustive
local enumeration and interval arithmetic. No independent review.
Use Python 3.10+ and the [dependencies](requirements.txt).
In this directory run

```sh
python3 contexts.py
python3 check.py
python3 certify.py
```

The [neutral context enumeration](contexts.py) checks 2,090
directed contexts in under one second. The [column checks](check.py)
test all allowed words on 5–9 sites, 321 two-marker neutral
columns and 40,976 active columns (up to five payload bits)
in about three seconds. [Output](checks.txt).
The [interval script](certify.py) takes about 20 seconds locally.
For an exact rational marker price use the first component
of `price(n, eta)` with a rational `flint.fmpq`
endpoint parameter. The printed price enclosures are for
inspection. The tests in that script concern the leading band,
without asserting a quantitative small-$t$ cutoff.
