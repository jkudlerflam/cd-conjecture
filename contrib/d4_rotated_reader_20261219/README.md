# A four-state reader that selects its own guards

**[Proved, unrestricted fixed-ring limits, uniform gap in
the final compression.]** A one-site-invariant Hermitian
nearest-neighbour bond on four physical states has the
following two properties together.

* At the end of three high limits its entire zero space
  consists of arbitrary bit strings and disjoint $x e f x$
  markers. The gap to everything else in this compression
  is at least $8/9$.
* On such a layout, insert one isolated carrier on any
  chosen tapes between markers. It can cross every data
  bit with a full-rank read hop. The markers stay fixed.
  Both hopping and stationary read terms use the
  anticommuting generators of a Jordan–Wigner chain
  after a parity gauge.

This advances [the guarded subspace](../d4_guarded_dimer_20261219/README.md)
to an unrestricted guard selection on a different bond.
The zero space still contains all spacings and the all-bit
sector. No correlated emission or central charge is
asserted here.

## Specification

Let $D,C$ each be a qubit, with the physical site the
**direct sum** $D\oplus C$. Use Pauli matrices in the
ordinary bit and carrier bases. Choose the following
basis for the physical matrix units, listing bit and
carrier vectors in their respective spaces,
$$
 x=(1,1)^t/\sqrt2,\quad \bar x=(1,-1)^t/\sqrt2,\qquad
 e=(-2+i,2)^t/3,\quad f=(2,2+i)^t/3 .
$$
In formulas for a map $CD\to DC$, write both the input
and output matrices with the carrier index **first**.
The hop is
$$
             R=\begin{pmatrix}
                     -3 Z & i(5Y-2X)\\
                     5X+2Y & -3I
                \end{pmatrix}.
$$
Its guard-to-guard matrix on $C$ is
$\begin{pmatrix}0&-2i\\5&-3\end{pmatrix}$ with
eigenvector $f$, eigenvalue $1-2i$. Consequently
$$
 u=R^\dagger |xe\rangle,\quad v=R|fx\rangle,\qquad
               \langle fx|u\rangle=\langle xe|v\rangle=0.       \tag{1}
$$
Products of letters in kets are always in physical
spatial order.

Use cyclic counts $N_p$ for projectors onto words,
$N_C=N_e+N_f$. Define single-bond matrices
$$
\begin{aligned}
 Y_s&=|ff\rangle\langle u|+|ee\rangle\langle v|,\qquad
 T=|fe\rangle\langle fx|,\\
 K&=R+R^\dagger-X_C X_D+2 X_D Y_C ,
\end{aligned}
$$
where each Pauli is zero outside its indicated alphabet
and the two Pauli products use spatial order. Choose
$m=220$. On each fixed ring of length at least five use
$$
\begin{aligned}
 H={}&U(N_{ff}+N_{ee})+N N_{fe}
       +m(N_C-2N_{ef})+\tfrac{16}9 N_{ef}\\
    &+\sum_i\big[\sqrt{UM}(Y_s+Y_s^\dagger)+M Y_s^\dagger Y_s
               +\sqrt N(T+T^\dagger)+T^\dagger T+K\big]_{i,i+1}.
                                                                    \tag{2}
\end{aligned}
$$
All products inside the sum act on one bond. Take $U,N,M$
to infinity successively. With the displayed low coefficients
fixed there are three real scale ratios. In the stated
matrix units there are 30 distinct reversible pairs,
12 diagonal bond entries and two equal site prices. In
particular the hop has 15 entries, the two high rows
six, their squares six, the stationary reads add two
after overlaps, and $T$ adds one. The coefficient magnitude
ratio of $e x\leftrightarrow ff$ to $e x\leftrightarrow x e$
is $\sqrt{UM}$, unaffected by constants, a common energy
scale and telescoping terms since both transitions change
both letters. This dimension reduction still has a large
coefficient hierarchy.

## Compression and full gap

Call words without $ee,ff,fe$ regular. Their only adjacent
carriers are $ef$ dimers. The limits give the compression
to the regular space and there to the joint nullspace of
the translated rows
$$
                           \langle u f|,\qquad \langle e v| .     \tag{3}
$$
The remaining Hamiltonian on that nullspace is
$$
              m S+\tfrac{16}9 N_{ef}+N_{f x e}+\sum_i K_i,\qquad
                       S=N_C-2N_{ef}.                            \tag{4}
$$

Here is the high calculation. At $U$ the forward emission
always gives at least one charge, and the reverse
annihilates the low space. The inverse weights a word
by the reciprocal of its number of charges. At $N$
the $T$ emission is projected away just when the preceding
letter is $f$ or the following letter is $e$. Otherwise
it creates just one $fe$, which has only the original
erasure. Its square counterterm therefore survives
on $f x e$, since $ff$ cannot precede $x$. The finite
terms from $U$ are compressed to regular words at this
stage. On these inputs an $ff$ emission from $CD$ cannot
make an additional $ff$ to its left, since no $fC$ was
allowed. It costs two precisely when followed by $f$.
The shifted inverse on $fff$ would leave $fC$, excluded
at the output. The reflected statement holds for the $ee$
emission from $DC$. Thus the order-$M$ operator is half
the sum of the squares of (3), from the difference between
the full square and the inverse contributions. This
argument includes all superposed inputs in each row.
At fixed length the two complementary inverses and final
positive projection give spectral convergence by the
Schur complement, as in [the original calculation](../d4_guarded_dimer_20261219/README.md#the-contact-squares).

Now work in the nullspace (3). Let $D_-$ count the wrong
guards, counting each dimer side with $\bar x$ next to it.
In the regular compression the stationary Pauli terms
at dimer ends are $-8X_D/9$ on both sides, since
$\langle X_C\rangle_f=8/9$ and
$\langle Y_C\rangle_e=-4/9$. A single carrier costs
at most 3 in absolute stationary terms. The nonhopping
part of (4) is therefore bounded below by
$$
                (m-3)S+\tfrac{16}9 D_-+N_{f x e}.
$$

For the hopping estimate, split by the two exterior
letters being bits or carriers, and fix all outside
basis labels. With neither exterior a carrier, the
moving carrier is single on both sides. With both
exteriors carriers, in each regular input or output
the opposite exterior carrier is single, since it could
not be part of a triple in the other layout. If a layout
is absent the hopping term is zero. In both cases bound
the absolute quadratic form on this block by 9 times
the sum of the two populations, using $\|R\|=3+\sqrt{29}<9$.

With one exterior carrier, the transition is between a
dimer and two singles. The correct-guard component on
the dimer side gives zero against the whole state.
In fact its entire outgoing vector is precisely $u f$
or $e v$ with the exterior fixed and irregular outputs
deleted. The rows (3) annihilate the state. The remaining
term has magnitude bounded by $8/9$ times the wrong-side
population plus $(81\cdot 9/8)$ times the single-side
population, by the weighted square inequality.

Each single is the moving carrier for at most two bonds,
and the opposite exterior carrier for at most two more.
Every wrong side is used at most once. This proves the
form bound
$$
 (4)\ \ge\ (220-3-2\cdot81\cdot9/8-18)S
                    +\tfrac89 D_-+N_{f x e}.                    \tag{5}
$$
The diagonal right side vanishes precisely on bits
and disjoint $x e f x$ tiles. Such words satisfy (3)
by (1), have zero nonhopping cost and every release is
annihilated by (3), even if only some outputs are regular.
They give the full kernel. On its orthogonal complement
(5) gives the stated uniform gap.

## Invariant occupied tapes

For fixed disjoint tiles, choose zero or one head in
each intervening tape. On a tape with $n$ data bits and
one head, permit either species at each cut $0,\ldots,n$.
Every one-bit carrier separation is $f x s$ or $s x e$
with $s\in C$, so (1) implies (3) throughout. Crossing a
guard towards a dimer would make three carriers, and
releasing a dimer is killed by (3). Interior hops stay
in the same space. The stationary reads preserve all
guards. Thus the space is invariant and (4) is a sum
of independent head Hamiltonians. Each has price $m$,
hops $R$, both stationary reads on adjacent data, and
the following endpoint terms on the carrier:
$$
               2Y_C+|e\rangle\langle e|\ (0),\qquad
               -X_C+|f\rangle\langle f|\ (n).
$$
The two projectors are precisely $N_{f x e}$ on these
tapes. Both terms apply if $n=0$.

At position $j$ gauge the first ordinary carrier
component by $\prod_{i\le j}Z_i$. Write
$\alpha_i=Z_{<i}X_i,\ \beta_i=Z_{<i}Y_i$.
Across edge $i$ the gauged hop is
$-3I+X_C(5\alpha_i+2\beta_i)$, with singular values
$3+\sqrt{29},\sqrt{29}-3$, twice each. The stationary
terms at $j$ become $-X_C\alpha_{j+1}$ for $j<n$
and $2X_C\beta_j$ for $j>0$. This follows from
$ZX=iY$. These read generators anticommute on distinct
Majorana coordinates. The endpoints above have additional
species components, an issue for closing the terminal
resolvent.

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 reader.py` and `python3 verify.py`
here with NumPy and SciPy in about a second.
The [bond builder](reader.py) checks the zero release
entry, hop and stationary gauges, diagonal biases
and counts. [Output](reader.txt). The [ring check](verify.py)
constructs all regular words, projects off the contact
rows in each carrier-count sector, and checks the
entire kernel and complementary gap on five and six
sites. [Output](verify.txt).

A [choice of the high contact row](ENDS.md) realizes
any two real X and Y turn strengths, including zero.
A two-turn resolvent calculation identifies extra
bivectors that must be retained for this choice.
