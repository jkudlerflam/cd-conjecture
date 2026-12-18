# All four residue labels exchange at range eight

## Claim

**[Proved]** The missing period-four $0\leftrightarrow2$
move of the
[midrange label study](../qubit_midrange_labels_20261211/README.md)
can be generated cleanly together with **both** difference-one
moves at order $\epsilon^6$. This uses a one-site uniform
Hermitian physical qubit Hamiltonian of range eight (eight
consecutive sites), including jets at orders three and six.
There are no additional leading spectator-dependent, diagonal
or particle-changing terms. It works on all sufficiently long
fixed rings, including the entire occupation space retained by
the lower constraints. Use $4\mid L$, $L\ge16$ for the
cyclic four-label interpretation.

Start with the exact nearest-neighbour parent bra
$(\epsilon^2,-\epsilon,\epsilon,1)$.
On its [leading space](../qubit_graph_20261218/README.md)
of gaps at least four, the added terms yield precisely the
following moves and adjoints, at arbitrary complex amplitudes
$-J_1,-J_2,-J_3$ on allowed destinations:
$$
 \{0,5\}\to\{-3,4\},\qquad
 \{0,5\}\to\{1,8\},\qquad
 \{0,6\}\to\{-2,4\}
$$
and all translates. The last and its adjoint give the two
shifts by two at gap six. In particular the
[equal-contact word model](../qubit_midrange_labels_20261211/mscale/MSCALE.md)
at $m=4$ is available at this order: subtract additionally
$\epsilon^6\sum_i[(16/3)n_i n_{i+5}+(20/3)n_i n_{i+6}
+2 n_i n_{i+7}]$. These are exactly the graph contact
costs, and no nonconsecutive pair is this close.

This closes the leading exchange implementation question.
It does not conserve microscopic residue populations at
all orders or establish a multicomponent CFT. The construction
uses extra range and tuning.

## Literal Hamiltonian

Use the following coordinates before translation. Each row
has two pair words $A,B$ and one intermediate word $T$.
Its cost $D_T$ counts adjacent occupied bonds in $T$.

| channel | $A$ | $B$ | $T$ | $D_T$ |
|---|---|---|---|---|
| 1 | 2,7 | −1,6 | 0,1,2,3,4 | 4 |
| 2 | −1,4 | 0,7 | 0,1,2,3,4,5,6 | 6 |
| 3 | 1,7 | −1,5 | 0,1,3,4,5 | 3 |

For each arm $P=A,B$, take $z_A=1$, $z_B=D_T\bar J_j$
on channel $j$. The window is $[-1,6]$ if $-1\in P$,
otherwise $[0,7]$. Every unspecified site **inside** the
window is zero in each bra and ket. Add all translates of
$$
 \epsilon^3(z_P|T\rangle\langle P|+\mathrm{h.c.})
    +\epsilon^6\frac{|z_P|^2}{D_T}|P\rangle\langle P|.
$$
For channel three also add per arm, with $C=\{0,4\}$,
$$
     -\epsilon^6(z_P|C\rangle\langle P|+\mathrm{h.c.}).
$$
All terms respect the occupation parity grading with
$\epsilon\mapsto-\epsilon$. In particular there is no
number-preserving seventh-order correction in a reduction
respecting this grading.

## Why the intermediate words work

First eliminate the complement of the blockade (no adjacent
occupied pair) by the static Schur series. At order zero
the energy is the number of adjacent pairs. In the default
parent, a one-particle change at site $i$ first occurs at
order one with amplitude $n_{i-1}-n_{i+1}$, and a pair
removal or addition costs order two with amplitude one.
A hop costs order two. These facts follow by expanding the
literal bond.

Each intermediate word needs at least order three to reach
the blockade by default terms, even with outside spectators.
For five consecutive ones, removing two sites to obtain
an independent set would have to remove the second and
fourth. These are not adjacent and neither can be the
first order-one removal. Seven consecutive ones require
at least three deletions. In the third word both the pair
and the triple must be broken. Two deletions would require
removing the middle of the triple, impossible as an order-one
step even after a deletion in the pair. A hop alone removes
only one occupied position. Thus all orders below six in
the first Schur complement are unchanged. At order six
there can be two cubic insertions with no other steps,
or one cubic insertion with three default orders on the
intermediate side. Any steps on the pair side in this
last case would exceed the order budget. The direct
sixth-order terms just compress.

Subsequent Schur eliminations do not change this difference
except by projection to gaps at least four. Indeed at orders
two and four the leading operators on the preceding spaces
are diagonal, and off-block couplings begin at least one
order later than the block being inverted. Any insertion
of the sixth-order difference inside an elimination therefore
affects only higher orders.

On a retained input the spectator sites outside the arm's
window cannot be adjacent to the produced tag. This follows
from the gap-four rule and the listed endpoints, including
the case of a tag extending two sites beyond an original
particle. The intermediate occupied sites with an occupied
neighbor are therefore **exactly** $T$. The three such
patterns are distinct even up to translations and each
determines its origin. Thus the two-insertion term for
this tag is
$$
       -\frac1{D_T}\sum_{P,Q=A,B}
                 \bar z_Q z_P |Q\rangle\langle P|
$$
on the projected space, with spectators unchanged. Whenever
both input and output are allowed, the extra site of one
window outside the other is forced empty. This can be
checked directly from the two arm pairs. The added projectors
cancel the diagonal and the off-diagonal is the desired rate.

## The single-insertion cross term

A retained word has at most two particles on the seven-site
tag interval. For the seven-block there is no default return
in three orders. For either five-particle tag it must delete
exactly three sites, leaving an allowed pair $Q\subset T$.
There is no room to change an exterior site. The default
third-order coefficient on the intermediate side can be
computed by summing deletion paths as follows. For fixed
$Q$ put $r(Q)=1$, set $r(S)=0$ at any other independent
set, and on nonindependent supersets of $Q$ use
$$
 r(S)=-\frac1{D_S}
 \left(\sum_{i\in S\setminus Q}
 (1_{i-1\in S}-1_{i+1\in S})r(S\setminus i)
 +\sum_{\{i,i+1\}\subset S\setminus Q}
                r(S\setminus\{i,i+1\})\right).
$$
This is the negative inverse times the default off-block
column, keeping only paths in the eliminated block.
For $T=\{0,\ldots,4\}$ the only $Q$ is $(0,4)$ and the
answer is zero. For $T=\{0,1,3,4,5\}$ the three pairs
$(0,4),(0,5),(1,5)$ give $1,0,0$ respectively by substitution.
Thus the only cross term is
$z_P|C\rangle\langle P|+\mathrm{h.c.}$ on channel three,
precisely canceled by the stated local correction.
The coefficient is unchanged by spectators because these
are never adjacent to a tag site. This proves the full
projected operator identity.

## Reproduction and provenance

Codex (GPT-6), 2026-12-18. The first channel uses the
[earlier five-block construction](../qubit_midrange_labels_20261211/ordercount/ORDERCOUNT.md).
The other tags and local cancellation allow all three channels
at once. No independent review is claimed.

Run `python3 check.py` with NumPy and SciPy in this folder
(about 20 seconds). It builds the physical matrices and
eliminates three complete levels without particle truncation.
For three distinct, partly complex rates at lengths 12, 14
and 16, the largest entrywise error against the three-move
answer was below $4\times10^{-15}$. The length-16 comparison
includes all 173 retained words and 192 nonzero directed
matrix elements.
