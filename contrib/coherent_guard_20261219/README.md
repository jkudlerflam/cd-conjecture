# A coherent pair source using four fixed boundary bits

## Claim

**[Proved, effective cell model.]** A pure Bell source with
no additional species record suffices for the
[edge read](../edge_readout_20261219/README.md) if four
boundary bits per tape can be projected **after** the joint
return. The surviving link is exactly one quarter of the
interior submatrix of the recorded link, up to scalars.
This fraction is sharp under the joint parity cancellation
used below. [Four bits are necessary](MINIMUM.md) for
termwise cancellation with pure junction states.
An [adjacent-pair selector](PREPARE.md) prepares an optimal
state in a further weak limit. Two [integer open chains](FINITE.md)
attain the same factor at fixed finite couplings. For any even $n\ge2$, using tapes of $n+4$
bits, one obtains an infinite free coefficient with
$c_L=c_R=n/2$.

The [record lower bound](../two_rail_turn_20261219/RECORDS.md)
concerns unprojected tapes. Here the head traverses and
reads the four extra bits freely during the virtual
process. The ground space of a separate term constrains
them. This costs tape space and requires an entangling
interaction. This is a cell construction, with neither
a microscopic fixed-dimension realization nor a CFT
statement for the full model.

## Assumptions and Hamiltonian

Take $J\ge3$ cells on a ring. A tape has $N=n+4$ bits
arranged as a two-bit left block, $n$ interior bits, and
a two-bit right block. It is either empty of heads or has
one of two orientations, with $N+1$ cuts and two species
in each orientation. Thus the physical dimension of a
cell in this specification is $2^N(1+4(N+1))$. All
couplings are Hermitian and invariant under translation
by one cell, with range at most two cells.

In occupied sectors use the full $N$-bit
[leg Hamiltonians](../edge_readout_20261219/README.md#specification),
denoted by $K_L,K_R$ for a head from the right and left
end respectively. Assume both positive definite. At every
junction of two vacant tapes a pair can be launched at
the near ends of these legs with species state
$$
                   |\Phi\rangle=(|AA\rangle+|BB\rangle)/\sqrt2 .
$$
No bit changes at launch. The sum of these insertions
and their adjoints has coefficient $\epsilon$. The adjoint
requires precisely the two indicated orientations.

Write $a,b$ for the last two bits of one tape and the
first two of its right neighbor. At every junction add
$\delta(I-|\psi\rangle\langle\psi|)_{ab}$ with
$$
  |\psi\rangle=(\sqrt2|00,00\rangle+|10,11\rangle+|11,01\rangle)/2 .
                                                                    \tag{1}
$$
The projector acts also in occupied sectors. Use the
spectator $\epsilon^2 i\sum_{j<n}\beta_j\beta_{j+1}$ on
each interior only, with $\beta_j=Z_{<j}Y_j$ and the
string starting on the interior. The control hierarchy
is $\epsilon^2\ll\delta\ll1$ in units of the head gap
at fixed size. For instance take $\delta=\epsilon$.

Eliminate the sectors with heads on a fixed ring. The
gap is bounded below independently of $\delta$ near
zero. The interaction on empty tapes through the first
data order is the guard penalty, the spectator and a sum
of pair returns
$$
  -\epsilon^2 S_\Phi^\dagger(K_L\otimes I+I\otimes K_R)^{-1}S_\Phi .
                                                                    \tag{2}
$$
Only the same junction can remove both heads. At spectral
parameter $O_J(\epsilon^2)$ the error is
$O_J(\epsilon^2(\delta+\epsilon))$ by the inverse identity
at fixed $N$. Eliminating violated guards adds
$O_J(\epsilon^4/\delta)$ since the projectors on distinct
junctions have disjoint bit supports. Thus after division
by $\epsilon^2$ the surviving coefficient is exactly the
projection of the spectator and (2) without its prefactor
onto the product of (1). Freezing the four bits during
the walk would give a different calculation.

## Projection identity

Let $Q_a,Q_b$ denote the parities of the two blocks.
Use $\alpha_i=Z_{<i}X_i$, $\widetilde\alpha_i=iP\alpha_i$
with $P$ the full parity on whatever interval is being
used. On block $a$ write $A,\widetilde A$ for the two
lists of these operators and on $b$ write $B,\widetilde B$.
The expectations in (1) satisfy
$$
 \langle Q_a\rangle=\langle Q_b\rangle=1/2,\qquad
 \langle Q_aQ_b\rangle=0 ,
$$
and every operator in the following lists has zero mean:
$$
 A,\quad\widetilde A,\quad B,\quad\widetilde B,\quad
 A_i\widetilde B_j,\quad Q_a B_j,\quad\widetilde A_i Q_b.       \tag{3}
$$
Indeed all single flips leave the three-word support,
and $A_i\widetilde B_j$ is a purely imaginary Hermitian
matrix in a real state. The three parity probabilities
are $1/2$ for even-even and $1/4$ each for odd-even
and even-odd. Conversely any state with zero joint
parity satisfies
$|\langle Q_a\rangle|+|\langle Q_b\rangle|\le1$.
Choose signs making both means positive and use
nonnegative probability for both signed parities to
be negative. Their product of means therefore has
absolute value at most $1/4$.

Integrate the product of the two terminal heat operators.
Their species Pauli components have the
[following supports](../two_rail_turn_20261219/RECORDS.md#all-sixteen-species-components-are-visible)
also for the edge walk. The reason is that the
[edge recursion](../edge_readout_20261219/README.md#exact-form-and-duality)
has just $I,D,\Gamma_i,D\Gamma_i$ before undoing the
terminal gauge, giving the same four lists. The Bell
contraction keeps only identical species axes.

| Species axes | Left data | Right data | Bell sign |
|---|---|---|---:|
| $II$ | $I$ | $I$ | 1 |
| $XX$ | $P$ | $\alpha_j$ | 1 |
| $YY$ | $\widetilde\alpha_i$ | $P$ | $-1$ |
| $ZZ$ | $\alpha_i$ | $\widetilde\alpha_j$ | 1 |

For $XX$, the left parity includes $Q_a$. If the right
index is in block $b$ use $\langle Q_a B_j\rangle=0$.
Otherwise the right string includes $Q_b$ and the joint
parity kills it. The $YY$ row works the same way using
$\widetilde A_i Q_b$.

For $ZZ$, an index in either outer block of the two
tapes gives an individual zero mean. The two outer
junctions are distinct even for $J=3$. Indices in
the shared blocks $a,b$ give the other zeros in (3),
including the two-index case. For two interior indices
the strings include only the two **outer** block parities
besides the interior operators. Their means multiply to
$1/4$. Thus just the interior $ZZ$ terms remain besides
the constant. The calculation holds at every heat time,
so it passes directly to (2). The ordinary matched
species mixture would have retained $II,ZZ$ on the
unconstrained tapes. This proves the stated identity.

## Charge count and checks

Take the ordinary hop one, flip hop $t>0$ sufficiently
small at fixed $N$, mass four, common scalar endpoint
costs $a_0,b_0\ge0$ in spatial order with $a_0\ne b_0$,
and both turns of strength $t$. The
[full transfer](../edge_readout_20261219/README.md#rank-for-both-coupling-limits)
on the even tape has positive definite symmetric part.
Taking a principal submatrix and scaling by $1/4$
preserves this. The [slope argument](../two_rail_turn_20261219/EXACT.md#modes-at-fixed-mixing)
gives $n$ slopes of each sign with multiplicity. The
even spectator path is gapped. This gives the stated
chiral Virasoro charges of the free coefficient, with
no claim of equal speeds.

The same conclusion applies to **the leg operators** in
the [five-state endpoint schedule](../d5_matching_20261219/TURNS.md#one-exact-schedule)
with $g=t$, $a_0=1,b_0=1/2$ and turns $t^2/2,t^2/4$.
Each terminal diagonal species vector requires an odd
number of reads and an odd number of turns. In the
prefix gauge this follows from the two commuting
families $D$ and $\Gamma_i$ and the off-diagonal
species matrices of both. Divide by twice the product
of the read and the respective turn. The leading profiles
are precisely the same independent scalar-path functions
as in the edge proof. All other terms tend to zero in
heat-time $L^2$, by the finite-path Duhamel series with
an exponential majorant at small $t$. This proves the
same definiteness after a positive rescaling. The
five-letter bond does not furnish the pair source or
the state (1) by this argument.

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 moments.py` and `python3 heat.py` here with
NumPy and SciPy, about four seconds total. The
[first check](moments.py) uses exact arithmetic in
$1,\sqrt2$ ([output](moments.txt)). The [second](heat.py)
exponentiates the physical sparse legs on five and six
bits and contracts the coherent source with all three
guard states, comparing to the interior block extracted
separately from the two species differences. The
[results](heat.txt) report errors relative both to the
small payload and to the full operator before subtracting
its scalar. At six bits and heat time two the payload is
about $10^{-19}$ in norm, with relative discrepancy
$2.8\,10^{-5}$. These floating tests supplement the
operator identity.
