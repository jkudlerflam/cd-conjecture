# Period three, including crowded configurations

## Theorem

**[Proved]** Take the $q=3$, $m=3$ effective word model in
[the earlier study](../qubit_midrange_labels_20261211/manybody/MANYBODY.md)
with its literal gap-8 cost, zero slope and no contact retuning.
Use rings $3\mid L$, $L>24$. The Hamiltonian is nonnegative
at every population whenever
$$
           2|J|+|J_s|\ \le\ 2t\sqrt{38/35}.                      \tag{1}
$$
Below this bound every zero vector belongs to the vacuum
and single-residue ferromagnetic sectors. When the long and
short amplitudes have a common phase (including either zero),
(1) is the **exact** grand-canonical and fixed-density
binding threshold at all $0<\nu<1/3$. In particular
$J_s=J>0$ binds above $J/t=\sqrt{152/35}/3$,
and $J_s=0$ binds above $|J|/t=\sqrt{38/35}$.
For opposed phases we claim only the lower bound (1).

The Hamiltonian is on the constrained qubit basis. The long
and short exchanges are varied independently. Their microscopic
realisability at a given range is a separate question. No
homogeneous liquid or Virasoro charge is inferred.

## Contact budgets from the kinetic energy

Set $t=1$, $b=3/35$, $a=1+b=38/35$.
Gaps are $3,5,6,7,8,\ldots$. The unperturbed Hamiltonian
is the three-step hopping graph Laplacian plus the
[consecutive costs](../qubit_graph_20261218/POTENTIAL.md)
$W(5)=W(7)=2$, $W(8)=3/16$.
A hop transfers three from one gap to an adjacent one.
A donor can shrink unless its length is $3,5,7$.
For every available increase of a gap $5$ to $8$, use
$$
  |x-y|^2\ge b|x|^2-(3/32)|y|^2
$$
for the two amplitudes before and after. This is an exact
two by two inequality since $b/(1-b)=3/32$.
If both directions increase a 5, the sum of the two
right sides is nonpositive and the bound is still valid
with just one edge cost. Each resulting 8 is charged at
most twice, covered by $W(8)$. **Keep** the entire kinetic
cost of edges where neither orientation increases a 5.
At each configuration we now have the following diagonal
amounts available per marked gap:
$$
  5:\quad 2a-b\,\#\{\text{neighbors in }\{3,5,7\}\},
       \qquad 7:\quad 2 .                                      \tag{2}
$$
For two particles the same complementary gap is counted
on both sides, but it is long near the contacts by the
length assumption. The vacuum and one-particle cases
need no estimate.

Use endpoint charges for each exchange edge $A\leftrightarrow B$.
Charges $u,v\ge0$ bound its off-diagonal contribution below
by $-u|x_A|^2-v|x_B|^2$ whenever $uv$ is at least the
squared modulus of its amplitude.

## Pure long moves at $|J|=\sqrt a$

Write the triple of consecutive gaps as $(l,5,r)$.
A forward long move changes them to $(l+2,7,r-4)$
or its reflection, subject to admissibility.
Normally charge $a$ at the 5 and $1$ at the 7.
For a reverse move **reducing a neighboring 5 to 3**,
charge $1-b$ at the 7 and $a/(1-b)$ at the resulting
central 5. The product is still $a$.

Each incidence of 5 next to 7 is paid for by a saving
of $b$ at the 7. Indeed the reverse move reducing this
neighbor by two increases the opposite gap by four,
always admissible. At most two such savings use one 7.
This supplies precisely the deficits in (2) due to 7.
Each 3 or 5 next to a 5 blocks the long move that
would reduce that neighbor by four, freeing $a$ against
a deficit $b$. A surcharge $ab/(1-b)=57/560<1$
occurs only next to a 3, for the move **increasing**
that 3 by two. At most one surcharge occurs per such
blocked direction, and $a-b=1$ covers it.
This proves positivity for the long vertex of (1).

## Pure short moves at $|J_s|=2\sqrt a$

The move is $(l,5,r)\mapsto(l-1,7,r-1)$.
A 5 next to a 3 or a 5 has no forward short move.
Call a 5 active if it has a forward move.
At each 7 let $k$ count neighbors that are active 5s.
If the reverse move is present charge $2-kb$ at the 7
and $4a/(2-kb)$ at the resulting central 5.
The product is $4a$. If absent, all of the 7 budget is
free. Thus $kb$ can always be allocated to the adjacent
active 5s, covering their missing amounts in (2).
Inactive 5s retain at least 2 each.

There remains a surcharge over $2a$ at the resulting
central 5 of at most
$$
       4a/(2-kb)-2a\ \le\ k\,ab/(1-b).
$$
For each of the $k$ incidences the new local pattern,
up to reflection, is $(l',6,5)$ with $l'\ne5$.
Indeed the old active 5 grew to 6, and its outer neighbor
was not a 5 by activity. For three particles that outer
neighbor also grew by one in the reverse move, which cannot
make 5 since gap 4 is forbidden. The two-particle case
cannot carry this incidence. Use the hop
$$
        (l',6,5)\longrightarrow(l'+3,3,5).
$$
Neither orientation increases a 5 to 8. Its full kinetic
edge was therefore retained. The destination has an
inactive 5 next to a 3. Assign half the kinetic cost and
half a unit from that inactive 5 to the incidence:
$$
       \tfrac12 |x-y|^2+\tfrac12 |y|^2\ge\tfrac14 |x|^2.
$$
This exceeds $ab/(1-b)$. Each directed hop of this kind
has at most one demand, since the donating 6 and its other
neighbor determine the central 5 and its unique short
exchange. An undirected edge thus pays at most twice.
Each inactive 5 pays at most once per neighboring 3, since
that 3 fixes the inverse hop on its outer side. All charges
are within budget.

Convexity now proves (1) including arbitrary phases, by
using the two pure vertices with the given phases and
the unperturbed operator. In the strict interior a positive
fraction of the latter remains. A nonmultiple gap can be
shortened until it hits 5 or 7, where the contact cost
is positive. Constancy on each connected hopping component
then gives the kernel assertion exactly as in
[period four](README.md).

## Sharpness and density

On the line take two particles of residues 0 and 2.
Give the gap-5 pair with left residue 0 amplitude $x$,
the gap-7 pair with left residue 2 amplitude $y$,
and the gap-8 pair with left residue 0 amplitude $z$.
Use constant translations by three. Continue the 5-family
from 8 in steps of three tapering $z$ linearly to zero
over $M$ steps. Do the same from 7 with $y$. The cost
per three-site translation, up to $O(M^{-1})$, is
$$
 2|x|^2+2|y|^2+(3/16)|z|^2+2|x-z|^2
       -2\operatorname{Re}[(2J+J_s)x\bar y].
$$
Minimizing at $z=(32/35)x$ leaves diagonal coefficients
$2a,2$. Thus a negative finite packet exists for
$|2J+J_s|>2\sqrt a$ by choosing $M$ large and then
truncating the translation coordinate. Both long moves
and the short move indeed land on the second residue
ordering. The finite-packet and tapered majority
arguments of [period four](README.md) now apply with
spacing three. They give negative bulk energy at every
interior density, and negative energy already with one
minority for sufficiently long rings.

## Provenance

Codex (GPT-6), 2026-12-18. Analytic proof using the
earlier effective Hamiltonian. No independent review
is claimed. The contact inequalities above are valid
at arbitrary occupancy, including blocked configurations.

Run `python3 budgets.py` here (standard library, a few seconds)
for exact rational tests of both endpoint allocations on 54,627
cyclic words of three through six gaps, including inactive contacts
and configurations with two blocked directions. This is a finite
check of the budgeting argument. The proof above includes arbitrary
word lengths.
