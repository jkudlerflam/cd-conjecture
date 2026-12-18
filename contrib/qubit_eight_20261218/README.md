# Exact range-eight qubit compiler for five and six letters

## Claim and status

**[Proved]** Every Hermitian one-site translation-invariant
nearest-neighbour bond on five or six physical states has an
exact one-site translation-invariant compiler acting on **eight
consecutive qubits** with a gap to the complement uniform in
ring length. This attains the [generic codeword lower bound](../qubit_range_shrink_20261211/lowerbound/README.md)
also for the two alphabet sizes missing from the direct gapped
table. The proof uses [Theorem G](../qubit_range_shrink_20261211/gapper/README.md)
with a different data alphabet.

Use the six words
$$
 00001,\quad00101,\quad10001,\quad10101,\quad11001,\quad11101 .
$$
For five letters omit any one. The rule is **three data bits with
first two different from 01, followed by 01**. Write $D$ for the
chosen data alphabet. Each site starts an eight-bit gate with
allowed patterns $x\,01\,y$ for $x,y\in D$, and a seven-bit
penalty test allowing all length-seven factors of word concatenations
at arbitrary phases. On the gate space use the matrix
$h'=h-\lambda_{\max}(h)I$ on $x,y$, extending by zero. Charge
$\Lambda$ on each failed penalty test. Sum both terms over all
qubit sites. This is a literal qubit chain with one extra penalty
coefficient. Put $B=\lambda_{\max}(h)-\lambda_{\min}(h)$.
For $\Lambda>4B$ and $L=5N\ge21$ physical qubits, the legal
subspace consists of five translated copies of the full parent
spectrum shifted by $-N\lambda_{\max}(h)$. Every state in its
orthogonal complement has energy at least
$\Lambda-4B$ above the legal ground energy.

## Proof

Every six-bit legal factor determines its phase. Inside a legal
string, a start of 01 has offset 3 in its word (the required
suffix) or offset 1 (inside the data). Offsets 0, 2 and 4 are
impossible by the alphabet rule and the two fixed bits. The
five pair starts in a six-bit window cover all residues modulo
five. The required start therefore occurs once. If two starts
are present, precisely one is the required one: it is two
positions after the optional start modulo five, and the reversed
difference is three. This rule works for every subset of the
displayed words.

Consequently legal seven-bit factors have unique phase and
overlaps of six bits force successive phases to advance by one.
A stretch passing every seven-bit test has consistent alignment.
Every whole word inside it is legal, since it lies in a tested
window. In the twenty-bit neighbourhood of an eight-bit gate,
consisting of that gate and six extra bits on either side, the
central gate can fire on a passing stretch only at phase zero.
Indeed each allowed gate is a legal factor at that phase and its
first six bits determine the phase. It contains the three data
bits of each of two whole words in the stretch. Replacing them
by any other pair in $D^2$ keeps every test valid, since the
stretch is a factor of a concatenation with the same fixed
alignment. At either partial end this follows by extending the
first and last tested window into full words. This verifies
PHASE and LOCAL of Theorem G.

Two gates cannot start one site apart because their mandatory
01 suffixes would overlap. Separation two puts the second
suffix at the first two bits of the first gate's second datum.
Separation three puts the first suffix at the first two bits
of the second gate's first datum. Both are excluded. Thus starts
are at least four apart. The fourteen possible starts meeting
a fixed seven-bit test contain at most four active gates,
even on an invalid string. This verifies $C\le4$. The proof
of Theorem G now gives the stated gap and copies at
$L\ge 2\cdot8+7-2=21$. Briefly, split off gates touching bad
tests, paying at most $4B$ per failure. The others preserve the
bad-window pattern and good phases, and form disjoint open
parent chains on at most $\lfloor L/5\rfloor$ words. Completing
them to the full ring can only decrease the ground energy
because $h'\le0$.

## Application and scope

The [six-state trimer](../d6_trimer_20261218/README.md) therefore
has a range-eight qubit implementation. The exact ground states
and low spectrum transfer inside the legal subspace. A complete
word is a local isometry and the five origins contribute at most
a bounded entropy on growing intervals. The
[physical entropy theorem](../d6_entropy_20261218/README.md)
thus gives coefficient $n/6$ on $5(n+3)\ell$ qubits in its
moving-coupling ground-state limit for a translation-invariant
mixture of the five encoded origins. For a concrete choice use
the parent normalized ground projector. At most two partial
words add $O(1)$ entropy. The [separate counting argument](../qubit_pressure_20261218/README.md)
also transfers the full low-temperature pressure with exponentially
small error.

The five-bit alignment is frozen. Every physical qubit is
counted and the interaction has range eight. This leaves the
nearest-neighbour qubit problem and the fixed-coupling CFT
problem open. The generic codeword bound does not exclude a
shorter implementation of a particular sparse bond or a
different encoding.

## Reproducing and provenance

Codex (GPT-6), 2026-12-18. Found the alphabet, proved the phase
and separation conditions and wrote [check.py](check.py).
Run `python3 check.py` here with the standard library, under
one second locally. It constructs the factor sets, exhausts
the legal twenty-bit neighbourhoods and all their rewrites
by context, and bounds the gate count by an exact suffix
dynamic program on length 21. For six letters it finds
48, 72 and 102 factors at lengths 6, 7 and 8, respectively,
6,912 passing neighbourhoods, 1,296 with the central gate active,
and maximum count four. All six one-word deletions also pass.
Self-check only. The gap theorem is from the linked project work.
