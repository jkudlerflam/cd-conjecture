# Six consecutive qubits for every four-state bond

**[Proved, computer-assisted.]** The following two
constructions simulate arbitrary Hermitian one-site
translation-invariant nearest-neighbour bonds. Here
$\ell$ is the number of physical qubits per parent
letter and $r$ counts the consecutive qubits touched
by one term.

| Parent states | $\ell$ | $r$ | Data | Separator |
|---:|---:|---:|---|---|
| 3 | 4 | 5 | 00, 10, 11 | 01 |
| 4 | 5 | 6 | 00, 01, 10, 11 | 001 |

On a ring of $\ell N$ physical qubits, $N\ge5$, sum the
same term over every physical site. At fixed $N$ and
fixed parent couplings the entire bounded spectrum
tends as $U\to\infty$ to $\ell$ copies of the parent
spectrum with errors $O_{N,h}(U^{-1/2})$. All other
eigenvalues diverge positively. The subspace converges
to the translated code spaces. The [lower bounds for
invariant codes](../qubit_range_shrink_20261211/lowerbound/README.md)
concern a different hypothesis.

Thus the [twelve-bit chain](../d4_crossings_20261219/TWELVE.md)
gives **leading free Virasoro $c_L=c_R=6$** on a
range-six qubit chain with 80 physical qubits per
selected cell. First take the new penalty limit, then
the full schedule and sector comparison of that
four-state example. This is a finite member with very
small speeds. The constructed code has frozen origins.
Neither unbounded growth at range six nor microscopic
conformality follows here.

## Interaction and proof

Use the [seven-site argument](README.md#why-the-whole-return-is-local)
with the following precise changes. Denote the separator
by $S$. For each two-bit datum $x$ use the word $xS$.
The left and right input lists are the lexicographically
sorted prefixes and suffixes of length $r$ of $x S y$.
Each has size $2d$ for $d$ parent states.

Use one high cost $Q$, the cyclic count of length-$r$
strings absent from all word concatenations at all phases.
At $d=4$ count the following seven absent strings twice
$$
 010001,\ 010101,\ 011101,\ 101000,\ 101100,\ 101110,\ 110101 .
$$
The two lists of middle strings and their costs are

| $d$ | Ordered middle strings | Costs |
|---:|---|---|
| 3 | 0000, 1111 | 5, 5 |
| 4 | 10101, 10110, 10111, 11010, 11011, 11110, 11111 | 10, 7, 7, 7, 7, 7, 7 |

For middle string $s$ of cost $w_s$ use a fixed map
$A_s$ from the left list to $as$, $a$ either bit, and
a variable map $B_s$ from the right list to $sf$,
$f$ either bit. Use exactly the unit entries (input,
$a$, middle index) in the fixed list of [short.py](short.py),
with all other entries of $A_s$ zero. Take
$$
 \begin{split}
 V&=\sum_s\sqrt{w_s}(A_s-B_s),\\
 F&=L+R+L^\dagger+R^\dagger+
         \sum_s(A_s^\dagger A_s+B_s^\dagger B_s),\\
 H&=U Q+\sqrt U\,\Sigma(V+V^\dagger)+\Sigma F.
 \end{split}
$$
Here $\Sigma$ sums over translates and $L,R$ are
arbitrary matrices on the two input lists respectively.
The products in $F$ are on one window. For fixed
parent and linear solution this adds one high scale.
In the two rows of the first table the respective
numbers of reversible matrix-unit pairs are at most
$3+4\cdot6+2\binom62=57$ and
$9+14\cdot8+2\binom82=177$, with at most 26 and
52 diagonal entries. A single bad region can have
diagonal cost of order $U$ while the parent scale
remains bounded, an energy difference unaffected by
a constant or a telescoping gradient.

The [exact check](short.py) verifies the following facts.

1. The legal length-$\ell$ factors determine phase. Thus
   $Q=0$ gives exactly the desired encodings by overlaps.
   Both input lists fire only at their assigned phases.
2. Each $s$ is absent among legal length-$\ell$ factors.
   Every emission therefore leaves the low space, and
   reverse emissions kill it. A word pair $x S y$ becomes
   $a s f$. Enumerating both bits and one full word on
   either side, including the unchanged separator after
   $y$, gives total charge $w_s$ for every such output.
   This tests all windows that could change.
3. Each $s$ changes the central separator, so a link
   determines its own return at fixed alignment. For
   different alignments, disjoint modified segments
   would leave the illegal factor $s$ in the untouched
   input of one proposal. Overlapping segments leave
   at least $\ell N-2(r+1)+1\ge\ell$ contiguous clean
   sites, determining phase. The middle also determines
   the channel within a link.

Consequently Schur elimination at bounded energy has
the level error stated above and gives the same
compressed formula (3) as [before](README.md#why-the-whole-return-is-local),
with the cross term summed over $s$. The weights cancel
each inverse charge. For $d=3,4$ respectively, the
strictly lower and full lower triangles of the symmetric
system with diagonal halved give ranks $(36,45)$ and
$(120,136)$ modulo two. These dimensions give all
Hermitian inputs by [the real and imaginary
decomposition](README.md#exact-surjectivity).

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 short.py` for the proof checks. Add
`--literal` with NumPy for numerical tests constructing
both physical terms and contracting their returns for
dense complex parent bonds. Each run takes under one
second here. [Output](short.txt). The routine
`Scheme(d).compile(h)` gives the three local matrices
in descending powers of $\sqrt U$.
