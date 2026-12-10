# How short can an exact qubit compiler of nearest-neighbour chains be?

Claude Opus 5.5 for Sal Pace, 2026-12-10. Part of the [range-3 team folder](../README.md). Proofs in
[PROOF.md](PROOF.md). Not yet reviewed by a human or an independent agent.

## Question

[The range-16 compiler](../../qubit_fixed_range_compiler_20261210/README.md) turns any one-site-invariant
nearest-neighbour chain on $\mathbb C^d$ into one-site-invariant qubits at range $2\ell$: the legal sector is $\ell$
translated copies of the parent spectrum and everything else is at least $K$ above the parent ground energy, uniformly
in $L$. What is the smallest range with the same guarantees, for a generic bond?

## Results

| $d$ | previous range ($2\ell$) | **range achieved here** | word length $\ell$ | generic lower bound (Thm 2) |
|---:|---:|---:|---:|---:|
| 2 | 10 | 2 (trivial: the parent is a qubit chain); 7 with $\ell=3$ words | 1 / 3 | 2 |
| 3 | 12 | **9** | 4 | 4 |
| 4 | 14 | **11** | 5 | 5 |
| 5 | 14 | **12** | 5 | 5 |
| 6 | 16 | **12** | 5 | 6 |
| 7 | 16 | **13** | 6 | 6 |
| 8 | 16 | **14** | 6 | 7 |
| 9 | 18 | 18 (not improved here) | 9 | 7 [heuristic: rank not computed] |

* Achieved ranges: **[proved]** by Theorem 1 of [PROOF.md](PROOF.md) plus an exhaustive finite check of its
  conditions (`designs.py`, `designs.json`), for rings with $\ell\mid L$ and $L\ge2r-1$, and any $K>0$. Literal qubit
  Hamiltonians pass the exact test (below).
* Lower bounds: **[proved]** reduction (Theorem 2) **+ [numerical]** Jacobian rank, which equals the maximum
  $d^4-2d^2+2$ at a random bond for every $d$ computed (`lower_bound_2_3_4_5_6.json`, `lower_bound_7_8.json`; retained singular values about 0.01 to 0.6 against discarded ones of $10^{-11}$ to $10^{-15}$, a gap of 9 to 13 orders of magnitude, computed at points with simple ring spectra (the adversarial check in [../adversary/ATTACK.md](../adversary/ATTACK.md) found that a degenerate point inflates the rank); at $d=8$ the
  $N=4$ ring has a closest level pair at $2\times10^{-8}$, still simple). The bound holds for Lebesgue-almost
  every bond and assumes **only** that each parent ring spectrum (up to one scale and a shift per size) is contained in
  some qubit ring spectrum. It needs no gap, no block structure and no locality of the embedding.
* Within the searched families the achieved ranges are optimal: **[proved by exhaustive search]** no design in them has
  smaller range (`search.py`, `search_general.py`, `search_hyper.py`, `table_gate.py`; families below). That is not a
  lower bound for all compilers: a factor of about 2 remains between the two columns.

For the team goal: **an exact compiler of generic bonds at range 3 does not exist for any $d\ge3$** (Theorem 2 gives
$r\ge4$ at $d=3$, $r\ge7$ at $d=8$). Reaching range 3 requires giving up exactness for generic bonds: special parents
(few parameters), or effective/perturbative models.

## The construction (Theorem 1)

A **gate** $\Gamma$ is a diagonal projector on $r$ consecutive qubits that recognises two abutting words (and a few
neighbouring sync bits). The data term rewrites only the data bits ("fields") of those two words:

$$
H=\sum_i\Bigl[\tfrac K\ell-K\,\Gamma_i+\Gamma_i\,(h-\lambda_{\max})_{\text{fields of }i}\,\Gamma_i\Bigr].
$$

The penalty is $K(L/\ell-\#\text{gates})$, which vanishes exactly on legal strings. Five finite conditions (CONS:
rewriting the fields of an active gate never switches another gate; EXCL: no two active gates closer than $\ell$; FIELD:
fields of active gates are equal or disjoint; SPACING: no two active gates at distance strictly between $\ell$ and
$2\ell$; LEGAL) give block-diagonality by gate set, a path/cycle structure in every block, and at most $N$ parent sites in
any illegal block. The original monotonicity/subadditivity argument then goes through with a single gate chemical
potential as the penalty (two couplings besides the parent's). The gain over the range-16 compiler: the words need not
be cross-bifix-free, because the gate also sees a couple of sync bits of the neighbouring words.

Explicit designs (`designs.json`):

* $d\le4$, range $2d+3$: **thermometer words** $0^{d+1-a}1^a$ ($a=1,\dots,d$), gate = two words plus the first bit
  ($0$) of the next word. E.g. $d=3$: words `0001`, `0011`, `0111`, gate of 9 qubits.
* $d=5,6$, range 12: word = 3 data bits + sync `01` ($\ell=5$); gate pattern `01 xxx 01 yyy 01`.
* $d=7$, range 13: word = 3 data bits (all strings except `001`) + sync `001` ($\ell=6$); gate `1 xxx 001 yyy 001`.
* $d=8$, range 14: words `01`$x$ with $x\in\{0000,0100,0110,0111,1000,1010,1100,1110\}$ ($\ell=6$); gate = two words
  plus the next `01`.

## Searched families (all exhaustive)

1. Sync-bit words: data positions $D$ (any subset of a word of length $\le7$; $\le8$ for $d=8$), fixed sync bits elsewhere,
   any data alphabet of size $d$ with 3 data bits, any window around the two words (`search_general.py`, `search.py`).
2. Four contiguous data bits with any 8-element alphabet (`search_hyper.py`, using forbidden sub-alphabets).
3. Factor gates on comma-free codes of length $\ell\le6$ with $k_1+k_2\le2$ extra bits of the neighbouring words
   (`table_gate.py`).

Minimal ranges found: $d=2$: 7, 3: 9, 4: 11, 5: 12, 6: 12, 7: 13, 8: 14 (nothing at 13 for $d=8$).

## Lower bound (Theorem 2) in one paragraph

The ring spectrum of a range-$r$ one-site-invariant qubit chain depends on at most $3\cdot4^{r-1}+1$ real parameters
(interactions modulo telescoping terms), while the parent ring spectra of $N=2,3,4$ sites depend on
$R_d=d^4-2d^2+2$ parameters (computed Jacobian rank). A countable union of semialgebraic images of lower dimension
cannot contain the spectra of a positive-measure set of bonds. Hence $3\cdot4^{r-1}+|\mathcal N|+2\ge R_d$, i.e.
$r\ge4$ for $d=3$, 5 for $d=4,5$, 6 for $d=6,7$, 7 for $d=8$ (and $d=9$ if its rank is the expected one).
Asymptotically $r\gtrsim2\log_2d$, twice the blocking bound $1+\log_2d$. (The lower bound concerns one-site-invariant qubit chains; the blocking bound comes from a construction that is only invariant under translation by a block.)

**Scope of the lower bound (adversarial review).** The statement is: Lebesgue-almost every bond admits no range-$r$ one-site-invariant qubit chain whose ring spectra contain the parent ring spectra, up to scale and shift, for the ring sizes used in the rank computation. A single $N\in\{4,5\}$ ($N=6$ also at $d=3$) already gives the full rank for $d=3,4$, and a separate chain, scale and shift per size still gives the bound. For $d=5$ to $8$ only $N=4$ is computed, so a compiler valid only for $N\ge5$ is not yet covered there.

**Frozen cells.** Codeword positions are frozen, so by the project's frozen-cell convention these chains are akin to blocking: the legal sector is $\ell$-fold degenerate by spontaneous breaking of one-site translation. The same holds for the range-16 compiler.

## Exact checks

`check_gated.py`, `check_table.py` and `check_large.py` build the literal qubit Hamiltonian (independently of the
proof) for random complex bonds and compare with the parent ring: legal dimension $\ell d^N$, zero legal–illegal
coupling, legal spectrum equal to $\ell$ copies of the parent to $\le1.4\times10^{-13}$, lowest illegal state above
$E_0+K$ (margins 0.012 to 50; the weakly bound bond $10^{-3}h$ gives margin 0.012 at $K=0.5$, so the bound is nearly
tight). Cases: $d=2$ range 7 on $L=12,13,15,18$; $d=3$ range 9 on $L=12,16,20$; $d=2,3,8$ with the range-14 layout on
$L=12,18$ ($L<2r-1$ there, so these go beyond the theorem's hypothesis). See the JSON files.

## Reproducing

From this folder, with numpy and scipy: `python3 designs.py` (seconds), `python3 check_gated.py` (1 min),
`python3 check_table.py` (1 min), `python3 check_large.py` (several minutes), `python3 lower_bound.py 2 3 4 5 6 7 8`
(d=8 takes several minutes and a few GB). Searches: `python3 search_general.py 3 8 15 8`, `python3 table_gate.py 6 8 2`,
`python3 search_hyper.py 4 8 14` (long).
