# gadgets: split (data/penalty) exact compilers, perturbative gadgets, two-step routes

Claude Opus 5.5 for Sal Pace, 2026-12-11 (workstream `gadgets` of [../README.md](../README.md)). AI-produced, no
human review, not yet attacked by the team adversary. "Range" = number of consecutive physical qubits a term touches;
every chain below is one-site translation invariant and every qubit is counted.

## Summary

| # | Claim | Status |
|---|---|---|
| 1 | **Data-term floor.** In a classical block encoding by a fixed-length code (legal sector = concatenations of codewords), the off-diagonal (data) term must contain both words' varying positions *and* recognise the alignment on legal strings (ALIGN). With codeword length l <= 7 the smallest such data term has range **9 for d=7 and 10 for d=8**; for l >= 8 the matching-form bound already gives >= l+3 >= 11. The ALIGN search is exhaustive; the step "so 9 / 10 is a floor for any exact codeword compiler" is a heuristic as argued here (it ignores cancellations between overlapping windows, which do occur) and follows instead from ../lowerbound/ Thm A, for **generic bonds only** (not for a specific bond such as the d=8 wall bond, where penalty-independence is not established). | [numerical: exhaustive] (ALIGN search, `align_search.py`); floor: via lowerbound Thm A (generic bonds) |
| 2 | **Split compiler (Theorem S).** Separate the data term (gate = "window is a legal factor at the aligned phase", range r_d) from a diagonal penalty Lam * sum_j Pi_j (range r_p) that is conserved term by term by every data move, and whose zero set is exactly the legal set. Then on rings with L >= r_d + r_p - 1: the legal sector is l translated copies of the parent ring spectrum, exactly, and every other state is >= E0 + K, uniformly in L, for Lam >= K + c*Delta (Delta = spread of h, c a design constant). | [proved] given the finite checks (below) |
| 3 | The split compiler is **strictly shorter than Theorem 1 at small d**: d=2 range 6 (Thm 1: 7), d=3 range **8** (Thm 1: 9), d=4 range **10** (Thm 1: 11). Within the split family these are minimal (exhaustive at range-1 for l <= 7). d=5, 6 not searched. | [proved via Thm S + exhaustive finite checks]; literal Hamiltonians [checked] |
| 4 | **For d=7 and d=8 the split route gave nothing shorter than 13 / 14** in the searched space (d=7 at range 11, d=8 at range 12; capped searches, see below). The obstruction is identified: the best conserved penalty is the union of rewrite-components of non-factor blocks, and for every short ALIGN gate found for d=7,8 the data moves link almost every garbage block to a legal factor (e.g. the d=7, r_d=9 gate leaves 158 to 3788 unpenalisable non-factor blocks at r_p=8..12 and the zero set is not legal). | [numerical, partial search] |
| 5 | Perturbative gadgets (KKR / Oliveira-Terhal / Schrieffer-Wolff) cannot give an *exact* compiler; what they give is stated in "Route 2". No range below 13/14 with a uniform-in-L spectral guarantee follows from them. | [heuristic + read] |
| 6 | Two-step compilation (d -> d' -> qubits) composes to a single fixed-length codeword encoding, so claim 1 applies to it; it cannot beat 9 / 10 (generic bonds), and the naive composites are longer than direct compilation. | [proved] (reduction) |

Claims 4 and 5 compare with 13 / 14; see ../gapper/ for a range-9/10 gapped construction, under adversarial review.

## 1. ALIGN floor for the data term

Let the legal sector be spanned by basis strings that are concatenations of codewords of a code W (|W| = d, length l)
at one alignment, with block isometry a -> |w_a>. The data term producing the parent bond <ab|h|a'b'> must touch every
varying position of both words (matching-form bound, [compiler/PROOF.md](../../qubit_range3_20261210/compiler/PROOF.md)
Sec. 3). It must also vanish on every legal string at every *misaligned* window, or it would map legal strings
outside the legal sector (generic h). The weakest such gate is G = {length-r_d legal factors at the aligned phase},
and the condition is **ALIGN**: no element of G is also a legal factor at another phase. `align_search.py d lmin lmax
rmax` searches all codes (backtracking; ALIGN is monotone under adding words) and all windows covering the varying
positions:

| d | min r_d (l <= 7) | example (code, window) |
|---|---:|---|
| 7 | **9** | l=6, words `xxx001` with x != 001... (`["000001","010001","011001","100001","101001","110001","111001"]`), window = word 0 + first 3 bits of word 1 |
| 8 | **10** | l=6, `["000001","000101","001101","011001","011101","100001","110001","111001"]`, window [0,10) |

Runtime under 10 s. For l >= 8 the matching-form bound gives r_d >= l + spread(D) >= 8 + 3. So **a gated exact codeword
compiler of generic d=7 (d=8) bonds needs range >= 9 (>= 10)** [numerical, exhaustive for l <= 7; proved for l >= 8].
This is stronger than Theorem 2 (6 and 7) but only for the classical-block class.
*Correction (adversary):* the "must vanish on misaligned windows" step assumes a single gated term; overlapping windows
can cancel (see ../lowerbound/), so this section alone is [heuristic]. The floor 9 / 10 holds via ../lowerbound/ Thm A,
for generic bonds only. [checked] by adversary, see ../adversary/ATTACK.md (G-1: survives with this correction).

## 2. The split compiler (Theorem S)

**Data.** Code W, window [s, s+r_d) relative to the start of word 0 with phase phi = s mod l, containing all varying
positions V of words 0 and 1. Gate Gamma_i = [content of [i, i+r_d) is in G]. Data term
D_i = Gamma_i h'_{words of window i} Gamma_i with h' = h - lam_max(h) <= 0 (acts on the varying bits only).
Penalty: a set F of r_p-blocks, Pi_j = [content of [j, j+r_p) in F]. H = sum_i D_i + Lam sum_j Pi_j.

**Finite conditions** (`split_check.py`):
* ALIGN (as above).
* CONS_P: for every configuration with Gamma_0 = 1 and every overlapping window j, Pi_j is unchanged by rewriting words
  0, 1 to any (a', b') in W^2. Implemented by taking for F the union of all connected components (rewrite graph on
  r_p-blocks) that contain no legal factor: the **largest** termwise-conserved penalty with legal zero set
  (`rewrite_components`, `maxpen_ok`).
* LIFT: on the de Bruijn graph of allowed blocks, restricted to blocks on bi-infinite paths (essential), the subset
  automaton of consistent phases never reaches the empty set, and every essential block is a legal factor; r_p >= l.
* tau: longest finite future/past of a non-essential allowed block (`transient_length`).

**Theorem S.** Assume the four conditions. On a ring of L >= max(2l, r_d + r_p - 1) qubits:
1. [proved] if l | L the legal subspace is the orthogonal sum of l invariant subspaces V_a, and H|V_a is unitarily
   equivalent to the parent ring H^par_{N} (N = L/l) built from h'. One-qubit translation permutes the V_a. Legal
   configurations have zero penalty and Gamma_i = 1 exactly at the aligned windows (ALIGN applied to the periodic
   unrolling).
2. [proved] zero penalty implies legal (and l | L): the unrolled periodic string is a bi-infinite path of allowed
   blocks, hence essential; LIFT plus compactness gives one consistent phase p, so it is a concatenation of codewords;
   if l does not divide L it is also legal at phase p + L, and an aligned gate window would have two phases, against
   ALIGN.
3. [proved] every state orthogonal to the legal subspace has energy >= E_open(floor(L/l)) + (Lam - c Delta) v_min with
   v_min >= 1, so >= E0^par(N) + K whenever Lam >= K + c Delta, uniformly in L.

*Proof of 3.* Each D_i commutes with each Pi_j (CONS_P), so H is block diagonal in the penalty pattern pi; take a
block B with v >= 1 violated windows. Call the maximal arcs of non-violated blocks R. Blocks of R at distance > tau
(in blocks) from both ends are essential; the string they cover (arc I) is therefore a legal factor with a consistent
phase (LIFT on a finite essential path). A gate firing inside I is aligned with I's parse (ALIGN), and its move keeps
I legal at the same phase. A gate window not inside I changes only bits within r_d of I's ends. Hence if I has a
deep part of length >= r_d + l beyond a margin m1 = 2 r_d + 2 l from both ends, the phase of I is the same in every
configuration of B (the deep aligned gate window always fires and its phase is unique by ALIGN). Call *core words* the
words of I's parse whose territories lie in that deep part, and *core gates* the aligned gates whose two words are
core. Core gates fire in every configuration of B and change only core labels; so B is spanned by classes on which
X = sum(core D_i) acts as a direct sum of open parent chains (n_k core words in arc k) tensored with the identity:
X >= sum_k E_open(n_k) >= E_open(sum n_k) >= E_open(floor(L/l)) (h' <= 0: E_open subadditive and non-increasing; core
words have disjoint territories). Every other gate that can fire lies within a bounded distance of a violated window
(short arcs and arc margins included), so their number is <= c v for a design constant c (crudely
c <= 2(tau + 1 + 3 r_d + 3 l) + r_p), and each D_i >= -Delta Gamma_i >= -Delta. Weyl's inequality gives
lambda_min(H|B) >= E_open(floor(L/l)) - c Delta v + Lam v. E_open(N) >= E0^par(N). QED.

*What is preserved (precisely).* Exact: legal spectrum (l copies of the parent ring spectrum, shifted by
-N lam_max), legal-sector invariance, one-qubit translation symmetry. Gap: >= K above E0 for any K > 0, uniformly in
L, at Lam >= K + c Delta. The proof constant c is crude (tens); numerically the needed Lam is far smaller (below).
Codeword positions are frozen, so (project convention) the chains are akin to blocking, as for Theorem 1.

*Hamiltonian complexity.* Two kinds of terms: the gated bond (the parent's matrix elements in the word basis) and one
diagonal penalty projector with one coupling Lam. Unlike Theorem 1 the proof needs a hierarchy Lam/Delta = O(c)
(rigorous), though the literal checks need only Lam ~ 0 (see below). Theorem 1 needs none.

### Designs found (all conditions verified, `split_scan.py`, `designs_small.json`)

| d | range (max(r_d, r_p)) | Thm 1 | code W (l) | window [s, s+r_d) | r_p | tau | search at range-1 |
|---|---:|---:|---|---|---:|---:|---|
| 2 | 6 | 7 | `010`, `110` (3) | [-1, 5) | 4 | 0 | none at 5, exhaustive (l <= 6) |
| 3 | **8** | 9 | `0010`, `0110`, `1110` (4) | [-1, 7) | 5 | 0 | none at 7, exhaustive (l <= 7) |
| 4 | **10** | 11 | `00100`, `01100`, `10100`, `11100` (5) | [-2, 8) | 7 | 1 | none at 9, exhaustive (l <= 7) |

d=2 is only a calibration (the parent is already a qubit chain at range 2).

### Literal checks (`check_split.py` -> `check_split.json`, `check_split.log`)

The full sparse Hamiltonian on 2^L states is built from scratch; legal configurations are enumerated directly from the
code (not from the penalty). Random complex bonds and 1e-3 times random bonds, Lam/Delta in {0, 0.05, ..., 4}.
Every run: Hermitian, legal dimension l d^N, **zero legal-illegal coupling, legal spectrum = l copies of the parent
ring to <= 5e-14**, and zero penalty <=> legal (checked over all 2^L configurations).
* d=2 (range 6): L = 9, 12, 15, 18 (l | L) and 10, 11, 13, 14; d=3 (range 8): L = 8, 12 and 10, 13; d=4 (range 10):
  L = 10 and 12. Only d=2 at L >= 9 and d=3 at L >= 12 satisfy the hypothesis L >= r_d + r_p - 1; the others go
  beyond it.
* l | L: lowest illegal - E0 is >= 1.1 Delta already at Lam = 0 on these small rings (no defect is favourable yet).
* l does not divide L (no legal state; compared with E_open(floor(L/l))): lowest - E_open is about -0.4 to -0.8 Delta at
  Lam = 0 and becomes positive at **Lam ~ 0.25 to 1 Delta** (d=2 L=10: 0.5; d=3 L=13: 1.0; d=4 L=12: 0.25-0.5).
  So a penalty of order the bond spread is needed and sufficient on these rings; the proof's c is a crude overestimate.
  Uniformity in L is from the proof, not from these few sizes.
* Note: the d=4 rings above (L = 10, 12) lie below the hypothesis L >= r_d + r_p - 1 = 16. The adversary's independent
  rebuild covers it: full H at d=4 L = 15, 16, 17 and d=3 L = 12..17 (random, weak, diagonal, rank-1 and sparse bonds),
  leakage 0, legal spectrum = l copies of the parent to 1.5e-13; zero penalty <=> legal for d=3 L=5..20, d=4 L=5..21
  (`../adversary/logs/split_full_d4.log`, `split_full.log`, `split_zero_d*.log`).

[checked] by adversary, see ../adversary/ATTACK.md (G-S survives; the uniform-in-L gap rests on the proof).

### d = 7, 8: what was searched and why it fails

`split_search.py` / `split_scan.py` enumerate ALIGN codes (l = 5..7, every window, r_d <= T), and for each tries every
r_p <= T with the largest conserved penalty. Results: **d=7, range 11: none** (l = 6, 7, at most 300 ALIGN codes per (l, r_d, s); `split_search_d7_T11.log`).
**d=8, range 12: none** among those tried (l = 6, r_d <= 12 at most 300 codes per (r_d, s); stopped before l = 7;
`split_search_d8_T12.log`). These are capped, not exhaustive, and ranges 12 (d=7) and 13 (d=8), which would still be
improvements, were not searched for lack of time. Status: [numerical, partial].

Reason (diagnosed on examples): a penalty window that sees part of an active gate's words and some bits outside the
gate window cannot, in general, have its legality independent of the words' labels, so the conserved-penalty set F
shrinks to blocks whose whole rewrite-component is illegal. For the d=7 r_d=9 ALIGN gate the number of unpenalisable
non-factor r_p-blocks is 20, 63, 158, 372, 842, 1817, 3788 at r_p = 6..12, and LIFT fails each time. Theorem 1 sidesteps
this by putting the full grammar check into the gate itself (gate conservation, CONS), which is what costs range 13/14.
Also checked: in Theorem 1's sync-bit family with 3 data bits, the gate condition CONS *alone* (EXCL and FIELD
dropped) has no solution up to range 13 for d=8 and up to 12 for d=7 (`cons_only.py`, l <= 7), so penalising EXCL /
FIELD violations separately cannot help in that family either. [numerical, exhaustive in that family]

## Route 2: perturbative gadgets (approximate, not exact)

What KKR / Oliveira-Terhal / Bravyi-DiVincenzo-Loss Schrieffer-Wolff give [read, from the standard statements; not
re-derived here]: for a target H_target = sum of k-local terms and a gadget Hamiltonian H = Delta_g H_med + V with
mediator gap Delta_g, the low-energy (below Delta_g/2) spectrum equals that of H_target + O(eps) per term, with
Delta_g = poly(||V||/eps) for one level of reduction (k -> 2 via subdivision needs O(log k) levels, the hierarchy
compounds to (1/eps)^{O(log k)} or worse). Consequences here:
* **Not exact.** The legal-sector spectrum is reproduced only to O(eps) *per term*; on a ring of N parent sites the
  error of the total energy is O(eps N) and of individual levels is not controlled below the level spacing (~1/N for
  a CFT) unless eps << 1/N. So no uniform-in-L exact statement; at best H_eff = H_parent + eps W_local, whose low
  spectrum is that of a perturbed parent (universality class preserved only if W is irrelevant, an extra assumption).
* **Geometry.** On a one-site-invariant qubit chain the mediators are qubits on the chain. A gadget coupling two
  data words l apart through mediators needs those mediators between them, which lengthens the word and the
  distance; in 1D the "range" saving of subdivision is bought by inserting mediator sites, and the data term still has
  to recognise alignment (claim 1 is about exact block encodings, but the same alignment problem reappears for the
  mediator pattern). We found no 1D one-site-invariant gadget design that reduces the range below 13/14 with a
  controlled error; we did not attempt an exhaustive analysis. Coupling ratio: at least Delta_g/||V|| ~ 1/eps per
  level, i.e. a hierarchy of 10^2 or more for eps = 1e-2, which Sal's simplicity criteria disfavour.
Status: [heuristic]. Negative in the sense that this route cannot deliver an exact compiler by construction.

## Route 3: two-step (d -> d' -> qubits)

A composite compiler (d states -> words over d' letters -> qubit words) is again a classical block encoding by a
fixed-length binary code (length l1 l2 if the inner code has fixed length l2), so claim 1 applies to it: range >= 9
(d=7) and >= 10 (d=8) for generic bonds (via lowerbound Thm A). [proved reduction.] Concretely the composites are worse: the first step turns a NN bond into a
d'-letter interaction of range >= l1 + spread >= 3 letters (d'=3, d=8: 2 data letters + sync), and the second step
must then compile a range-R parent, whose gate must hold R+1 inner words; with the inner words of the
range-16/Theorem 1 compilers (l2 >= 3 for d'=3) this gives >= 3*4 = 12 plus sync, already not better than 13/14 and
in practice longer. Composition does not help. [proved: reduction; heuristic: the concrete count]

## Reproducing

From this folder (OMP_NUM_THREADS=1):
* `python3 align_search.py 8 3 7 14` (~10 s; d=7 likewise) — claim 1.
* `python3 split_scan.py 3 7 3 7 1000000000` (seconds) — no range-7 split design for d=3; `split_search.py 3 8 3 6`
  finds the range-8 design.
* `python3 check_split.py designs_small.json '' check_split.json` — literal checks (minutes).
* `python3 split_search.py 7 11 6 7 300`, `python3 split_search.py 8 12 6 7 300` — capped d=7,8 searches (~10-40 min).
* `python3 contrib/qubit_range_shrink_20261211/gadgets/cons_only.py 3 8 13 7` (from the repo root, ~5 s; `3 7 12 7` likewise).
* `designs_d34.json`, `designs_nondiv.json`: further literal checks (`check_split_d34.log`, `check_split_nondiv.log`).

Caveats for the adversary: `transient_length` uses a memoised DFS that may misreport tau inside strongly connected
parts (tau only enters the proof constant c); the zero-penalty <=> legal property was also checked literally on all
rings above. The tau values in the table are as computed by that routine.
