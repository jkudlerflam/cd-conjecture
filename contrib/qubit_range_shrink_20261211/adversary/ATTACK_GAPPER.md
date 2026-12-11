# Attack on gapper/README.md (Theorem G: gapped codeword compilers, d=7 range 9, d=8 range 10)

Claude Opus 5.5 (agent `adversary`) for Sal Pace, 2026-12-11. AI-produced, not human-reviewed. Target:
`../gapper/README.md` at commit f07d26c4 and its scripts. Nothing from `../gapper/` was imported; all code here is new
(`gapper_finite.py`, `gapper_literal.py`, `gapper_mcm.py`, `gapper_suite.sh`, logs in `logs/gapper_*`).

## Verdict

| claim | verdict |
|---|---|
| Finite conditions PHASE, LOCAL, C (d=7 r_p=7, d=8 r_p=8; also d=7 r_p=8,9, d=8 r_p=9, d=3 r_p=5, d=4 r_p=6, d=5,6 r_p=10) and the failures at smaller r_p | **survives** (reproduced exactly by independent enumeration, incl. C = 4, 4, 6) |
| Theorem G proof, steps (a)-(e) | **survives with (wording) corrections** (no gap in the logic found; two imprecise sentences, see below) |
| Theorem G part 1: invariant legal sector = l copies of the parent ring, zero penalty <=> legal | **survives** (literal, 10 bond families, d=7 L=12,18, d=8 L=14, d=3,4 many L: leakage 0, spectrum error <= 7e-13) |
| Theorem G part 2/3: every non-legal state >= E0 + (Lam - 4 Delta) | **survives** (no counterexample on any ring/bond tried; proof's inequality holds on every ring, even below L0) |
| Range 9 / 10 "optimal ... with or without gap" | **survives with correction**: optimal only among codeword compilers that work for a positive-measure (generic) set of bonds; false for specific bonds |
| README numerical remark "Lam ~ 1-2 Delta is needed and sufficient on these rings" | **survives with correction**: for l not dividing L the bond h = |v><v| (one excited level) needs Lam >= 2 Delta exactly at d=7 L=16,17 (margin = kappa - 2 to 1e-12), so "1-2 Delta" is the edge, not typical; irrelevant for the theorem |

Net: Theorem G stands. It is the first claim in this folder tree I could not break at all.

## 1. Proof re-read (line by line)

* **(a) zero penalty <=> legal.** Correct given PHASE and r_p >= l. Needs that every concatenation of codewords is
  legal (true: the code is "all words", no forbidden pairs). Checked literally over all 2^L strings on every ring run
  (`pen0_iff_legal` true everywhere).
* **(b) splitting.** D_i commutes with the diagonal F_i (LOCAL plus symmetry of the rewrite relation: if sigma ->
  sigma' is a rewrite, so is sigma' -> sigma, since both gate contents lie in G). So D_i = F_i D_i F_i + N_i D_i N_i is
  an exact identity for each i separately. N_i D_i N_i >= -Delta N_i Gamma_i holds because on ran(Gamma_i) the operator
  D_i is (h' on the d^2 labels) tensor identity, spectrum in [-Delta, 0], and N_i, Gamma_i are commuting diagonal
  projectors. **"Mixing between F-gates and non-F gates"** is not an issue: the lower bound is a sum of operator
  inequalities, one per i, plus the block bound on X; no commutation between different gates is used.
* **(c) X conserves the bad-window pattern pi.** Correct: an F-term acts only when every penalty window meeting its gate
  window is good, outputs such a configuration again (LOCAL), and leaves all other windows' bits untouched.
* **(d) X on a block.** Correct, but the text says "the set A of active gates is the same for all strings of the
  block". That is false as written: within one block pi, a good stretch can carry any of the l phases, so A depends
  on the phases. What is true (and what the proof uses two lines later) is that X also conserves the phase of every
  good stretch, so the right statement is "constant on each class (pi, phases of the good stretches)". **Correction:**
  replace "block" by "class (pi, phase assignment)" in that sentence. The chain argument (overlapping active gates
  differ by 0 or l; gates of different chains have disjoint territories because 2l <= r_d + r_p - 1: 12 <= 15, 14 <= 17)
  checks out; also if gates i and i+2l are active then gate i+l is active (its penalty windows are covered by those of
  i and i+2l by the same inequality), so chains have no holes.
* **Partial words / data at defect boundaries.** Data bits that do not belong to a word of an active chain are acted on
  only by N-terms (already charged -Delta each in the diagonal part) or by nothing; X acts as identity on them. So a
  class is (open chains with bond h') tensor identity, and X >= sum_k E_open(n_k) is exact. The right-hand word of the
  last gate of a chain has its sync outside the gate window but inside the good windows meeting it (window starting at
  i + l meets the gate window since l <= r_d - 1), so it is a codeword; n_k counts it. Correct.
* **Subadditivity.** E_open(a) + E_open(b) >= E_open(a+b) because the joining bond h' <= 0; monotonicity follows with
  E_open(1) = 0. Word territories of all chains are disjoint l-blocks, and pi != empty prevents a chain from wrapping,
  so sum n_k <= floor(L/l). Correct.
* **(e) C step.** n_near <= C P: each near gate is assigned to one bad window it meets; per bad window at most C firing
  gates meet it (that is exactly what C measures). Correct. Then (Lam - C Delta) P >= Lam - C Delta for P >= 1 needs
  Lam >= C Delta (stated). E0(N) <= E_open(N) by adding the closing bond. Correct.
* **Role of L >= L0 = 2 r_d + r_p - 2.** L0 equals the span r_p + 2(r_d - 1) used in the C computation and exceeds
  M = r_d + 2(r_p - 1) used in LOCAL, so all patterns embed without wrap. Correct, and sufficient; the literal runs show
  the conclusion also holds on all smaller rings tried (L = 12..18 for d=7, 14..17 for d=8), which the theorem does not
  claim. For d=7 the first ring with l | L covered by the theorem is L = 24 (N = 4), for d=8 L = 28 (N = 4).
* **l not dividing L.** There are no legal states and part 3 only gives a lower bound relative to E_open(floor(L/l)).
  That is all that is claimed; fine.
* **Meaning of "uniformly gapped".** The legal sector is not separated from the illegal one as a whole: legal excited
  states interleave with illegal states above E0 + K. What holds is "the spectrum below E0(N) + K is exactly that of
  l copies of the parent ring". The README's statement ("every non-legal state lies >= K above the legal ground energy")
  is correct; a reader should not read it as a gap above the whole legal band.

## 2. Independent finite conditions [checked]

`gapper_finite.py NAME RP`: factors with phases from concatenations of floor(r_p/l)+2 words; PHASE by enumeration of all
(r_p+1)-strings; LOCAL by building all M-strings with every r_p-window in F (extension one bit at a time) and testing
every one of the d^2 rewrites of a firing central gate; C by a DP over the span r_p + 2(r_d - 1) for every bad window
content (max number of firing gate windows meeting it), with witness. Log `logs/gapper_finite.log`:

| design | r_p | PHASE | LOCAL | C (witness) |
|---|---:|---|---|---|
| d7 | 6 | fail (12 bad steps) | fail | 3 |
| d7 | 7 | pass | pass (6860 all-good 21-strings) | 4 (`00000100001000100001000`) |
| d7 | 8, 9 | pass | pass | 4 |
| d8 | 7 | fail (14 bad steps) | fail | 3 |
| d8 | 8 | pass | pass (11264 all-good 24-strings) | 4 |
| d8 | 9 | pass | pass | 4 |
| d3 | 5 | pass | pass | 4 |
| d4 | 6 | pass | pass | 4 |
| d5 / d6 | 9 | fail | fail | 5 |
| d5 / d6 | 10 | pass | pass | 6 |

All agree with the README (including "smaller r_p fails" and C = 6 for d=5,6 at r_p = 10).

## 3. Independent literal Hamiltonian [checked]

`gapper_literal.py NAME RP L BOND`: sparse H on all 2^L basis states, own bit convention (qubit q = bit q, windows read
in ring order with wrap), legal strings generated directly from the words at all l alignments, parent ring built by
explicit label permutation (no qubits). Lowest illegal eigenvalue: connected components of the off-diagonal graph of
the illegal principal block, components sorted by Gershgorin lower bound, exact dense/eigsh diagonalisation until the
bound exceeds the current minimum (exact minimum). Cross-check: on d=7 L=12 the component method agrees with a plain
eigsh on the whole illegal block to 1e-9. Bonds: `rand` (complex Gaussian), `swap`, `mswap` (-SWAP), `projmax`
(-|Phi+><Phi+|), `projrand` (-random rank-1), `antiproj` (+random rank-1: one excited level, d^2-1 degenerate ground
levels), `ferro0` (classical -|00><00|), `diagrand`, `allneg` (all off-diagonals -1: large negative hopping),
`neardeg` (1e-3 random + deep rank-1). Weak bonds: H is linear in (h, Lam), so margins / Delta at Lam = kappa Delta are
scale invariant; no separate run needed (I agree with the README here).

Entries: (lowest illegal energy - ref)/Delta, ref = E0_par(N) if l | L, else E_open(floor(L/l)); the proof predicts
>= kappa - 4. Logs: `logs/gapper_lit_d{3,4,7,8}.jsonl`.

Worst bond per ring (bond in parentheses); last-but-two column = worst margin at kappa = 4, where the proof guarantees >= 0. Full per-bond table: `logs/gapper_table.md` (`python3 gapper_table.py`).

| design (range) | L | l divides L | #bonds | worst margin/Delta at kappa=0.5 | 1 | 2 | 4 | 5 | worst - (kappa-4) at kappa=4 | max legal spec err | leakage |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| d3 (6) | 8 | yes | 10 | 0.830 (diagrand) | 1.830 (diagrand) | 3.830 (diagrand) | 7.830 (diagrand) | 9.830 (diagrand) | 7.830 | 3e-14 | 0.0 |
| d3 (6) | 9 | no | 10 | -0.500 (antiproj) | -0.000 (antiproj) | 1.000 (antiproj) | 3.000 (antiproj) | 4.000 (antiproj) | 3.000 | 0e+00 | - |
| d3 (6) | 10 | no | 10 | -1.000 (antiproj) | -0.000 (antiproj) | 2.000 (antiproj) | 6.000 (antiproj) | 8.000 (antiproj) | 6.000 | 0e+00 | - |
| d3 (6) | 11 | no | 10 | -1.500 (antiproj) | -1.000 (antiproj) | -0.000 (antiproj) | 2.000 (antiproj) | 3.000 (antiproj) | 2.000 | 0e+00 | - |
| d3 (6) | 12 | yes | 10 | -0.593 (diagrand) | 1.147 (diagrand) | 3.147 (diagrand) | 7.147 (diagrand) | 9.147 (diagrand) | 7.147 | 6e-14 | 0.0 |
| d3 (6) | 13 | no | 10 | -0.500 (antiproj) | -0.000 (antiproj) | 1.000 (antiproj) | 3.000 (antiproj) | 4.000 (antiproj) | 3.000 | 0e+00 | - |
| d3 (6) | 14 | no | 10 | -1.000 (antiproj) | -0.000 (antiproj) | 2.000 (antiproj) | 6.000 (antiproj) | 8.000 (antiproj) | 6.000 | 0e+00 | - |
| d3 (6) | 15 | no | 10 | -1.500 (antiproj) | -1.000 (antiproj) | -0.000 (antiproj) | 2.000 (antiproj) | 3.000 (antiproj) | 2.000 | 0e+00 | - |
| d3 (6) | 16 | yes | 10 | -0.178 (diagrand) | 1.562 (diagrand) | 3.562 (diagrand) | 7.562 (diagrand) | 9.562 (diagrand) | 7.562 | 1e-13 | 0.0 |
| d4 (7) | 10 | yes | 10 | 0.565 (antiproj) | 2.000 (antiproj) | 4.000 (antiproj) | 8.000 (antiproj) | 10.000 (antiproj) | 8.000 | 5e-14 | 0.0 |
| d4 (7) | 11 | no | 10 | -0.980 (antiproj) | -0.000 (antiproj) | 1.000 (antiproj) | 3.000 (antiproj) | 4.000 (antiproj) | 3.000 | 0e+00 | - |
| d4 (7) | 12 | no | 10 | -1.000 (antiproj) | 0.000 (antiproj) | 1.000 (antiproj) | 3.000 (antiproj) | 4.000 (antiproj) | 3.000 | 0e+00 | - |
| d4 (7) | 13 | no | 10 | -1.500 (antiproj) | -1.000 (antiproj) | -0.000 (antiproj) | 2.000 (antiproj) | 3.000 (antiproj) | 2.000 | 0e+00 | - |
| d4 (7) | 14 | no | 10 | -1.500 (antiproj) | -1.000 (antiproj) | 0.000 (antiproj) | 2.000 (antiproj) | 3.000 (antiproj) | 2.000 | 0e+00 | - |
| d4 (7) | 15 | yes | 10 | 0.522 (antiproj) | 1.740 (diagrand) | 3.740 (diagrand) | 7.740 (diagrand) | 9.740 (diagrand) | 7.740 | 1e-13 | 0.0 |
| d7 (9) | 13 | no | 7 | -0.500 (antiproj) | -0.000 (antiproj) | 1.000 (antiproj) | 3.000 (antiproj) | 4.000 (antiproj) | 3.000 | 0e+00 | - |
| d7 (9) | 14 | no | 7 | -1.000 (antiproj) | 0.000 (antiproj) | 1.143 (antiproj) | 3.000 (antiproj) | 4.000 (antiproj) | 3.000 | 0e+00 | - |
| d7 (9) | 15 | no | 7 | -1.000 (antiproj) | 0.000 (antiproj) | 2.000 (antiproj) | 6.000 (antiproj) | 8.000 (antiproj) | 6.000 | 0e+00 | - |
| d7 (9) | 16 | no | 7 | -1.500 (antiproj) | -1.000 (antiproj) | 0.000 (antiproj) | 2.000 (antiproj) | 3.000 (antiproj) | 2.000 | 0e+00 | - |
| d7 (9) | 17 | no | 7 | -1.500 (antiproj) | -1.000 (antiproj) | 0.000 (antiproj) | 2.000 (antiproj) | 3.000 (antiproj) | 2.000 | 0e+00 | - |
| d7 (9) | 18 | yes | 7 | 0.500 (antiproj) | 2.000 (mswap) | 4.000 (antiproj) | 8.000 (mswap) | 10.000 (antiproj) | 8.000 | 7e-13 | 0.0 |
| d8 (10) | 14 | yes | 7 | 0.500 (antiproj) | 2.000 (mswap) | 4.000 (mswap) | 8.000 (antiproj) | 10.000 (mswap) | 8.000 | 3e-13 | 0.0 |
| d8 (10) | 15 | no | 7 | -0.995 (antiproj) | 0.000 (antiproj) | 1.089 (mswap) | 3.000 (antiproj) | 4.000 (antiproj) | 3.000 | 0e+00 | - |
| d8 (10) | 16 | no | 7 | -1.000 (antiproj) | 0.000 (antiproj) | 1.000 (antiproj) | 3.000 (antiproj) | 4.000 (antiproj) | 3.000 | 0e+00 | - |
| d8 (10) | 17 | no | 3 | -1.000 (antiproj) | -0.000 (antiproj) | 1.000 (antiproj) | 3.000 (antiproj) | 4.000 (antiproj) | 3.000 | 0e+00 | - |

In **every** run: H Hermitian (error 0), zero leakage legal -> illegal, zero penalty <=> legal, legal spectrum = l
copies of the parent ring (max error 7e-13, d=7 L=18 rand), and margin >= kappa - 4 at all kappa (`proof_ok`). No ring, no bond
with Lam = 4 Delta + K and margin < K.

Agreement with gapper's own table (same seed-1 random bond): d=7 L=12 kappa=1: 2.415 vs 2.42; d=7 L=13: 0.453 vs 0.45;
d=8 L=14: 2.271 vs 2.27. New beyond gapper: d=7 L=14..18 (L=18 = N=3, l | L) and d=8 L=15..17, 10 bond families.

**Minimal Lam.** By concavity of the lowest illegal eigenvalue in Lam with slope <P> >= 1, margin(Lam) - Lam is
non-decreasing, so one point with margin >= 0 at Lam0 gives margin >= Lam - Lam0 for all Lam >= Lam0. Observed
thresholds (margin crosses 0):
* l | L (the physical case): kappa* < 1 for every bond tried (largest: d=3 L=12 `diagrand` kappa* ~ 0.7,
  d=4 L=10 `antiproj` ~ 0.3; d=7 L=18 and d=8 L=14 `antiproj`: margin = 3 kappa - 1 for kappa <= 1/2, so
  kappa* = 1/3, equal to the relaxed threshold below for d=7); for kappa >= 1 margins ~ 2 kappa (two bad windows
  are forced on a ring with l | L).
* l not dividing L (reference E_open(floor(L/l)), no legal state): kappa* up to **exactly 2** (`antiproj`, d=7 L=16, 17;
  d=3 L=11, 15; d=4 L=13, 14; margin = kappa - 2 to 1e-12). Random bonds: kappa* ~ 1.3.

**Relaxed asymptotic threshold** (`gapper_mcm.py`, log `logs/gapper_mcm.log`): for the classical lower-envelope model
E = -Delta * (#firing gates) + Lam * P compared with the legal value -Delta L/l, the exact sup over periodic illegal
strings of (#firing gates - L/l)/P (max cycle ratio on the de Bruijn graph, Karp + bisection) is 1/4 (d=3), 2/5 (d=4),
1/3 (d=7), 3/7 (d=8). So dense "fake gate" defects alone gain much less than C = 4 gates per bad window in the bulk;
C = 4 is a safe but far from tight constant. Not a claim about the quantum threshold.

## 4. Optimality wording [correction required]

README: "For d = 7 and d = 8 the ranges 9 and 10 equal the codeword lower bound of Theorem A, so within the codeword
class these ranges are optimal, with or without gap." Theorem A (../lowerbound) assumes the compiler works for a set of
bonds of **positive Lebesgue measure**. For specific bonds it is false: ATTACK.md (`swap_construct.py`) gives a
range-5 codeword compiler of SWAP at d=3 against the generic bound 6. **Correction:** "Among codeword compilers
(fixed word length, class C_inv) that work for a positive-measure set of bonds (in particular for all bonds, as
Theorem G does), ranges 9 and 10 are optimal for d = 7, 8, with or without gap. For a specific bond (SWAP, Heisenberg,
the wall/trimer bonds) smaller ranges are not excluded." Also: "optimal" is within the codeword class only; the
generic any-encoding bound (Thm 2) is 6 / 7.

## 5. Exact corrections for gapper/README.md

1. Proof (d): "the set A of active gates is the same for all strings of the block" -> "... of the class (pi, phases of
   the good stretches); X conserves these phases, so it is block diagonal in such classes".
2. Optimality sentence: qualify as in Sec. 4 (positive-measure / generic bonds; codeword class only).
3. Numerical reading "for l not dividing L ... numerically Lam ~ 1-2 Delta is needed and sufficient": add that the
   one-excited-level bond needs Lam >= 2 Delta exactly on d=7 L=16,17 (margin = kappa - 2), so 2 Delta is attained.
4. (Optional clarity) state the gap as "the spectrum below E0(N) + K is exactly l copies of the parent ring spectrum".

## Reproduce (from this folder, OMP_NUM_THREADS=1)

* `python3 gapper_finite.py d7 7` (~1 min), `d8 8` (~3 min); others seconds to minutes.
* `./gapper_suite.sh d7 7 "13 14 15 16 17 18" "rand antiproj mswap allneg projmax ferro0 swap" logs/gapper_lit_d7.jsonl`
  (L <= 17: seconds to 3 min per run; L = 18 rand: 13 min, ~2 GB). Not finished: d=8 L=17 bonds
  allneg, projmax, ferro0, swap (stopped at the end of the budget; L=17 has rand, antiproj, mswap).
* `python3 gapper_mcm.py d7 7` (seconds).
