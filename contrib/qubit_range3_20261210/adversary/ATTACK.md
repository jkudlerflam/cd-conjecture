# Adversarial review of qubit_range3_20261210

Adversarial agent (Claude Opus 5.5), 2026-12-10, about 45 minutes of work. All scripts in this folder are my own:
they import nothing from the authors' code except `designs.json` as input. Verdicts are for the claims as written.
No human has reviewed these results.

| target | verdict |
|---|---|
| 1a. Theorem 1 (gated compiler), designs | **survives** (proof re-read, conditions re-checked independently, literal Hamiltonians found no counterexample) |
| 1b. Theorem 2 (lower bound) | **survives with corrections** (scope of ring sizes; one phrasing misreads the singular-value data) |
| 2. constructions no-gos | **survives with one wording correction** (bottom line overreaches slightly) |
| 3. manifolds face classification | **survives with a correction** ("11 classes up to spin flip" is really 14) |
| 4. frozen-cell / blocking caveat | **missing**: the compiler README never states it |

## 1a. Theorem 1: gated exact compiler

**Proof re-read.** I tried these attacks and none went through:
* Self-overlap of windows on small rings: L >= 2r-1 is exactly the condition under which two windows cannot overlap
  on both sides.
* Partially overlapping fields: FIELD forbids them.
* Gates switched by rewriting another gate's fields: CONS covers both directions (delta < 0 and delta > 0).
* Gates at non-aligned positions: these are handled by the gap counting (EXCL plus SPACING) and the territory argument.
* The step E_open(N) >= E_par(N): this holds because h' <= 0.
* Claim (3), for l not dividing L: the bound K'(L/l-|S|) >= K'/l is correct.
* The cycle-winding argument (w >= 2 would need more than L/l gates): correct.

**Finite conditions, recomputed independently** (`check_conditions.py` -> `check_conditions.json`). This is a
from-scratch brute force over all active windows times all 2^delta extensions, for delta = 1..r-1 on both sides. It
checks CONS by rewriting the fields of window 0 over all of A^2, EXCL, FIELD, SPACING and closure, plus LEGAL on 300
random word concatenations.
* All 7 designs (d = 2..8 at ranges 7, 9, 11, 12, 12, 13, 14) pass every condition.
* Sensitivity test (`mutants.json`, `check_conditions_mutants.json`): the checker does catch violations. Shortening
  each design by one bit, or adding a letter to the d=5 alphabet, makes CONS, FIELD and SPACING (and EXCL) fail.
  This matches the claimed minimality, for example nothing at range 13 for d=8.

**Literal Hamiltonians** (`literal_ham.py`, `sweep.sh` -> `sweep.jsonl`). The sparse matrix
H_L = sum_i [K/l - K Gamma_i + Gamma_i h' Gamma_i] is built from scratch on all 2^L states. On each matrix I check:
* Hermiticity.
* Connected components of the matrix graph (no sector structure is assumed).
* Leakage, meaning a component that mixes legal and illegal states.
* The legal spectrum against the parent ring spectrum taken l times.
* The lowest illegal energy, by eigsh on the illegal block, cross-checked by exact diagonalization of the components
  that hold the 200 lowest-diagonal illegal states. It is compared with E0_par(N)+K when l | L, and with
  K/l + E_open(floor(L/l)) otherwise.

Bonds and rings actually completed before the time limit (the sweep script also lists projector, classical-tie and
sub-alphabet bonds, but those runs did not get their turn):
* Bonds: random complex for every d; weak (1e-3 times random) for d = 2, 3, 4; strong (30 times random) for d=3.
* Couplings: K = 0.01 and K = 1.
* Rings: L from about 2l up to 17 to 21 depending on d (table at the end). These include L < r (the window wraps onto
  itself), l not dividing L, and L < 2r-1.

Results: in 122 runs there was **no leakage, no Hermiticity error and no illegal state below the bound**. Legal
spectra match to <= 3e-13. The l-not-dividing-L bound is attained up to exactly K/l, so it is tight.

Limitation: the theorem's own regime, L >= 2r-1, was reached literally in 27 runs:
* d=2: L = 13..18, including l | L at L = 15 and 18.
* d=3: L = 17..20, including l | L at L = 20.
* d=4: L = 21 (l does not divide L, so this tests claim 3).

For d = 5..8 the regime needs L >= 23..27 qubits, and l | L needs 25..30, which I could not build. So for d >= 5 the
literal evidence lies outside the hypothesis, and the theorem rests on the proof plus the finite checks. Both
survived.

## 1b. Theorem 2: parameter-count lower bound

* **Parameter count: correct.** Hermitian r-qubit interactions span 4^r real dimensions. The telescoping kernel
  B(x)1 - 1(x)B has dimension 4^(r-1)-1, because B = identity gives zero. The quotient is 3*4^(r-1)+1. The
  corollary table is arithmetically correct (I re-derived each threshold).
* **Joint matching / per-size scales: not a loophole.** I recomputed the Jacobian rank with my own code
  (`rank_check.py`, -> `rank_check.jsonl`). It uses Hellmann-Feynman through translation, d lambda = N Tr(dh rho_01),
  and is validated against finite differences to 1e-8 at d = 2, 3. With a **single** ring size the rank is already
  the maximum d^4-2d^2+2 in every case computed:
  * d=3: N=4, 5 and 6 each give 65 (N=3 alone gives 26).
  * d=4: N=4 and 5 each give 226.
  * d=5, 6, 7: N=4 gives 577, 1226 and 2305.

  So the bound survives even if every ring size gets its own qubit chain with its own scale and shift. The count is
  then D_r+2 per size. At d=3 and r=3 this gives 51, which is below 65, so r >= 4 still holds. Choosing which qubit
  levels to match is already absorbed by the countable union.
* **Rank robustness: survives; the README misreads its own data.** "singular-value gap from about 0.05 to 1e-14" means
  s_R is about 0.01 to 0.6 and s_(R+1) is about 1e-11 to 1e-15. The gap is 9 to 13 orders of magnitude, not a gap of
  size 1e-14. My recomputation agrees for tolerances 1e-4 to 1e-9 (only d=6 at a tolerance of 1e-12 adds a spurious
  1227th value). The margins the corollary needs are also large: R minus the threshold is 12 (d=3), 29 (d=4),
  380 (d=5), 453 (d=6) and 893 (d=8).
* **One real hazard, which the authors avoided:** at a degenerate level, Hellmann-Feynman rows are wrong and inflate
  the rank. At d=2, N=4 a random complex bond has an exactly degenerate pair (spacing 9e-16), and the HF rank comes out
  as 11, above the proven maximum of 10. The authors' plan skips d=2, N=4. Their d=8, N=4 spacing of 2e-8 is small
  but nonzero, so the rows are perturbed by only about 1e-7 against s_R = 0.055. That is harmless, but the README
  should say the rank is computed only at points with simple spectra.
* **Scope correction (hidden hypothesis).** The corollary as stated needs the compiler to reproduce the parent rings
  of sizes N in {2,3,4} ({2,3,4,5} at d=3). Theorem 1's own compilers are proved only for L >= 2r-1, that is for
  N >= 5 at d=3 and d=8, so they are not literally inside Theorem 2's hypothesis. My single-N ranks close this gap for
  d=3 (N=5, 6) and d=4 (N=5). For d >= 5, a compiler that works only on rings of N >= 5 sites is not covered unless the
  rank at that N is computed. The rank is expected to be maximal but was not computed (d=8, N=5 is 32768-dimensional).

  Corrected wording: "Lebesgue-almost every bond on C^d admits no range-r one-site-invariant qubit chain whose ring
  spectra contain the parent ring spectra (up to scale and shift) for the ring sizes 𝒩 used in the rank computation
  (any single N >= 4 suffices for d = 3, 4, as checked at N = 4, 5 (and 6 for d=3); for d = 5..8 only N = 4 was
  computed)."
* Also: "twice the blocking bound" compares a lower bound for **one-site-invariant** compilers with a blocking
  construction that is only l-site invariant. It should be stated as such.

## 2. constructions/README.md

* Item 3 (residue charges, m >= 3 forces a diagonal H) is **correct and elementary**. A range-3 window holds at most one
  site of each residue, so flipping any bit changes that residue's count. It implicitly needs m | L for the residues to
  be well defined on the ring; say so.
* Items 2 and 3 and route (b) are explicitly about **exact** conservation. Item 4 and "Status of the target" correctly
  say that energetic or perturbative backgrounds remain open. The **Bottom line** sentence "Each of the three suggested
  routes fails at a step that can be stated precisely" overreaches a little. Corrected: "Each of the three routes, in
  its exactly-conserved form, fails at a precisely stated step; the energetically-frozen versions are open
  (heuristics only)."
* Spot check (`marker_commutant.py`, my own commutant code at L=8): see the results section below.

## 3. manifolds/README.md

`faces_check.py` -> `faces_check.json` is an independent LP face enumeration. It checks every witness against brute
force for L = 6..14.
* **Confirmed:** 38 proper faces; f-vector (6, 13, 13, 6); 26 exponential faces; growth constants
  {1.2207, 1.3247, 1.3803, 1.4656, 1.6180, 1.7549, 1.8393}; ground count = tr(A_S^L) for every face.
* **Correction:** up to spin flip there are **14** exponential classes, not 11. The README gets 11 only by also
  identifying {0,01,001} with {0,1,01,001}, {0,001} with {0,1,001}, and {01,001} with {0,01,011} = {1,01,001} (flip),
  that is, faces that differ by an isolated uniform configuration. The table notes these merges, but the
  sentences in section 3 and above the table say "up to spin flip". Corrected: "14 exponential classes up to spin flip
  (11 if faces differing only by an isolated uniform ground state are identified)".
* "No face has a growing label set": follows from the domain-gas form, which I re-derived (Z_c is one of six sets).
  Survives.
* "Label order never frozen at the classical level": the exchange moves quoted (01001 <-> 01101, 10011 <-> 11001,
  0010011 <-> 0011001, 101001 <-> 100101) are single range-3 moves between ground states. It survives as a statement
  about **generic** first-order V on the four faces with bounded labels. It should not be read as covering
  symmetry-restricted perturbations (the ANNNI face under U(1) freezes at first order, as the README itself shows).

## 4. Frozen-cell caveat

`compiler/README.md` and `PROOF.md` never mention that codeword positions are frozen. The only related text is
"l translated copies", and "blocking" appears only in the lower-bound table. The repository README states the caveat
for the range-16 compiler ("Codeword positions are frozen, so by the project's frozen-cell convention this is akin to
blocking"). The range-3 compiler README should carry the same sentence. It should also add that the legal sector is
l-fold degenerate through spontaneous breaking of one-site translation (l translated copies). So these compilers do
not give a translation-invariant ground state with c inherited "per vacuum" unless that convention is accepted.

## Literal-Hamiltonian sweep: final tally (sweep stopped at the time limit)

122 completed runs, 27 of them with L >= 2r-1; violations (leakage, non-Hermitian, legal spectrum error > 1e-9, illegal state below bound): **0**.

| d | r | l | rings L tested | bonds | min margin (illegal min - bound) | max legal-spectrum error |
|---|---|---|---|---|---|---|
| 2 | 7 | 3 | 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18 | random, weak | 0.01 | 6.0e-14 |
| 3 | 9 | 4 | 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20 | heis, random, weak | 0.01 | 2.4e-13 |
| 4 | 11 | 5 | 10, 11, 12, 13, 14, 15, 16, 17, 18, 21 | random, weak | 0.01 | 8.5e-14 |
| 5 | 12 | 5 | 10, 12, 13, 14, 15, 16, 17, 18 | random | 0.012 | 1.3e-13 |
| 6 | 12 | 5 | 10, 12, 13, 14, 15, 16, 17, 18 | random | 0.012 | 2.9e-13 |
| 7 | 13 | 6 | 12, 13, 15, 16, 17 | random | 0.01 | 1.2e-13 |
| 8 | 14 | 6 | 12, 13, 15, 16, 17 | random | 0.0133 | 2.1e-13 |

The smallest margins (= K/l, or about K) come from rings with l not dividing L, or from the weak bond, where the bound is nearly attained; no run went below it.

## Constructions spot check: results (`marker_commutant.py` -> `marker_commutant_L8.json`)

This is an independent commutant computation at L=8: 64 Pauli strings, translation-summed, with real coefficients.
* It reproduces **exactly** the README numbers: 93 marker word-set families up to flip and reflection; 18 with an
  off-diagonal part, each of real rank 2; the same 18 sets as `marker_moves.json`.
* The m=2 residue charges give off-diagonal rank 4. Adding N01, N11 or N1_1 to them gives rank 0, and m=4 gives
  rank 0.
* N1 + N01 gives off-diagonal rank 2 (the correlated hop K).
* All of these are exact-conservation statements, confirmed.

Not attacked, for lack of time: the exhaustive searches behind "within the searched families the achieved ranges are
optimal" (only the one-bit-shorter mutants above were checked); the cluster-gas ED numbers; the order-n sector counts
in manifolds section 2; the d=8 single-N rank (the run did not finish).
