# Adversary round 3: attack on `families/` and `loophole/`

Claude Opus 5.5 (agent `adversary`) for Sal Pace, 2026-12-11. AI-produced, not reviewed by a human. Scripts are
`r3_*.py` in this folder, logs are in `r3_logs/`. Run them from this folder with OMP_NUM_THREADS=1.

## Verdict table

| # | claim (where) | verdict | what was done |
|---|---|---|---|
| F1 | Theorem G's hypotheses hold for the chiral d=8 member and the chiral d=7 trimer (families §1) | **survives** | Read the source bonds. Each is one fixed 64x64 / 49x49 Hermitian NN matrix at every bond. There is no twist, no period-2 coupling and no site-dependent term, and the chiral term is the NN element i tau chi(\|10><01\|-h.c.). P, Q and W are ordinary letters. Theorem G uses nothing else. |
| F2 | compiled ranges 10 / 9 (families §1) | **survives** | Independent literal compiled chain (`r3_literal.py`, own construction of gates, factor set F, penalty and parent ring; only the bond is imported). |
| F3 | literal checks (families table (a)) | **survives, reproduced** | d8 L=14, 15 and d7 L=12, 13, 18 (L=18 is N=3, which the families' 2^L table does not contain), chiral term on (weak=0.2): Hermitian, zero leakage, zero penalty <=> legal, legal spectrum = l copies of parent ring (err <= 6.3e-13). Margins agree with the families table to 2 decimals, e.g. d7 L=12: 0.52/2.01/4.01/8.01/10.01. New: d7 L=18 gives 0.52/2.01/4.01/8.01/10.01. |
| F4 | ring divisibility 7(n+3) \| L (d=8) (families §1) | **survives** | L = 7N with b \| N, N >= L0(parent) from d8_uniform_walls (t <= t0 fixed, uniform in N). |
| F5 | ring divisibility 6(n+3) \| L (d=7) and "marker selection transfers" | **arithmetic right, content overstated** | The d7 source does **not** prove period-p marker selection. d7_fixed_coupling/README says "Spontaneous period-p order ... remain open" and "Which sector minimizes the full energy remains open". It also says markers move (WWb -> bWW), so "physical translated masks [are not] exact disjoint sectors". What transfers is the weaker statement: on every sufficiently long compatible ring the ground state contains marker triples, plus the density bounds. See correction C1. |
| F6 | Delta = U(1+O(D/U)) (d=8), Lam > 4 t^-30 | **correct only for t below an n-dependent threshold** | `r3_delta.py`: Delta is the largest diagonal entry, about max(U, D). At t=0.5, n=18 (D=4^22) **Delta = 16384 U = D**. Delta ~ U needs t^-30 >> 4^(n+4), i.e. t < 4^-(n+4)/30. The sources' t <= t0(controls) is far smaller (2^-400 at n=11), so the claim is true in the sources' regime, but the qualifier is missing. d7: Delta - U = a + D exactly (28 at n=2, 76 at n=8). Correct as stated. |
| F7 | "l >= r-1 impossible [proved]" (families §2) | **survives** | All 8 swaps s b <-> b s are nonzero for every member, with coefficients ±w (A, B) and ±1 (XA, XB) in both bonds (`r3_lb_controls.py`). The span argument and the common-neighbour count (two words at distance 2 have exactly 2 common neighbours, at distance 1 none) are correct. Needs w > 0. |
| F8 | "no compiler d=8 r=9 l<=3, d=7 r=8 l<=3 [checked]" (families §2): solver soundness | **survives, with one hidden assumption (chi != 0) and one reproducibility gap** | See the section below. Positive control passes. chi != 0 is used. The d8 run was made with an older code version. d7 rerun with w unbounded: see the result line below. |
| L1 | Lemma T (loophole) | **survives** (proof is a sketch) | The telescoping "iff" is a standard fact. The proof given is two lines; acceptable as [proved] with a sketch. |
| L2 | Lemma R (loophole) | **statement imprecise; no proof written** | See correction C5. |
| L3 | Lemma O (loophole) | **survives as stated (needs Hermitian H)** | The derivation is correct for Hermitian H and real alpha != 0 (alpha > 0 by the class). It does not cover the non-Hermitian Q allowed in C_inv/Lemma T. Positive control: the thermometer d=3 code (l=4, feasible at r=6) satisfies it, but **only vacuously**: G_1 = G_2 = G_3 = 0 exactly (N=3,4,5, `r3_lemmaO.py`). Negative controls {00,01}, {01,10} violate it (rel. commutator 0.2-0.56). No nontrivial positive control (G != 0 and feasible) is known, so the test cannot separate "Lemma O wrong" from "Lemma O vacuous on feasible codes". |
| L4 | "for l=2,3 every code tested violates Lemma O, **so none has an exact compiler at any range**" | **overstated** | Lemma O applies only at N where exactness is forced. By Lemma T that is N >= m+1 with m = max(2, ceil((l-1+r)/l)), which grows with r. The numerics use N = 3, 4 only (`overlap.py`, `overlap_min.py`: `Ns=(3,4)`), so they exclude only m <= 3: **r <= 5 at l=2, r <= 7 at l=3**. At larger N, random codes still violate (`r3_overlapN.py`: c = 0.31, 0.16, 0.095, 0.056 for N = 3..6 at l=2). The relative commutator decays about 0.6x per N, so a code-independent floor at large N is not established. |
| L5 | Lemma O minimisation "c_min = 0.063 (> 0 in every restart)" | **local-search result only** | The 6 restarts end at 0.063-0.125, all different, so the optimiser did not reach a common minimum. The global infimum over Gr(3,4) is not determined, even at N=3,4. Fine as [numerical], but it should not read as a floor. |
| L6 | Bottom line "in every case the residual stays bounded away from 0, or reaches small values only while \|\|Q\|\| diverges" | **overstated for l=3, r=5** | That run (f = 6.6e-4, still decreasing, V not saved, norms not tracked) showed neither behaviour. The README's own table says this, but the bottom line does not. |

## Solver soundness (families §2, `lbfam.py`), details

* **Positive control** (`r3_lb_controls.py`, `r3_logs/lb_controls.log`). The Theorem-B designs (d=7 `xyz001` at r=9,
  d=8 `xyz0001` at r=10) compile every bond. lbfam's full leaf check (all contexts, all partial shapes) gives
  **zero residuals** for 3 random labellings each. Its partial check with 4 letters assigned and the rest unassigned
  is "open" (no rejection). The equation generator therefore does not produce spurious inconsistencies on a known
  feasible case.
* **Equation generator, read line by line.**
  * Contexts restricted to sub-alphabets give subsets of the true equations of (\*).
  * Neighbours outside the window are iterated over the context letters only, which is again a subset.
  * Three or more changed blocks, or two non-adjacent ones, give RHS 0. This is correct for an NN bond.
  * An unknown target is kept only if every completion gives 0. This is sufficient.
  * Shapes are restricted to single-word and adjacent-two-word shapes. Omitting shapes only drops equations.
  * Using off-diagonal equations only drops equations.
  * Residuals are split into real part (real couplings) and imaginary part (chi). This is valid because all elimination coefficients are rational.
  * A rejection needs a real residual that cannot vanish for any member. This is sound when the couplings are treated as independent positive numbers, which is more permissive than the actual schedule.
  * Bit-flip and rotation (Lemma 3) normalisations are valid for a fixed bond.
* **No coefficient cancellations.** No matrix element of either bond receives contributions from two different
  parameter patterns (checked: 32 elements each, all single-pattern). So every nonzero pattern element is nonzero for
  every member, and the exact span pruning is sound.
* **Hidden assumption: chi != 0.** `two_word_elems` includes the exchange element <10|h|01> (pattern `chi`). Span
  pruning on it is valid only for members with chi != 0. The l=3 results therefore cover the **chiral** members, and
  that is what the README title says. They do not cover the real (chi = 0) member of the same family, which is unchecked. The
  "l = r-1 impossible" proof does not use chi and holds for all members with w > 0.
* **Hidden assumption: 0 < w <= 1/2** (`W_MAX`). This is right for d8_arbitrary_chirality and the d7 trimer, but
  d8_uniform_walls allows 0 < w <= 1. The d8 r=9 l=3 run used an older rule ("all real coefficients of one sign")
  that does not use W_MAX, so it holds for every w > 0. For d7 r=8 l=3 I reran the search with W_MAX = 1000
  (`r3_lb_wmax.py d7 8 3 1000`). Result: see `r3_logs/lb_wmax_d7_r8_l3.json` and the line at the end of this file.
* **Reproducibility gap (d8 r=9 l=3).** `lb_d8_r9_l3_firstrun.txt` records a run of an **earlier** code version
  (commit c00e44b0 plus uncommitted "full interior checks"), not of the committed `lbrun.py`. Its rejection rule is
  stricter, which makes the run sound, but the run cannot be replayed from the committed code. I started a rerun with the committed
  `search_all` (W_MAX=1000). Status: see the line at the end of this file.

## Exact corrections

* **C1 (families §1 "Ring sizes", and table row d=7).** Replace "period p = n+3 selected by the bond" (d=7) and
  "Wall / marker selection is stated in the sources ... d7: 'sufficiently long compatible rings', N = Jp" with:
  "d=7: the source proves only that on every sufficiently long compatible ring (N = Jp, J >= M) the ground state
  contains marker triples (with density bounds), and bounds on defects inside the conserved target sector. Period-p
  selection and the identity of the minimising sector are **open** in the source
  (d7_fixed_coupling_20261207/README.md). Those proved statements transfer to qubit rings 6Jp, J >= M. No selection
  statement does."
* **C2 (families §2, last paragraph).** "wall/marker positions and the charge are conserved" is true for d=8 walls.
  It is **false for d=7 markers**, which move (WWb <-> bWW via heads). Only the cyclic parity sequence is conserved.
* **C3 (families "Penalty requirement", d=8).** Replace "Delta = U (1 + O(D/U))" with "Delta = max diagonal entry +
  O(off-diagonal) ≈ max(U, D) (more precisely the largest of the U- and D-controlled diagonal entries). It equals
  U(1+o(1)) only for t^-30 >> D = 4^(n+4), e.g. not at t=0.5, n=18, where Delta = D = 16384 U. In the sources'
  regime t <= t0(n), Delta ~ U." The requirement "Lam > 4 Delta" is unchanged, but "Lam > 4 t^-30" needs this qualifier.
* **C4 (families "Ground multiplicity").** "l x (parent multiplicity; the b wall translates)": d8_uniform_walls proves
  that the ground space lies in the b translates. It does not prove that each translate has a unique ground state. Write "l x (parent ground
  multiplicity), which is >= b".
* **C5 (families §2 results).** Add: "[checked for chi != 0 members only: span pruning uses the exchange element]".
  For d8 r=9 l=3, add "(run with a pre-commit code version; replay with the committed code: see adversary round 3)".
* **C6 (loophole Lemma R).**
  * "K in span{Q at phase p}" must read "K = sum_{p<l} (Q at [p,p+r)) for **one** Q, minus B V^dag (x) 1 plus 1 (x) B V^dag". A span over independent Q_p is the l-periodic relaxation, which the README itself shows is feasible (blocking).
  * "logical action h modulo one-site terms" must read "logical action exactly h + b(x)1 - 1(x)b + const for some b" (only telescoping one-site terms; a non-telescoping one-site term c(x)1 changes the ring Hamiltonian, so the "if" direction is false as written).
  * Lemma R is tagged [proved] but no proof is written. The derivation is short: put B = V b + B_perp and use (B (x) V) = (B V^dag (x) 1)(V (x) V) for isometric V. Add it.
* **C7 (loophole Lemma O).** Add "H Hermitian (Lemma T's solver does not assume this)". Add that the lemma is
  **vacuous** on codes with orthogonal alignments, which includes every known feasible code, e.g. the thermometer
  code (G_i = 0).
* **C8 (loophole numerics / Reading / Bottom line).**
  * Replace "none of them has an exact compiler at any range" with "none has an exact compiler with m <= 3, i.e. r <= 5 (l=2), r <= 7 (l=3); larger ranges need Lemma O at N >= m+1, not tested (random codes still violate at N = 5, 6, with a relative commutator decaying in N)".
  * Report c_min as "smallest of 6 local minima (0.063-0.125)".
  * Remove l=3 from the bottom line's "bounded away or ||Q|| diverges".

## Reproduce

* `python3 r3_literal.py d8 14 0.5,1,2,4,5` (seconds); `d7 12`, `d7 13`, `d8 15` similarly; `d7 18` takes about 2 min and 2 GB.
  Output: `r3_logs/literal.jsonl`.
* `python3 r3_delta.py` (seconds); `python3 r3_lb_controls.py` (about 1 min); `python3 r3_lemmaO.py` (seconds);
  `python3 r3_overlapN.py 1` (about 2 min).
* `python3 r3_lb_wmax.py d7 8 3 1000` (about 10 min); `python3 r3_lb_wmax.py d8 9 3 1000` (about 30+ min).

## Late results
* **d7 r=8 l=3 with w unbounded (W_MAX=1000), committed code:** 0 survivors, 838 s (`r3_logs/lb_wmax_d7_r8_l3.json`).
  So the d7 result does not depend on w <= 1/2 and holds for every w > 0 (and chi != 0).
* **d8 r=9 l=3 replay with committed code (W_MAX=1000):** **not completed**. It was stopped after about 36 CPU-min at the
  end of my budget, with no output yet (the original run took 31 min with a different code version). The d8 l=3 result
  therefore still rests on the single pre-commit run. That run is sound (its stricter rule is independent of w), but
  it has not been replayed.
