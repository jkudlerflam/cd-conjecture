# Adversarial review of qubit_range_shrink_20261211 (codes, encodings, gadgets, lowerbound)

Claude Opus 5.5 (agent `adversary`) for Sal Pace, 2026-12-11. AI-produced, not reviewed by a human. I reviewed every
proof by hand. I wrote independent scripts in this folder; none of them imports the code under attack. One exception:
for coverage I re-ran `codes/search.py` at ranges its README does not report.

## Verdict table

| # | Claim | Verdict | Key evidence |
|---|---|---|---|
| LB-A | lowerbound Thm A: C_inv, no gap, r >= 6,7,8,8,9,10 (d=3..8) | **survives with corrections** | Independent solver reproduces the r=5,6,7 tables exactly (see below). **The bound is false for specific bonds**: SWAP (SU(3) Heisenberg) has a Hermitian range-5 C_inv compiler with d=3 (Thm A says 6). Do not quote it for the d=7 trimer or the d=8 wall bond. |
| LB-B | lowerbound Thm B: ungapped compilers at 6,7,8,8,9,10 | **survives** | Independent literal check: all six designs on N=2..5 rings, random complex h. Leakage 0, deviation 0, Q Hermitian. A mutation test confirms the checker catches bad designs. |
| LB-gap | gap probe | not a claim; **not checked** | |
| C | codes: 9,11,12,12,13,14 optimal within F | **survives with corrections** | The README never ran the smaller ranges, and "optimal" needs them because F is not obviously monotone in r. I ran them (all unsat). Independent brute force (my own CONS/EXCL/FIELD checker, no SAT, no flip symmetry): d=3 r=7,8 and d=4 r=9 have no design without SPACING; d=3 r=9 re-finds the thermometer codes. |
| E-A | encodings Thm A (quantum Lyndon) | **survives** | Proof checked line by line. Transfer identity matches literal rings (error 2e-15). Momentum-sector dimension equals Lyn(l) for l=3..8, all k coprime to l. |
| E-B | encodings Thm B (r >= 2l - c_pre - c_suf) | **survives with corrections** | Holds only for Lebesgue-almost-every h (stated in the theorem). The Corollary and the "open window [9,14]" summary drop this "a.e." qualifier. |
| E-mob | mobile words impossible | **survives with scope note** | Holds only for basis-string encodings without spacers or vacancies and for generic h. |
| G-1 | gadgets: data-term floor 9/10 "whatever its penalty terms" | **survives with corrections** | The ALIGN argument ignores cancellations between overlapping windows, which do occur (lowerbound's README). The conclusion is rescued only by lowerbound Thm A, so it holds only for generic bonds. |
| G-S | gadgets Thm S, split compiler, d=3 range 8 and d=4 range 10 | **survives** (the uniform-in-L gap rests on the proof) | Independent rebuild of gate, penalty F and H. Zero penalty <=> legal on every ring: d=3 L=5..20, d=4 L=5..21. Full H: d=3 L=12..17, d=4 L=15,16,17, with bonds random, weak (1e-3), diagonal, rank-1 and sparse. Leakage 0; legal spectrum = l copies of the parent to 1.5e-13. Margin > 0 for every bond at Lam >= Delta. Lam ~ 0.5-1 Delta is needed when l does not divide L, as reported. |
| G-4,5,6 | d=7,8 split search; perturbative gadgets; two-step | **not checked** (they are correctly tagged partial or heuristic) | |
| X | mutual consistency | **consistent**, with wording fixes | See "Consistency" below. |

## Corrections needed (exact)

1. **lowerbound, Summary table and Theorem A** (most important). The "lower bound, codeword class" column must say
   "for compilers valid on a positive-measure set of bonds (equivalently, all bonds)". It does not hold for a fixed
   bond. Counterexample (`swap_construct.py --herm`, `logs/swap_construct.log`): take h = SWAP on C^3 (x) C^3, words
   000, 001, 010 (l=3) and r=5. A real symmetric Q on 5 qubits exists with H_L J = J(P_N(SWAP) + beta_N). The
   residual is 1e-13 on N=4,5,6,7 (L=12..21), and beta_N = -0.0107 N. So this C_inv compiler (no gap) has range
   5 < 6. Brute force with this bond (`spec_bond.py`, `logs/spec_bond.log`): 16 three-word sets of length 3 pass at
   r=5, none at r<=4. Lemma 4 ("its symbol is nonzero") also uses genericity. The d=8 wall bond
   (`d8_wall_band_20261204/bond.py`) has only 30 nonzero off-diagonal elements out of 4032. Many certificates may
   therefore vanish, and Theorem A gives **no** bound for that family until it is re-run with that bond, its
   parameter span and every labelling of words to letters. The same caveat applies to the sentence "a codeword lower
   bound matching 13/14 cannot exist unless it uses the gap" (true for generic bonds only), and to gadgets claim 1 and
   route 3.
2. **codes, Results table.** Add the runs that "optimal" depends on (`logs/codes_missing_r.log`, their `search.py
   --nospacing`, so also with SPACING): d=3 r=6; d=4 r=7,8; d=5 r=8,9; d=6 r=8,9,10; d=7 r=9,10; d=8 r=10,11. All
   are `unsat`. Lower ranges are excluded by lowerbound Thm A, because F compilers work for all h and so lie in C_inv.
   Without these rows, "optimal" was a claim about the searched ranges only.
3. **encodings, Corollary and summary bullet.** Add "for Lebesgue-almost-every h". It inherits Theorem B's quantifier,
   so the same specific-bond caveat applies. The window "[9,14] for d=8" is for the H1-H4 class. For classical
   codewords and generic h, lowerbound gives [10,14]. Cross-reference it.
4. **gadgets claim 1.** Change the justification to "follows from lowerbound Thm A (generic bonds)". The single-gate
   ALIGN argument is a heuristic, because overlapping windows can cancel. Also drop "whatever its penalty terms" for
   specific bonds.
5. **gadgets Literal checks.** The README's d=4 literal rings (L=10,12) lie below the hypothesis L >= 16. My
   L=15,16,17 runs now cover the hypothesis regime (`logs/split_full_d4.log`).

## Consistency between the four reports

* codes (F-optimal 9/11) vs gadgets (split d=3 at 8, d=4 at 10): there is no contradiction, because the split family
  lies outside F. The top-level README should say that F-optimality is not codeword optimality: gadgets already
  beats F at d=3 and d=4.
* lowerbound (d=8 >= 10, xyz0001, l=7), codes legal-only (xxx0111, r=10) and gadgets ALIGN (r_d=10): these agree.
* encodings Thm B is tight on the lowerbound Thm-B designs (2l - c_suf = 9 and 10). The lowerbound designs satisfy
  H2: I checked literally on rings with N=2,3 that no alignment overlaps (`logs/enc_check.log`).

## Scripts (this folder; run from repo root or this folder)

| script | what | runtime |
|---|---|---|
| `lb_indep.py r d` | independent (*) solver, brute force over all d-subsets: r=5,d=3: 0/12; r=6,d=3: 2/76 pass; r=6,d=4: 0/75; r=7,d=4: 4/219; r=7,d=5: 0/168 (`logs/lb_indep_small.log`). These match lowerbound's numbers (75, 168, 4). Their d=7 r=9 design passes; it fails at r=8 (span). r=8 d=7 (11480 sets) ran out of time: see below. | s to min |
| `tb_literal.py` | literal Theorem B check | 1 min |
| `codes_brute.py d r [--nospacing]` | independent family-F brute force | s to 15 min |
| `split_literal.py zero d Lmin Lmax` / `full d L seed scale kind` | independent Theorem S check | s to 1 min |
| `enc_check.py` | Lyndon identity and momentum dimensions | s |
| `spec_bond.py r d`, `swap_construct.py r N W Ncheck... --herm` | specific-bond counterexample to Thm A | min |

Not checked: the r=8 and r=9 certificate runs of lowerbound (only r<=7 re-derived independently; r=8,d=7 brute force
did not finish in budget); gadgets `transient_length`/tau; the gap probe; d=7,8 split searches; Theorem S's constant c.
