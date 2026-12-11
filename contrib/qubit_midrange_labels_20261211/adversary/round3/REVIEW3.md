# Adversarial review, round 3: mscale (K8, m-scaling) and largesize (DMRG, RK point)

Claude Opus 5.5 (in-team adversary, round 3) for Sal Pace, 2026-12-11. Targets: [mscale/MSCALE.md](../../mscale/MSCALE.md),
[largesize/LARGESIZE.md](../../largesize/LARGESIZE.md), and the overall statement proposed for the README. Budget about
45 min on 3 cores. Not human-reviewed. All numbers come from the scripts in this folder.

| script | what | runtime |
|---|---|---|
| `k8exact.py L` | attempted non-perturbative K8 check (exact Löwdin at finite ε + fit); **did not complete, P4 candidate flawed** — see §1 | >15 min, aborted |
| `span5.py` | independent minimal swap spans on the final space {m} ∪ {≥9}, m=5,6, 2- and 3-particle moves | 10 s |
| `lapcheck.py` | J=0 zero modes per composition (med.py, PBC); Dicke-state entanglement fit | 20 s |
| `calibcheck.py` | exact Schmidt spectrum of the c=4 calibration, optimal χ-truncation, DMRG energy error | 2 s |
| `compress.py q L J Nmax` | E0(N) at fixed L (med.py, all compositions, all T^m momenta); second differences | 1–15 min |

## 1. K8 three-body ε⁶ term — **not independently checked; MSCALE stands on its own (single-code) evidence**

* `k8exact.py` (exact Löwdin partitioning at finite ε, fit in ε) **did not deliver**: (a) the candidate P4 = "all
  cyclic gaps ≥ 4" (d = 173 at L=16) is too large — H_eff has an eigenvalue ≈ 145 ε⁶ = 0.36 ε⁴ at ε = 0.05, i.e. at least
  one included state belongs to the ε⁴ shell, so P4 must be taken from the hierarchy itself; (b) sparse LU of H_QQ
  (14 720 states, 8.9e7 fill) costs ~60 s per ε and the run ended without output inside the budget. The script is kept
  as a starting point (fix: take P4 from the kernel of the ε²/ε⁴ blocks, use translation-momentum blocks). So the
  three-body term rests on MSCALE's khier.py, which shares the des Cloizeaux convention and `classify` with advhier;
  its L=16/20/24 L-independence and the hand mechanism (leg 1 on a gap-6 pair next to a gap-4 spectator → 4-chain
  {0,3,6,9} → reversed leg 2) are consistent, and the mechanism is kinematically correct by my own check: {0,4,10}
  → {0,3,6,9} → {−1,5,9}, residues {0,0,2} → {3,1,1}, net span 12 > 8.
* Bookkeeping check of the MSCALE text: the summary writes the term as {0,6,10} ↔ {1,5,11}, the table and mechanism as
  {0,4,10} → {−1,5,9}. These are the same term (mirror image = h.c. translated by one site), residues {0,0,2} → {1,1,3},
  span 12. Not an inconsistency, but the README should quote one form.
* Can it be cancelled or avoided at range ≤ 8? Not searched exhaustively (budget). Two structural remarks
  [heuristic]: (i) the defect intermediate is a 4-chain {0,3,6,9}, the K8 intermediate a 3-chain; a diagonal that
  distinguishes them needs n_x n_{x+3} n_{x+6} n_{x+9} (range 10). A range-7 3-chain penalty shifts both denominators
  and can only rescale the ratio defect/J2, not zero it. (ii) Any second route that cancels it must produce the same
  span-12 three-particle element with opposite sign; with all K8-type routes sharing the gap-3-chain intermediate, a
  weighted combination of K8 and its translates/mirror changes J2 and the defect by the same product b₁b₂, so the
  ratio 2/3 is route-independent within that family. **Verdict: q=1 has no known clean range-≤8 0↔2 swap; "none
  exists" is not shown.**

## 2. m-scaling, m=5 "[proved, kinematic]" — **survives, scope-corrected**

* Final space: HIGHER_ORDER.md (qubit_resonance_hierarchy_20261116, §1) states the sixth-order zero space for
  q5 = 5−2√5 forbids every separation 1–8 except m, numerically checked against the actual zero-diagonal space at each
  size; `kin.branch(5)` reproduces exactly {5} ∪ {≥9}. So the final space is what the repo establishes —
  **numerically, on finite open intervals and compatible rings**, not proved. The *level* assignment of the forbidden
  gaps (which hierarchy shell each sits in) used by the two-jet R column is the conjectured doubling pattern, but the
  m=5 R ≥ 9 bound does not use it.
* Spans: my `span5.py` (own code, symmetric-difference span, 2- and 3-particle moves) gives m=5: s₁ = 12, **s₂ = 16**
  ({0,12} → {−3,10}); m=6: 14, 15, 13. Identical to `swapspan.json`.
* R ≥ 9: two windows of range R must cover the 16 changed sites and overlap (the second jet must act on the virtual
  defect the first created), so 2R − 1 ≥ 16. Correct.
* Scope: this is a bound for **direct and two-jet insertions only**. Three-or-more-jet chains, jets acting through
  spectators, and shell propagation (the way K_m itself arises) are not covered. "m=5 needs range ≥ 9" without that
  qualifier overstates it.

## 3. largesize — **Laplacian claim survives with corrections; c=4 calibration failure is a DMRG convergence problem, not a χ limit; lead not independently re-run**

* **Laplacian [proved here, checked].** At s=1, J=0, q=1: a particle can hop across gap g by ±4 iff g ≥ 8, so on a
  ring degree = 2·#(gaps ≥ 8) = 2N − 2·#(gaps in {4..7}) = diagonal/t (2tN plus −2t per contact). Off-diagonals are −t.
  So H = t(D − A) on rings. q=3 identically (non-shrinkable allowed gaps are exactly {3,5,7}). `lapcheck.py`: E0 = 0
  to 1e-15 at k=0 for every composition tested (q=1 L=32, q=3 L=36). **Correction:** on the *open* chains used by
  DMRG the identity becomes diag − degree = t·(number of end particles that cannot hop outward) ≥ 0, a boundary
  field. The open-chain J=0 state is not exactly RK (consistent with the edge depletion LARGESIZE reports). The
  single-residue sector is exactly the spin-½ Heisenberg ferromagnet on blocks (boundary fields on open chains).
* **"½ ln ℓ per species ⇒ c_fit ≈ 3 per species" — corrected.** (i) The exact Dicke state (single residue, ring)
  fitted with LARGESIZE's own form and window gives **c_fit = 2.53** (Lb = 32 … 1024, converged), not 3; this matches
  the 2.4–2.8 LARGESIZE found for (16,0,0,0). (ii) "Per species" is wrong for a fixed word: at J=0 each word has its own
  zero mode, and for a fixed word the species counts in a block are fixed by the total count, so the RK part gives
  **one** ½ ln ℓ (c_fit ≈ 2.5) in total. Extra entropy in the all-residue states comes from the superposition over
  words that J selects, i.e. from a label sector [heuristic: in the J → 0 limit this is a squeezed-space label chain
  with first-order transposition amplitudes, whose own gaplessness is the real question]. The conclusion "no c can be
  assigned from these fits" survives.
* **c=4 calibration.** `calibcheck.py`: exact S_mid = 2.671; the *optimal* χ-truncation gives S = 2.50 / 2.63 /
  2.658 / 2.668 at χ = 64 / 128 / 200 / 400 (discarded weight 1.2e-3 at χ=200). DMRG gives 1.75 / 2.09 / 2.35 with
  energy errors 5.3e-2 / 1.6e-2 / 5.3e-3 above the exact free-fermion energy. So **χ = 200 is in principle enough to
  resolve S_mid to 0.013; the failure is non-convergence of two-site DMRG on the interleaved range-5 couplings (10
  sweeps), not a χ limit and not a bug in the exact reference.** LARGESIZE's "χ ≤ 400 cannot resolve c = 4" should read
  "our DMRG did not converge". This also means the all-residue χ ladders are likely under-converged in the same way;
  the energies are still variational upper bounds, so the *lead* survives as a lower bound provided the two-residue
  energies are converged (they are claimed converged; not re-run).
* **q=1 J=0.25 lead (0.47 at N=12, 0.66 at N=16).** Not independently re-run at those sizes (no time for my own DMRG).
  Consistency only: PBC ED (REVIEW2) gives 0.258 → 0.425 for N = 4 → 8 at L = 8N, i.e. 0.05–0.06 per particle; the
  open-chain 0.039–0.041 per particle is the same order. **Scope:** "N ≤ 16" rests on two open sizes (N=12, 16).
* **q=3 "N ≤ 24": broken.** There is no two-residue run at L=144 (`runs/` has only `q3_L144_c888`, unconverged), so
  the q=3 lead exists only for N = 12 (0.12) and N = 18 (≥ 0.14, three-residue energies still moving 0.01–0.03). Per
  particle 0.010 → ≥ 0.008: **extensivity is not shown at q=3.**
* **New concern: negative compressibility at low density [numerical, `compress.py`].** E0(N) at fixed L, J = J2 =
  0.25: q=1 L=32: 0, −0.191, −0.506, −0.914, −1.106, −0.890 (N=1..6), second differences −0.12, −0.09, +0.22, +0.41;
  q=1 L=48: 0, −0.135, −0.348, −0.625, … (second differences −0.08, −0.06); q=3 L=36: 0, −0.245, −0.550, −0.820,
  −1.110, −1.085 (second differences −0.06, +0.03, −0.02, +0.31). E(N) is **concave at low density**: J is attractive
  at first order on top of a point with zero compressibility cost, so dilute uniform states are unstable to clustering
  (E/N at L=32 is minimal near N=4, density ≈ 1/8). The production density ν = 1/8 (q=1) sits at the edge of this
  region. Any phase statement at fixed density must first establish the system is not phase-separated.

## 4. The proposed overall statement — corrected

Proposed: "All-residue mixing at weak exchange beats two-residue pairing by an extensive margin at q=1 (N≤16) and q=3
(N≤24), but no c can be assigned because equal contacts sit at a z=2 Laplacian point; realisable at range 8 only on
q=3 (m=3); q=1 needs a clean 0↔2 swap, which no range-≤8 route gives so far; m=5 needs range ≥ 9; no growing-c family
at fixed range ≤ 8."

Errors: q=3 N≤24 (no N=24 comparison; extensivity not shown at q=3); "extensive" at q=1 from two open sizes plus
PBC ED; "no c because z=2 point" is only the J=0 reason — at J>0 the obstacle is also unconverged DMRG and possible
phase separation; "m=5 needs range ≥ 9" holds only for direct/two-jet insertions; "no growing-c family" is an absence
of construction, not a theorem.

**Corrected statement:**

> In the ε⁶ equal-contact word model at J = 0.25t, the best all-residue composition lies below the best two-residue
> composition by a margin that grows with N at q=1 (PBC ED N ≤ 8; open DMRG N = 12, 16; ≈ 0.04t per particle,
> variational lower bound), and by 0.12 (N=12) and ≥ 0.14 (N=18) at q=3, where extensivity is not established. These are
> sector-energy comparisons, not a phase: at J = 0 equal contacts are an exact Laplacian (RK/ferromagnet-type, z = 2)
> point on rings (with a non-negative boundary term on open chains); at J > 0 E(N) is concave at low density, so dilute
> uniform states are unstable to clustering; and the DMRG χ ladders are not converged (the c = 4 calibration fails by
> non-convergence, not by χ). No central charge is assigned. Microscopically, only q=3 (m=3) is realised cleanly through
> ε⁶ at range 8. q=1 needs the 0↔2 swap (without it the lead is < 0.01 and not growing); the only parity-preserving
> range-8 route found (K8) carries an ε⁶ residue-changing three-body term at (2/3)·J2, and no clean route is known.
> For m = 5 no direct or two-jet range-≤8 insertion can produce the k = 2 swap (span 16 ⇒ R ≥ 9, on the numerically
> established final space); longer jet chains and shell propagation are not excluded. No family with growing c at fixed
> range ≤ 8 has been constructed; none has been ruled out.
