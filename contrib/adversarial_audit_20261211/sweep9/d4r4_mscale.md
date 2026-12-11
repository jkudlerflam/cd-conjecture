# Sweep 9 / b: d=4 round 4 (signs_r4) and qubit mobile-label scaling (mscale, largesize, midrange_scoring) (skeptic agent; scripts in scripts_b/)

Summary: the K8 three-body ε⁶ term is real and changes residue content, breaking midrange README item 14 ("only
N-changing ε⁷"). Round-4 antisym FINAL predates and ignores its adversary's AS1–AS3; the π-flux correction (item 70) is
not applied. Lemma A holds; one OSR row and the W2 code table reproduce.

* π-flux correction (item 70): not fixed — signs_r4/README line 5, labels_r3/README lines 15–17, REPORT line ~5008 still
  "exchange amplitudes ≤ 0"; only the obstruction O1 table row is correct. antisym argues via O1′, which is fine.
* Lemma A1/A2 (OSR window bound; full swap connected OSR n²−1), A3 counting, A4 order gap: survive (line-checked).
* A4 numerics: reproduced s=2, g=1, gen, seed 1 (own shift-invert + Bloch): connected rank 3, 3, 11–12, 13–14, 15 at
  k=2..6; β = 1.971e-7, 1.541e-6, 1.184e-5. Gap: β grows ~7.7× per λ doubling, i.e. order λ³ below the swap order k=4,
  so the sign check measures a lower-order partial-window term. Gap: test H uses Q = 1 − P with P a global product
  projector — not NN, not a "literal d=4 chain"; linked-cluster fails (4th-order Bloch leaves −2 H2_x⊗H2_y).
* Lemma B (Casimir contact): survives (scope: finite G only via A1 pointer).
* Antisym FINAL vs ATTACK AS0–AS4: not fixed (AS1 headline scope; AS2 "resonant overlap is covered" overclaims; AS3
  "[proved: growing multiplets need non-abelian G]" and "only abelian symmetries" false — translation-protected residue
  labels exist; (U(1)×U(1))⋊Z2 is non-abelian). "Adversary posted no objection" stale.
* Hierarchy W2 code table: survives (own exhaustive search: max exchange-dominant binary codes 2,2,3,3,3 for s=1..5;
  sorted-code costs (m−k)s and ≤ 2s−1). W1 gap: "affine dim 2 ⇒ all strings degenerate" is binary-only; with 3 letters
  + hole the window-count space has dim 6 (up to 7 words escape); no-family conclusion survives. Table 2b stray "FACT192"
  placeholder; c_total ≠ charge + squeezed (2.58 vs 2.63).
* K8 three-body ε⁶ term: survives as a finding and breaks midrange README item 14. Own nested Schur (q=1, K8 jets):
  exchange {0,6}→{2,8} = −0.1875; {0,4,10}→{−1,5,9} = −0.125 at L=16 and L=18 (team khier.py: 0.125 at L=20). Not
  wrap-around (same amplitude for complementary arcs 4, 8, 10). Residues (0,0,2)→(3,1,1): number-conserving,
  residue-changing at ε⁶, 0.67·J2, span 12 > 8. README item 14 still says "likely wrap-around" and "only N-changing ε⁷".
  Residue-conserving word models (item 13, largesize DMRG, midrange_scoring) omit it.
* swapspan.py: gap (m ≥ 6 uses two-particle moves only, so spans are upper bounds; m=7, 8 conjectured).
* gm.py word model: reproduces med.py at m=4 (E=−0.36295761522); but N ≈ m (few-body), density varies with L, all-residue
  winner flips with size at m=5, 6 (L=80/72 vs 84), m ≥ 5 phenomenological; omits K8 term. No README claim yet.
* largesize DMRG "validated to 1e-10": validation only N ≤ 4, L ≤ 32; production q=1 L=128 (4,4,4,4) J=0.25 unconverged
  (E −2.475, −2.591, −2.638 at χ=64, 128, 200; trunc 1.6e-4), drops exceed the 0.01–0.2 composition gaps.
