# Sweep 6 / c: Lemma E synthesis, ladder_scoring, public documents (skeptic agent; scripts in scripts_c/)

Summary: the Lemma E synthesis states the factor 2, the t_n→0 quantifier, the ring failure of Prop. 4 and the
t^12|T00| comparison, but every underlying file still says the opposite. ladder_scoring data show the label mode is
gapped (labels bind) and Luttinger parameters unconverged. REPORT/UPDATES still carry the item 8/41 overclaim.

* Lemma E synthesis (803c8f50) vs sources: factor 2 fixed in synthesis, not in c_notion (l.46–48, 250, 502 still
  "c_T = F_n ... unbounded in n at fixed t"). Prop. 4: synthesis fixed; construction l.18 and §7 still [proved]; ATTACK E5
  still "GAP (fixable)". Proposed repair "parity-sector decomposition" broken: jw_parity.py (XX ring L=5, x=2) gives
  ‖P±[s_{<x}, H_closing]P±‖ = 4.0 in both sectors. §3c: truncation summary item 3 still "[proved negative...]". Remark 1
  and slot factor (4 vs 5) unfixed in construction. Synthesis "IR question is now purely the fermionic RG for H_code − W"
  relies on the unestablished fermionic form and treats a time-ordered word sum as a Hamiltonian term: gap.
* ladder_scoring: own label-chain ED (m=3, L=12, content 444, dim 34650) reproduces runs.jsonl to 1e-8. Label chain is
  postulated (fitted from 4 two-body levels, no three-body terms). x ≤ −1 side is ferromagnetic/ordered (S_mid 2.37 is
  symmetric-state entropy; 0.0017 at x=−1.5) and must be excluded from c fits. m=3 ρ=1/6: mixed sector wins
  (E(033)=−5.064 vs E(006)=−4.384 at L=36) but label12 gap 0.799→0.769 (L=24→36; 1/L would give 0.533): label mode
  gapped, c_total = 1. Only two of three residues present. Luttinger K: charge 2.72→1.92, v 2.31→3.22, label 0.61→0.36:
  unconverged. m=4: L=24 and 32 at N=4 are different densities (not a size series); few-body; uses range-(m+1) λ_like.
  Calibration covers only free Casimir with exact v_F; entanglement estimator reads 2.03 on a c=1 single-label pair.
  README links a non-existent adversary/ folder. ladders_r2 E2 (λ_like D_m is range m+1) survives.
* Public documents: "Proved: no classical d=4 face carries a growing label set" (UPDATES, REPORT §9.242, d4 README row 1)
  contradicts item 8 — not fixed. d4 README row 8 still "exact" (item 40); §9.242 drops "exact" but omits fine-tuning.
  "Calibrated d=4 ED/iDMRG tooling" (§9.242) vs items 9/31 — not fixed. Order-4 closure (UPDATES, §9.243) survives with
  minor caveats unfixed. "c_half = 3.25 adversarially confirmed finite-size precursor" overstates adversary C3 ("not yet
  checkable"). Items 21/33/44 unfixed in NOTES. No public statement yet of Lemma E or Theorem G.
