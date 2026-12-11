# Sweep 8 / a: Lemma E round 3 (FR9, Theorem C, t-window) and d8_fragility proxy final (skeptic agent; scripts in scripts_a/)

Summary: FR9 is fixed as an exact identity but overstated as closing what the RG needs: the P-sector covariance is
O(1) only for β ≳ J/v, while Theorem C's physical-chain statement takes J → ∞ first, so H_P stays open. Theorem C
survives as a conditional; its proven window is t ≲ 1.4e-9 with uncomputed constants and does not reach t ≈ 1e-4.

* Theorem S / Corollary S (soft/hard factorization): survives. Soft levels |ε| < δ kept as an exact 2^m trace, hard
  Z_{1,P} = ∏(1−e^{−βε}) ≠ 0. thmS.py: ring M=6, two levels at 1e-9 (unsplit Z_{0,P} ~ 1e-13–1e-19), δ=1e-3, 20 random
  4-point words: error 1e-17 (β=0.5), 5e-15 (β=1), 2e-7 at β=3 (roundoff from unordered words, not the identity).
* Incommensurate filling (old T7): fixed by moving near-zero levels into the soft sector; fr9_free.py μ=0.3 reproduces
  min J·min|ε| = 4.4e-4 at J=772; with δ_P = πv_F/J the soft count is m=2 at every J; ‖g_{1,P}‖ ≤ 1/(1−e^{−βδ}) holds.
* FR9 as closure: gap. At fixed β the hard P covariance grows ∝ J: β=2 sup 3.4, 10.6, 39.4, 189 at J=50, 200, 800, 3200
  (bound 4.5, 16.6, 65, 258). fr9 §6.3 itself says P sectors should not be RG'd for β ≪ J/v, the limit Theorem C uses.
  So H_P (|Z_{s,P}(O)| ≤ e^{−c(β)J}Z_{s,A}‖O‖) is not supplied; synthesis's "H_K is the one real gap" is wrong (H_P and
  H_S also open). Proposition T covers free energy only; part (b) relies on an unwritten open-chain Lemma E.
* Free P/A suppression: log|Z_P/Z_A| ≈ −Jπ/(4βv) per Fermi point (−255.7 vs −254.4 at β=5, J=1601), i.e. c(β) ~ 1/(βv);
  chiral_rg §7 still writes 1/(β²v) (CR9 not fixed). CR4 (translation invariance for all (s,b)) and CR5 (2^{n|X|})
  also unapplied.
* Theorem C: survives as a conditional. Hypotheses H_G, H_UV (Pedra–Salmhofer, abstract only), H_K (multiscale theorem
  extended to retarded, many-body, non-density–density kernels with near-resonant Cooper channel; not in print), plus
  H_P and H_S for the physical chain. Model inputs checked (γ = 1.92091e-4 over 4⁴ quadruples; Lemma 5).
* t-window: rigorous chain gives t ≲ 1.4e-9 (Corollary E, 8^20 matrix-unit count; arithmetic checked). C_15, C_K, λ̄
  uncomputed; c15 ~ 1e-6 would force t < 8e-8. Ground-sector-selection threshold missing for this member: naive
  transfer of check_budget.py to M=4, D=64 fails its scalar premise by ~3×. t ≈ 1e-4 is in no window (heuristic single-μ
  window 4.1e-5, 3.8e-5 with exact second-order self-energy; one-loop t_c = 1.13e-4).
* c_notion/truncation unchanged since 06:33 (items 37, 57 not fixed); d8_fragility rg/README line 64 still t < 1.12e-3.
* Proxy final: F=3 π-CDW from exact Q=π nesting survives (excess D1 0.046, 0.056 at L=48, 96); "removed by detuning"
  is one size (L=48) with D1 1.8× free: gap. F=4 pairing at V=−0.5 survives (D1 0.195, D2 0.063 vs free 0.051).
  "Detuning removes F=4 pairing" (C0.15n) broken as stated: fin_F4_C0.15n_V-0.5_L56.json has D1=−0.028, D2=0.012 vs
  free 0.022, 0.041 (non-convex sector energies, the signature used to discard V=+1), truncation 1.4e-4, and a doubled
  RR margin 0.011 (1/δ ≈ 90 > L=56).
