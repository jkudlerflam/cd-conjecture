# Sweep 4 / a: d8_rg_matching final state and d8_lemmaE (skeptic agent; scripts in scripts_a/)

Summary: the truncation proofs hold (Lemma A*: exp(−c t^-5), no log; Theorem F*; Theorem W as mathematics). The
readings overstate: Corollary W certifies c_T ≥ F_n/2 on the full chain, not c_T = F_n; "fixed t, unbounded in n" has
its quantifiers in the wrong order; §3c is an assessment tagged "proved"; ledger items 1, 2, 4 still unfixed.

* Lemma A* (truncation §1): survives, line-checked. k! from nested commutators cancels the 1/k! of e^{ad G}; generator
  at step j depends only on ε_j; δ=κ/(2m), m=⌊κ/(eΓλ)⌋ gives e^{−m}. Constants rechecked (x ≤ ½; Γ=128A1+64B2+32;
  Σx_j ≤ ln 2; Y2 increments ≤ C0λ³). U=t^-30 enters only via √(λ/U)=t^17.5 ≤ λ³. Caveats: c=κ/(eΓ) never computed;
  Γ, C0, t0 depend on n; Y_{1,X} need symmetrising.
* Theorem F* (§2): survives. Windows T_− ∝ t^18.5 e^{−ct^-5}, J_+ ∝ t^−6.5 e^{ct^-5}. Free energy is for the
  prescribed (exactly conserved) wall sector, not the physical free energy.
* §3 gap obstruction: 3a, 3b survive; 3c ("no non-extensive gap improvement with current tools", "Lemma E in strength")
  is an assessment but tagged "[proved negative/structural results]".
* §4 "c grows" corollary: conditional. All content sits in hypothesis (LL) for H_code down to T≈e^{−c't^-5}, which is
  the open IR problem. (LL) uses Fermi velocities; interacting T² and Casimir coefficients involve normal-mode speeds.
  Needs t < t0(n); upper end T2 ≪ v_min(n) ~ 10^{−6.4(n−1)}, so the window closes at fixed t as n grows.
* Lemma K (c_notion §3): survives (Cauchy–Schwarz + Kantorovich).
* Theorem W: W1, W3 survive. W2 (full chain) is valid but gives s_full ≥ (e−f)/T ≈ (π/12)TB0, half the true entropy
  (π/6)TB0: s_factor.py gives ratio 0.5000 at T=1e-3, 3e-3, 1e-2. So it certifies c_T ≥ F_n/2, not c_T = F_n
  (Summary item 3, §7 item 1). Two-sided c=F_n only in the selected sector. Nonemptiness needs t1(n) ≲ (v_n D_n/C_n)^{1/2},
  decaying like 10^{−6.4(n−1)}: unbounded growth holds only along t_n → 0. The window certifies free-band
  thermodynamics and is compatible with a gapped or phase-separated IR.
* n=2 window (window_n2.json): numbers match (T+=5.62e-6, t ≤ 1.42e-7, δ=4.570e5 t²) but not certified: t^15 terms are
  ≈1.8e19·C15·t³ in band units (need C15 ≲ 2e-7); t0(F), t0(uniform_walls), Lemma D thresholds uncomputed (≈2^-400 at
  published controls).
* construction/: plan only. Its "semigroup domination" premise is already broken by the team's own adversary (P2).
* d8_rg_matching: item 1 not addressed (literature README line 44 unchanged); item 2 partly (Δ_ps=1.92e-4 quoted, but
  line 92 still "γ(n)>0 by compactness", H10 ignores γ=O(χ) in λ̄); item 4 not addressed and the synthesis now asserts
  phase separation from the restricted HF ansatz. Lemma C (grading_check rerun identical), Lemma A, Lemma D, Theorem F,
  ed_L4-7.json (reproduced at L=4–6) survive.
