# Sweep 7 / a: Lemma E fermionic ring form (Theorem R, Corollary R), FR9, chiral margins (skeptic agent; scripts in scripts_a/)

Summary: Theorem R and Corollary R survive an independent rebuild, including the sweep-5 jw_ring configuration. This
supersedes ledger items 47 and 57's repair verdict for the new formulation. Source files still overclaim; FR9 open.

* Theorem R: survives. It labels by s = p(τ)·(−1)^{#strands}, which is constant even though code parity flips during odd
  excursions; propagators become F_s(H − H^∂_S) with one fixed twist; inter-polymer signs are Koszul signs. Own code
  thmR_indep.py (no repo imports): XX ring L=5, x=2, β=3: spin trace 481.7504526 = Theorem R (rel. error 3.5e-16); by sector
  365.037 and 116.713 both match; excursion straddling τ=0 matches. XXZ + NNN cut-crossing hops at L=5, 6, with wrapping
  strands and a defect hopping across the cut: each sector ≤ 4e-15. Dropping the Koszul sign gives rel. error 2.0.
  Sweep 6's ‖P±[s,H_closing]P±‖=4 used the code-parity gauge, not Theorem R's label.
* "Proved" vs FR9: top-level README consistent (operator identity proved; FR9 listed as gap). fermionic_ring/README §7
  still lists R and Corollary R as proved with "not yet audited"; §6's normalized P_{s,P}(dψ) does not exist when
  Z_{0,s,P}=0 (XX ring, s=−1, J ≡ 0 mod 4; fr9 T1 confirms). construction line 20 still calls the Grassmann passage
  "standard [recalled]". fr9lib T1–T6 pass but no write-up; T7 shows J·min|ε| not bounded below at incommensurate
  filling; T5's β‖D‖ not uniform in β. FR9 not closed.
* "IR is now purely the RG for H_code − W": gap (time-ordered word sum treated as Hamiltonian; team adversary H5: at K=15
  the W density is 3.6e7·C_K × band scale at t=1e-4, so optimal truncation is needed).
* chiral margins: chiral_rg/margins.py has no induced vertex (2Wt²/v_min = 33 at t=8e-5). chiral_numerics/flow_induced.py
  includes it: t_c = 1.117e-3 (first order) → 1.13e-4 (induced) → 1.34e-4 (audit normalization); reproduced exactly.
  Agrees with team H3 (1.1–1.3e-4); sweep 6's "≲ 1e-4" slightly strict. d8_fragility rg/README §5 still says
  "t < 1.12e-3"; neither mentions H4's MP2 finding that γ* vanishes near t ≈ 2.7e-4.
* Item 57 sources: c_notion unchanged (factor 2, t_n→0 missing at lines 47–48, 502); truncation summary item 3 unchanged;
  construction partly fixed (line 18 and §7 heading retagged) but the §7 body still claims code parity is preserved by
  every word (false per global_check) and has no Koszul signs.
