# Sweep 5 / b: d8_lemmaE construction, toy numerics, adversary sync (skeptic agent; scripts in scripts_b/)

Summary: the operator form of Lemma E (doubling, Hölder/word-algebra Kotecký–Preiss, Corollary E) survives. The
fermionic form (Proposition 4) is broken on the ring by the Jordan–Wigner string, a different failure from the team's E5.
Toy ED reproduces exactly. Lemma E does not touch the factor 2 of Corollary W.

* Lemmas 1–2 (doubling): survive. lift_check.py rerun (H̃W−WH ≈ 9e-16). Own build dbl.py (3 cells, d_c=3, d_D=2, mobile
  defects, complex o_X): H̃W = WH exactly; Tr e^{−βH} = Tr[P_W e^{−βH̃}] to 3e-15 at β=0.5, 2, 5.
* Theorems 1–3 (KP): survive. P ≤ 4ε/Δ_min uniform in J and β ≥ β0; β0 = (2/λ)log(d_D Δ_max/ε), d_D ~ 8^{n+3}, so β0
  grows linearly in n. Slot-factor slip (≤5 not 4) unfixed but harmless.
* Corollary E (d=8): survives as a representation theorem. Needs κ ≈ 8.3(n+3); C_{K,n,κ} carry e^{κ·range}, so t1(K,n)
  shrinks fast in n: growth only along t_n → 0 (item 37). Says nothing about c; not circular, but all IR physics deferred
  to the §9 RG for H_code − W with retarded kernels. Remark 1 compares t^K with t^14 though band scale is t^12|T00|,
  |T00| ≈ 5.5e-20 (team's E4 also flags).
* Proposition 4 (fermionic form): broken on the ring. Proof assumes the vertical propagator commutes with s_{<x}; on a
  ring closing-bond hops change N_{<x}. jw_ring.py: XX ring L=5, defect at x=2: ‖[s_{<x}, H']‖ = 2.0 (0 open); spin
  excursion trace 481.75 vs string-cancelled 238.75. Correct form couples every odd excursion to the cut-bond sign
  non-locally (the 1/J twist physics). Holds on an open chain. Team's E5 fix still relies on the false commutation.
* Toy numerics: reproduced (own momentum ED, M1_pert J=8–16 to 1e-13; triple-fit c = 0.99960, 0.99985, 0.99995;
  two-parameter fit 1.034→1.012). Minor: "J·(Ep+Em−2E0) constant to 1e-3" is only true of full-minus-bare (raw drifts
  0.7%). J ≤ 16, τ/λ = 1/8 vs real t^7; neutral defects never see the twist.
* Tags: construction README still tags §7 "[proved]" despite team E5 GAP; slot slip and Remark 1 uncorrected.
* REPORT/UPDATES/STATUS: no Lemma E summary yet.
