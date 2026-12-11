# Sweep 9 / a: d8_fragility summary and corrections; d8_chiral_stability nscaling (skeptic agent; scripts in scripts_a/)

Summary: earlier items mostly absorbed, and n=2, 3 t_c reproduce. But nscaling's "t_c(n)" for n ≥ 3 is in every row the
deep-orbital perturbativity bound t_pert = √(0.1/(0.851|c01|)), not a critical coupling, so "10^{−0.6n²}" is just
c01(n)^{−1/2}. HF shifts unchecked for n ≥ 4 (need ~1e-28 relative precision). The top-level "super-exponential"
headline inherits both and is stale.

* Item 54 (chiral n=2 t_c): fixed (≲1.3e-4, ≲4e-5 with Fermi-point shifts; 1.12e-3 called first-order only; n=11 tagged
  cross-family). 1.10e-4 / 1.13e-4 / 1.35e-4 differ by ~1.2 from convention.
* Item 53 (real runaway, induced same sign): survives, now checked at wall n=3 (induced_ff.py): dominant Cooper channel
  L0R5←L2R3 first-order +0.620/t², induced +4.72e18/t⁴, same sign; overtakes at t ≈ 3.6e-10, so the rg table's n=3
  "t ≪ 2.1e-6" is ~4 orders optimistic (labelled "not the validity window").
* Headline "real members do not keep c=F_n ... at every fixed t > 0": gap; one-loop applies only below t_pert(n)
  (≈1e-8 at wall n=3).
* Finding 3 "window closes super-exponentially in n": gap/stale; driven by t_pert (validity bound) and by D=4^{n+4}
  (exponential at fixed D); n=2 "~1e-4" is the COEFFICIENT member, audit rails give 1.5–2.5e-5 (own 1.6e-5).
* Finding 4 F=3 detuning up to L=96–120: survives with caveats (gaps reproduced exactly from adversary data; no V=0
  control at L=120; χ drops 192→160; S_mid falls; staggered density grows 6e-7→6e-5 (C0.1n), 3e-9→7.6e-4 (C0.3n);
  "every pair sum" should be "every distinct pair sum").
* Item 67: partially fixed (summary drops it; Table 3 still labels C0.15n "no pairing gap" while equal-signature V=+1 runs
  are called metastable; proxy status line stale).
* nscaling claims 9–10, t_c(n) ≈ 10^{−0.6n²}: broken as a critical coupling (equals t_pert at every n ≥ 3; χ00(π)=0.851
  borrowed from n=2 COEFFICIENT, 0.90 on the n=2 e=6 rail; orbital-1 perturbativity (T11=2.3e-4) not considered).
* Induced vertex proxy κ·c01² n1n1 (κ=0.170): survives within ×1.5 at n=2 (own C1 7.33e6, t_c 1.6e-5 vs 1.5e-5) and n=3
  (C1 4.31e12, t_c 2–3e-9 vs 1.8e-9); not tested beyond.
* HF: own first-order HF incl. bare t^14 one-body terms (Gauss–Legendre, converged 200→3000 nodes), |δq| = q/4 at
  t = 5.3e-5 (n=2 e=6), 1.9e-8 (n=3 e=9), 1.3e-8 (n=3 e=10): not binding at n ≤ 3. Bare tier W(n_R0+n_R1) alone would
  limit n=3 to t ≈ 9e-14; rescued by Hartree cancellation needing ⟨n_j⟩−½ to ~1/W: 1e-17 (n=3), 1e-28 (n=4), 1e-42
  (n=5). Not attempted for n ≥ 4.
* c01 ∝ D^{−7}: survives for n ≤ 5 (ratios 6.1663e-5, 6.1192e-5, 6.1074e-5 vs 4^{−7}); tier-0 dominance assumed beyond.
  Large-n precision handled in mpmath; no bug found.
