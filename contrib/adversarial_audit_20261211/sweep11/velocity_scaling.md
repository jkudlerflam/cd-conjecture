# Sweep 11 / b: d8_chiral_stability velocity_scaling, toy recompute, nscaling, Lemma E edit (skeptic agent; scripts in scripts_b/)

Summary: velocity_scaling reproduces (velocities and forward vertex at n=2, 3 by own mpmath code; n ≥ 4 HF done at
adequate precision, stable to ~17% under grid offsets). t-power verdict holds; n-scaling holds with two qualifiers
(n² law from D = 4^{n+4}; window assumes uncomputed t^15 and induced-Fock terms). Item 73 fixed (d4f70bf6). Toy ratio
withdrawn by authors (supersedes item 79's bracket).

* Velocities: own hfv.py (Fermi points to 3e-24): n=2 e6 v̂ = 3.015e-4/3.055e-4; n=3 e10 3.674e-8/3.795e-8 (table
  3.0/3.1e-4, 3.7/3.8e-8). Fits v̂_min ≈ 10^{−3.93n+4.2}, t_pert ≈ 10^{−0.602n²−1.505n+1.05} match.
* Vertex channels: n=2 g2=7.33e6, g4=7.28e6; n=3 g2=4.36e12, g4=4.31e12; one-cell monomials reproduce to 3e-14. "Tier 0
  to ≤1.1%" true only for the largest channel (up to 2.8%, n4 e12 forward g4).
* Cross-junction (max 0.12), Luttinger positivity (±1 similarity): survive.
* HF shifts: mpmath dps 30+6n; cancellation ~1e-3 (n4 e14), ~1.5e-8 (n5 e18) above the 1e-25 floor. Grid-offset reruns
  (0.5 vs 0.3, 0.1): n3 e10 1.243e10 vs 1.278e10; n4 e14 1.37e16 vs 1.13e16; n5 e18 2.04e26 vs 1.95e26, 1.79e26; n5 e11
  unchanged. n=2 e6 poorly converged (×2.35 between N=4096, 8192; flagged). Breakpoints at ±π/2 required (own GL without
  them was ×5000 off at n=3). Resolves sweep-9's precision concern.
* t-powers: every payload-dependent term is a positive power of t relative to t^12; dimensionless couplings → 0 as t → 0
  at fixed n.
* n-scaling: 10^{1.24n²} from |T00| ∝ D^{−2(n+2)} with D = 4^{n+4} (Verdict bullets omit this; c01 extrapolated n > 5);
  t_*(n) = t_pert assumes uncomputed K15(n) and induced Fock shift for n ≥ 3; orbital-1 perturbativity (~11× lower) not
  imposed; HF along t_pert only n ≤ 5. C1·t_pert² = 2e-2, 8e-6, 5e-9, 2e-9 for n=2–5.
* Item 73: fixed (n ≥ 3 relabelled t_pert, "not a critical coupling").
* Toy: q_c(V), 3.1±0.3 and the 2.2–3.6 bracket withdrawn; V=0 control exact (tenpy ED vs free to 2e-15; E_exact −0.516281,
  −0.523191), so the 1.2e-2 iDMRG miss is real. "Ansatz cannot represent the unlocked state" overstates (cold-start
  convergence failure). Stale: claim 8 sentence, ATTACK.md l.147, 188, 190.
* Lemma E README: calibration ratio removed; t_c=1.13e-4 now a one-loop estimate (fixed); pointer omits D-dependence and
  uncomputed t^15 / Fock terms.
