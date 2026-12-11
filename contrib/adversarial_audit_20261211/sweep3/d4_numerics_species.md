# Sweep 3 / b: d4_nn numerics README, d4_multicritical constructions_species (skeptic agent; scripts in scripts_b/)

Summary: item 10 fixed; item 9 fixed only in README text. Walls-binding finding survives and the proposed fix works at
L=8. Lemmas S1–S5 survive. B3 "robust species 3" depends on ring size; B1 binding at L=16 is 2.4× too large; the "c=3
ceiling" is untested and the B3 search cannot test it (all bonds real).

* Item 10 fixed: su4.json L=12 E0=−10.110984 at k=π; c=3.18 (v1=1.561) or 3.16 (v=π/2).
* Item 9: README table uses even sizes (two_xx 2.125 = free-fermion closed form; xx_spec 1.062; ladder 0.64, 0.39), but
  data/ed/two_xx.json and two_xx_v03.json still store −38, −30.7, ~1e15, −82, −66 and run_calib_ed.sh has no --period
  flag, so rerunning reproduces the broken values. Slowest-mode velocity documented, not removed. "Ladder ±0.4–0.6, sign
  alternating" only alternates with invalid odd sizes.
* C3 FES column: two_xx "~2.1 (χ≤48)" has no data file; data/fes/su4.log gives c=1.05 (χ16→32) and 0.54 (32→48) vs
  exact 3 and predates the start fix. Needs a working SU(4) calibration.
* Walls cluster binding: survives. Own ED L=8 (1960 states, all k): E0/L=−0.26778, P(1 carrier run)=0.988 (0.943 at
  V=2); near 3-fold degenerate. Fix (remove −V on BA → P(2 runs)=0.943; +2 on BA → 0.968) works at L=8 only.
* S1–S5 lemmas: survive (attempted K1=K3=0, K4=π counterexample to S5 fails: 3=1+1+1 forces K3=K1+π).
* B3 few-body spectrum: reproduced to 5 digits at L=12. Triplon at K=π stable (gap 0.5495, 0.5493, 0.5492 at L=12,14,16),
  but at L=16 the n=3 argmin moves to K=0 (scattering, gap −0.144), so species.py would call n=3 unbound. 3+1 binding
  0.0444, 0.0393, 0.0358 stays positive: the two robust species attract, violating the README's H1. Triplon needs
  density ~0.1. fb.bond asserts h==h.T: all ~7e3 searched bonds are real, and by S5 real bonds cannot make {1,2,3}
  pairwise nonresonant, so "≤2 robust species" is forced by the search space.
* B1 Bose–Hubbard (U=2, V=−0.8): L=16 reproduced, but E2−2E1 = −0.01965 (16), −0.01168 (32), −0.00864 (64), −0.00812 (256):
  L=16 overstates binding 2.4×; window membership and collapse line are finite-size biased.
* "Three robust species is the ceiling, c=3=d−1": not yet checkable (no instance, no many-body run, no proof).
