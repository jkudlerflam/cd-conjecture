# Sweep 3 / a: c_numerics qubit, effective_d8 update, micro_d8 (Claude Opus 5.5 skeptic agent; scripts in scripts_a/)

Summary: one qubit headline breaks (B(iii) real MPS is not the variational minimum), one has a dishonest error bar
(B(ii)); qubit/README.md is mid-edit with placeholders. effective_d8 fixed 3 of 5 sweep-2 issues. micro_d8's C2 sign
is within DMRG error.

* qubit/README.md: placeholders RESULT_I0, RESULT_I1, WALL_ROW, SU3_48, SU3_PAIR24/48, SU3_CHI96, SU3_96, SU3_EXTRAP
  unfilled; the B(iii) section is a verbatim copy of B(ii).
* B(ii) δ=1/8, h=1.755, pinned iDMRG c=1.07±0.02 — gap. Own complex iDMRG reproduces E (−1.0155861550 / −1.0156036296 at
  χ=32/64), chirality (−0.1628/−0.1562) and ξ. Pinning survives. But local S-vs-ln ξ slopes drift 1.19, 1.57, 1.14,
  1.10, 1.085, 1.05; Pollmann ξ∝χ^κ gives κ=1.051 → c≈1.49 (controls: XXZ κ=1.321 → 1.03, xx2 0.876 → 1.98). The two
  estimators disagree (1.07 vs 1.5); ±0.02 is fit-choice spread. The c=2 control comment says Δ=0.2, code uses 0.4.
* B(iii) δ=3/16, h=1.783, c=2.00±0.05 — broken as stated. Their real MPS is not the minimum at fixed χ: pinned complex
  iDMRG is lower by 6e-6 (χ=32, E=−1.0378205780) and 4.6e-6 (χ=64, −1.0378781040) with chirality −0.095 → −0.070.
  The order shrinks with χ, so c=2 may still hold; their own data pass the κ check (κ=0.866 → 2.01). Needs a complex χ ladder.
* B(i) SU(3) m=48 c=1.68±0.04, SU(2) m=128 0.92±0.01 — numbers survive (own ED m=12 E0=−19.263188 matches), error bars
  do not: a CC fit with decaying period-q oscillation gives SU(3) 1.89–2.03, SU(2) 1.01–1.05. Estimator choice moves c
  by 0.1–0.3 (5–25× quoted errors); "approaches from below" is an estimator artefact. m=48 at a single χ=128.
* effective_d8: F>2 data fixed (wall_n3 N=65536: 3.468, 3.042, 3.0005 at 8000→16000; F=4, F=6 runs labelled
  unconverged). F_n not monotone in n (2,3,2,3,4 for n=2–6). Table 4 added; F=2 proxy now reported 1.97±0.09. Not fixed:
  g≲1e-4 (should be 2e-5); exact cell-parity form (residual ≈29|T00|g²). New gap: "F=3 at V=0.5 flows to gapping"
  rests on 2.1±0.8 vs 1.2±0.5 (≈1σ), single χ, trunc 1–2e-6; S_mid 2.04→2.15 from N=96→192 implies c≈0.95 survives.
* micro_d8 C2/C3: gap. C2 seeded state 1.7e-10 above product, but χ=48→96 alone moves E by 1.1e-10, TeNPy norm_err
  1.1–1.9e-5, product run χ=48 only. Seed energy 18λ vs final ≈1.97λ, S_mid≈1.0 vs 1.79 free. ed_n2_C2.json empty.
  C3 single χ=48, product run not clean (n1=0.06/0.94).
