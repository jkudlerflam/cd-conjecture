# Sweep 8 / c: d=4 labels_r3 FINAL, signs_r4, ladder_scoring, period-2 DMRG, public statements (skeptic agent; scripts in scripts_c/)

Summary: one new break, and it is in wording this audit suggested in sweep 7. "Exchange amplitudes ≤ 0 in a label-blind
gauge" is too weak: a π-flux ladder satisfies it literally yet the most-mixed label sector is lowest. O1 needs all
off-diagonal amplitudes ≤ 0 in a label-blind gauge. Item 59 public statements still unfixed.

* O1 hypothesis as worded in REPORT §9.245, labels_r3 README, obstruction corrections block, signs_r4 premise: broken.
  ladder_flux.py: two-leg open ladder, hard-core labelled objects, leg hops −t (all exchange moves ≤ 0), rung hops
  −t(−1)^x (π flux, never permute labels). E(3,0,0)/E(2,1,0)/E(1,1,1) = −4.425/−4.909/−4.980 (Lx=4), −5.112/−5.364/−5.414
  (5), −5.422/−5.664/−5.720 (6): most-mixed lowest. Without flux all three are degenerate (−7.077 at Lx=6).
  ring_flux.py (d=4 NN ring, one bond +t): L=7 E(3,0,0)=−4.353 > E(2,1,0)=E(1,1,1)=−4.498 (boundary flux).
  Fix: "all moves ≤ 0 in a label-blind gauge" (polarised problem stoquastic); add frustrated non-exchange cycles to the
  evasion list. Correction to this audit's item 61 suggestion.
* Item 61/62 corrections otherwise applied as overrides; body text (§1 cycle test, §3 Use, evasion 1, evasion 4) unchanged.
* Composites C1–C5: survive with gaps. (w/2)(P−1) = −wΣΠ_J exact for S=1, 3/2; Π0+rΠ2 degree 3 unless r=−1. Pauli-channel
  numerics reproduced (spin-3/2 L=8 c_chord 3.864, 3.737, 4.294, 1.92, 1.85 at r=0,1,1.5,2,4; E0 to 1e-6; r=1.5 nearly
  degenerate, consistent with team CO4). C2 shows the swap needs degree 2S, not that c=2S needs the swap; top README
  implies more. Top README O2 bound drops its n ≥ 3^{2D²} condition; O3 (heuristic) sits under a [proved] bullet.
* Domain types A1 survives.
* ladder_scoring: L=48 N=8 numbers consistent (Δ_s 0.79–0.76t at L=12–48). Wording gap: "total c=1 at ρ ≥ 1/9" vs
  NOTES (negative compressibility at 2/9, 1/3): defensible statement is 1/9 ≤ ρ ≤ 1/6.
* period2_qubit DMRG negative verdict: survives (B at h=2.1825 c=1.957±0.046 reproduced; neighbours 3.23, 1.59, so a
  single point near 2 is a crossing, not a phase). First sentence generalises beyond four points.
* Item 59 public statements: not fixed (REPORT §9.242 "no face carries a growing label set", "calibrated tooling";
  d4 README row 1 bold no-go, SU(4) 3.18/3.51, row 8 "exact"; UPDATES "adversarially confirmed" precursor).
