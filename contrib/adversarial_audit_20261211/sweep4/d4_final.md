# Sweep 4 / c: d=4 final summaries, ladders_r2, d4_multicritical verdict, search_su2 (skeptic agent; scripts in scripts_c/)

Summary: the "c>3 corollary" holds as an exact reduction (two decoupled copies of the d=2 phase-1.53 bond, c=4 iff
the d=2 c=2 claim holds), but summaries overstate in five places and items 9, 21, 33 and sweep-3 B3/B1 remain unfixed.

* c>3 corollary (numerics §4, README row 8, REPORT §9.242): construction survives (h_A⊗1+1⊗h_B is NN at d=4). Gaps:
  tagged "exact" though the d=2 c=2 is physics-level; identical copies make inter-copy pair tunnelling Δ_A†Δ_B
  zero-momentum with dimension ≈2η_pair≈1.25–1.29 (relevant), so c=4 is a fine-tuned point, not a phase — not stated in
  README row 8, §9.242 or UPDATES. d4_multicritical W1 says "c≈3.9" for the same doubling.
* Item 8: nogo A2 now says "elementary labels", but nogo line 8, README row 1, §9.242 and UPDATES ("Proved: no classical
  d=4 face carries a growing label set") drop the qualifier; sweep-1's face is a counterexample to that sentence.
* Item 9: data/ed/two_xx.json still c_cas=−38.03; run_calib_ed.sh still lacks --period. Ladder "±0.4–0.6, sign
  alternating" still relies on odd sizes (valid (6,10): 0.51).
* FES SU(4) calibration: fixed (su4_partial.txt fit 3.14; step slopes 3.53, 2.53, 3.52; ξ ≤ 7 stated). Item 10 fixed.
* constructions_walls: involution lemma survives. Aligned two-letter control gives signature 2 (not 4) at n=4, so
  "alignment is the failing ingredient / needs ~7 letters" lacks a positive control; caveat missing from README row 5 and §9.242.
* ladders_r2: Z1 zigzag check not reproducible (zz_literal.py imports candidates/r2_qubit_residue_zigzag.py, absent from
  all commits). mixing scan "BEST (0,2,1)" broken as evidence for requirement 2′: mixed contents win only at V=−3t to
  −4.5t, with negative, size-independent energies (E(012)=−0.149/−0.122 at L=24/36; −0.85 at V=−4): bound molecules.
* d4_multicritical: 224 fixed in counting/, top README still "~240". B3: at L=16, 18 the n=3 argmin is K=0, unbound
  (gap −0.144, −0.116); 3+1 binding 0.0443, 0.0392, 0.0357, 0.0332 (L=12–18) fits A+B/L² with A≈−0.024: bound in the
  thermodynamic limit, violating H1. "At most 3 robust species found" overclaims: no bond with 3 robust species was found.
  B1 still L=16 without caveat. Sp(4) fixed (c=3 at λ=1/3; Martins tension explained, arithmetic checks). W2 survives.
* search_su2: item 33 not fixed (NOTES line 12 "3.0 ± 0.1", no tetramer/2311.08099 flag; README now says c≈3). Item 21
  not propagated (search_clock/NOTES.md lines 126, 177).
