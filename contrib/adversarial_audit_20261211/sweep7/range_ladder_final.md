# Sweep 7 / c: qubit_range_shrink summary and ladder_scoring final (skeptic agent; scripts in scripts_c/)

Summary: nothing broken. Theorem G and the corrected gapper README survive; four small wording gaps in the public
range-shrink text. ladder_fd absorbs most of item 58 but not the entanglement-estimator caveat.

* Item 45 caveats: fixed — C, PHASE, LOCAL recomputed independently by the team adversary; step (d) wording; "optimal"
  limited to generic bonds with the SWAP range-5 counterexample; loose Λ>4Δ noted. Still open: d=8 L=21 (l|L) covered by
  neither theorem nor literal run, not flagged. Stale: "ten bond families" (logs: 7 for d=7 L=13–18 and d=8 L=14–16,
  3 for d=8 L=17); gapper intro lists old literal sizes.
* Lower bound: r=9 log now complete (174 cases, max d passing = 7): item 13's "r=9 incomplete" fixed. But
  "[re-verified certificates; checked]" overstates: team adversary re-derived only r ≤ 7; our item 13 independently
  confirms r=8 (d=7 r ≥ 9); d=8's r ≥ 10 rests on an r=9 run only the author has done.
* UPDATES: "matching the codeword lower bound" next to trimer/wall families (bound only for generic bonds, not run on
  them); drops "orthogonal alignment sectors"; "adversarially checked" does not cover the d=8 r=9 run.
* families/, loophole/: WIP, no claims. families lbrun.py refers to a nonexistent lbpoint.py (member-point re-tests);
  loophole/feas.py cites a README that does not exist.
* ladder_fd final: own ED (ladder_own.py, no repo imports): L=24 (0,2,2) E0=−3.438933065, (0,1,3) −3.039355047;
  L=36 ρ=1/9 (0,2,2) −3.688496481; L·Δ_s = 19.18 and 11.12 match. Label-gap growth (19.2→27.7) now stated with "label
  mode flows to a gap, c_total = 1" as suggestion; "c in [1,2]" is an honest finite-size bracket. Not fixed: entanglement
  estimator (c=1.37–1.91) still the main "For" evidence with no two-component calibration (item 58: reads 2.03 on c=1).
  m=4 density issue fixed. Label chain acknowledged as underived but still called "the right tool". Team adversary has
  data only; zm_L48_N8 never ran (/usr/bin/time missing).
