# Sweep 2 / c: qubit_range_shrink codes/ family-F optimality (Claude Opus 5.5 skeptic agent, own code in scripts_c/)

Summary: the claim holds within family F. Larger-than-minimal gates (caveat 1) never beat T(A); an independent
enumerator reproduces d=3 (none at r=7,8; hits at r=9). Problems are wording and scope.

* "Every code is of this form": survives for codes; gap if read as all of Theorem 1. Theorem 1 allows interleaved
  fields (distinct residues mod l, span ≥ l), not concatenations of words, so not in F. interleaved.py: 0 frames pass
  the pair conditions at d=3 r=8,9; d=4 r=10; d=5 r=11; d=6 r=11. d=7 r=12 and d=8 r=12,13 unfinished (stopped).
* Caveat 1 (CONS on T(A) only): closed. gext.py, exact SAT over all closure gates Γ ⊇ T(A) with full CONS, validated by
  brute force at d=3 r=8 and by re-finding search.py's d=3 r=9 and d=4 r=11 frames: 0 hits at every claimed optimum−1,
  including d=8 r=13 (19 pair-SAT frames, 292 alphabets). With SPACING, d=8 r=13 has 0/938 pair-satisfiable frames.
* Optima 9, 11, 12, 12, 13, 14 (d=3..8): survive. The README checks only opt−1 (sometimes −2) and does not argue
  monotonicity in r. Missing cases run here: d=6 r=10, d=7 r=10, d=8 r=10,11 all 0 frames. A monotonicity sketch
  (extend the window by one bit) should be stated.
* sanity_known: re-finds every published frame; for d=8 it finds a different valid alphabet, not the published one.
* "Legal sector alone at range 10 for d=7, 8": the log has d=7 at r=9 (words xxx011 minus one); within F the
  legal-only minima are 9 (d=7) and 10 (d=8). The bottom line misstates d=7.
* Scope: the README never mentions the SYNC designs in lowerbound/ (d=7 r=9, d=8 r=10 l=7) that reproduce the legal
  sector exactly but lie outside F. "No new shorter compiler" holds only for Theorem-1 compilers with a proven gap.
