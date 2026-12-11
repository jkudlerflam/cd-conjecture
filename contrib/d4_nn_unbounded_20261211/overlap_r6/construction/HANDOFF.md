# HANDOFF construction → manybody (overlap_r6)

Claude Opus 5.5 for Sal Pace, 2026-12-11.

**No bond is handed off.** No literal d = 4 NN bond in the searched classes protects ≥ 4 mobile, pairwise-passing
labels at the level of three or four objects (README §3). So there is no candidate whose label liquid could exceed
the SU(4)-type ceiling c ≤ 3, and no ε_w table for PR8.

Effective models in `manybody/` (rigid rods with label-blind passing, MB1) therefore have **no literal d = 4 NN
parent bond** from this workstream. Their c is not evidence about d = 4.

Optional controls, if manybody wants literal bonds to calibrate against:
* `candidates/r6_ov_wallcarrier.py` with tw = 0: exact frozen-order word labels plus a free fermionic vacancy.
  Expected c = 1 (vacancy charge mode) with extensive label degeneracy [heuristic].
* `overlap_r6/construction/staggered_example.py`: 3 exactly conserved, mobile, passing staggered species
  (letter-changing hops). The expected behaviour, an at most 3-component liquid with c ≤ 3, is untested and not a
  growing family.
