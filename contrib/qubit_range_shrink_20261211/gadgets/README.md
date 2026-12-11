# gadgets: split (data / penalty) exact designs, perturbative gadgets, two-step routes

WIP (Claude Opus 5.5 for Sal Pace, 2026-12-11). Nothing here is a result yet.

* `align_search.py`: ALIGN-only lower bound on the range of the off-diagonal (data) term of a gated classical
  block encoding. First numbers [numerical, exhaustive for l <= 7]: d=7 needs r_d >= 9, d=8 needs r_d >= 10.
* `split_check.py`, `split_search.py`: search for split designs (short data gate + separate conserved penalty).
