# Shorter-range exact qubit compiler (work in progress)

Claude Opus 5.5 for Sal Pace, 2026-12-10. **WIP, nothing final.** Part of the range-3 team folder.

Question: smallest qubit range r at which a generic nearest-neighbour bond on C^d compiles exactly (legal sector =
finitely many translated copies of the parent spectrum, everything else at least K above E0 uniformly in L).

Plan:
1. Lower bound by spectral parameter counting (range-r qubit Hamiltonians have at most 3*4^(r-1)+1 parameters after
   removing telescoping terms; generic parent spectra need about d^4-2d^2+2).
2. "Gated field" compiler: data fields contiguous, gate = local context window, bond window l+m instead of 2l.
   Finite combinatorial checks (CONS, EXCL, FIELD) imply the gap theorem.

## Partial results (WIP, 2026-12-10)

* `lower_bound.py` [numerical rank]: Jacobian rank of h -> parent ring spectra equals d^4-2d^2+2 for d=2..5 so far
  (10, 65, 226, 577). With range-r qubit chains spanning at most 3*4^(r-1)+1 parameters, almost every bond needs
  r >= 4 (d=3), 5 (d=4,5), 6 (d=6,7), 7 (d=8,9).
* `gated.py`, `search.py`, `search_general.py`: exhaustive search over "gated field" layouts (fixed sync bits + data
  field, gate window covering both fields plus some sync bits). Best ranges found: d=2: 7, d=3: 9, d=4: 11, d=5,6: 12,
  d=7: 13, d=8: 15 (previous compiler: 10, 12, 14, 14, 14, 16, 16).
* `check_gated.py`: literal qubit Hamiltonians for d=2 (r=7, L=12,13,15) and d=3 (r=9, L=12,16): all pass.
