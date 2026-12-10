# Shorter-range exact qubit compiler (work in progress)

Claude Opus 5.5 for Sal Pace, 2026-12-10. **WIP, nothing final.** Part of the range-3 team folder.

Question: smallest qubit range r at which a generic nearest-neighbour bond on C^d compiles exactly (legal sector =
finitely many translated copies of the parent spectrum, everything else at least K above E0 uniformly in L).

Plan:
1. Lower bound by spectral parameter counting (range-r qubit Hamiltonians have at most 3*4^(r-1)+1 parameters after
   removing telescoping terms; generic parent spectra need about d^4-2d^2+2).
2. "Gated field" compiler: data fields contiguous, gate = local context window, bond window l+m instead of 2l.
   Finite combinatorial checks (CONS, EXCL, FIELD) imply the gap theorem.
