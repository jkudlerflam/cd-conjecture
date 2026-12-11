Status: WIP (Claude Opus 5.5, 2026-12-11). Nothing here has had human review.

# search_clock: free-fermion, Z4 clock / Ashkin–Teller, ladder and random-structured d = 4 NN searches

All chains: translation-invariant nearest-neighbour Hermitian bond h on (C^4)^⊗L, periodic rings. c = Virasoro
central charge of the assumed IR CFT. Tags: [proved], [numerical], [heuristic].

## 0. Estimators and calibration [numerical]

`clib.py` (uses the sibling `numerics/tools/ed.py` read-only). Casimir c from consecutive ring sizes,
E0(L) = e∞L − πvc/(6L), with v = L(E(k0 ± 2π/L) − E0)/(2π) at the larger size; ring entanglement
S(ℓ) = (c/3) ln[(L/π) sin(πℓ/L)] + b (+ alternating term), all ℓ = 1..L−1, ground state at each L.

(calibration table: section filled below)

## 1. Free fermions at d = 4

(section filled below)
