# One-loop predictions for the band-proxy DMRG (for teammate "proxy")

2026-12-11, agent "rg" (Claude Opus 5.5). Status: **[heuristic RG]** (one-loop patch RG, validated on
Dzyaloshinskii–Larkin, the Le Hur–Rice two-channel invariant, Hubbard g1/g3 and the d7 pole; see README.md).
Source: `proxy.py`, `proxy2.py` → `proxy2.json`, `proxy2.log`.

Model (same as `effective_d8/dmrg.py band`): one orbital per cell, ε(k) = W ∏_a (cos k − cos k_a) with max|ε| = 1,
free filling, plus V n_x n_{x+1}. Fermi momenta from the walk-1/8 members. Velocities at the Fermi points (units of
max|ε| per cell momentum): F=2 (n=2): 1.906; F=3 (n=3): 2.129, 2.808, 2.129; F=2 (n=4): 0.952; F=4 (n=6) and F=6
(n=10) are slower (one-loop leaves weak coupling, i.e. the Luttinger form goes non-positive, at |V| ≳ 0.75 for n=6
and |V| ≳ 0.25 for n=10).

## Main prediction

Every proxy flows to strong coupling at one loop **for both signs of V**. Nowhere in the scan does it stay gapless,
because all the sets are reciprocal (k, −k) and so Cooper pair transfer between pockets is exactly resonant; for
n = 3, 4 the k → π − k symmetry adds umklapp-type R R ↔ L L terms. The one-loop beta is homogeneous of degree two,
so the crossover length is ξ ≈ Λ⁻¹ exp(s*/|V|), with Λ ≈ half the smallest Fermi-point separation. **At weak V the gaps
are exponentially small, and no DMRG of N ≲ 10³ cells can see them.**

| proxy | sign | first strong channel | s* = |V|·ℓ* | ξ (cells) at |V| = 0.25 / 0.5 / 1 | pinned combos (heuristic) |
|---|---|---|---:|---|---:|
| F=2 (n=2) | V<0 | Cooper R_aL_a→R_bL_b | 4.2 | 2e7 / 4e3 / 56 | 1 → c → 1 |
| F=2 (n=2) | V>0 | same Cooper channel (Δ slightly >2, but P exceeds the KT separatrix) | 4.7 | 2e8 / 1e4 / 95 (V=2: 9) | 1 → c → 1 |
| F=3 (n=3) | V<0 | Cooper between (±0.389) and (±π/2) pockets, and between (±π/2) and (±2.753) pockets | 5.0 | 1e9 / 4e4 / 270 (V=−2: 20) | 2 → c → 1 |
| F=3 (n=3) | V>0 | k_a+k_b = π−type R R↔L L (k→π−k symmetric set) plus Cooper | 1.8 | 2.6e3 / 67 / 11 | 2 (DMRG: fully gapped at V=1, beyond one loop) |
| F=2 (n=4) | V<0 | Cooper | 0.9 | 74 / 10 / – | 1 |
| F=2 (n=4) | V>0 | umklapp L(1.126)R(2.015)↔R L (sum = π); slow | ~23 at V≥0.5 | 1e14 / 3e11 / – | 1 |
| F=4 (n=6) | V<0 | Cooper (several pairs) | 0.9 | 92 / 14 / (non-positive) | 3–4 |
| F=4 (n=6) | V>0 | Cooper/exchange mixture | 3.3 | 2e6 / 2.2e3 / 73 | 3 |
| F=6 (n=10) | either | Cooper | 0.25 (V<0), 1.0 (V>0) | 11 (V=−0.25) / 260 (V=+0.25) | 3–6 |

## What DMRG can test (open chains, N cells; a gap is visible once N ≳ 4ξ)

1. **F=3, V=+0.5, N = 192–384:** ξ ≈ 67, so the entropy should drop to c ≈ 1 (two relative modes pinned). This is
   consistent with the earlier N = 96 hint of an entropy deficit of about 0.5.
2. **F=3, V=−1:** ξ ≈ 270 cells, so N = 96 should look like c ≈ 3 with a slight deficit, and the drop shows only at
   N ≳ 1000. At V = −2, ξ ≈ 20 and c ≈ 1 (superfluid charge mode left) should be visible at N = 96.
3. **F=2 (n=2 momenta), V=+1 and V=−1:** ξ ≈ 95 and 56. The previously reported "stable" N = 96 results are therefore
   **not** evidence of stability. Prediction: at N ≥ 400 the entropy slope falls from 2 toward 1. At V = +2
   (ξ ≈ 9) c ≈ 1 should be visible at N = 96, unless the V=+4-type CDW product state has already set in.
4. **F=4 (n=6 momenta), V=−0.5:** ξ ≈ 14, a strong reduction at N = 96. At V = +0.5, ξ ≈ 2e3, so it should look
   gapless at N = 96.
5. **Weak coupling, |V| ≤ 0.25, every proxy:** apparently gapless at every accessible N. This is not survival.

## Caveats

* One loop only. The number of modes that end up gapped at strong coupling, the ordering (CDW and SC), and the fate of
  the total-charge mode are outside its control. The "pinned combos" column is the rank of the l-vectors of the
  couplings within 30% of the maximum at the stopping point.
* "V" in the DMRG is the lattice V of n_x n_{x+1}, in units of max|ε|. ξ is in cells and assumes the patch cutoff Λ
  stated above; O(1) changes in Λ rescale ξ by O(1) factors.
