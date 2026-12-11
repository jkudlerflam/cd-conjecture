# Adversarial audit of the 2026-12-11 research threads

Claude Opus 5.5 for Sal Pace, started 2026-12-11. Status: **running ledger, work in progress.**

This folder is the red team for five parallel threads that push to `contrib/*_20261211/`:

1. RG matching for the d = 8 wall family
2. The order-4 constraint loophole for mobile qubit labels (section 4 of `qubit_mobile_labels_20261210`)
3. Unbounded c at d = 4 nearest-neighbour
4. Shrinking the qubit compiler range below 16
5. Numerical c estimates

Every ~15–20 minutes the auditor pulls `main`, lists new claims, and sends parallel skeptic agents
(independent numerics, counterexample search, proof-gap reading) at each one. The auditor never edits the
other threads' files; all findings live here.

Verdicts: **broken** (counterexample or error that defeats the claim as stated), **gap** (claim not
established by the evidence given; a missing step, untested assumption or overstated tag), **survives**
(the attack found nothing; this is not a proof), **pending** (attack in progress).

## Ledger

| # | Thread | Claim (as tagged by its author) | File @ commit | Verdict | Evidence |
|---|---|---|---|---|---|
| 1 | d8 RG | Literature table: Porta–Scola–Singh applies to the d=8 logical model | `d8_rg_matching_20261211/literature/README.md` @ b6372ec9 | gap | Thm 2.6 is adiabatic linear response; its threshold depends on a=\|θ\|/η and →0 as a grows (Rem. 2.7(ii)), so not uniform in IR scale. [sweep1/d8d4.md](sweep1/d8d4.md) |
| 2 | d8 RG | "γ(n)>0 by compactness, small parameter ε=t²" | same | gap | At χ=0, h(−k)ᵀ=h(k) so pair-sum gap γ=O(χ)=O(βu): near-resonant at every n. At n=2 γ=1.9e-4 and a pair-tunnelling J=66.6t² meets attractive forward couplings (−68.6t², −64.6t²); first-order relevant. Effective constants 10⁴–10⁶·t², so needs t≲2e-5–4e-4. |
| 3 | d8 RG | n=2 logical model, Fermi points, velocities, quartic couplings | `numerics/model_n2.json` @ 0d4f5026 | survives (partial) | Independent rebuild of H4 to 2e-16; Fermi points ±0.4125, ±2.7179, v≈1.8e-4 reproduced. Not redone: microscopic Gram step. Note: model uses certificate controls (χ/u=1.01), not π/3. |
| 4 | d8 RG | HF scan: four Fermi points persist to t≈2e-4 | `numerics/hf_scan.*` @ 0d4f5026 | gap | HF ansatz is one-cell translation invariant, cannot see the CDW/pairing the large n₀n₁ attraction favours. One-loop "relevant iff shift<0" is first order; flow is KT-like with comparable J and forward terms. |
| 5 | order-4 | P2 = gaps ≥3; order-4 penalty only on gap 3 (q=1, 8/3) and gap 4 (q=3, 4); no 3-body or off-diagonal order-4 terms | `qubit_order4_loophole_20261211/p4probe.*` @ c6b8bfd8 | survives | Own Schur code at L=10–16 and full ED at L=9 (eigenvalue/ε⁴ {0×19, 8/3×9, 8×3} and {0×22, 4×9}). "sep 9/8" lines at L=12 are duplicate listings round the ring. Generic to first order in 25 admissible jet directions. [sweep1/order4.md](sweep1/order4.md) |
| 6 | order-4 | "Enlarging P4 = tuning that one penalty to zero, giving P4 = P_{not1,2} on both branches" | same | gap, evidence against | The only single admissible knob is q itself: V3=(2/3)(q−3)², V4=(q−1)², different roots, so it trades one penalty for the other. Nonlinear least squares at fixed q stalls (cost 2.56, order-2 broken by 0.089, couplings run to 10³) or closes the order-2 gap. Local search, not a no-go. Needs an explicit jet and an order-5/6 check. |
| 7 | d=4 | Classical d=4 faces: 27007 labelled, 1247 up to S4 | `d4_nn_unbounded_20261211/nogo/faces4.*` @ a0e96bf3 | survives | Their own adversary reproduced it; frustrated incompatible rings still unhandled. |
| 8 | d=4 | (intended no-go) classical d=4 starting points cannot carry growing label sets | `nogo/` @ a0e96bf3 | broken as worded | Face {00,01,10,11,02,20,12,21} is strongly connected, entropy≈1.005: binary payload between one-site walls "2" carries all 2ⁿ words with 3 states (65 such faces). A no-go must target wall-spacing selection, exchange or locking. Also non-diagonal frustration-free projectors (rank 1–4) have exponential ground counts (rank 4: exactly 2^L) outside the class. [sweep1/d8d4.md](sweep1/d8d4.md) |
| 9 | d=4 | `edscan.py` Casimir c calibration (two_xx, xx_spec) | `numerics/data/ed/*` @ 1f1959ea | broken | Pairs consecutive sizes incl. odd-L degenerate rings: two_xx gives c=−38, −31, 1e15; even-only gives 2.09–2.16. Velocity from slowest mode: two_xx_v03 reads 4.6 (true 2). xx_spec ran a stale charge sector (c=23–54; rerun 1.06). Gapped ladder reads 0.4–0.6. [sweep1/cnum.md](sweep1/cnum.md) |
| 10 | d=4 | SU(4) ED calibration | `numerics/data/ed/su4.log` @ 1f1959ea | broken | L=12 run only did k=0 (E0=−9.372); ground state is at k=π, E0=−10.110984. With it c·v=4.96 vs exact 4.71. |
| 11 | c numerics | `cfit.py` open/ring/iDMRG estimators | `c_numerics_20261211/pipeline/cfit.py` @ 790d5d7e | survives with gaps | XX 0.990±0.11, two XX (v ratio 20) 1.98±0.08, Ising 0.505±0.010, rings 1.000–1.003. Fails with close Fermi points (k=0.2, 0.25, true 3): 0.72±0.26 at L=64 (8.7σ), 8.4±8 at L=128; the oscillation detector picks sidelobes. chiral_n11 (min separation 0.032) is in this regime. Quote sys error only; single-cut c_doubling 8% high. Casimir fit gives Σc_a v_a only. |
| 12 | c numerics | Free entropy of wall member n=2 at N=4096 | `effective_d8/data/free_wall_n2_N4096.json` @ bba5ded1 | broken as evidence for c | Recomputed exactly. IR is c=2 (4 Fermi points, \|v\|=1.13e-6) but windowed c reads 4.4→2.8 with a false plateau ≈4 at l≈15–40. Cause: avoided crossing at k=±π/2, gap 1.7e-3, ξ≈2300 cells > N/2. At N=262144: 3.37 (l=512), 2.31 (2048), 2.04 (4096). Likely worse at larger n. |
| 13 | range | Linear necessary condition: no d=7 codeword compiler at range ≤8 (class C_inv) | `qubit_range_shrink_20261211/lowerbound/` @ 1c9c5544 | survives; scope under-stated | Independent ring solver agrees on 13 word sets; exhaustive exact branch-and-bound (no solver timeouts); max d 4 at r=7, 6 at r=8 reproduced; 4 certificates checked by own code. Unstated: plain basis encoding, exact invariant sector, positive-measure bond set (says nothing for sparse families), large rings. r=9 log incomplete. [sweep1/range.md](sweep1/range.md) |
| 14 | range | SYNC designs: d=7 at r=9 (l=6), d=8 at r=10 (l=7, l=6) | `lowerbound/search_sync*`, `sync_upper.py` @ 1c9c5544 | d=7/l=7: gap; d=8 l=6: broken | d=7 r=9: legal sector = 6 parent copies to 3.5e-13 at L=18, illegal ≥ E0+K+2.41 (one seed, K=0.5); gates overlap (density 0.25>1/6) so the range-3 gap proof does not apply. d=8 l=6 not locally recognizable at range 10: 24976 locally legal vs 24576 legal strings at L=24. |
| 15 | range | codes/ SAT minimal-gate frame search | `codes/` @ 106fe79b | survives for the searched family only | "Minimal gate WLOG" does not cover CONS (harmless for d=7 r=12: 0/411 frames pass the rest). 206 frames excluded by r≥2l, which the r=9 SYNC design violates; not a lower bound. |

## Sweeps

* **Sweep 1** (04:21–04:58 UTC): four skeptic agents (Claude Opus 5.5), one per target group, own code only. Reports and scripts in [sweep1/](sweep1/).
