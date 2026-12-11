# effective_d8: the logical band model of the eight-state family, free and interacting

2026-12-11. Sal Pace (salpace), with Claude Opus 5.5 (agent "effective_d8" of the c-numerics team) doing the
computation and write-up. **Status: [numerical], with [exact] reconstructions. The team adversary has not checked it yet.**

Question: in the logical (payload-fermion) model of the eight-state family
([d8_wall_band_20261204](../../d8_wall_band_20261204/README.md)), does c grow with n, and does it survive interactions?
"c" below always means the coefficient of the interval entanglement entropy, S = (c/3) ln ℓ on rings and (c/6) ln on
open chains. For F gapless free Fermi pairs it equals F whatever the velocities are.

## Summary

1. **[exact, reproduced]** I rebuilt T, the weak fields and the chiral terms from the repository's certified scripts,
   imported unchanged. They give the certified Fermi-point counts for every member tried (Table 1):
   * walk-1/8 members n = 2, 3, 4, 5, 6, 10: 4, 6, 4, 6, 8, 12 points;
   * the n = 2 member of COEFFICIENT.md: 4 points;
   * the n = 11 nine-mode chiral member: 18 points, minimum velocity 1.4598e-41 |T00| and minimum pair-sum chord
     1.1522e-4, both equal to its certificate;
   * the n = 11, D = 64 member of bands.json: 10 points.

   I did not finish the 32-bit 15-mode member (its rebuild via audit_intervals.py is wired up but was not run to
   completion on the shared CPU).
2. **[numerical] The velocity hierarchy among Fermi points is mild. The hierarchies that matter are elsewhere.**
   * Speeds: v_min/v_max is 0.68–1 for the real members and ≈0.013 for the two n = 11 non-reciprocal members.
   * All Fermi points sit on the lowest levels of a graded band, so v_F/|T00| ≈ 10^{-6.4(n-1)}: 1e-6 at n = 2,
     4e-32 at n = 6, 1e-57 at n = 10 and 1e-39 to 1e-41 at the chiral n = 11 member.
   * **Avoided crossings.** Higher levels hybridise with the next level at near-crossings, giving massive Dirac
     fermions with correlation length ξ from 18 cells to ≥ 3100 cells (n = 10). For the chiral n = 11 member, P(k) varies strongly over
     most of the zone.
   * **Resonances.** The real walk-1/8 members are exactly resonant: their Fermi sets are reciprocal and, up to the
     1e-15 field, symmetric under k → π−k. The non-reciprocal members have pair-sum margins of 1.2e-4 to 1.4e-3.
     Resolving those margins takes N ≳ 2π/margin ≈ 5e3 to 5e4 cells.
3. **[numerical] Free model: c → F_n, with no saturation, but only beyond a crossover size N\*.** N* ≈ 4–5 ξ_max
   when only a few avoided crossings are near-critical (n = 2, 3). For n ≥ 6 there are dozens of them and N* is far
   beyond 1e3 cells. The method is the exact
   correlation matrix on rings of up to 65536 cells, with intervals of ℓ cells. The windowed slope c_eff(ℓ) starts
   near F plus the number of near-critical avoided crossings and decreases to F. Values of N* (5%):
   * n = 2 COEFFICIENT member: 79 cells;
   * walk-1/8 n = 2: 1.7e3 cells;
   * walk-1/8 n = 3: N* ≈ 3e3 cells. The slope is 8.4 at ℓ ≈ 200, 3.47 on 2000→4000, 3.04 on 4000→8000 and
     3.000 on 8000→16000;
   * walk-1/8 n = 6 (F = 4): c_eff ≈ 25 at ℓ ≈ 100, 22 at ℓ ≈ 500 and 17.9 on 640→1280;
   * walk-1/8 n = 10: c_eff = 74, 69, 65, 63, 61 and 57 on the doublings from ℓ = 10 to 640 (F = 6). There are ≥ 52
     unresolved avoided crossings on a 16384-point grid. N* ≫ 1e3 cells.
   * chiral n = 11: c_eff = 90 at ℓ = 10, 46 at ℓ = 100 and still 14.7 at ℓ ≈ 500 (F = 9). N* is beyond 1e3 cells and beyond the reach of this run.

   Open chains need about 3.5 times more (n = 2 COEFFICIENT member: N* ≈ 256 cells). **Below N\*, finite chains
   overestimate c, by an order of magnitude for the chiral member.**
4. **[exact]** I decomposed the order-g⁴ two-cell junction of the n = 2 COEFFICIENT member exactly into fermion
   monomials. Besides the connected density product 0.132 g² n_{x,0}n_{x+1,0} of COEFFICIENT.md, it contains a
   **cell-parity term W g² (n₀ + n₁ − 2n₀n₁) per cell, with W = 4.570e5 |T00|.** That is 2.5e9 v_F per unit g².
   **[heuristic]** At Hartree level with ⟨n₀⟩ = 1/2 its effect on the Fermi-surface orbital (weight 0.9997 on
   orbital 1) cancels. The fluctuation coupling −2Wg² δn₀ n₁ to the fast orbital-0 band is perturbative only for
   g ≲ 1e-4. Above g ≈ 1.5e-3 the g⁴ term exceeds the entire g² band. So the "leading quadratic band" is leading
   only for g ≲ 1e-3 in this member.
5. **[numerical] Interacting proxies (DMRG, N = 96 cells, open).** The proxy is one orbital per cell with a
   reciprocal band ε(k) ∝ ∏_a(cos k − cos k_a) at the certified members' Fermi momenta, plus a nearest-cell V in units
   of max|ε|. The estimator is calibrated on the exact free chain at the same N (Table 4).
   * **F = 2** (the walk-1/8 n = 2 momenta) is stable: c = 1.97 ± 0.09 at V = +1 and 2.06 ± 0.06 at V = −1. At V = 4 it
     becomes an insulating product state (c ≈ 0).
   * **F = 3** (the n = 3 momenta, half filling, k → π − k symmetric Fermi set) loses entanglement already at small V.
     At V = 0.25, c = 2.4 ± 0.4 (N = 96). At V = 0.5 the entropy is about 0.5 below the free chain at N = 96 (the
     V = 0 control's deficit is 0.04). An N = 192 point (1.2 ± 0.5) was withdrawn: the same script reads only
     1.33 ± 0.21 on the exact c = 3 chain at N = 192, so it carries no information and no size trend is claimed
     ([ATTACK.md](../adversary/ATTACK.md)). V = 0.25 is indistinguishable from the control. It is fully gapped at V = 1, where S saturates at 1.29. This is the umklapp /
     k_a + k_b = π channel that the real members leave open.
   * **F = 4** (the n = 6 momenta) is fully gapped at V = 1, where S saturates at 0.83.

**Verdict.**

* **Free logical model [numerical]: c = F_n with no saturation.** This is verified to 0.2% at n = 2 (two members)
  and n = 3 (ℓ up to 16000 cells). For n = 6, 10 and 11, F_n is the certified count. Finite-size numerics there are
  dominated by near-critical avoided crossings and give c_eff ≈ 22 (F = 4), 57 (F = 6) and 15 (F = 9) at ℓ ≈ 500.
  So small or moderate chains do not see c = F_n at all for n ≳ 6. They overestimate it, and the overestimate is
  larger at larger n. "c grows with n" cannot be distinguished numerically from "c_eff is inflated by the hierarchy".
* **Interactions [numerical, proxies].** The real walk-1/8 members are exactly resonant (reciprocal and k → π − k
  symmetric). For them, a nearest-cell density interaction gaps modes at modest strength: all modes at V = max|ε|
  for F = 3 and F = 4, and F = 3 flows toward c ≈ 1 already at V = max|ε|/2. F = 2 is stable at |V| = max|ε|.
  **Flag: the logical c of the real (theorem) members is not robust to generic interactions of order the active
  bandwidth. Partial gapping at F = 3 is seen.**
* **The actual microscopic interaction [exact + heuristic].** For n = 2, the g⁴ cell-parity coefficient is 2.5e9 v_F
  per unit g². The perturbative window is g ≲ 1e-4 for that member. Since v_F/|T00| ~ 10^{-6.4(n-1)} while
  interaction coefficients are not suppressed the same way (an untested extrapolation), the window presumably shrinks
  with n.
* **Nonresonant members.** These are the chiral members whose pair sums are separated. They are the ones the infrared
  argument needs, and they are out of numerical reach. Their margins (1e-4) need N ≳ 5e4 cells, and their free c_eff
  has not come down to F by ℓ ≈ 600.

## Table 1. Bands (units |T00|, cell momentum) [exact reconstruction, numerical roots at 30–860 digits]

| member | n | F (certified) | Fermi points found | v_max/|T00| | v_min/v_max | min Fermi-point separation | min pair-sum chord | ξ_max (cells) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| coef_n2 (COEFFICIENT.md: D=64, w=1/2, term. 1, u=1e-6, χ=1.01u) | 2 | 2 | 4 | 1.82e-4 | 0.970 | 0.825 | 1.92e-04 | 18 |
| wall_n2 (check_finite: D=4096, w=1/8) | 2 | 2 | 4 | 1.13e-6 | 1.000 | 1.523 | 0 (reciprocal) | 411 |
| wall_n3 | 3 | 3 | 6 | 5.24e-13 | 0.955 | 0.778 | 0 | 678 |
| wall_n4 | 4 | 2 | 4 | 2.41e-19 | 1.000 | 0.889 | 0 | 934 |
| wall_n5 | 5 | 3 | 6 | 1.06e-25 | 0.990 | 0.749 | 0 | 1077 |
| wall_n6 | 6 | 4 | 8 | 4.47e-32 | 0.933 | 0.627 | 0 | 1561 |
| wall_n10 | 10 | 6 | 12 | 1.24e-57 | 0.676 | 0.394 | 0 | ≥ 3120 (at k = ±π/2; the coarse search gave 1489) |
| bands_n11_D64 (bands.json case 0) | 11 | 5 | 10 | 1.38e-15 | 0.012 | 0.355 | 1.41e-03 | 208 |
| chiral_n11_V1 (certify_chiral, D=4^15, 1e-41) | 11 | 9 | 18 | 1.05e-39 | 0.014 | 0.032 | 1.15e-04 | ≥195* |

The normalisation is T → T/|T00| with the fields in the same units, so h(k) = e^{ik}T + e^{-ik}Tᵀ + uI + iχ(E−Eᵀ)
(walk-1/8 members: u = −e). The velocity is ∂ε/∂k per cell momentum, in |T00| units. The physical velocity is
(n+3) t¹² |T00| times this in the units of INFRARED.md.

ξ_max = max_k ‖∂P/∂k‖_F/√2 away from Fermi points: the inverse width of the sharpest avoided crossing in the
occupied projector, found by a 1500-point grid plus golden-section refinement. *For chiral_n11, P(k) jumps by ≳0.1
at 418 of 8192 grid steps (median 2e-3), so the projector is rough across the zone and 195 is only the largest
refined peak. Its entanglement (Table 2) shows that the effective length is much larger.

The precision was checked for chiral_n11: the entropies at dps 80 and dps 140 agree to 1e-4. Filling changes only
at the 18 certified points.

## Table 2. Free model: c_eff(ℓ) of an interval of ℓ cells in a large ring [numerical]

c_eff(ℓ) is 3 × the least-squares slope of S against ln chord over [ℓ, 2ℓ]. The calibration is F decoupled
nearest-neighbour chains with the same k_F: their estimator error is below 0.01 for ℓ ≥ 15 and below 0.001 for ℓ ≥ 50.

| member | F | ring N | c_eff at ℓ=10 | 30 | 100 | 300 | 1000 | largest ℓ | N* (within 5% of F) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| control (2 NN chains) | 2 | 32768 | 2.05 | 2.00 | 2.00 | 2.00 | – | 494 | 7 |
| coef_n2 | 2 | 32768 | 3.53 | 2.67 | 2.04 | 2.00 | – | 494 | 79 (≈4.3 ξ) |
| wall_n2 | 2 | 32768 | 4.08 | 3.97 | 3.81 | 3.31 | 2.36 | 1981: 2.06 | 1.72e3 (≈4.2 ξ) |
| wall_n10 | 6 | 16384 | 74 (10→20) | 69 (20→40) | 63 (80→160) | 61 (160→320) | – | 320→640: 57.5 | ≫ 1e3 |
| wall_n3 | 3 | 65536 | – | – | 8.4 (125→250) | 7.7 (250→500) | 6.4 (500→1000), 4.7 (1000→2000) | 3.47 (2000→4000), 3.04 (4000→8000), 3.000 (8000→16000) | ≈3e3, between 2000 and 4000 (≈4.5 ξ) |
| wall_n6 | 4 | 32768 | 28 (10→20) | 26 (40→80) | 25 (80→160) | 24 (160→320) | 22 (320→640) | 17.9 (640→1280) | ≫ 1e3 |
| chiral_n11_V1 | 9 | 8192 | 90 | 71 | 46 | 21 (300→420) | – | 420→600: 14.7 (dense) | > 1e3 (still 1.6 F at ℓ ≈ 500) |

Open chains for coef_n2 (exact diagonalisation in double precision, chord fit over the middle 60%): c_eff = 3.00, 2.88,
2.31, 2.01 and 1.99 at N = 32, 64, 128, 256 and 512 cells. N*_open ≈ 256 ≈ 14 ξ.

## Table 3. The exact g⁴ two-cell junction of the n = 2 COEFFICIENT member [exact]

`extract_h4.py` reruns `d8_microscopic_matching_20261207/coefficient_check.py`, takes its exact rational
H₄ = −(VRVRS)†R(VRVRS) on the 16 pinned two-cell words, and solves exactly for its coefficients in the
normal-ordered number-conserving monomials. The modes are (L0, L1, R0, R1) and the Jordan–Wigner convention
was checked against `quadratic_transfer`. Coefficients are in |T00| units and multiply g² relative to the band
(file `h4_n2.json`):

| term | coefficient |
|---|---:|
| 1 (scalar) | −9.4547e9 |
| n_{R0}, n_{R1} | +457047.233, +457054.601 |
| n_{R0} n_{R1} | −914065.156 |
| n_{L0} | −0.0640 |
| c†_{L0}c_{R0} + h.c. | −0.1489 |
| c†_{R0}c_{R1} + h.c. | −0.0887 |
| n_{L0} n_{R0} | +0.1321 (the connected 7.2486e-21 of COEFFICIENT.md, divided by |T00|) |

No three-body term or correlated hopping appears.

## Table 4. Interacting band proxies, open chains of N = 96 cells (DMRG) [numerical]

The model is H = Σ_r t_r (c†_x c_{x+r} + h.c.) + V Σ n_x n_{x+1}. Here ε(k) = Σ t_r e^{ikr} ∝ ∏_a (cos k − cos k_a)
is normalised to max|ε| = 1, so the band spans [−1, 1] or less and the range is F cells. Each run uses the free
filling. The DMRG is tenpy 1.1.1 two-site with mixer, χ ≤ 300–400, 24 sweeps.

The estimator is Δc = 6 × slope of [S_int(x) − S_free(x)] against ln chord, averaged over four fit windows and two
smoothing widths. The error is the spread. c = F + Δc. At N = 96 the same chord fit on the exact free chain gives
1.94 for F = 2 and 2.81 for F = 3, so the calibration error is about 5%.

| F (momenta from) | V | c | trunc. err | comment |
|---|---:|---:|---:|---|
| 2 (wall_n2) | +1 | 1.97 ± 0.09 | 2e-7 | stable |
| 2 | −1 | 2.06 ± 0.06 | 3e-7 | stable |
| 2 | +4 | ≈ 0 (S < 0.1) | 1e-18 | insulating / product |
| 3 (wall_n3) | +0.25 | 2.4 ± 0.4 | 8e-6 | entropy below free by 0.1–0.25 |
| 3 | +0.5 | 2.1 ± 0.8 | 1e-6 | entropy below free by ~0.5, uniformly |
| 3 | +1 | 0.1 ± 0.2 (S saturates at 1.29) | 2e-10 | fully gapped |
| 3 | +0.5, N = 192 | withdrawn (estimator reads 1.33 ± 0.21 on the exact c = 3 control at this N) | 2e-6 | no size trend claimed |
| 4 (wall_n6) | +1 | ≈ 0 (S saturates at 0.83; Δc = −1.6 ± 2 is boundary-dominated) | 4e-10 | fully gapped |

The DMRG was validated against exact free entropies on the F = 2 chain at V = 0 and N = 48, where they agree to 6e-4.

**[negative result]** Direct DMRG on the literal two-orbital n = 2 model did not converge. On 24 cells, with χ = 200
and 40 sweeps at g = 0, the energy error was 1e-4 against level spacings of 1e-5. The fast orbital-0 band is of
order |T00| while the Fermi sea lives at v_F = 1.8e-4. The walk-1/8 members (v_F/|T00| ≤ 1e-6) and every n ≥ 3 member
are far beyond double-precision DMRG. This is why the interacting study uses the proxies above.

## Reproduction

Run from this folder with `OMP_NUM_THREADS=1`. The dependencies are python-flint 0.9, mpmath, numpy, scipy and
physics-tenpy 1.1.1, plus the repository's certified scripts, which are imported unchanged.

```sh
python3 bands.py coef wall        # Table 1 roots/velocities (~3 min); also: chiral, dyadic
python3 pairsums.py               # pair-sum margins
python3 xi.py coef wall dyadic chiral   # projector smoothness lengths (~15 min)
python3 extract_h4.py             # Table 3 (~5 s)
python3 free.py coef2 32768 30 1000; python3 free.py wall2 32768 30 4000   # Table 2 (minutes to ~1 h)
python3 cacheP.py wall3 65536 40; KMAX=1000 python3 targeted.py wall_n3_N65536 4000,8000,16000
python3 cacheP.py wall6 32768 60; KMAX=1000 python3 targeted.py wall_n6_N32768 10,20,40,80,160,320,640,1280
python3 free.py chiral11 8192 80 500; python3 chiral_large.py   # chiral n=11 (~30 min)
python3 free.py wall10 16384 90 40; python3 targeted.py wall_n10_N16384 10,20,40,80,160,320,640
python3 jumps.py data/P_wall_n10_N16384.npy; python3 xi_refine.py wall_n10_N16384 90 3   # unresolved avoided crossings
python3 free_open.py 32,64,128,256,512
python3 estimator_test.py         # free calibration of open-chain estimators
sh run_dmrg.sh; sh run_dmrg_b.sh  # Table 4 (5-15 min per point on one core)
SWEEPS=16 python3 dmrg.py band 0.5 192 400 0.388825241685,1.570796327806,2.752767414022   # ~30 min
python3 summarize.py              # tables from data/
```

Data are in `data/` (JSON). Cached projector arrays (`data/P_*.npy`) are git-ignored.
