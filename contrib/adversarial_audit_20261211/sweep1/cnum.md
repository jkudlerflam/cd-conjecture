# Adversarial audit: c-numerics tools (2026-12-11)

**Summary:** cfit.py's estimators are unbiased within their quoted sys on simple controls. Two real problems were found. (1) The effective_d8 free_wall_n2 N=4096 entropy data does not reach the IR: c_eff ≈ 4 → 2.8 drifts with l, while the true asymptote c = 2 only shows at l ≳ 4000 cells (> N/2). (2) The d4 edscan "c_cas" calibration logs are invalid as run. Odd/even size pairs give c = −38 or 1e15. Dividing by v_min gives c = 4.5 for the two_xx_v03 model, whose true c is 2. The su4 L=12 run is in the wrong momentum sector, and the xx_spec data is in the wrong charge sector.

Scripts: /tmp/audit/cnum/t*.py (my outputs: wall_big.out, su4_L12.log/json, xx_spec_rerun.json). Python deps installed: python-flint, mpmath, sympy, scipy, numba. No repo file was edited. Bytecode caches that my imports created in the repo were deleted.

## (a) contrib/c_numerics_20261211

### pipeline/cfit.py c_open / c_ring (Calabrese–Cardy battery): **survives, with gaps**
Controls (t1_cfit.py, t2_poly.py, t8_ring_cas.py) give c = value ± stat ± sys:
* XX open, half filling: 0.962±0.23 (L=64), 0.980±0.16 (128), 0.990±0.11 (256). kF=0.3π: 0.990±0.04 (L=256).
* Two decoupled XX, kF = 0.3π and 0.7π, hoppings 1 and 0.05: 1.947±0.39 (L=64), 1.980±0.08 (L=256), true 2.
* Ising open (Majorana): 0.519±0.019 (L=64), 0.505±0.010 (L=256), true 0.5.
* Rings (XX, kF = π/2 and 0.3π): 1.000–1.003 ± 0.01–0.02.
* Three Fermi pairs at k = 0.4, 1.2, 2.5: 2.81±0.40 (L=128), 2.95±0.07 (L=512).

Small systematic bias on these controls: about 1–4% low for free fermions and 1–4% high for Ising, always inside sys. The "stat" error is meaningless for deterministic data (1e-4, 300× smaller than the bias), so quote only sys or the combined error.

**Gap: close Fermi points.** Pairs at k = 0.2 and 0.25 plus 2.5 (true c=3, velocity ratio 1 : 0.002) give:

| L | c | true |
|---|---|---|
| 64 | 0.72 ± 0.26 | 3 (−8.7σ, overconfident) |
| 128 | 8.36 ± 8.0 | 3 |
| 256 | 3.18 ± 7.9 | 3 |
| 512 | 2.95 ± 0.80 | 3 |

The window fits explode (−10 to +16) because of the beat at 2Δk = 0.1. detect_osc_freqs found q = 0.076, 0.203 instead of 0.4 and 0.5. Even on the well-separated case it misses one of the three 2kF frequencies, and its second pick is a sidelobe of the first (0.799 and 0.826; the exclusion width 4π/len(x) is too narrow). The chiral_n11 member has min Fermi separation 0.032, so it is in exactly this regime.

### cfit c_block_infinite (exact Toeplitz): **survives**
XX gives 1.0000. For the close-pair three-pair case, local slopes are non-monotone (2.40 → 3.24 → 3.09) and c = 3.18 ± 0.10 (1.8σ high).

### cfit c_doubling (single cut): **gap**
XX half filling gives 1.079, 1.041, 1.021, 1.010 for L = 64 to 512 (8% high at L=64). c_doubling_avg gives 0.985 to 0.997. Prefer the averaged form. The incommensurate-kF run did not finish within its timeout.

### cfit casimir_fit: **survives as an A = Σ c_a v_a estimator; dangerous downstream**
Two XX rings, L = 30 to 102 with L = 4m+2, velocities (2, 0.6) and (2, 0.1): A = 2.6000 and 2.1000, exact. A/v_min = 4.33 and 21.0; A/v_max = 1.30 and 1.05. The true c is 2 in both. tower_velocities correctly separates (0.600, 2.000) and (0.100, 2.000). The docstrings warn about this correctly. It is not yet wired into any c number.

### effective_d8 free.py / data/free_wall_n2_N4096.json: **broken as evidence for c (IR not reached)**
* I reproduced their S(l) independently (t5_wall_ent.py, t7_wall_big.py): S(8) = 4.458164 and S(128) = 8.139972, identical to the JSON.
* bands.py gives 4 Fermi points with |v| = 1.13e-6, so the IR is c = F = 2 and the coefficient should be F/3 = 0.667.
* The stored c_window is 4.44 (l=3), 4.02 (l=15), 3.94 (l=40), 3.70 (l=137), 3.16 (l=365), 2.80 (l=597). That is a monotone drift with no plateau at 2. Near l ≈ 15–40 it looks like a spurious plateau at c ≈ 4.
* Cause (t4_wall.py): h(k) has a second, wide band (−2cos k) with an avoided crossing at k = ±π/2. The gap there is 2 × 8.6e-4, so ξ ≈ v/Δ ≈ 2/8.6e-4 ≈ 2300 cells and the k-width is about 4e-4. The N=4096 k-grid spacing 2π/N = 1.5e-3 does not resolve this, and ξ > N/2.
* Effectively infinite system (N = 262144): local c = 4.10 (l=16), 3.37 (l=512), 2.84 (l=1024), 2.31 (l=2048), 2.04 (l=4096). The asymptote c = 2 appears only for l ≳ 4000.
* The small IR velocities (1e-6) are not the issue for entropy. This hidden massive mode is.
* The control_F2 run (decoupled nearest-neighbour chains, exactly 2.000) has no such avoided crossing, so it does not test this failure mode.
* Expect the same or worse at larger n: the velocities fall to 1e-13 … 1e-57 and there will be more avoided crossings. Each member needs l ≫ ξ_max computed from the band gaps, and N ≫ 2π/δk.

### members.py / bands.py / extract_h4.py: **not yet checkable** (no c claims)
bands.py's Fermi points and velocities for wall_n2 agree with my numerical eigen-solve.

## (b) contrib/d4_nn_unbounded_20261211/numerics

### ed.py (momentum/U(1) sector ED): **survives**
ising2 E0(L = 6..10) matches the exact antiperiodic TFIM sum to 1e-13. The su4 L=12 k=π sector reproduced (E0 = −10.110984).

### edscan.py c_cas as run by run_calib_ed.sh: **broken**
Re-analysis of their JSONs is in t6_reanalyse.py.
1. **Odd/even size pairs.** period=1 is the default and the script never sets it, so consecutive L are paired. Odd L at half filling is degenerate (deg = 14–15, v ≈ 1e-14). The logged c_cas values for two_xx are 1.3e15, −30.7, 4.8e15 and −38.0. With period=2 or 4 (L = 6, 8, 10), two_xx gives c = 2.16, 2.09 and 2.12 (true 2). The ~6% high bias comes from the unextrapolated v(L) = 1.967 and from 1/L² terms.
2. **v_min bias.** v is the lowest level at k0 ± 2π/L, which is the slowest mode. For two_xx_v03 (velocities 2 and 0.6, true c = 2), cv = 2.68–2.73 is correct as A, but c_cas = 4.68, 4.54, 4.60. That is c inflated by roughly Σv/v_min. The same failure will hit any candidate with unequal velocities. Use per-mode velocities (cfit.tower_velocities) and solve Σ c_a v_a, or use entanglement.
3. **xx_spec in the wrong sector.** The stored JSON/log has Q ∈ {7, 8, 9} at L=8, which corresponds to charges [0,1,1,2], not the [0,0,1,1] now in models.py. That sector forces spectator flips, giving c_cas = 7.6, 23, 34, 54. Rerun with the current models.py (L = 6, 8, 10, period 4): c_cas = 1.062 (true 1) and v = 1.967. The stored data is stale and must be regenerated.
4. **Gapped control does not show c = 0.** The ladder (true c = 0) gives c_cas = 0.64, 0.39, 0.51 at L ≤ 10 (period 2/4). ξ ~ L at these sizes, so Lgap should be reported alongside c_cas.

### data/ed/su4.log: **broken (wrong ground state); otherwise not yet checkable**
* The L=12 run computed only the k=0 sector (E0 = −9.37167, e = −0.781). My rerun finds the true ground state at k = π: E0 = −10.110984, e = −0.842582, gap to k=π/2 is 0.61. This is consistent with k0 = π(N−1)L/N for SU(N).
* Any Casimir number from the logged L=12 is garbage: (8, 12) gives cv = 18.5.
* With the correct E0: cv = 4.96, against exact 3·π/2 = 4.71, so c ≈ 3.16 with exact v (5% high, consistent with SU(4)_1 log corrections). There is no velocity at L=12 because sectors 5 and 7 were not computed. edscan needs a full momentum scan, or k0 ± 1 around the true k0.

### data/fes/su4.log + fes.py/dmrg.py: **not yet checkable**
* Only χ = 16 and 32 are present. The slope between them gives c = 6·0.2920/ln(4.151/2.483) = 3.41 (true 3).
* e(χ=32) = −0.8211, still above e∞ ≈ −0.8251.
* Two points cannot be fit, and cell=2 for an SU(4) chain with 4-site correlations is a possible frustration that should be tested with cell=4.
* TeNPy is not installed here, so I did not rerun it.

### dmrg.py cc_fit_obc: **gap (by inspection)**
It uses only a (−1)^l oscillation, so it will be biased for incommensurate fillings. Compare cfit's multi-q fit, which itself only partly handles incommensurate fillings.
