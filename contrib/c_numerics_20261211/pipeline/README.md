# pipeline/ — calibrated central-charge estimators (`cfit.py`)

2026-12-11. Sal Pace (salpace) with Claude Opus 5.5 (pipeline agent). Status: **[numerical] calibration, WIP**
(adversarial pass not yet recorded). Tags: [exact] = analytic identity or exact free-fermion computation to machine
precision; [numerical] = finite-size / DMRG data; [recalled] = standard result quoted from memory.

## API (`import cfit as cf`, numpy + scipy only)

| function | what it returns |
|---|---|
| `c_open(S, L, x)` | open-chain Calabrese–Cardy battery: windows {0, .1, .2, .3} × methods {`evenodd` (mean of even-x and odd-x fits), `smooth` (3-point average), `osc` (oscillating terms cos/sin(qx)/chord, q auto-detected from the residual periodogram or passed as `osc_q`)}. `CEstimate(value=median, stat=median fit stderr, sys=half 16–84 % spread)`; `.details` lists every combo. |
| `open_fit(S, L, x, window, method)` | a single fit. |
| `c_ring(S, L, x)` / `ring_fit` | same with S = (c/3) log[(L/π) sin(πx/L)]. |
| `c_doubling(S_L(L/2), S_{L/2}(L/4))` | 6ΔS/log 2 (single cut). |
| `c_doubling_avg(S_L, x_L, L, S_h, x_h)` | doubling averaged over the central half of the cuts — **use this one**. |
| `extrapolate_c(Ls, cs)` | L→∞ with 1/L and 1/log L drift laws; band contains both and the largest-L value. |
| `c_fes(S, xi)` | iDMRG finite-entanglement scaling S = (c/6) log ξ, sys from dropping smallest-χ points. Average S over the bonds of the unit cell first. |
| `c_block_infinite`, `local_slope` | infinite-chain block S = (c/3) log ℓ; local slopes. |
| `casimir_fit(L, E0, bc)` | **Casimir amplitude A = Σ_a c_a v_a**, not c. PBC: E0 = eL − πA/(6L); OBC: E0 = eL + f − πA/(24L); extra 1/L^p terms, sys from size windows. |
| `velocity_from_gaps(L, dE, q)` | v = ΔE/q with 1/L² extrapolation. |
| `tower_velocities(L, E, E0)` | distinct velocities (with multiplicities) in the momentum-2π/L tower. |
| `ff_hopping_matrix`, `ff_ground_correlation`, `ff_entropy`, `ff_profile` | Peschel free-fermion entropies for any multi-orbital finite-range hopping model, open/periodic/antiperiodic. |
| `ff_ring_block_entropies`, `ff_infinite_block` | one-band rings (Toeplitz) and infinite chains with a Fermi sea given as k-intervals (ℓ up to ~10⁴). |
| `poly_band_blocks(kF)` | one-band dispersion ∏_j(cos k − cos k_j): exactly F = len(kF) Fermi pairs, with its velocities. |

Scripts: `calib_ff.py` (free fermions, parts casimir/hybrid/generic/resolution/polyopen), `calib_dmrg.py` (tenpy
1.1.1: XXZ, SU(3) ULS, two decoupled XX chains, iDMRG), `analyze.py` (applies cfit to the DMRG data). Data and logs in
`data/` (all < 1 MB). Every run used OMP/OPENBLAS/MKL_NUM_THREADS=1. The machine was ~3× oversubscribed, so the DMRG
part is smaller than planned (see "Failed / incomplete").

## Calibration table

c = value ± stat ± sys as returned by the estimator; "bias" = value − true c. All [numerical] unless tagged.

### Free fermions, generic Fermi seas, F = 1..6 pairs (`poly_band_blocks`, velocity ratios up to 2.4) [exact data]

| F | L | open `c_open` | `c_doubling` (1 cut) | `c_doubling_avg` | ring `c_ring` (L+1 sites) |
|---|---|---|---|---|---|
| 1 | 64 | 0.953 ± 0.012 ± 0.031 | 0.62 | 0.976 | 1.003 ± 0.000 ± 0.011 |
| 1 | 256 | 0.991 ± 0.002 ± 0.012 | 0.96 | 0.983 | 1.000 ± 0.000 ± 0.001 |
| 1 | 1024 | 0.997 ± 0.002 ± 0.013 | — | 0.998 | 1.000 ± 0.000 ± 0.001 |
| 2 | 64 | 1.81 ± 0.09 ± 0.13 | 2.17 | 1.94 | 2.028 ± 0.004 ± 0.072 |
| 2 | 256 | 1.962 ± 0.013 ± 0.046 | 2.16 | 1.99 | 2.001 ± 0.000 ± 0.012 |
| 2 | 1024 | 1.987 ± 0.008 ± 0.020 | — | 1.99 | 2.000 ± 0.000 ± 0.007 |
| 3 | 64 | 2.96 ± 0.14 ± 0.12 | 3.82 | 2.97 | 3.09 ± 0.01 ± 0.16 |
| 3 | 256 | 2.895 ± 0.023 ± 0.033 | 3.23 | 2.97 | 3.005 ± 0.001 ± 0.075 |
| 3 | 1024 | 2.977 ± 0.012 ± 0.028 | — | 3.01 | 3.000 ± 0.000 ± 0.013 |
| 4 | 256 | 3.77 ± 0.04 ± 0.07 | 4.41 | 3.95 | 4.012 ± 0.001 ± 0.114 |
| 4 | 1024 | 3.98 ± 0.02 ± 0.10 | — | 4.03 | 4.000 ± 0.000 ± 0.020 |
| 5 | 256 | 4.67 ± 0.05 ± 0.10 | 4.56 | 4.85 | 5.022 ± 0.002 ± 0.144 |
| 5 | 1024 | 4.98 ± 0.03 ± 0.21 | — | 4.96 | 5.001 ± 0.000 ± 0.028 |
| 6 | 256 | 5.60 ± 0.07 ± 0.15 | 5.21 | 5.72 | 6.03 ± 0.00 ± 0.17 |
| 6 | 512 | 5.79 ± 0.03 ± 0.07 | 6.49 | 5.95 | 6.006 ± 0.000 ± 0.070 |

Full rows (L = 32..1024) in `data/ff_log2.txt`, `data/ff_generic.json`.

Findings [numerical]:
* **Ring entropy is the best estimator** for multi-pair systems: |bias| ≤ 0.03 when L·δk_min ≳ 50 (L ≥ 512 for generic random seas; the adversary found +0.07 and +0.10 at L = 257 for F = 3, 6 with Fermi points 0.16 apart) up to F = 6; small rings
  overestimate (F = 6, L = 65: 6.67). Its quoted sys is conservative (≥ |bias|) for L ≥ 128.
* **Open-chain fits are biased low** with incommensurate Fermi points and the bias grows with F: −0.05 (F=1, L=64),
  −0.10 (F=3, L=256), −0.4 (F=6, L=256), still −0.2 at F = 6, L = 512. The quoted sys does **not** cover this bias
  for F ≥ 3 at L ≤ 512: treat open-chain c from multi-pair systems as a lower bound with a ~5–7 % deficit at
  L ≈ 256–512, or extrapolate in L.
* The **single-cut doubling estimator is unreliable** (scatter ±0.5 for F ≥ 2: it samples the incommensurate
  Friedel oscillation at one point). The window-averaged `c_doubling_avg` is within 0.05 for F ≤ 3, L ≥ 64.

### Velocities differing by 10–100 (two hybridized orbitals, t_B/t_A = r, ring) [exact data]

| r | v_slow / v_fast | ring c at L = 34 | L = 130 | L = 514 |
|---|---|---|---|---|
| 1 | 0.82 | 2.015 ± 0.001 ± 0.054 | 2.001 ± 0.030 | 2.000 ± 0.021 |
| 0.1 | 0.090 | 2.040 ± 0.002 ± 0.060 | 2.005 ± 0.082 | 2.000 ± 0.024 |
| 0.01 | 0.0090 | 2.015 ± 0.001 ± 0.054 | 2.002 ± 0.035 | 2.003 ± 0.023 |

Entropy counts a 100×-slower band from L = 34 on. [exact] reason: the ground state of a quadratic Hamiltonian is
the Fermi sea projector, so entanglement depends only on the occupied set in k-space and the Bloch vectors, never
on the band velocities. A small velocity hurts entropy estimators only when it comes with a small k-space feature
(next section). In interacting models a slow mode also hurts through convergence (DMRG ladder test below).

### Fermi points close together: the resolution length (infinite chain, exact Toeplitz, ℓ ≤ 2048)

Fermi seas with one feature of k-size δ added to a c_short = 1 or 2 background (true c = 3): a narrow pocket
(Fermi points 1.5, 1.5+δ), a narrow hole (1.0, 1.0+δ), a pocket at k = 0 of width δ (v ≈ δ·(band scale): the
slow-velocity case). c_eff(ℓ) = 3[S(2ℓ) − S(ℓ)]/log 2, δ = 0.3, 0.1, 0.03, 0.01 (`data/ff_resolution.json`).

| sea | ℓδ at half-count | max overshoot (at ℓδ ≈ 2–3) | ℓδ for \|c_eff − 3\| < 0.1 | < 0.03 |
|---|---|---|---|---|
| narrow pocket | 0.2–0.3 | +0.25 | 6–8 | 10–16 |
| narrow hole | 0.15–0.3 | +0.25 (+0.5 at δ=0.3) | 6–10 | 10–14 |
| k = 0 pocket | ≈ 0.3 | +0.13 | ≈ 4 | 8–12 |

The curves collapse in ℓδ [numerical]. Finite rings (narrow pocket, L+1 sites, `c_ring`): Lδ = 3.2 → 3.30;
Lδ = 13 → 3.30; Lδ = 26 → 3.18; Lδ = 51 → 3.03; Lδ = 154 → 3.005. Open chains of the same model are poor
(scatter ±1 until Lδ ≈ 100; L=512, δ=0.3: 2.97 ± 0.06 ± 0.09).

### **Rule of thumb** [numerical, free fermions]

> A pair of Fermi points separated by δk (or a pocket of width δk) is **not counted** (contributes ≈ 0) for
> ℓ·δk ≲ 0.1, half-counted at ℓ·δk ≈ 0.3, **over-counted by up to +0.25 per feature** near ℓ·δk ≈ 2–3, and counted
> to 0.1 only for ℓ·δk ≳ 8 (0.03 for ℓ·δk ≳ 15). Here ℓ is the block length in an infinite chain (iDMRG: ℓ → ξ_χ);
> for a ring fit at size L use L·δk ≳ 50 for ±0.03; for open chains require L·δk ≳ 100 and still expect ±0.1–0.3.
> If the slow mode is the bottom of a band of hopping t, δk ≈ v_slow/t, so the condition is
> **L ≳ 50 t / v_slow** (ring) — e.g. v_slow/v_fast = 1/100 needs L ≳ 5000 sites, beyond DMRG. A slow velocity from
> a *narrow band* with an O(1) Fermi momentum costs nothing in the entropy [exact], but it does in the Casimir term
> and in DMRG convergence.

The overshoot means a non-monotone c(L) near the crossover is *expected*, not evidence of a larger c.

### Casimir amplitude and tower [exact data unless noted]

| model | Casimir A (PBC rings) | Σ v | tower velocities (multiplicity) |
|---|---|---|---|
| F=1, k_F = π/2, closed shells L = 2 mod 4 | 1.0000 ± 0.0019 | 1.000 | 1.000 (2) |
| F=2, generic k_F, L = 40..1024 | −1.2 ± 0.4 ± 0.9 | 1.835 | 0.761 (2), 1.071 (2) |
| F=3, generic k_F | 1.4 ± 0.4 ± 1.5 | 1.947 | 0.429, 0.502, 1.014 (2 each) |
| hybrid r=0.01 (L = 34..514) | 2.05 ± 0.02 | 1.878 | — |

* With all Fermi points commensurate (closed shells), A = Σ_a v_a exactly; c follows only after dividing by a known
  common v. With incommensurate Fermi momenta, E0(L) has O(1/L) shell oscillations and **the Casimir fit is
  meaningless** (sign wrong for F = 2). The tower at momentum 2π/L resolves each velocity exactly (to O(1/L)), and
  c = A/v only when all tower velocities coincide.
* XXZ open chains (DMRG), A/v with the Bethe velocity v = (π/2) sin γ/γ [recalled]: Δ=0 0.915 ± 0.010,
  Δ=0.5 0.840 ± 0.015, Δ=1 0.743 ± 0.015 from only four sizes L = 16..128. The exact XX energies give the same 0.915
  for those four sizes, but **0.995–1.000 with 15 sizes L = 16..128** [exact]: the OBC Casimir needs ≳ 10 sizes and
  1/L², 1/L³ terms; at Δ = 1 the log corrections make it worse.

### Interacting controls (tenpy DMRG, open chains, Sz conserved; S at every bond)

| model | L | `c_open` | `c_doubling` | `c_doubling_avg` | χ |
|---|---|---|---|---|---|
| XXZ Δ=0 (c=1) | 32 / 64 / 128 | 0.926 / 0.960 / 0.980 (± 0.015) | 1.15 / 1.08 / 1.04 | 0.989 / 0.985 / 0.989 | ≤ 320 |
| XXZ Δ=0.5 | 32 / 64 / 128 | 0.874 / 0.927 / 0.956 (± 0.02) | 1.17 / 1.11 / 1.07 | 0.959 / 0.962 / 0.974 | ≤ 320 |
| XXZ Δ=1 (log corr.) | 32 / 64 / 128 | 0.821 / 0.878 / 0.905 (± 0.02) | 1.12 / 1.07 / 1.04 | 0.911 / 0.912 / 0.925 | ≤ 320 |
| ULS SU(3) (c=2) | 12 / 18 / 24 | 1.11 / 1.34 / 1.46 (± 0.4) | 2.14 (L=24) | 1.75 (L=24) | ≤ 250 |

| iDMRG finite-entanglement scaling | χ range | c (all χ) | c (5 largest χ) | ξ_max |
|---|---|---|---|---|
| XXZ Δ=0.5 (c=1) | 8–128 | 0.995 ± 0.009 ± 0.004 | 0.982 ± 0.012 ± 0.003 | 312 |
| ULS SU(3) (c=2) | 12–192 | 1.963 ± 0.014 ± 0.016 | 1.993 ± 0.048 ± 0.011 | 39 |

* Open-chain DMRG fits approach c from below with a slow drift; the size-dependent bias at L = 128 is −2 % (XX),
  −4 % (Δ=0.5), −10 % (Δ=1, marginal). `extrapolate_c` on L = 16..128 brackets c = 1 but the band is ±0.08–0.12.
  The single-cut doubling overshoots by +4…+7 % at L = 128; the averaged doubling is the best open-chain number
  (−1 %, −3 %, −8 %).
* **iDMRG FES is the most accurate interacting estimator here** (±1–2 %), provided S is averaged over the bonds of
  the unit cell (the two bonds of the XXZ cell give 1.03 and 0.96 separately). ULS has marginal corrections: the
  local slopes scatter 1.6–2.5 at small χ, settle near 2.0 for χ ≥ 48.
* Two decoupled XX chains with J_B = 0.01 on a ladder (DMRG, χ = 160, default mixer, max_E_err 1e-11; results in
  `data/dmrg_log3.txt`), compared with the exact sum of two open XX chains [exact]: L = 16 rungs, S_mid 1.42830 vs
  1.42865, E0 error 1e-7; **L = 24 rungs, S_mid 1.5822 vs 1.5861 (−0.004) while E0 agrees to 2·10⁻⁶ (3·10⁻⁷
  relative)**. The 100×-slower chain is under-converged in the entropy although the energy looks converged — its
  energy is ~1 % of the total. Teammates running DMRG on models with a small band scale should converge on S
  (max_S_err) and compare against a run with more sweeps, not rely on the energy criterion.

## Failed / incomplete

* DMRG ULS open chains only reached L = 24 and the ladder only L = 24 rungs (J_B = 0.01) (machine load ~12 on 4 cores); the planned
  L = 96 ULS, ladder L = 64 with J_B = 0.1, 1 and ladder iDMRG were not finished. ULS open-chain c at L ≤ 24 is
  useless (1.1–1.5); use FES for SU(3)-like c = 2 systems.
* `c_open`'s sys underestimates the finite-size bias whenever the drift is monotone (all methods share it). Always
  quote a size series or `extrapolate_c`, not a single L.
* `osc` with auto-detected q is ill-conditioned for F ≥ 3 on short chains (combos with < 4 cuts per parameter are now
  refused, but outliers remain; the median protects the central value).

## Recommendations for the team

1. For c of a candidate with several modes: ring/periodic entropies if affordable, else iDMRG FES (average bonds over
   the unit cell, χ range giving ξ over a decade); open chains only as a lower bound with an L-series.
2. Compute the smallest k-space feature δk (or t/v_slow) of the mode you expect, and check L·δk (or ξ_χ·δk) against
   the rule of thumb before claiming a mode is (not) present. A c(L) that overshoots and comes back is the crossover.
3. Never convert a Casimir amplitude to c without the tower velocities; with unequal velocities report A = Σ c_a v_a.
