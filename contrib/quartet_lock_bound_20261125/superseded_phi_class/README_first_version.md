# The quartet cannot lock at the phase-1.53 bond

Date 2026-11-25. Claude Opus 5.5, in a session with Jonah Kudler-Flam. Not independently reviewed by a human.

## Claim

At the collaborator's phase-1.53 bond (p153c, and its n = 3/16 twin p153_n316), the charge-four quartet
O₄ ~ cos(2√2 θ_c − q₄x) cannot lock. It is the one relevant operator that could gap a mode there.
Locking would need a locking length below 273 sites. The same coupling on the symmetric line, where it is
resonant, has a locking length of at least 1800 sites with no extrapolation, and of at least 3100 sites by
interpolation. The two-component liquid is then the infrared fixed point, with c = 2.
[physics level: an exact sine-Gordon threshold, existing qubit-chain data and a calibration in the right class]

## The argument

1. **Threshold** [derived, [THRESHOLD.md](THRESHOLD.md)]. A cosine of dimension x whose operator carries momentum q locks only if

   q < q_c = 2 x M,   (1)

   with M the soliton mass (inverse sites) of the same cosine at q = 0. Equivalently, the locking length
   ξ_lock = 1/M must be below 2x/q. Checked on free fermions (x = 1) and in Luttinger normalization.
2. **Inputs** [numerical, existing data].
   - x₄ = 2η_pair: 1.27 to 1.29 on the qubit chain (C193b, L = 256), 1.24 in the effective model (REPORT §9.162).
   - q₄ = 2(Q − π) at φ = 1.53: 0.0144 and 0.0150 in the effective model at L = 256 and 128 (REPORT §9.162 and
     §9.166, momentum systematic ±0.002 on Q). On the qubit chain 0.025, 0.022 and 0.0186 at L = 64, 128 and 256
     (`codex/work_C193/ckpt_meas/analysis.txt`, both parity sectors to 1e-4), approaching 0.015 as 1/L, and
     0.0166 at L = 512 ([dressed modes](../qubit_finite_density_modes_20261118/README.md)).
   - Worst case q₄ ≥ 0.0104, x₄ ≤ 1.29, and 10% for charge–pseudospin mixing: locking needs ξ_lock < 273.
3. **Bound on ξ_lock** [numerical, calibrated]. On the symmetric line Q = π exactly, so the quartet is
   resonant. c_two(256 → 512) on that line reads 1.971, 1.983 and 1.993 at W = 1, 6 and 12 (χ = 2048, lower
   bounds, REPORT §9.203). The detuned phase-1.53 bond reads 1.939, 1.954 and 1.965, and the exact c = 2 control
   reads 2.01, 1.95 and 1.97. Against a generous unlocked reference of 2.05 (the chain read 2.03 from 128 to
   256 and falls with L), a locking-induced deficit is at most 0.079, 0.067 and 0.057. A gapped mode of
   soliton mass M lowers c_two(256 → 512) (W = 6) by:

   | ξ_lock = 1/M (sites) | 241 | 471 | 925 | 1805 | 3539 |
   |---|---|---|---|---|---|
   | XXZ + staggered field, x = 1.281 | 0.855 | 0.630 | 0.354 | 0.161 | 0.065 |
   | free Dirac fermion, x = 1 | 0.882 | 0.486 | 0.171 | 0.049 | 0.013 |

   The XXZ row is the sine-Gordon model at the measured x₄. The ξ are from the soliton-mass law with the fitted
   exponent 1.36; the field-theory exponent 1.39 gives 3 to 7% larger ξ. The deficit falls monotonically, so a
   deficit at most 0.079 needs ξ_lock ≥ 1805 with no extrapolation, and ≥ 3068 to 3798 by interpolation over the
   three windows and two exponents. Free fermions fall faster and alone would give ≥ 1406.
4. **Result.** ξ_lock ≥ 1805 against the 273 needed, a margin of 6.6 at the least and 11 to 14 by
   interpolation. The quartet coupling at φ = 1.53 could exceed its symmetric-line value by a factor
   (margin)^(2 − x₄), 3.8 at the least and 5.6 to 6.5 by interpolation, before it locked.
5. **Nothing else locks.** Backscattering has dimension 2.9 (K_s > 1) and also carries momentum off the line.
   The pair sources have dimension 0.32 to 0.65 but sit at momenta near π and ±0.47. That is several times
   their thresholds even at a bare coupling of 0.03 t₂, and locking by them would show as c ≈ 1 at every size
   studied. Mixed vertices have dimension above 2 (REPORT §9.162).

## Assumptions

- The liquid before locking is the two-boson theory of REPORT §9.161 and §9.162, with x₄ = 2η_pair (the pair is
  the charge vertex).
- The quartet coupling changes by less than the factor in item 4 between φ = π/2 and 1.53 (Δφ = 0.041). No
  symmetry ties it to zero on the line ([AMPLITUDES](../v4_locking_operators_20261118/AMPLITUDES.md)).
- The measured q₄ is the infrared mismatch. It is flat in L in the effective model and approaches its value
  as 1/L on the qubit chain.
- The entropy deficit of the chain's charge mode is that of one sine-Gordon mode with the same x and soliton mass.

Not covered: the symmetric-line bonds themselves, where the quartet is resonant and relevant and the data say
only that it cannot lock within about 1800 sites; and the four-term chain of REPORT §9.213.

## Checks

- Soliton masses from ⟨S⁻S⁺⟩ ∝ K₀(Mr) are independent of the fit window to 1 to 2%. M ∝ h^1.36 for h ≤ 0.1
  (local exponents 1.356, 1.365, 1.363), against 1.391 in field theory. Both exponents are carried through.
- All XXZ entropies are converged to about 1e-5 in S̄₆ at χ = 160 (discarded weight ≤ 3e-9). The massless L = 512
  baseline moves by 6e-4 to χ = 224, which changes c_two by 0.005 and the deficits by at most that.
- Free fermions are exact (correlation matrix).
- Two L = 256 and 512 runs hit a LAPACK gesdd non-convergence and were rerun with a new seed, with a gesvd
  fallback in `lib/z2dmrg.py`. That fallback is the only change from `codex/work_C195/z2dmrg.py`.

## Files

- [THRESHOLD.md](THRESHOLD.md): derivation and checks of (1).
- `ff_calib.py`, `ff_calib_W.py`: free-fermion deficit tables (exact, seconds).
- `xxz_calib.py`: XXZ chain with Δ = −0.338 (K = 1.281) and a staggered field, by DMRG with `lib/z2dmrg.py`.
  `corr L h chi out` gives the soliton mass; `run L h chi out` gives the entropies (about 1 to 1.5 h per L = 512
  run on one core).
- `fit_mass.py`: the mass law. `decide.py`: the whole inequality with every input; its output is `decide_output.txt`.
- `xxz_out/`: all run outputs (JSON).
