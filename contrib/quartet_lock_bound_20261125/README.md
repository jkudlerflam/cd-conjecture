# The quartet does not lock at the phase-1.53 bond

Date 2026-11-25 to 26. Claude Opus 5.5, in a session with Jonah Kudler-Flam. Not independently reviewed by a human.
An independent agent checked the threshold and found the error in this note's first version
([below](#correction-to-the-first-version)). A second independent agent audited the final argument and found nothing
that changes the conclusion; its corrections are folded in.

## Claim

At the collaborator's phase-1.53 bond at density 3/16 (p153_n316, and its rational twin rat_n316), the charge-four
quartet O₄ ∝ cos(2√2 θ_c − q₄x) does not lock. It is the one relevant operator that could gap a mode there, so the
two-component liquid is the infrared fixed point, with c = 2.
[physics level: an exact sine-Gordon threshold, two independent measurements on the qubit chain, each calibrated
in an exact one-mode analogue]

- Locking needs a locking length below 273 sites (at zero mismatch, worst-case inputs).
- **Direct measurement.** The anomalous pair correlator is first order in the quartet coupling, and measures it at
  each bond. At the phase-1.53 bond (p153_n316, L = 128, both sectors) it puts the quartet's locking length at zero
  mismatch at 6900 to 19600 sites, 25 or more times the 273 needed. In the same units, locking would need the
  correlator ratio R4(r = 16) above 0.30, and the bond reads 0.014 to 0.028. The coupling there is 5 to 15% below the
  symmetric-line one (sym40_n316, 6200 to 16000 sites).
- **Pair exponents** (second order in the coupling, three sizes). If the coupling is the same at the two bonds,
  the symmetric-line locking length is 1922 sites or more: 1163 with the errors doubled, 670 in the least favourable
  variant (one fit range, mismatch lowered by 0.004, doubled errors). Without that assumption, locking at phase 1.53
  is excluded at the measured errors for any ratio of the two couplings. With inflated errors it needs the coupling
  at φ = 1.53 to be at least 1.2 to 2.1 times the symmetric-line value, and then the symmetric line locks too.
- The bonds at φ and π − φ are exactly equivalent (valley exchange Σ), so the magnitude of the quartet coupling is
  even in φ − π/2 and changes only at second order across Δφ = 0.041.
- With ξ ≥ 6900, locking at phase 1.53 would need an infrared mismatch below 4.1e-4. The chains measure 0.0166 or
  more at every size up to L = 512. Stacking every non-conservative factor the audit could quantify moves the
  coupling by about 2, which still leaves ξ ≥ 2500 against the 273 needed.

## The argument

1. **Threshold** [derived, [THRESHOLD.md](THRESHOLD.md)]. A cosine of dimension x whose operator carries momentum q
   locks only if

   q < q_c = 2 x M,   (1)

   with M its soliton mass in inverse sites at q = 0, so only if the locking length ξ = 1/M is below 2x/q.
2. **Inputs** [numerical, existing data]. x₄ = 2η_pair ≤ 1.29 (C193b, L = 256; 1.24 in the effective model,
   REPORT §9.162). q₄ = 2(Q − π) = 0.0144 at L = 256 in the effective model, and 0.025, 0.022 and 0.0186 at
   L = 64, 128 and 256 on the qubit chain, and 0.0166 at L = 512 (finite-window carriers). The decrease with L is slow,
   closer to logarithmic than 1/L, so the infrared value is not pinned down. With q₄ ≥ 0.0104 and 10% for
   charge–pseudospin mixing, locking needs ξ < 273. Item 8 needs much less: only q₄ ≥ 4.1e-4.
3. **The entanglement cannot decide it** [numerical]. The quartet locks θ_c, the phase conjugate to the charge.
   Number-conserving ends leave θ_c free. The qubit chain's ends break U(1) only weakly. The anomalous ratio of
   item 8 does not depend on the pair's distance from the nearest end: the connected R4 at a pair centre 36 sites in
   is 0.92 to 0.96 of its value at 58 sites, against 0.97 in the analogue, whose ends leave θ free. The pair one-point
   function, 2.4e-3 to 8e-3 in the bulk, comes from the detuned pair sources. A finite chain that locks θ_c with free ends is a
   superposition of its two locked vacua, and that adds entropy. In the analogue below c_two(256 → 512) at W = 6
   *rises*, from 0.992 unlocked to 1.009, 1.037, 1.109, 1.260 and 1.292 at ξ = 2551, 1285, 646, 321 and 161
   ([calib_table_output.txt](calib_table_output.txt)). So c_two near 2 neither excludes locking nor shows it.
4. **An exact one-mode analogue** [numerical, `xyz_calib.py`]. The open XXZ chain at Δ = 0.4285 (K = 0.780), with

   H = Σ_j [S^x S^x + S^y S^y + Δ S^z S^z] + (g/2) Σ_j [e^{−iq(j+1/2)} σ⁺_j σ⁺_{j+1} + h.c.].   (2)

   S⁺ ∝ e^{iθ} carries the pair's exponent, 1/(2K) = 0.641. The C193b estimator reads 0.651, 0.642, 0.641 and 0.642 at
   L = 64, 128, 256 and 512, and on the qubit chain sym40_n316 reads 0.675, 0.633 and 0.640 at L = 64, 128 and 256. The
   anisotropy is cos(2θ − qx), of dimension 1/K = 1.282 = x₄. The open ends leave θ free, as the qubit chain's do.
   The soliton mass comes from the splitting of the two lowest parity states, δE ∝ e^{−ML}. At g = 0.2 it is
   M = 0.0798 (local values 0.0799, 0.0798, 0.0798 from L = 48 to 128). With the field-theory exponent the mass law is

   M = 0.0798 (g/0.2)^{1/(2 − x₄)},   (3)

   which predicts 0.0304 at g = 0.1 and 0.0116 at g = 0.05. The local values are still falling at the largest
   sizes, and reach 0.0312 and 0.0123 ([mass_gap.py](mass_gap.py)). At fixed L the exponent drop scales as
   ξ^(−1.41 to −1.44), as it must at second order in g, which checks the relative ξ.
5. **Calibration** [numerical, `xyz_out/`]. Locking lowers the pair exponent. Below, the drop η(g = 0) − η(g) has
   the mean of the two frozen fit ranges. The detuned column uses the qubit chain's own finite-size mismatch at each L.

   | ξ (sites) | 273 | 646 | 1285 | 2551 |
   |---|---|---|---|---|
   | L = 64, resonant / detuned (q = 0.025) | 0.0230 / 0.0207 | 0.0068 / 0.0061 | 0.0025 / 0.0023 | 0.0010 / 0.0008 |
   | L = 128, resonant / detuned (q = 0.022) | 0.0608 / 0.0443 | 0.0185 / 0.0129 | 0.0070 / 0.0048 | 0.0026 / 0.0018 |
   | L = 256, resonant / detuned (q = 0.0186) | 0.1496 / 0.0666 | 0.0490 / 0.0154 | 0.0188 / 0.0053 | 0.0071 / 0.0019 |

   At the resonant bond the drop grows as (L/ξ)^1.44. At the detuned bond it saturates once L exceeds about 1/q.
   Locking therefore pushes the resonant exponent below the detuned one, increasingly with L.
6. **The qubit chain** [numerical, existing data, `codex/work_C193/ckpt_meas/analysis.json`]. Let
   D(L) = η(sym40_n316) − η(detuned), taken sector by sector. It reads +0.0102, +0.0050 and +0.0053 at L = 64, 128
   and 256. The errors, 0.0033, 0.0017 and 0.0014, come from the scatter of four entries, sym40 and sym80 in both
   sectors, and so include the sym40–sym80 difference. The model is D(L) = D₀ − drop_res(L; ξ_res) + drop_det(L; ξ_det)
   with D₀ free. No locking fits with χ² = 2.0 for 2 degrees of freedom. Equal couplings at ξ = 273, 646, 1285 and
   2000 give χ² = 1059, 178, 28 and 8.3, against 9.21 at 99%.
7. **Result** [numerical, [decide.py](decide.py), [decide_output.txt](decide_output.txt)]. Three estimators (the
   frozen mean, and each fit range alone), errors as measured and inflated:

   | | frozen mean | range 1 | range 2 |
   |---|---|---|---|
   | equal couplings: ξ ≥ (errors ×1 / ×1.5 / ×2) | 1922 / 1432 / 1163 | 1599 / 1135 / 910 | 2612 / 1853 / 1468 |
   | any ratio, errors ×1: min χ² at ξ_det = 273 | 24.1, excluded | 21.0, excluded | 26.1, excluded |
   | any ratio, errors ×1.5 | 10.7, excluded | 9.3, excluded | 11.6, excluded |
   | any ratio, errors ×2: g(1.53)/g(π/2) needed | ≥ 1.73 | ≥ 1.45 | ≥ 2.14 |

   Extrapolating the detuned calibration to ξ_det = 150 lowers the last row to 1.43, 1.29 and 1.55. Without L = 64
   the equal-coupling bounds are similar (1029 to 2677), but the any-ratio test then has one degree of freedom
   and needs a ratio of at least 1.5 to 2.6.

   The test rests on the finite chains' own mismatches, which both sectors give to 1e-4. Lowered by 0.004 (a
   ±0.002 error on Q, doubled), the equal-coupling bounds become 1486 / 1080 / 866 (frozen), 1192 / 835 / 670 and
   2019 / 1432 / 1121. Locking at phase 1.53 stays excluded at the measured errors for any coupling ratio (min χ² 10.8
   to 12.9). With 1.5 or 2 times the errors it needs a ratio of at least 1.17 to 1.42. If the chains had the infrared
   worst case q = 0.0104 at every size, the test would lose its power: at qL ≤ 2.7 the detuned bond is nearly
   resonant (detuned drop 0.0136 against resonant 0.0188 at L = 256, ξ = 1285). That is why the direct measurement
   below matters.
8. **The anomalous pair correlator measures the coupling directly** [numerical; qubit data from the V/Δ = 8 rerun
   session (REPORT §9.223), [contrib/vdelta8_rerun_20261125](../vdelta8_rerun_20261125/README.md) (`scripts/meas/anom4.py`, `ana_anom.py`,
   `ana_anom2.py`, `vd40_table.py`; table `tables/anomalous_vdelta40.txt`)]. Let
   R4(r) = |⟨D D⟩| / |⟨D† D⟩| for a pair D_j = b_j b_{j+d}, with the π harmonic and centred pairs. Number conservation
   would make ⟨D D⟩ vanish, and the quartet makes it first order in its coupling. In sine-Gordon at the pair's
   dimension,

   R4(r) = C (r/ξ)^{2 − x₄},   (4)

   with C universal in the bulk: the integral of the three-point function converges at both ends (its bulk value is
   π γ(0.359)² γ(0.282) = 24.7). At L = 128 the ends cut its slow tail, by 15% at r = 8 and by 45 to 65% at r = 32 to
   64. So what is used is the finite-size function at the same L, rows and windows, taken from the analogue.
   - The analogue (`anom_ratio.py`, the same rows, windows and harmonics, with S⁺ as the pair). R4 is exactly linear
     in g: R4(r = 16)/g = 14.0 to 14.4 for g = 0.0024 to 0.0219 at L = 128, and exactly zero at g = 0, so in the analogue
     truncation adds no spurious anomalous part. On the qubit chain it does at low χ: p153's even sector read 0.14 to
     0.60 at χ = 128, with a one-point amplitude of 0.042. The slope over r = 8 to 32 is 0.58 to 0.61 (0.72 in the scaling limit). At the
     chain's mismatch q = 0.022 the detuned value is 96%, 92% and 82% of the resonant one at r = 16, 32 and 64. In
     these units, locking at phase 1.53 needs R4(r = 16) ≳ 0.30 at L = 128.
   - The qubit chain, sym40_n316, L = 128, even sector (χ = 384, a snapshot after sweep 12). With the one-point term
     subtracted, R4 = 0.017, 0.024, 0.038, 0.054 at r = 8, 16, 32, 64 for d = 2, and 0.021, 0.032, 0.046, 0.062 for
     d = 3. Its slope over r = 8 to 32 is 0.55 to 0.59. Matched to the analogue separation by separation, the
     effective coupling is flat in r: 0.00166 to 0.00193 (d = 2) and 0.00217 to 0.00232 (d = 3). That gives ξ = 8000
     to 9900 and 6200 to 6800. The χ = 512 final reproduces these to three digits. Without the subtraction R4 is
     smaller, and ξ = 9000 to 29000. The one-point product is 30 to 57% of the connected value in the even sector and
     5 to 24% in the odd. It is exactly antiparallel to the raw value, so connected = |raw| + |one-point product|, and
     the connected estimator is the conservative one.
   - sym40_n316, odd sector (χ = 384): R4 = 0.012, 0.017, 0.027, 0.038 (d = 2), so ξ = 13100 to 16000 (8300 to 10100
     for d = 3).
   - The phase-1.53 bond, p153_n316, L = 128, both sectors (χ = 384, three sweeps; R4 moved by at most 0.003 from
     χ = 256). The measured mismatch is 2(Q − π) = 0.024 to 0.025. It is matched to the detuned analogue at
     q = 0.022. With q·r ≈ 0.4 at r = 16, R4 there measures the bond's own coupling.
     - Even sector, d = 2: 0.014, 0.020, 0.031, 0.042, so ξ = 8600 to 12000.
     - Odd sector, d = 2: 0.010, 0.014, 0.022, 0.028, so ξ = 15100 to 19600.
     - d = 3: ξ = 6900 to 7800 (even) and 9500 to 12000 (odd).
     - Without the one-point subtraction: ξ = 9500 to 31000.

     In matching sectors R4(p153)/R4(sym40) = 0.72 to 0.90 (d = 2: 0.74 to 0.83). With the detuned calibration
     this puts the coupling at φ = 1.53 at 0.86 to 0.97 times the symmetric-line value. The parity sectors differ by
     about 1.4. Every sector, estimator and separation gives ξ ≥ 6900 at φ = 1.53. `r4_to_xi.py` does the whole mapping (output `r4_to_xi_output.txt`).

     The non-conservative factors in the coupling multiply to about 2:
     - lattice corrections, 1.3 (d = 2 against d = 3);
     - χ, 1.05 (sym40 even agrees between χ = 384 and 512 to 0.001, and p153 moved by at most 0.003 from 256 to 384);
     - a possible r-independent offset, 1.2;
     - q = 0.022 used against the measured 0.024, 1.08;
     - x₄ = 1.24 to 1.29 against the analogue's 1.282, 1.15.

     That moves ξ to 2500 at the least, still 9 times the 273 needed. (With the audit's earlier allowance of 1.3 for χ,
     made before the χ = 384 states, it was 2.8 and ξ ≥ 1600.) Locking would need R4(r = 16) ≈ 0.30 at this
     size. No term with the quartet's r-profile can hide that much, since the largest such term, the one-point
     product, is at most 0.013 at r = 16.
9. **The coupling cannot jump between the two bonds** [proved for the bond, `sigma_check.py`]. The valley exchange
   Σ maps (J_x, J_y, D) → (−J_y, −J_x, D) (REPORT §9.138), that is Re w → −Re w, or φ → π − φ. Exact
   diagonalization of open chains of 8 and 10 sites gives identical spectra at φ and π − φ to 1e-12, while they
   differ from φ = π/2 by 6e-4. So every Σ-invariant quantity, the magnitude of the quartet coupling among them,
   is even in φ − π/2. To exceed its symmetric-line value by a factor 1.3 at φ = 1.53, the coupling would need a
   coefficient of order 200 in (φ − π/2)² = 0.0017. In terms of the valley polarization, about 0.14 there, it would
   need a coefficient of order 15 in P².
10. **Nothing else locks.** Backscattering has dimension 2.9 (K_s > 1) and also carries momentum off the line. The
   pair sources have dimension 0.32 to 0.65 but sit at momenta near π and ±0.47, several times their thresholds even
   at a bare coupling of 0.03 t₂, and locking by them would show as c ≈ 1 at every size studied. Mixed vertices have
   dimension above 2 (REPORT §9.162).

## Assumptions

- The liquid before locking is the two-boson theory of REPORT §9.161 and §9.162. The pair is the charge vertex, so
  x₄ = 2η_pair and the pair exponent is the charge one.
- The quartet's effect on the pair exponent is that of one sine-Gordon mode with the same dimension, at the same
  L/ξ and qL, that is the analogue (2). This holds in the scaling limit. At L = 64 both chains' exponents are still
  drifting, by 0.035 on the qubit chain and 0.010 in the analogue.
- θ_c is free at the ends, as above.
- The quartet coupling's magnitude is smooth as well as even in φ − π/2 (item 9). This enters only the inflated-error
  case of the any-ratio test.
- For item 8: the finite-size first-order function behind (4) is the same in the analogue and on the qubit chain,
  up to lattice corrections. It is the same in a two-mode liquid because the pair and the quartet are multiples of one
  charge vector, so only 2η_pair enters. The d = 2 and d = 3 pairs differ by 20 to 30% in the coupling they give,
  which estimates the lattice corrections.
- The anomalous correlator is the quartet's response. The flatness of the effective coupling in r (±8% for sym40 even,
  ±11 to 15% for p153) rules out only an r-independent admixture of D† in D. A fit with such a constant raises the
  coupling by at most 20%. Terms with nearly the quartet's own r-profile, the one-point product and a second-order
  pair field from the ends, cannot be separated by fitting. They are bounded instead: at most 0.013 at r = 16, against
  0.30 for locking.
- The two parity sectors give couplings that differ by 1.4 to 1.5. A bulk coupling cannot depend on global parity, so
  this is a zero-mode effect, which the analogue (S^z = 0, even sector) does not model. The bound takes the larger.
- R4 is from one size, L = 128. The states are converged in χ to 0.003 in R4.
- The infrared mismatch does not vanish: q₄ ≥ 4.1e-4 is all item 8 needs. The finite chain sees its own finite-size
  mismatch q(L), and the infrared q₄ enters only the threshold.
- "Nothing else locks" (item 10) rests on REPORT §9.162 and is not tested here.

## Not covered

- The symmetric-line bonds themselves. There the quartet is resonant and relevant. The pair exponents say it cannot
  lock within about 1160 to 1920 sites. The anomalous correlator puts the locking length at 6200 to 9900 sites, so the
  symmetric line probably does lock, beyond about 10⁴ sites (both sectors at one size). sym40_n316's
  c_two(256 → 512) exceeds p153c's by 0.03. In the analogue, a rise that size comes with ξ ≈ 1800, but p153c sits at another density (0.22) and the exact c = 2
  control scatters by 0.06, so this is not a measurement.
- p153c (n ≈ 0.22), the same bond at a slightly different field. Its q₄ and pair exponent match p153_n316, but no
  symmetric-line partner at its density was measured.
- The four-term chain of REPORT §9.213.

The inflated-error loophole of the pair-exponent test is closed by the phase-1.53 bond's anomalous correlator,
which measures the coupling ratio at about 1 (item 8).

## Checks

- Analogue convergence (χ = 160): discarded weight at most 3e-10 at L = 256 and 2.5e-9 at L = 512. S̄₆ changes by at
  most 1e-6 over the last sweeps.
- The detuned Hamiltonian at q = 1e-9 reproduces the resonant ground energy of a 24-site chain to 1e-14.
- An independent audit re-derived the first-order integral, the demodulation equivalence (the measured A2 phase
  slope is 0.002 to 0.005, against q₄/2 = 0.012, confirming π in i + j) and the mass prefactor. It checked the code
  and found no arithmetic errors.
- The anomalous rows of `xyz_calib.py anom` agree with exact diagonalization of a 14-site chain to 5e-9. The ratio
  estimator reproduces the V/Δ = 8 session's sym40 table exactly from its file.
- The C193b estimator is imported unchanged (`codex/work_C193/ckpt_meas/ana193.py`, frozen ranges). Its mean of the
  two ranges equals the stored pair3 (checked for sym40_n316 and p153_n316 at every size and sector).
- The finite-ring quartet response of [the detuned-quartet contribution](../qubit_detuned_quartet_20261118/README.md)
  cannot measure the coupling ratio. Rerun at φ = π/2, 1.51 and 1.55 ([quartet_phi/](quartet_phi/)), it changes by
  factors of 1.5 to 3 with φ and with the particle number of the ring's ground state. It follows level gaps of 0.004
  to 0.06 t, as that contribution warns.

## Correction to the first version

The first version, local and never pushed, claimed a locking length above 1800 sites from c_two(256 → 512) on the
symmetric line. It was calibrated on a free Dirac fermion and on an XXZ chain with a staggered field. Both lock the
density, which open ends pin, and there c_two falls. The quartet locks the conjugate phase, which open ends leave
free, and there c_two rises (item 3). That calibration is kept in [superseded_phi_class/](superseded_phi_class/) for
the record. Its threshold and inputs are unchanged here.

## Files

- [THRESHOLD.md](THRESHOLD.md): derivation and checks of (1).
- `xyz_calib.py`: the analogue (2) by DMRG with `lib/z2dmrg.py`. That library is `codex/work_C195/z2dmrg.py`
  plus a gesvd fallback for the rare gesdd failure. Environment variables: QDET for the mismatch, PAR for the parity
  sector. An L = 256 detuned run takes about 1 h on one core.
- `mass_gap.py`: soliton masses from the parity splittings and the mass law (3).
- `calib_table.py`: pair exponents and c_two of the resonant analogue (output `calib_table_output.txt`).
- `decide.py`: the whole pair-exponent test, with every variant (output `decide_output.txt`).
- `anom_ratio.py`: the anomalous ratio R4 of the analogue (output `anom_ratio_output.txt`).
- `r4_to_xi.py`: the qubit chain's R4 mapped to a coupling and locking length (output `r4_to_xi_output.txt`).
- `sigma_check.py`: the φ ↔ π − φ equivalence (output `sigma_check_output.txt`).
- `xyz_out/`: all analogue outputs (JSON). `xc{L}_{g}` resonant, `xd{L}_{g}_q{q}` detuned, `xg{L}_{g}_P{P}` parity gaps,
  `xa{L}_{g}` and `xad{L}_{g}_q{q}` anomalous rows. The `xd*_q0.0104` runs are the infrared-worst-case
  mismatch at every size, which is not what the finite chains have (item 7).
- `quartet_phi/`: the finite-ring response rerun at other phases.
- `superseded_phi_class/`: the first version's calibration and README.
