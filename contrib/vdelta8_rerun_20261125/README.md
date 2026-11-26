# The two-valley qubit chain at V/Δ = 8, rerun on its tuning condition (2026-11-25)

## Claim

Question (STATUS open item 4): does the c ≈ 2 reading of the d = 2 candidate family survive at V/Δ = 8, where an older
infinite-chain run read about 1.4?

1. [numerical] On the correctly tuned V/Δ = 8 bond, converged open chains do not read c ≈ 1.4. With the central-quarter
   estimator of REPORT §9.212 they read c(64 → 128) = 2.05 and 2.35 and c(128 → 256) = 2.50 and 2.44 (even, odd parity,
   χ = 768). The exact c = 2 control reads 1.95 and 1.89 at the same sizes, and the V/Δ = 40 anchor reads 2.03 to 2.13.
   So V/Δ = 8 reads above 2, outside the band registered for "c ≈ 2 within the control spread".
2. [numerical] The infinite-chain code of C177, rerun at the tuned bond, reproduces the low reading (finite-entanglement
   slopes 1.4 to 1.6 for ξ = 130 to 330), while it reads 2.2 to 2.4 on the exact c = 2 control. Its states are not
   number-conserving liquids. They carry a staggered-chirality order of 0.07 that barely falls with χ, and their pair
   phase is frozen beyond about 40 sites. So the 1.4 is not caused by the mis-tuned bond of C177 (|w|/|t₂| = 0.93).
   Finite-χ infinite-chain states condense pairs at V/Δ = 40 too (REPORT §9.187, |⟨bb⟩| ≈ 0.08), so the condensate
   by itself is not evidence of physical locking; the evidence for that is claim 3.
3. [numerical] A direct test shows that particle number is not emergent at V/Δ = 8 on the scales reached. The
   charge-four anomalous correlator ⟨D_i D_j⟩, D = σ⁺σ⁺ on sites two or three apart, reaches 0.79 and 0.89 of the
   number-conserving ⟨D_i† D_j⟩ at r = 64 and 128 (L = 256). At fixed r it depends neither on L (128 or 256) nor on the
   distance of the pair from the nearest end (68 to 122 sites), so it is not set by the ends. The time-reversal-odd quadrature of the pair field decays as r^(−0.38), the even one as
   r^(−1.2). At V/Δ = 40, on the same geometry and density, the ratio is 0.017 to 0.054 and the two quadratures agree
   to 10%. In both chains the ratio grows as r^0.5 to r^0.6 at short distance. The pair exponent at V/Δ = 8 falls from
   0.74 to 0.40 between L = 64 and 256; at V/Δ = 40 it holds at 0.63.
4. [heuristic] Read with first-order perturbation theory, as calibrated on an anisotropic XY chain, this is the
   charge-four term ("quartet") locking the pair phase to ±π/2, which breaks time reversal (the staggered chirality is
   the corresponding order parameter). Its dimension is about 1.2 to 1.5, so it is relevant. Its strength at V/Δ = 8 is
   16 to 17 times that at V/Δ = 40 (against 25 for a coupling ∝ (Δ/V)²). The locking length is about 100 sites at
   V/Δ = 8, against an extrapolated 10⁴ sites at V/Δ = 40.

Verdict: undecided by the registered entanglement rule, and against an asymptotic c = 2 at V/Δ = 8 by the locking test.
The 1.4 reading is not an artifact of the old bond or solver. It is the infinite chain seen at finite χ, in a regime
where the charge phase is locking. The open chains read above 2 at L ≤ 256, which the locking picture does not
explain without an extra assumption (a time-reversal cat forming as L passes the locking length, [heuristic]). Deciding
needs L = 512 at V/Δ = 8, both parities, χ ≥ 1024: c(256 → 512) and whether the odd quadrature of the pair field reaches
a plateau. The new test should also run at V/Δ = 12, 16 and 24, to check that the locking strength scales as (Δ/V)².

## Hypotheses

- The chain is the nearest-neighbour qubit chain below, translation invariant, with open ends. Its only exact internal
  symmetry is Z₂ parity ∏Z; time reversal is complex conjugation in the staggered gauge, where H is real.
- c is the Virasoro central charge read from the size dependence of the ground-state entanglement at fixed field
  (grand canonical in the emergent particle number), per parity sector. No claim is made about L → ∞.
- The locking reading (claim 4) assumes that the two valleys and their inter-valley pair are described by a
  two-component Luttinger liquid, so that the pair field is a vertex operator of the charge boson and the quartet is its
  square, as in REPORT §9.161 and §9.216.

## Bond

    H = Σ_j [ (X_jX_{j+1} − Y_jY_{j+1})/2 + (1/32)(X_jY_{j+1} − Y_jX_{j+1}) + 2 Z_jZ_{j+1} ] − 3.8801 Σ_j Z_j

Open ends, field on every site (the STATUS convention). In the family of REPORT §9.213: Δ = J_x − J_y = 1,
V = 4J_z = 8, t₂ = Δ²/2V = 1/16, and D = 1/32 sets the direct hop 2D equal to t₂.

- On the tuning condition at the physical chemical potential [numerical]. The dressed one-particle band at this field
  was measured on a 12-site ring from the number-filtered one-excitation states, with C177's `twob_phys.levels` (script
  `scripts/vumps/bandcheck.py`). It gives |t₂|/t₂(leading order) = 1.002 and |w|/|t₂| = 1.003. C177's bond had D = 0.029018,
  tuned at μ_eff = −12, which is |w|/|t₂| = 0.93 to 0.95 at the physical μ (REPORT §9.147).
- Field [numerical]. Three L = 128 even runs at χ = 192, at μ_eff = −2.19, −2.16 and −2.13, used the leading-order map
  h_z = (μ_eff t₂ + 3Δ²/V − V)/2. They give n_mid = 0.1657, 0.2018 and 0.2323. A straight-line fit reaches the
  V/Δ = 40 candidate's n_mid = 0.1957 at h_z = −3.880119, which was rounded to −3.8801 and held fixed for all L and
  both parities. The production states have n_mid = 0.187 to 0.199 (0.195 at L = 256).
- Other members of the family used here. V/Δ = 40 is the STATUS bond (J_z = 10, D = 1/160, h_z = −19.976047, the C190
  field for n_mid = 0.1957). V/Δ = 4 with D = 1/16 is the four-term chain at δ = 1/8, h = 1.7405 (REPORT §9.212).

## Results

### Open chains, entanglement

Solver: C190's Z₂ DMRG (`codex/work_C190/z2dmrg.py`, unchanged), random parity-symmetric start, mixer to χ = 192, then
χ = 256, 384, 512 and 768, 2 to 3 sweeps per stage and at least 3 at χ = 768. Checked against a hand-built dense
Hamiltonian at L = 10: energies to 1e-13, entropies to 4e-11, densities to 7e-12, both parities (`scripts/edcheck.py`).
The §9.212 filter holds for every state used: the last sweep changes E by less than 1e-8|E| and S(L/2) by less than 1e-4.

S̄ is the mean entropy over the central quarter, and c(L₁ → L₂) = ΔS̄/ΔX̄ with X = (1/6) ln[(2L/π) sin(πl/L)].

| run | c(64 → 128) even | odd | c(128 → 256) even | odd |
|---|---|---|---|---|
| V/Δ = 8, this bond, χ = 768 | 2.05 | 2.35 | 2.50 | 2.44 |
| c = 2 control, two XX legs (exact free fermions = DMRG to 1e-4) | 1.95 | | 1.89 | |
| c = 1 control, XX chain | 0.95 | | 0.98 | |
| V/Δ = 40 anchor (C190 states, χ = 384, 512, 1024) | 2.09 | 2.03 | 2.13 | 2.00 |
| V/Δ = 4 anchor, δ = 1/8 (TeNPy, §9.212 table) | 1.91 | | 2.20 | |

The controls are the C190 states, the same solver line at the same sizes and χ ≤ 1024. Their exact free-fermion
entropies, computed with C190's `analyze190.ff_entropies`, agree with them to 1.2e-4 (`scripts/controls.py`). For the
grand-canonical ground sector of the XX control, the parity alternates with L.

χ drift, with S̄ at χ = 256, 384, 512, 768 (`tables/open_chain_ladder.txt`):

| L, parity | S̄ by χ | c(128 → 256) by χ |
|---|---|---|
| 64 even | 1.56388, 1.56402, 1.56403, 1.56403 | |
| 64 odd | 1.54244, 1.54255, 1.54257, 1.54257 | |
| 128 even | 1.79227, 1.79889, 1.80032, 1.80085 | |
| 128 odd | 1.80603, 1.81251, 1.81391, 1.81443 | |
| 256 even | 2.01300, 2.06180, 2.07980, 2.09045 | 1.91, 2.27, 2.42, 2.50 |
| 256 odd | 2.01439, 2.06618, 2.08511, 2.09622 | 1.80, 2.19, 2.35, 2.44 |

At L = 256 the step from χ = 512 to 768 is 0.011 (even) and 0.011 (odd). The readings therefore rise with χ and are
lower bounds. The profile fit inside one length, c_prof over L/8 ≤ l ≤ 7L/8, is 2.27, 2.36 and 2.33 at L = 64, 128 and
256 (even), against 2.09 at V/Δ = 40 and L = 256. In every window of the L = 256 profile V/Δ = 8 is steeper than
V/Δ = 40 by about 0.2. At L = 64 and 128, S̄ agrees with V/Δ = 40 to 0.04. At L = 256 it lies 0.035 higher.

Parity [numerical]. L(E_odd − E_even)/t₂ = +0.010, −0.187, +0.107 at L = 64, 128, 256. The sign alternates and the
value stays small, so no pair-breaking gap is resolved, as at V/Δ = 40.

### Correlators with the frozen C193 estimators

`scripts/meas/meas_real.py` is C193's `meas193.py` in real arithmetic. It agrees with the original to 1.4e-15 and
reproduces the stored energy to 1e-13 and S̄₆ to 1e-15. The analysis uses C193's `ana193.py` with `frozen.json`
unchanged.

| L, parity | n_mid | boson valleys k/π | pair momentum Q/π | η_b | pair exponent (d = 3) | K_s (pair) |
|---|---|---|---|---|---|---|
| 64 even | 0.199 | ±0.073, ±0.927 | 1.0000 | 0.248 | 0.737 | 3.9 ± 0.4 (below calibrated sizes) |
| 64 odd | 0.187 | ±0.073, ±0.927 | 1.0000 | 0.245 | 0.713 | 3.8 ± 0.4 |
| 128 even | 0.192 | ±0.075, ±0.925 | 1.0000 | 0.27 ± 0.05 | 0.585 | 2.1 ± 0.9 |
| 128 odd | 0.196 | ±0.075, ±0.925 | 1.0000 | 0.28 ± 0.04 | 0.580 | 1.9 ± 0.5 |
| 256 even | 0.195 | ±0.073, ±0.927 | 1.0000 | 0.27 ± 0.02 | 0.407 | 1.49 ± 0.22 |
| 256 odd | 0.194 | ±0.073, ±0.927 | 1.0000 | 0.27 ± 0.03 | 0.393 | 1.46 ± 0.24 |

The pair exponent falls with L: 0.74, 0.58 and 0.40 at L = 64, 128 and 256. At V/Δ = 40 it is 0.63 to 0.64 and stable
(REPORT §9.182). In a liquid with emergent particle number this exponent is 1/K_c and does not drift. Here the pair
correlations become longer ranged with size, which fits the locking below. So K_s from 1/K_s = 4η_b − 1/K_c is quoted
but is not a clean number at V/Δ = 8. The structure-factor K_c reads 1.34 and 1.33 at L = 256 (K_s(sf) = 3.0 ± 1.0).
The pair momentum is π to the resolution of the estimator, as expected on the symmetric line J_x + J_y = 0. The
quartet, the square of the pair, therefore sits at momentum zero. The structure-factor K_c fails its control at
L ≤ 128, as recorded in REPORT §9.182, and is not used. η_b is spread between its two fit ranges (0.32 and 0.21 to 0.24
at L = 128), the open-end effect of §9.182.

### Is particle number emergent? Charge-four anomalous correlators

`scripts/meas/anom4.py` measures, on the stored states, for pairs (i, j) centred on the chain:
A2 = ⟨D_i D_j⟩ and N2 = ⟨D_i† D_j⟩ with D_j = σ⁺_j σ⁺_{j+d} (d = 2, 3; σ⁺ removes a particle), and the one-body
A1 = ⟨σ⁺_i σ⁺_j⟩ and N1 = ⟨σ⁻_i σ⁺_j⟩. It matches dense vectors on a random parity-symmetric MPS to 1e-16.
A2 changes the bare particle number by four. If the number is emergent in the bulk, A2 has no long-distance part. If
a charge-four term locks the charge phase, |A2| approaches |N2|. R4 is |A2|/|N2| for the π harmonics of the connected
correlators, averaged over a window of separations (`scripts/meas/ana_anom.py`).

| state | r = 8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|
| V/Δ = 8, L = 128 even | 0.29 | 0.39 | 0.61 | 0.85 | |
| V/Δ = 8, L = 128 odd | 0.24 | 0.32 | 0.48 | 0.64 | |
| V/Δ = 8, L = 256 even | 0.29 | 0.37 | 0.60 | 0.79 | 0.89 |
| V/Δ = 8, L = 256 odd | 0.30 | 0.39 | 0.63 | 0.83 | 0.94 |
| V/Δ = 40, L = 128 even (χ = 384) | 0.017 | 0.024 | 0.038 | 0.054 | |

These values are for d = 2; d = 3 gives the same pattern, larger by 5 to 30%. The L = 256 odd state is the one after
its second χ = 768 sweep; the third changed S(L/2) by 5e-5.

- Ends or bulk. If the only charge breaking were the pinning of the pair phase at the two ends, R4 would be a function
  of r/L, (sin πr/2L)^η_pair, which fits L = 128 even. A prediction was registered before any L = 256 correlator
  existed (`REGISTRATION.md`, addendum): 0.17, 0.25, 0.38, 0.57, 0.81 at L = 256. The measured even-sector values are
  0.29, 0.37, 0.60, 0.79, 0.89, which are 7% and 2% below L = 128 at r = 16 and 32. In the odd sector R4 is higher at
  L = 256 than at L = 128, by 22% at r = 16 and 31% at r = 32. Neither sector falls by more than 10%, so the registered
  rule gives (b), bulk locking, in both parities.
- Position test (added after the coordinating session pointed out that on open chains the ends pin the pair phase, so
  one-point pair amplitudes measure the ends rather than a bulk quartet coupling). The ends-only formula above, evaluated
  with the L = 256 pair exponent 0.40 instead of 0.6, comes within 2 to 16% of the central L = 256 values. So the
  comparison between L = 128 and 256 alone separates ends from bulk less sharply than the registration assumed. Pinning
  by the ends makes R4 at fixed r grow as the pair moves toward an end: by 13 to 18% between 122 and 68 sites from the
  end at L = 256 under the Dirichlet form. Measured, at L = 256 (even, d = 2), r = 8: 0.285, 0.289, 0.272 at 122, 100
  and 68 sites from the nearest end; r = 16: 0.368, 0.361, 0.353; r = 32: 0.596, 0.597, 0.579. Both parities, d = 3 and
  L = 128 show the same flatness (variations of 1 to 5%, slightly lower near the end), and L = 128 matches L = 256 at
  the same r and distance from the end (`scripts/meas/posdep.py`, `tables/anomalous_position.txt`). R4 is a function of
  r alone, as a translation-invariant bulk property must be. The connected correlators used here already subtract the
  pinned one-point amplitudes, whose product is below 1e-4 of N2.
- Quadratures. In the staggered gauge H and the state are real, and time reversal is complex conjugation. The pair
  field D = A + iB splits into a time-reversal-even part A and an odd part B. At L = 256 (even, d = 2) ⟨BB⟩ = 7.8e-3,
  5.3e-3, 4.6e-3, 3.6e-3, 2.7e-3 at r = 8 to 128, roughly r^(−0.38), while ⟨AA⟩ = 4.5e-3 to 1.7e-4, roughly r^(−1.2).
  The odd sector gives r^(−0.36) and r^(−1.35).
  At V/Δ = 40 the two agree to 10% at every r (7.4e-3 against 7.7e-3 at r = 8, 1.6e-3 against 1.8e-3 at r = 64), as
  they must when particle number is emergent.
- Total particle number. Its second cumulant per site, κ₂/L, is 0.037 at L = 64 and 0.040 and 0.037 at L = 128. It is
  flat, dominated by the virtual-pair background, and tells nothing at these sizes (`scripts/nvar.py`,
  `tables/nvar_*.txt`).
- One body. R1 = |A1|/|N1| is 0.26 to 0.40 at V/Δ = 8 (L = 256) and falls from L = 128 to 256 at fixed r, so the charge-two
  breaking is set by the ends. This fits the charge-two term being off resonance and the charge-four term on it.
- Staggered chirality κ_j = X_jY_{j+2} − Y_jX_{j+2}, the order parameter above the wedge at V/Δ = 4 (REPORT §9.212), is
  time-reversal odd. Its staggered correlator at V/Δ = 8 decays as about r^(−0.35) at L = 256 and r^(−0.5 to −0.9) at
  L = 128, and at fixed r it grows from L = 128 to 256 (3.2e-3 to 4.2e-3 at r = 64 against 1.6e-3 to 2.0e-3).
  `scripts/meas/kappa.py` is dense-checked to 2e-16.
- Calibration of the diagnostic on a known U(1)-breaking term [numerical]. Take the anisotropic XY chain
  −[(1+γ)X X + (1−γ)Y Y]/2 + h_z Z at L = 128, with γ = 0.0025, 0.005, 0.01. The pairing term there has dimension 1, and
  the one-body ratio R1 = 0.081, 0.158, 0.284 at r = 8 is linear in γ. R1 grows with r with local slope 0.72 to 0.86
  (exact 2 − 1 = 1, lowered by the finite size), and it reaches 0.91 at r = 64 ≈ 1/γ. So R ≈ 0.9 marks the locking
  length, and the short-distance slope underestimates 2 − x by 0.15 to 0.3 at these sizes.
- V/Δ = 4 is not a calibration [numerical, not interpreted]. Take the four-term chain at δ = 1/8, h = 1.7405 (n = 0.39),
  L = 128, χ = 512. There the π harmonic of the pair correlator is 10 to 100 times weaker than at V/Δ = 8, too weak for
  R4. The one-body ratio R1 is already 0.66 to 0.84, with the even quadrature dominant. Particle number is far from
  emergent there at the charge-two level and at this size, for reasons not studied here.

Reading [heuristic]. With R4 ∝ λ r^(2 − x₄) at short distance, the slopes 0.49 to 0.53 (V/Δ = 8) and 0.55 to 0.59
(V/Δ = 40) give x₄ ≈ 1.4 to 1.5, or 1.2 to 1.4 after the XY bias. Either way the quartet is relevant, consistent with
the recheck of REPORT §9.219 (1.5 to 1.7) and with the bosonized 2/K_c ≈ 1.25. The amplitude ratio between the two chains
is 16 to 17 at r = 8 to 32, against 25 for λ ∝ (Δ/V)². R4 ≈ 0.9 puts the locking length near 100 sites at V/Δ = 8.
Extrapolating the V/Δ = 40 values, 0.017 at r = 8 growing as r^0.56, puts it near 10⁴ sites there, in line with the
order-of-magnitude estimate of STATUS item 5. The sign shows the locked pair phase is ±π/2. That breaks time reversal,
which fits the staggered chirality order seen in the infinite-chain states and the growing κ correlations.

### V/Δ = 40: the symmetric-line bond against the phase-1.53 bond (added 2026-11-26, for the coordinating session)

[numerical] These are R4 measurements at L = 128, both sectors, for sym40_n316 and p153_n316. The p153 bond is C190's
phase-1.53 bond at its n = 3/16 field, h_z = −19.97598879265652, with no gauge and complex arithmetic. `anom4.py` now has a
complex path, dense-checked to 1.2e-16 on correlators up to 0.13. `scripts/meas/ana_anom2.py` adds demodulation at the
measured pair momentum, the raw (unsubtracted) ratio and the one-point amplitudes. The full χ ladder is in
`tables/anomalous_vdelta40.txt`. Energies agree with the C190 states to 5e-10 (sym40 even, χ = 512) and to 5e-7
(χ = 384 against C190's 512).

| state (d = 2) | χ | R4 connected, r = 8 / 16 / 32 / 64 | R4 raw | ⟨D_j⟩ at π |
|---|---|---|---|---|
| sym40 even | 512 | 0.017 / 0.024 / 0.038 / 0.054 | 0.010 / 0.011 / 0.026 / 0.023 | 8.0e-3 |
| sym40 odd | 384 | 0.012 / 0.017 / 0.027 / 0.038 | 0.010 / 0.013 / 0.024 / 0.027 | 3.8e-3 |
| p153 even | 384 | 0.014 / 0.020 / 0.031 / 0.042 | 0.010 / 0.010 / 0.023 / 0.020 | 6.6e-3 |
| p153 odd | 384 | 0.010 / 0.014 / 0.022 / 0.028 | 0.009 / 0.011 / 0.020 / 0.022 | 2.4e-3 |

- The pair momentum from N2 at p153 is Q − π = +0.0120 (even) and +0.0124 (odd) for d = 2, and 0.0115 to 0.0118 for d = 3.
  Demodulating at Q instead of π changes R4 by less than 0.001. That holds for every choice: both at π; A2 at π in
  i + j with N2 at Q in r; and A2 at its fitted slope. The choices agree to 2e-4.
- Convergence. sym40 even does not move from χ = 384 to 512 (at most 0.001). sym40 odd at r = 64 reads 0.068, 0.043,
  0.040 and 0.038 at χ = 128, 192, 256 and 384. At χ = 128, p153 even was a different, unconverged state, with
  R4 = 0.14 to 0.60 and a one-point amplitude of 0.042. From χ = 192 on it stays within 0.004 of the values above.
  The p153 χ = 384 states are taken after three χ = 384 sweeps; the change in S̄₆ over the last sweep was 1.4e-4.
- Ratio p153/sym40 in matching sectors, connected: 0.82, 0.83, 0.82, 0.78 (even) and 0.83, 0.82, 0.81, 0.74 (odd) at
  r = 8, 16, 32, 64. Raw: 0.9 to 1.0 at r = 8, falling to 0.81 to 0.87 at r = 64. The fall at large r sets in where
  2(Q − π) r approaches 1. [heuristic] The bare charge-four coupling at the phase-1.53 bond is then about 0.85 times the
  symmetric-line value, and the detuning starts to cut the first-order response near r ≈ 50.

### Infinite chain (the 1.4 reading)

`scripts/vumps/vumps_tuned.py` reruns C177's damped VUMPS (`vumps.py`, `vumps_fc.py`, unchanged apart from one scipy
keyword) at this bond, with a two-site cell and 800 iterations per χ, as in C177. `vumps_xx2.py` runs the same code on
the exact c = 2 control (two XX legs, the C190 `xx2` chain at its μ).

| χ | 16 | 24 | 32 | 48 | 64 | 96 | 128 |
|---|---|---|---|---|---|---|---|
| this bond: S | 1.1904 | 1.3074 | 1.3845 | 1.4964 | 1.5698 | 1.6684 | 1.7350 |
| this bond: ξ | 46.1 | 70.3 | 82.0 | 130.2 | 171.2 | 251.9 | 334.3 |
| this bond: staggered κ order | 0.0975 | | 0.0831 | 0.0785 | | 0.0714 | 0.0694 |
| c = 2 control: S | 0.8638 | 0.9957 | 1.0549 | 1.1863 | 1.2675 | 1.3860 | 1.4639 |
| c = 2 control: ξ | 16.9 | 23.5 | 27.5 | 45.5 | 56.5 | 76.2 | 94.6 |

- Pairwise slopes 6ΔS/Δln ξ: this bond 2.02 (χ = 16 → 32), 1.84 (24 → 48), 1.61 (48 → 64), 1.53 (64 → 96), 1.41 (96 → 128).
  The C177 bond (D = 0.029, n = 0.179) gave 1.56, 1.41, 1.38, 1.47, 1.33 over χ = 48 to 192 (REPORT §9.147). The control
  gives 1.77 (32 → 64), 2.25 (48 → 64), 2.38 (64 → 96), 2.16 (96 → 128).
- The states break the emergent particle number. The staggered pair amplitude ⟨σ⁺_jσ⁺_{j+2}⟩ equals the staggered κ
  order (0.07 at χ = 128). |⟨b_i b_j⟩|/|⟨b_i† b_j⟩| rises from 0.75 at r = 8 to 1.00 beyond r = 64. The length where it
  passes 0.95 grows from below 8 to about 38 sites between χ = 16 and 128, more slowly than ξ. The transfer-matrix
  tower is that of a single boson, with inverse lengths 1 : 4.3 : 10.8 at momenta k_a, 2k_a, 3k_a. The control has no
  κ order (5e-12).
- Energy. The open chains give a bulk energy per site (E(256) − E(128))/128 = −2.0067011 (even) and −2.0067001 (odd).
  The finite-size correction makes these slightly lower still. VUMPS gives −2.0066980 at χ = 128, and its ξ⁻²
  extrapolation gives −2.0066991, so it lies above the open-chain bulk by 1 to 2 × 10⁻⁶ (about 2 × 10⁻⁵ t₂).

Reading. The low infinite-chain slope does not come from the bond (it persists at the tuned bond) or from the code
(the control reads 2.2 to 2.4). It comes from the state the code converges to: a time-reversal-breaking pair condensate
whose charge phase is frozen at a length that grows more slowly than ξ. That is the same order the open chains show
setting in at ℓ ≈ 100 sites. Finite-χ iMPS also condense pairs at V/Δ = 40 (REPORT §9.187), where the open chains show
no locking, so the condensate alone is not evidence: it is a state the code favours at finite χ. What is specific to
V/Δ = 8 is that the parity-only open chains show the same time-reversal-odd anisotropy. The VUMPS energy is slightly
higher than the open-chain bulk, but the comparison is at the 1e-6 level.

## How it was established and checked

- Author: Claude Opus 5.5 (session started from the coordinator session of 2026-11-25), on J. Kudler-Flam's Mac. No
  second person or model has checked it.
- Checks: dense ED of the bond (L = 10, both parities); real against complex measurement code (1.4e-15); dense checks of
  `anom4.py` and `kappa.py`; V/Δ = 40 energies at L = 128 reproduce C190 to 1e-7 at equal χ; V/Δ = 4 energies against the
  TeNPy table (L = 128, δ = 1/8: 2.7e-7 above TeNPy's χ = 1024 energy at χ = 512); free-fermion controls exact.
- Registration: `REGISTRATION.md` fixed the bond, the estimator, the filter and the verdict rule before any L = 128 or 256
  entropy existed (15:15), and the ends-versus-bulk rule for the anomalous correlator before any L = 256 correlator
  (17:52). Both are applied as written above.

## Reproducing

Everything runs with numpy and scipy (here: anaconda Python 3.9, numpy 1.21 with MKL, scipy 1.7, on a 6-core Mac).
The exact configurations used are in `cfg/`. The L = 160, 192 and 96 files were prepared but not run. Work from a
directory holding the files of `scripts/` together with `cfg/`. For the correlators, add `scripts/meas/` next to a copy
of `codex/work_C193/ckpt_meas/{ana193.py, frozen.json, lib/}`. For the infinite chain, add `scripts/vumps/` next to a
copy of the C177 modules `codex/work_C177/*.py` and `tune.json`:

```
python mk_tune.py 8 -2.19,-2.16,-2.13            # field tuning configs (L = 128, even, chi 192)
python run_fam.py cfg/tune_fam8_-2.16.json out    # one run; C190 output format, checkpoint in out/ckpt/
python mk_prod.py f8 fam8 -3.8801 64,128,256      # production configs, both parities, chi to 768
./worker.sh 3 f8_L64_P0 f8_L128_P0                # sequential runs with 3 MKL threads
python ana_fam.py out f8                          # chi ladders, filter, c per parity and per chi
python controls.py                                # c = 1 and c = 2 controls (C190 states + exact free fermions)
python anchors.py                                 # V/Delta = 40 anchors from the committed C190 states
cd meas; python meas_real.py run ../out/f8_L128_P0.json ../out/ckpt/f8_L128_P0.npz m/f8_L128_P0_meas.json --numpy
python -E -s ana193.py states m/*_meas.json       # frozen C193 estimators (eta_b, pair exponent, K_c, K_s)
python qmom.py m/*_meas.json                      # pair momentum and boson valleys, per range
python anom4.py ../out/f8_L128_P0.json ../out/ckpt/f8_L128_P0.npz m/f8_L128_P0_anom.json; python ana_anom.py m/*_anom.json
python kappa.py ../out/ckpt/f8_L128_P0.npz m/f8_L128_P0_kappa.json
cd ../vu; python vumps_tuned.py T8 8 0.03125 -3.8801 t8_n2.json t8_n2.npz 8 16 24 32 48 64 96 128
python vumps_xx2.py 2 -1.6264588945348737 xx2_n2.json xx2_n2.npz 8 16 24 32 48 64 96 128; python anom.py t8_n2.npz
```

Runtimes on the Mac (3 MKL threads per run unless stated): L = 64 to chi = 768, 20 min; L = 128, 1.8 h;
L = 256 with 6 threads, about 2.5 h per parity when the machine is not shared. VUMPS to chi = 128, 1.4 h on one thread.
The L = 256 checkpoints are 2.1 GB and are not committed; they regenerate from the configs (seed rand:1).

Code changes against the repository. `z2dmrg.py` and `models.py` are unchanged copies of `codex/work_C190/`. `run190.py`
differs from the C190 driver only by an optional per-stage cap on Davidson iterations (5th entry of a schedule row,
key `maxit` of `final`), which `run_fam.py` uses with the new model names `fam<r>` (J_z = r/4, D = 1/(4r)).
`meas_real.py` is `codex/work_C193/ckpt_meas/meas193.py` with the bond family added and real arithmetic in the staggered
gauge (the gauge phases are restored at the end); on a stored state it agrees with the complex original to 1.4e-15.
The C177 VUMPS modules are used unchanged except one keyword (`rtol` -> `tol` in two gmres calls of `vumps.py`, for
scipy 1.7). `run_fam.py` also defines `xyg<γ>`, the anisotropic XY calibration chain. `solo.sh` runs one state with its
measurements. `fam.sbatch` is a Typhon batch script for the same, prepared and not submitted.

## Files

- `scripts/`: drivers, analysis, measurement and VUMPS wrappers (see "Reproducing").
- `out/`: run records in the C190 format (configuration, per-sweep history with energies, residuals, discarded weights,
  density and entropy profiles, final measurements) for every state used. Checkpoints (2.1 GB at L = 256) are not committed.
- `meas/`: C193-format correlators, anomalous correlators and κ correlators of the stored states (gzipped JSON).
- `vumps/`: VUMPS records for this bond and the c = 2 control.
- `tables/`: the outputs quoted above.
- `REGISTRATION.md`: rules fixed in advance.

## Relation to the rest of the repository

This resolves STATUS open item 4 as a reading, not as an artifact: the low infinite-chain value at V/Δ = 8 reproduces at
the tuned bond, and it goes with a charge-four locking that the open chains now show directly. It bears on items 5 and 6
(charge locking and operator identification). It gives a direct, wedge-independent sign that the quartet is relevant
(x₄ ≈ 1.2 to 1.5), with a locking length that shrinks steeply with Δ/V. It does not change the L ≤ 512 readings at
V/Δ = 40, where the same test finds particle number emergent to 5% out to r = 64.
