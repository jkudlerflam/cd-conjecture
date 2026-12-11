# period2_qubit / DMRG: the J-modulated D = 0 surface in the microscopic chain

Status: numerical, finite χ, **negative**. Claude Opus 5.5, 2026-12-11, for the d4_multicritical team (research
assistant run; nothing here has had human review). Tags as in CONTRIBUTING.md. c is the Virasoro central charge of the
assumed IR CFT, read from iDMRG entanglement scaling S = (c/6) ln ξ along a χ ladder. All c values are [numerical]
finite-χ estimates (χ ≤ 128) and **not** asymptotic.

Scope (corrected after adversary round 3): four period-2 points (A, B, C, plus the U calibration), one D = 0
parametrisation each, iDMRG only, χ ≤ 128 (χ = 32 only at C). Many χ ≥ 48 runs stopped at the sweep cap with
conv=False (listed in the logs). The uniform width it is compared against came from a stronger protocol (χ ≤ 256 plus
open chains to L = 256), so the comparison is across protocols. The negative verdict covers these points only, not the
whole D = 0 surface.

## Verdict

The J-modulated D = 0 surface is **not** a more robust c ≈ 2 region than the uniform candidate. It is less robust.

* Point A (J_e = 1.2, matched direct/NNN hop ratio to the uniform δ = 3/16 candidate): no c ≈ 2 reading anywhere.
  The whole intermediate region between the c = 1 liquid and the gapped phase reads c = 1.02 to 1.05, and the staggered
  chirality κ never orders. [numerical]
* Point B (J_e = 1.5, p_e = −1.6, the adversary's 0.44 point): a c ≈ 2 reading at one grid point only, h = 2.1825
  (fit χ 48–128: c = 1.96 ± 0.05; local 1.79, 1.92, 1.87, 2.20; χ ≥ 64 runs hit the sweep cap). The neighbours read
  c_xi = 2.2 → 3.0 → 3.4 with κ collapsing at 2.1815 (an unconverged crossover, not c ≈ 2) and 1.5 to 1.7 at 2.183.
  The κ-ordered, slowly decaying wedge (the uniform chain's structural definition) spans at most ≈ 2.1805 to 2.183.
  Width ≈ 0.001 to 0.003 in h, limited by the grid, against ≈ 0.0075 for the uniform candidate (different protocol).
  In units of t_AA: ≲ 0.02 against 0.06. (corrected after adversary round 3) [numerical, finite χ]
* At both period-2 points the next-nearest-neighbour pair amplitude ⟨σ⁺_iσ⁺_{i+2} + h.c.⟩ is large (0.03 to 0.44 in
  magnitude) [numerical]. In the uniform chain it is odd under translation by one site of the original frame, so it
  appears there only by spontaneous breaking: the stored uniform ladders give ≤ 0.01 at χ ≥ 96 (up to 0.08 at χ ≤ 48
  near h = 1.781, decaying with χ), and my U runs give ≤ 2e−3. On the period-2 chains that symmetry is broken
  explicitly, so a nonzero local amplitude is symmetry-allowed and generic. It is a short-distance expectation value. It
  does **not** by itself show a nonzero, let alone relevant, zero-momentum pairing coupling in the IR. It shows only that
  no symmetry protects the second-order cancellation D = 0, so higher orders can generate D_AA. The amplitude also does
  not track c: it is about −0.1 at the c ≈ 2 point 2.1825 and about −0.2 at the c ≈ 1.1 point 2.175. A real test would
  use the long-distance q = 0 pair correlator, or the dependence of the window on a tuned higher-order D. (corrected
  after adversary round 3) [heuristic]
* The free-model c_free = 2 window of the second-order SW model is not where the microscopic c ≈ 2 lies, in either the
  uniform chain or the period-2 chains. The microscopic intermediate region sits at the free model's band-empty edge
  h_empty, inside an interval that is 5 to 10 times narrower than the free-model window. [numerical] The free-model
  window fraction (0.34, 0.44, 0.52) therefore does not measure robustness of the interacting chain.

## Model and points

Rot frame, as in README.md and `contrib/d2_xy_yx_chirality_imps_20261118` [read]:
H = Σ_b [ d_b(σ⁺σ⁻ + h.c.) + p_b(σ⁺σ⁺ + h.c.) + J_b Z Z ] − h Σ_j Z_j. The bond (i, i+1) with i even is o and with i odd is e.
Two-site unit cell; parity ΠZ conserved.

| label | d_o | d_e | p_o | p_e | J_o | J_e | p_o d_e J_e vs −p_e d_o J_o | SW t_AB, t_BA, t_AA | matched uniform δ (t_dir/t_AA) |
|---|---|---|---|---|---|---|---|---|---|
| U (candidate) | 3/16 | 3/16 | 1 | −1 | 1 | 1 | 0.1875 = 0.1875 | 0.1875, 0.1875, 0.125 | 3/16 (1.50) |
| A | 3/16 | 0.15625 | 1 | −1 | 1 | 1.2 | 0.1875 = 0.1875 | 0.1875, 0.1563, 0.1136 | ≈ 3/16 (mean 1.51) |
| B | 3/16 | 0.2 | 1 | −1.6 | 1 | 1.5 | 0.3 = 0.3 | 0.1875, 0.200, 0.160 | ≈ 0.15 (1.21) |
| C | 3/16 | 3/16 | 1 | −2 | 1 | 2 | 0.375 = 0.375 | 0.1875, 0.1875, 0.1667 | ≈ 0.14 (1.13) |

Free model (second-order SW, adversary's `r2_sw_period2.py`, mapped to h by h = J_o + J_e − μ/2; `dmrg/hwin.py`,
output `dmrg/logs/hwin.log`):

| point | c_free = 2 interval in h | h_empty | microscopic intermediate region (this work) |
|---|---|---|---|
| U | 1.6875 to 1.7846 (w = 0.097) | 1.7852 | c = 1 liquid up to 1.778; c ≈ 2 wedge 1.780 to 1.7875; κ locked to 1.792; gapped above [d2 contrib, read; reproduced at χ ≤ 64] |
| A | 1.9136 to 1.9532 and 1.9846 to 2.0025 | 2.0031 | c = 1 liquid (parity cat) to 1.995; c = 1 (no cat, no κ) 1.996 to ≈ 2.006; ξ collapses 2.007 to 2.01 |
| B | 2.0352 to 2.1549 and 2.1678 to 2.1903 | 2.1910 | c = 1 liquid to ≈ 2.165; c ≈ 1.1 to 1.2 at 2.175 to 2.18; c ≈ 1.9 at 2.1815 to 2.1825; κ locked with c ≈ 1.3 to 1.5 at 2.183 to 2.185; gapped from 2.1875 |
| C | 2.4795 to 2.6507 | 2.6514 | see C below (χ = 32 scan only) |

## Method

`dmrg/p2ims.py` is a copy of the d2 contrib's `ims.py` in which only the target couplings and the run labels are
changed to (d_o, d_e, p_o, p_e, J_o, J_e). The protocol is unchanged: complex MPS, chirality pinned with
−ε Σ (−1)^j κ_j, ε = 0.02, at χ = 16 (60 sweeps), then released; two-site iDMRG at each χ of a ladder (20 mixer sweeps,
then mixer-free blocks of 20 sweeps until E, S and κ_stag change by less than 1e−11, 5e−6, 5e−6). ξ is from the
transfer-matrix spectrum in both parity sectors, excluding parity-cat partners. Local c = 6 ΔS/Δln ξ between successive χ;
"fit" = linear fit of S vs ln ξ over χ ≥ 48. `dmrg/an2.py` is the d2 contrib's table script, unchanged. Differences
from the d2 runs: I cap the mixer-free blocks at 15 (320 sweeps) for ladders and 8 to 10 for h scans to fit the
budget; the "conv" flag is in the logs. Fine h scans (`_s48`, `_s32`) warm-start from the previous h with a 10-sweep
ε = 0.02 chirality seed. No open-chain runs were done (budget); every c here is iDMRG only.

## (1) Calibration [numerical]

At U, h = 1.783, my run reproduces the stored ladder of `contrib/d2_xy_yx_chirality_imps_20261118/tables/target_ladders.txt`
to all printed digits at χ = 32, 48, 64 (E = −1.037810456646, −1.037857252380, −1.037875196509; S = 1.56613,
1.66783, 1.75088; ξ = 83.0, 107.8, 140.0; κ_stag = 0.0946, 0.0772, 0.0690). The c = 1 neighbour h = 1.776 also
reproduces (χ = 64: S = 1.84468, ξ = 215.4, parity cat). χ = 96 to 256 would have taken > 1 h on the shared 4 cores,
so I stopped there and use the stored χ ≤ 256 data for the uniform side: c = 1.973 ± 0.010 (χ ≥ 96) at h = 1.783. At
the χ range I can afford for the period-2 points, the uniform wedge already reads c_xi(48→64) = 1.9 to 2.0 at
h = 1.783, 1.784 and 1.97 (fit χ ≥ 96) at 1.782, while the c = 1 neighbour reads 1.03. So χ ≤ 96 does discriminate
c ≈ 2 from c ≈ 1 at this protocol.

## (2) Point A: J_e = 1.2, d_e = d_o/1.2, p_e = −1 [numerical]

| h | χ ladder | c (local, χ 48→64→96→128) | fit χ ≥ 48 | κ_stag (χ = 64) | pair amp. B = ⟨X_iX_{i+2} − Y_iY_{i+2}⟩ | ⟨Z⟩ |
|---|---|---|---|---|---|---|
| 2.000 | 32–128 | 1.12, 1.03, 1.01, 1.02 | **1.020 ± 0.002** | 2e−5 (→ 0) | −0.29 | 0.356 |
| 2.004 | 32–96 | 1.12, 1.07, 1.04 | 1.050 | 0 | −0.41 | 0.471 |

Scan at χ = 48 (chirality seeded at every h): κ_stag = 0 to 1e−4 at every h in 1.996 to 2.0095; ξ falls from 137
(1.996) to 84 (2.006), 31 (2.008), 18.5 (2.009), ⟨Z⟩ rises from 0.24 to 0.69. At χ = 32, 1.99 and 1.995 are parity-cat
c = 1 liquid states (⟨Z⟩ ≈ 0.21, as in the uniform c = 1 liquid). This is the uniform sequence (c = 1 liquid →
intermediate → gapped) with the c ≈ 2 wedge and the κ-locked strip removed. **c ≈ 2 window width at A: 0 (none seen
at Δh = 0.002 resolution).** The uniform chain at the same direct/NNN ratio has 0.0075.

## (3) Point B: J_e = 1.5, p_e = −1.6, d_e = 0.2 [numerical]

| h | local c (χ 32→48, 48→64, 64→96, 96→128; corrected after adversary round 3: the first value is 32→48) | fit χ ≥ 48 | κ_stag (χ = 32, 48, 64, 96) | dln κ / dln ξ | B | ⟨Z⟩ |
|---|---|---|---|---|---|---|
| 2.175 | 1.50, 1.16, 1.15, 1.08 | 1.137 ± 0.012 | → 0 | — | −0.20 | 0.388 |
| 2.180 | 5.6, 1.42, 1.18 (χ 48→64→96) | 1.27 (n = 3) | 0.14, 0.03, 0, 0 | — | −0.18 | 0.463 |
| 2.1815 | 2.17, 2.98, 3.40 (χ 48→64→96; κ collapses, not c ≈ 2) | 3.2 (unphysical; conv=False) | 0.157, 0.136, 0.108, … | −0.4 to −1.0 | −0.13 | 0.491 |
| 2.1825 | 1.79, 1.92, 1.87, 2.20 (χ 48→…→128) | **1.958 ± 0.046** (χ 48–128; χ ≥ 64 conv=False) | 0.164, 0.151, 0.141, 0.126 | −0.2 to −0.3 | −0.10 | 0.510 |
| 2.183 | 1.65, 1.50, 1.66 | 1.59 | 0.164, 0.155, 0.148 | −0.1 | −0.07 | 0.521 |
| 2.1835 | 1.60, 1.37, 1.48 | 1.43 | 0.165, 0.157, 0.152, 0.146 | −0.1 | −0.06 | 0.530 |
| 2.184 | 1.53, 1.34, 1.33 | 1.34 | 0.165, 0.158, 0.154, 0.150 | −0.05 | −0.03 | 0.541 |
| 2.185 | 1.58, 1.29, 1.26 | 1.27 | 0.161, 0.154, 0.152, 0.148 | −0.05 | +0.01 | 0.563 |
| 2.1875 | (χ = 48 only: ξ = 31) | | 0 | | +0.17 | 0.643 |

So B shows the uniform pattern (c = 1, then a κ-ordered c ≈ 2 wedge in which κ decays slowly with χ, then a κ-locked
strip, then a gap). The c ≈ 2 reading, however, is at the single grid point 2.1825, and the κ-ordered wedge is at most
≈ 2.1805 to 2.183 (corrected after adversary round 3). **c ≈ 2 window width at B ≈ 0.001 to 0.003, limited by the
grid** (Δh = 0.0005 inside 2.1815 to 2.1835, but 0.0015 between 2.180 and 2.1815), i.e. ≲ 0.02 in units of t_AA, against 0.0075 (0.06 t_AA) for the uniform chain at δ = 3/16 and about
0.008 at δ = 1/8 (the d2 contrib's table; the matched-ratio δ ≈ 0.15 lies between). The κ decay exponent in the B wedge
(dln κ/dln ξ ≈ −0.2 to −0.3) is smaller than the uniform wedge's (−0.43), i.e. B is closer to locking.

The pair amplitude B changes sign near h = 2.1845, but the c ≈ 2 sliver (2.1825) is not at that zero, so the
sliver is not simply "where the microscopic pairing vanishes". [numerical]

## (4) Point C (added in adversary round 3 from the author's finished `logs/scanC32.log`) [numerical, χ = 32 only]

χ = 32, chirality-seeded scan, h = 2.62 to 2.66: κ_stag ≤ 7e−4 everywhere (no κ order). ξ = 95, 92, 83, 78, 55 at
h = 2.62 to 2.645, collapsing to 10 at 2.65 and 8 at 2.655 to 2.66. Pair amplitude −0.25 to −0.34. No ladder was run,
so c is not measured at C. At χ = 32 C looks like A (no κ-ordered wedge). This is a single-χ reading, and no width is
claimed.

## Density and locking signs

* ⟨Z⟩ in the intermediate regions is comparable to the uniform wedge (U: 0.30 to 0.41 across 1.782 to 1.786; A: 0.30
  to 0.55; B wedge: 0.49 to 0.51). So the period-2 points are compared at similar density, unlike R8.
* Zero-momentum pairing: the NNN pair amplitude is 0.2 to 0.44 at A and 0.03 to 0.2 at B, against ≤ 0.01 at U for χ ≥ 96 (symmetry-forbidden there).
  This is consistent with the D = 0 cancellation holding only at second order (README R4) and not being protected by
  symmetry. It is not evidence that D_AA is relevant (see the Verdict; corrected after adversary round 3). A natural reading is that the induced pairing gaps the second mode at A (c = 1 throughout) and leaves only a
  sliver at B. [heuristic]
* κ locking: at B the chirality saturates (dln κ/dln ξ → −0.05) already at h = 2.183, only ≈ 0.001 above the
  sliver.

## Main objection

All c values are iDMRG at χ ≤ 128 with capped sweep counts, without open-chain cross-checks. The uniform candidate itself
needed χ up to 256 (iDMRG) and open chains to L = 384 for its c ≈ 1.97, and even there a slow crossover to c = 1 is not
excluded. A c ≈ 2 phase whose ξ(χ) only develops at larger χ could hide at A; but at A the χ = 48 to 128 ladder is
flat at c = 1.01 to 1.03 and κ is zero, which is the c = 1 signature and is not what the uniform wedge shows at the same χ.
The B sliver width is resolved only to Δh = 0.0005 to 0.0015. Only h = 2.1825 reaches χ = 128, and its χ ≥ 64 steps
and most χ ≥ 48 B runs stopped at the 320-sweep cap (conv=False), while the U calibration converged. At A the c ≈ 2
search grid is Δh = 0.002 (χ = 48, 0.0005 only above 2.0065), which is coarser than B's sliver. The A conclusion rests
on κ = 0 at every scan point and the flat c = 1 ladder, not on the grid. (corrected after adversary round 3)

## Files and runtimes (4 shared cores, 1 thread per run)

| file | what |
|---|---|
| `dmrg/p2ims.py` | period-2 copy of the d2 iDMRG driver. Example: `python p2ims.py do=0.1875 de=0.2 po=1 pe=-1.6 Jo=1 Je=1.5 h=2.1825 chis=32,48,64,96 corr=0 maxblk=15` (writes `out3/`) |
| `dmrg/an2.py` | d2 table script (unchanged); `dmrg/ladders.txt` is its output for all runs (`python an2.py chimin=48`) |
| `dmrg/hwin.py` | free-model c_free = 2 interval in h; output `dmrg/logs/hwin.log` |
| `dmrg/logs/` | run logs (RESULT lines, transfer-matrix spectra, sweep counts, wall times) |
| `dmrg/logs/`, `dmrg/npz/`, `dmrg/ladders.txt` | refreshed in adversary round 3 by re-running the author's `/tmp/p2run/collect.sh`. The committed copy had been taken at 08:24, before the 2.1815/2.183/2.1835/2.184 ladders, the χ = 128 run at 2.1825 and the C scan finished, so those table rows had no files behind them |
| `dmrg/npz/` | per-(h, χ) measurements (E, S, ξ, κ, pair amplitudes, TM spectra); states (.h5) not committed |

Runtimes: χ = 32 stage 1 to 1.5 min; χ = 48 2 to 4 min; χ = 64 3 to 6 min; χ = 96 6 to 12 min; χ = 128 ≈ 15 min (4
jobs in parallel). Total ≈ 70 min wall time.
