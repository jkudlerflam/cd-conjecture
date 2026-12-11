# search_su2: SU(2)-type d = 4 nearest-neighbour families

**Status: first pass complete** (Claude Opus 5.5, 2026-12-11; one ~2.5 h numerics pass; follow-ups listed at the end). Nothing here has had human review. Every c
below is a [numerical] finite-size estimate from rings with L ≤ 12, unless it is tagged [exact] (literature value for a
calibration model). No point here is an identified CFT. The SU(4)_1 reading of the period-4 region is an
interpretation that fits the data; it is not proven.

## Bottom line

* **Nothing above c = 3 was found.** In both the SU(2)-invariant spin-3/2 family (all 3 parameters) and the
  SU(2)×SU(2) spin–orbital family (all 3 parameters), the largest c belongs to a **period-4 region around the SU(4)
  point**. Across that region the size-difference entanglement estimator gives c = 3.0 ± 0.1, the same as the SU(4)
  ULS calibration (3.05). Larger raw numbers seen in the coarse scans (Casimir c of 4 to 40, single-ring entanglement
  "c" of 3.7 to 4.4) are all artefacts. Their sources are listed under "Artefacts" below.
* **No family shows c growing with a parameter.** Along three 1D cuts through SU(4), c stays flat to within the
  finite-size noise, and it falls to ≤ 2 in the other phases.
* Two-leg ladders with rung, diagonal and four-spin ring terms (a coarse 1D/2D slice) give at most about 2, the
  decoupled-leg value.

## Methods

* ED: the sibling team's momentum-sector `ed.py` (imported read-only), run in the U(1) sector S^z_tot = 0 for
  spin-3/2, or S^z = T^z = 0 for spin–orbital, or total S^z = 0 for ladders. For SU(2)-invariant bonds and even L, every
  multiplet has a member in this sector. Code: `core.py`, `families.py`.
* Estimators, from `core.py` and `confirm.py`:
  * Casimir: c = 6(e0(L1) − e0(L2)) / (π v (L2^-2 − L1^-2)), with v = L·ΔE/(2π) taken from the lowest level at
    k0 ± 2π/L. For period-4 phases only (4, 8) and (8, 12) are meaningful; for period 2, use (6, 8), (8, 10) and (6, 10).
  * Single-ring entanglement: S(ℓ) = (c/3) ln[(L/π) sin(πℓ/L)] + b, fitted for ℓ = 1..L/2 (or ℓ ≥ 2). This is biased
    upward by about +0.4 at L = 12 (see calibration). Use it only for comparisons at equal L.
  * **Size-difference entanglement (most robust here):** c_half = 3 [S_12(6) − S_8(4)] / ln(12/8), the half-ring
    entropy at L = 8 and L = 12. It needs no velocity, cancels the non-universal constant, and both sizes are
    commensurate with periods 2 and 4.
* iDMRG finite-entanglement scaling (sibling `dmrg.py`, no symmetries) was too slow here: about 330 s for χ ≤ 48 at
  SU(4), and not converged (c_fit = 2.70; consecutive slopes 1.5, 3.4, 2.6). It is not used for any claim.
* Scans: `scan_sphere.py` and `scan.py` (coarse, L = 4, 6, 8, 10), `cuts_su4.py`, `confirm.py` (L = 8, 12),
  `classify.py`, `summarize.py`. Data: `data/*.jsonl` and `data/*.json`, one JSON line per point.

## Calibration (exact c in brackets)

| model | Casimir | ring ent. (single L) | c_half(8→12) |
|---|---|---|---|
| SU(4) ULS swap chain [3] | (4,8) 3.62; (8,12) 3.18; v(12) = 1.561 vs π/2 | L=8: 3.48; L=12: 3.41 (ℓ≥1) / 3.51 (ℓ≥2) | **3.05** |
| spin-3/2 Takhtajan–Babujian, λ_J = H_J (harmonic numbers) [9/5] | (6,8) 2.02; (8,10) 1.92; (8,12) 1.89 | L=8: 2.12; L=12: 2.04 / 1.93 | **1.807** |
| spin-3/2 Heisenberg [1, with marginal crossover] | (8,10) 1.34 | L=8: 1.66 | – |
| two decoupled spin-1/2 Heisenberg chains (S·S + T·T) [2] | (8,10) 2.13; (6,10) 2.16 | L=10: 2.20 | – |
| two decoupled XX legs (sibling `models.two_xx`) [2] | (6,10) 2.12; (8,10) 2.09 | L=8: 2.19 / 2.11; L=10: 2.16 / 2.08 | – |

Calibration errors at these sizes: Casimir is +0.1 to +0.2 (worse at SU(2)_k points: +0.3 for spin-3/2 Heisenberg,
which has a marginal operator); single-ring entanglement is +0.1 to +0.5; c_half is +0.05 at SU(4) and +0.01 at TB (so c_half resolves about ±0.1 at these sizes when the velocity is O(1)). The iDMRG result
for SU(4) (2.70) has not converged.

## (A) Spin-3/2, h = Σ_J λ_J P_J

Parametrisation: μ = (λ1−λ0, λ2−λ0, λ3−λ0) on the unit sphere. This is the same family as the task's
cosθcosφ(S·S) + sinθcosφ(S·S)² + sinφ(S·S)³. The (θ, φ) grid is dominated by the cubic term (|S·S|³ reaches 11), which
puts about 80 % of a uniform (θ, φ) grid in the ferromagnet, so the projector sphere is used instead (`data/sphere_coarse.jsonl` = 70 (θ, φ)
points before the switch, all FM).

Coarse scan: 180 Fibonacci points, L = 4, 6, 8, Casimir and L = 8 ring entanglement (`data/s32_fib180.jsonl`). Classes
are assigned by ground-state momentum pattern (`classify.py`):

* FM / product, 53 points: E0/L is independent of L. Not a CFT.
* P2 (period 2, GS at k = π for L = 6), 38 points: Heisenberg / TB-like or dimerised. Casimir c(6,8) ≤ about 3.1, and
  the values above 2 sit next to level crossings (8·gap < 0.3).
* **P4 (SU(4)-like: GS at k = π for L = 4, degenerate for L ≡ 2 mod 4), 48 points**: Casimir (4,8) between 3.5 and 9,
  single-ring entanglement at L = 8 between 3.5 and 4.1.
* K0 (k = 0 at every L), 28 points: mostly gapped (L·gap grows) or close to the FM boundary.
* Other / incommensurate, 13 points, all next to the FM boundary: Casimir values of 30 to 240 come from a quadratic
  (z = 2) soft mode, and the entanglement is dominated by near-degenerate states.

L = 8 / 12 checks in the P4 region (`data/confirm_p4.jsonl`, `data/ent_8_12.json`):

| point | λ (λ0..λ3) | v(12) | Casimir (8,12) | ring ent. L=12 (ℓ≥1/ℓ≥2) | **c_half(8→12)** |
|---|---|---|---|---|---|
| SU(4) | (−1, 1, −1, 1) | 1.561 | 3.18 | 3.41 / 3.51 | **3.05** |
| p4top | (0, −0.382, −0.830, −0.406) | 0.097 (slow mode) | 8.3 (artefact, slow v) | 3.83 / 3.70 | **3.00** |
| p4b | (0, −0.077, −0.945, −0.317) | 0.227 (slow mode) | 5.9 (artefact) | 3.69 / 3.63 | **2.99** |
| p4c | (0, 0.711, −0.644, −0.283) | 0.148 (slow mode) | 5.5 (artefact) | 3.79 / 3.88 | **3.25** |
| p2top (period 2) | (0, 0.553, −0.654, −0.517) | 0.046, falling with L (z>1?) | 3.95 (unreliable) | 3.45 / 3.21 | 2.81 |

Straight-line cut in μ from SU(4) (t = 0) to p4c (t = 1), using c_half(8→12) and `data/confirm_cut.jsonl`:
t = 0: 3.05; t = 0.5: 3.04 (Casimir (8,12) 3.68, v = 0.38); t = 1 (p4c): 3.25; t = 1.3: 2.77, where the L = 12 ground
state moves to k = 0, i.e. the period-4 phase has been left. The runs at t = 0.85 and 1.15 were launched but ended without output (process terminated), so they have no data; their L = 8 velocities were 0.23 and 0.021.
So the only c_half above 3.1 in the spin-3/2 family sits just inside the edge of the period-4 region, where the velocity
collapses (0.15) and the low spectrum compresses. A finite-size bump at a phase boundary is the most likely reading.
An enhanced c at a multicritical boundary is not excluded at L ≤ 12.

p4top and p4b have a compressed low spectrum: many levels, with spins 0 to 4, within 0.06 to 0.19 at L = 8, against
bond couplings of about 0.8. They also have a slowly dispersing linear mode (L·gap about 0.47 at both L = 8 and 12).
This breaks the velocity-based Casimir estimate and inflates the single-ring entropy constant. The size-difference
entropy nonetheless gives c = 3.0. I read this as SU(4)_1-like physics with a soft high-spin multiplet nearby, perhaps
a nearby first-order line. Not resolved.

1D cuts through SU(4), λ = (−1, 1, −1, 1) + t δ, t ∈ [−1, 1], L = 4, 6, 8 (`data/cuts_su4.jsonl`). In the table, c(4,8)
is the Casimir estimate and ent8 the L = 8 single-ring entanglement:

* δ = P_0 (stays on the Sp(4)/SO(5) line λ1 = λ3): c(4,8) runs from 3.62 at t = 0 to 4.4 at |t| = 1; ent8 runs from 3.48
  to 3.6. L·gap collapses at t ≈ −0.9 (a transition). The rise away from SU(4) is what a marginal Sp(4)-breaking
  operator (log corrections) would produce. It is not evidence for larger c.
* δ = P_2: similar behaviour, with a level crossing at t ≈ +0.6 to 0.75.
* δ = P_3 − P_1 (breaks Sp(4) down to SU(2)): **flat**. c(4,8) stays between 3.41 and 3.62 and ent8 between 3.48 and
  3.56 over the whole cut. This is consistent with an extended SU(4)_1-like (c = 3) region in a direction with no Sp(4)
  symmetry.

Conclusion (A): the largest c in the spin-3/2 SU(2) family is about 3. It appears on an extended period-4 region that
contains the SU(4) point. There is no sign of c > 3 and no growth with a parameter. [numerical, L ≤ 12]

## (B) Spin–orbital SU(2)×SU(2), h = cosα cosβ S·S + sinα cosβ T·T + sinβ 4(S·S)(T·T)

The coarse scan uses 150 Fibonacci points, L = 4, 6, 8, 10 and the L = 10 ring entanglement (`data/so_fib150.jsonl`). The SU(4) point is
(1, 1, 4)/√18, where 4h = swap. Classes:

* P4 (SU(4)-like), 22 points, all with sinβ ≳ 0.5: a large region around the SU(4) point that extends to the pure
  four-spin chain.
* (0,3,0,5) pattern, 51 points: one factor is ferromagnetic, with a quadratic magnon (L·gap ∝ 1/L), times a Heisenberg
  chain in the other factor. The Casimir values of 5 to 40 are artefacts of z = 2. The constant single-ring entropy
  2.49 comes from a product of an FM factor and a Heisenberg factor.
* k = 0 everywhere, 60 points: mostly gapped (sinβ < 0, L·gap grows). The two-decoupled-Heisenberg line gives about 2.1.

L = 8 / 12 checks (`data/confirm_so.jsonl`, `data/ent_8_12.json`):

| point | bond | Casimir (8,12) | ring ent. L=12 | **c_half(8→12)** |
|---|---|---|---|---|
| SSTT_only | h = 4 (S_j·S_{j+1})(T_j·T_{j+1}) (no free parameter) | 3.14 (v = 0.847) | 3.44 / 3.54 | **3.07** |
| so_p4a | −0.40 S·S − 0.04 T·T + 0.91·4(S·S)(T·T) | 7.4 (slow v = 0.33: artefact) | 3.57 / 3.67 | **3.13** |

The pure four-spin chain Σ 4(S·S)(T·T) matches SU(4) ULS on every estimator at the same sizes. That makes it a
**structurally different c ≈ 3 point**: it has only SU(2)×SU(2) symmetry, and 4(S·S)(T·T) = SWAP − (P^S + P^T)/2 + 1/4,
where P^S and P^T are the spin and orbital swaps. [numerical; c = 3 is not identified]

Ladders, `ladder(Jleg = 1, Jr, Kd)` with ring-like term Kd·4(S_j·T_{j+1})(T_j·S_{j+1}), on a grid Kd ∈ {−1, −0.5,
0, 0.5, 1} × Jr ∈ {0, 0.5, 1}, L ≤ 10 (`data/ladder_cut.jsonl`, incomplete: 10 of 15 points). Casimir c(8,10) ≤ 2.3, and
the highest values are at points where L·gap grows (gapped). Nothing above the decoupled-leg value of 2.

## Candidates (bonds written out; all [numerical], none above c = 3)

Here "params" is the number of real parameters of the family point up to scale and constant. "max/min" is the ratio of
the largest to the smallest nonzero |coefficient| in the stated basis.

1. SU(4) ULS, h = swap = (−1, 1, −1, 1)·(P_0..P_3) = −1.125 S·S + 0.6111 (S·S)² + 0.2222 (S·S)³ + const.
   max/min 5.06. c_half 3.05. [calibration]
2. Four-spin spin–orbital chain: h = 4 (S·S)(T·T). 0 free params, max/min 1. c_half 3.07, Casimir (8,12) 3.14.
3. so_p4a: h = −0.40 S·S − 0.04 T·T + 3.64 (S·S)(T·T). 2 params, max/min 91 (the T·T term is negligible). c_half 3.13.
   This has the highest c_half here, but it is within noise of 3.
4. p4top (spin-3/2): λ = (0, −0.382, −0.830, −0.406), i.e. h = 0.0120 S·S + 0.0773 (S·S)² + 0.0034 (S·S)³ + const.
   2 params, max/min 22.7. c_half 3.00.
6. p4c (spin-3/2): λ = (0, 0.711, −0.644, −0.283) = −0.722 S·S + 0.2892 (S·S)² + 0.1037 (S·S)³ + const; 2 params, max/min 7.0. c_half 3.25: **the largest c_half found** (*adversary C3: not evidence for c > 3 — open DMRG at L ≤ 32 reads below the SU(4) calibration, the soft mode is a descending S = 3–4 multiplet, and just past p4c the ground state turns high-spin; 3.25 is a finite-size precursor of that level crossing*), but it sits at
   a phase boundary with v ≈ 0.15, so it is unresolved and probably a finite-size bump.
5. p4b (spin-3/2): λ = (0, −0.077, −0.945, −0.317), i.e. h = −0.2236 S·S + 0.1803 (S·S)² + 0.0413 (S·S)³ + const.
   max/min 5.4. c_half 2.99.

## Artefacts to watch for (all seen here)

* Period 4 combined with L ≡ 2 mod 4: a degenerate ground state, so Casimir pairs that include L = 6 or 10 are
  meaningless (values of 30 to 10⁴).
* An FM factor or proximity to an FM phase gives a quadratic magnon: v ∝ 1/L, so the Casimir estimate blows up.
  Classify with the L·gap trend.
* Compressed spectra or slow linear modes: the velocity-based Casimir estimate fails, and the single-ring entropy
  constant is inflated by up to +0.4. The size-difference entropy is immune to both.
* Frustration-free points, such as Σ P_3 alone, have a macroscopic zero-energy ground-state manifold. They were
  skipped.

## What next

* Run c_half(8→12) over the whole P4 region and over the P2/K0 boundaries (each L = 12 point takes about 5 min on one core).
* L = 16 with DMRG on the pure four-spin chain and on p4top, to test whether the slow mode is a separate gapless sector
  (which would give c > 3) or an SU(4)_1 multiplet split by marginal terms. Ring entanglement does not indicate the
  former.
* iDMRG with symmetries (U(1) or SU(2)), since the generic run is too slow at d = 4.
