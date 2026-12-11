# Adversarial check of the d = 4 starting-points search

**Status: done for this session** (adversary agent, Claude Opus 5.5, 2026-12-11, about 2 h, 4 cores). No human has
reviewed this. All code here is independent: `bonds.py`, `edring.py`, `dmrg_open.py`, `fitc.py`, `ff_attack.py` and
`c2_check.py`. Nothing is imported from search_su2, search_clock or lit, or from the sibling `ed.py`. Every c below is a
[numerical] finite-size estimate unless it is tagged otherwise.

## Verdicts

| claim | verdict |
|---|---|
| C1 free-fermion cap c ≤ 2 | **stands with correction** (scope wording only) |
| C2 two copies = range-3 doubling; "c ≤ 3 at d=4 ⇒ c ≤ 3/2 for qubit chains" | **stands** (add the two-different-chains form) |
| C3 p4c c_half = 3.25: any c > 3? | value **reproduced** (3.253); the c > 3 reading is **broken**: open DMRG reads p4c below SU(4), and the soft mode is a high-spin multiplet that becomes the ground state just past p4c (ferrimagnetic-like level crossing); whether p4c itself has c = 3 is **not yet checkable** |
| C4 four-spin chain 4(S·S)(T·T), c ≈ 3 | **stands** (open DMRG matches SU(4) to ±0.01 up to L = 32) |
| C5 anisotropic SU(4), c ≈ 3 for Δ < 1 | **stands** at Δ = 0.5, 0, −0.5; "c = 3 is the maximum in the family" is **heuristic only** |
| C6 literature: Sp(4) integrable point "c = 2" | **broken / needs correction**: numerically c ≈ 3 (≥ 3 at L ≤ 32), not 2 |
| C7 headline "nothing robustly above 3 …" | **overstated**; corrected wording below |

## Methods (adversary)

* `edring.py`: plain full-space ring ED with a matrix-free numpy matvec, `scipy.sparse.linalg.eigsh`, and the half-ring
  entropy from an SVD (L = 8 takes seconds; L = 12 takes about 12 min on 4 threads).
* `dmrg_open.py`: TeNPy 1.1.1 two-site finite DMRG on **open** chains, with the bond decomposed into on-site matrix
  units E^{ij} ⊗ E^{kl}. Conservation: S^z for spin 3/2; U(1)³ colour numbers for SU(4) and anisotropic SU(4);
  (S^z, T^z) for the spin–orbital chain. Settings: mixer on, chi schedule as listed, at most 12 to 20 sweeps, and
  data stored per chi. Checked against exact open-chain ED at L = 8 for su4, p4c, four and xxz(0.5) (energies agree to
  1e-9, or 1e-6 at p4c, where chi = 128 already truncates).
* Estimator: **c_mid(L1, L2) = 6 [S_{L2}(L2/2) − S_{L1}(L1/2)] / ln(L2/L1)** on open chains, with L/2 in the same
  residue class mod 4 (L = 8, 16, 24, 32, 48). Fits to the profile S(ℓ) with one constant per residue class mod 4 turned
  out to be unreliable: the period-4 oscillation amplitude decays from the boundary. They are kept in `fitc.py` but not
  used. **Calibration is SU(4) itself, run with identical settings.**
* Raw data: `data/dmrg_open.jsonl` (full S(ℓ) per run and chi), `data/edring.jsonl`, `data/log_*.txt`.
* Two runs exceeded the 15 min guideline (p4c L = 16 at chi = 800 took 16 min; p4c L = 24 at chi = 900 took longer). p4c
  L = 32 at chi = 800 was stopped (projected at more than 35 min).

## C1 — free-fermion cap c ≤ 2 [proved claim]: stands with correction

Argument check:

* **Degree.** h(k) = i(A + B e^{ik} − Bᵀ e^{−ik}) has entries of Laurent degree in [−1, 1]. So z⁴ det h is a polynomial
  of degree ≤ 8, and it has ≤ 8 zeros on |z| = 1 counted with multiplicity. Correct.
* **Counting.** I checked c = N_0/4 on XX (4 crossings, c = 1) and on critical Ising (a double zero at k = 0 from the ±E
  pair, c = 1/2). The particle–hole pairing E(−k) = −E(k) is already inside the count: both ±E branches are counted,
  and the 1/4 absorbs the Majorana double counting. Tangential (even-order) zeros use up degree without adding to c,
  so the result holds as an inequality c ≤ N_lin/4 ≤ 2.
* **Flat bands.** If det h ≡ 0, analytic perturbation theory gives one band ≡ 0. The other bands are zeros of the λ¹
  coefficient of the characteristic polynomial, which has Laurent degree ≤ 3, so there are ≤ 6 crossings and c ≤ 3/2
  plus a degenerate sector. That is still ≤ 2. The claim's dismissal of this case is fine.
* **Attack.** `ff_attack.py` drew 20 000 random (A, B) and gave crossing counts {0: 12158, 4: 7701, 8: 141}. A hill-climb
  on the crossing count from 40 starts topped out at 8. Nothing exceeds 8. (The "12" printed for the four-strand bond is
  a grid artefact: that bond's zeros sit exactly on grid points.)
* **Scope (the correction).** Two things limit the claim.
  * "4 Majoranas per site, JW inside the chain" covers any choice of 4 anticommuting on-site Γ's with string Π P_i.
    Every such choice is related to the standard one by an on-site unitary, which leaves c unchanged. Leg-by-leg JW
    (two separate strings, with a Klein factor) is also covered.
  * It does **not** cover free-fermion-in-disguise or Γ-matrix/Kitaev-type solutions with emergent gauge fields. In
    those cases the effective fermion bilinears need not be nearest-neighbour in the fermion cell. The Clifford
    dimension count bounds the number of Majoranas per cell (≤ 4 + 2/L), but **not the range** of the effective
    hopping. With range r, the degree is 8r, so the dimension argument alone does not give c ≤ 2.

  Required wording: "[proved] for chains that are quadratic in Jordan–Wigner Majoranas built from on-site Clifford
  generators with a product-of-on-site-parities string; for other free-fermion solutions (disguise, emergent Z2 gauge) c ≤ 2 is
  [heuristic], because the dimension count bounds Majoranas per cell but not the range of the effective hopping."

## C2 — two copies = range-3 doubling; conditional remark: stands

* `c2_check.py` (independent): with the qubits ordered A_0 B_0 A_1 B_1 …, the d = 4 two-copy ring at L = 4 and the
  8-qubit range-3 ring Σ_i b_{i,i+2} are **the same operator** (difference 4e−15; spectra agree to 6e−14). E0(d = 4, L = 4)
  = 2 E0(qubit, L = 4) to 1e−14. So the claim is an identity, not only a spectral equivalence.
* The logic holds. Two identical copies have equal velocities and c(h4) = 2c(b) exactly. If any NN qubit chain had
  c > 3/2, its double would be a d = 4 NN chain with c > 3. So the d = 4 bound implies c ≤ 3/2 at d = 2. It is correct
  as a conditional, but **weak**: the d = 2 conjecture is c ≤ 1, so this only says the d = 4 conjecture is not
  independent of the d = 2 question.
* Requested addition (more general and equally true): "c(b_1) + c(b_2) ≤ 3 for any two NN qubit chains b_1, b_2 (decoupled
  legs; velocities may differ)." Also note it needs both copies to flow to CFTs. If the d = 2 candidate has a degenerate
  or unconventional IR, then "c = 4" for the double inherits that.

## C3 — spin-3/2 point p4c: value reproduced, c > 3 reading broken, overall status not yet checkable

Equivalence: `bonds.py` gives Σ λ_J P_J with λ = (0, 0.711, −0.644, −0.283) as −0.72197 X + 0.28923 X² + 0.10373 X³
− 1.3044, residual 2e−15. **Verified.** SU(4) swap = −1.125 X + 0.6111 X² + 0.2222 X³ + const = P_3 + P_1 − P_2 − P_0, also verified.

Ring ED (independent): p4c S_8(4) = 2.64831, S_12(6) = 3.08800, so **c_half = 3.253**. This reproduces 3.25. The
ground state is unique at both sizes. Gaps are 0.0539 at L = 8 (to a doublet) and 0.0370 at L = 12, so L·gap is about
0.43 to 0.44: a slow, linear, gapless-looking mode.

Open-chain DMRG (c_mid, Smid = S(L/2), chi is the largest run):

| model | L = 8 | 16 | 24 | 32 | 48 | c_mid(8,16) | c_mid(16,24) | c_mid(16,32) | c_mid(24,32) | c_mid(32,48) |
|---|---|---|---|---|---|---|---|---|---|---|
| SU(4) (calibration, c = 3) | 1.4347 | 1.8024 | 2.0075 | 2.1492 | 2.3403 (chi 600, trunc 5e-6) | 3.18 | 3.04 | 3.00 | 2.95 | 2.83* |
| p4c | 1.7875 | 2.1281 (chi 800, conv.) | 2.3191 (chi 600)† | 2.4091 (chi 400, trunc 2e-5)* | – | **2.95** | **2.83†** | **2.43*** | – | – |

\* Truncation-limited, so biased low. At comparable truncation (chi = 300, trunc 1.4e-5), SU(4) gives c_mid(16,32) = 2.93.
† The p4c L = 24 entropy is still moving with chi: 2.2853 at chi 300, 2.3191 at 600 (see the update below for chi 900).
Linear extrapolation in the truncation error gives about 2.324, so c_mid(16,24) ≈ 2.90.

What this shows:

* At identical sizes and settings, p4c reads **below** SU(4) on open chains: 2.95 vs 3.18 at (8,16), and about 2.9 vs
  3.04 at (16,24). On rings it reads above (3.25 vs 3.05 at (8,12)). An estimator whose sign flips with the boundary
  condition is a finite-size effect, not a larger c. **Nothing points to c > 3.**
* p4c needs much larger chi than SU(4) at the same L (trunc 3e-6 at chi = 600, L = 24, against 2e-7 for SU(4)). It
  has a slow mode (v about 0.15 on the ring) and near-degenerate open-chain levels (the open L = 8 gap is 0.016). This
  fits a phase boundary or a nearby level crossing, not a clean CFT at these sizes.
* What I cannot decide: whether p4c is still inside the c = 3 singlet phase or already at the singlet/high-spin
  transition in the thermodynamic limit. The crossing moves with L. Its finite-size precursor (a descending S = 3, 4
  multiplet) explains both the ring bump and the slow DMRG convergence. A c > 3 multicritical point is not supported:
  the neighbouring phase is ferrimagnetic-like, not an extra CFT sector.

Cut SU(4) → p4c. My parametrisation: μ = (1 − t) μ̂_SU4 + t μ̂_p4c, with λ_0 = 0 and unit-normalised μ̂. It
reproduces both endpoints, but t is my reconstruction of the teammates' cut.

**The key finding: p4c sits next to a level crossing into a high-spin ground state.** Exact L = 8 ED with the total
spin measured (`stot_check.py`, `data/stot_check.txt`):

| t | OBC: GS S; first excitation (gap, S) | PBC: GS S; first excitation (gap, S) |
|---|---|---|
| 0 (SU(4)) | 0; (0.124, mixed SU(4) multiplet) | 0; (0.327, SU(4) multiplet) |
| 0.85 | 0; (0.031, S = 3) | 0; (0.097, S = 4) |
| 1 (p4c) | 0; (**0.016, S = 3**) | 0; (**0.054, S = 4**) |
| 1.15 | **S = 7** (S = 8 at +0.001) | **S = 8** (singlet at +0.014) |
| 1.3 | **S = 8** | **S = 8** |

So the "slow mode" at p4c (ring v ≈ 0.15, L·gap ≈ 0.43) is a high-spin (S = 3, 4 at L = 8) multiplet that comes down
and crosses the singlet between t = 1 and t = 1.15. Beyond that the ground state is partially polarised
(ferrimagnetic-like, S = L at L = 8).

Open DMRG along the cut (S^z = 0 sector, chi 400):

| t | Smid at L = 8 / 16 / 24 | c_mid(8,16) | c_mid(16,24) |
|---|---|---|---|
| 0.85 | 1.639 / 2.016 / 2.218 | 3.26 | 3.00 |
| 1.15 | 2.266 / 3.136 / 3.270 | 7.5 | 1.97 |
| 1.3 | 2.006 / 2.688 / 2.791 | 5.9 | 1.53 |

At t = 1.15 and 1.3 the S^z = 0 state is one member of a large-S multiplet, and its entropy is a multiplet-counting
artefact, not a CFT entanglement. The bump does not grow into a larger-c region. It marks the approach to a
**singlet / high-spin level crossing, which is first-order-like** at L = 8; the order of the transition in the
thermodynamic limit is not determined. Within the singlet phase (t = 0.85) c_mid tracks SU(4): 3.26/3.00 against
3.18/3.04.

Required wording for C3: "p4c: ring c_half(8→12) = 3.25 [reproduced independently]. Open-chain DMRG at L ≤ 32 reads
p4c *below* the SU(4) calibration at equal sizes (c_mid(8,16) = 2.95 vs 3.18). Exact L = 8 ED shows the soft mode is
a descending S = 3–4 multiplet. Slightly beyond p4c along the cut, the ground state becomes high-spin (S = L at L = 8),
i.e. a singlet / ferrimagnetic-like level crossing. The 3.25 is a finite-size precursor of that crossing, not evidence
for c > 3. Whether p4c is c = 3 or at the transition is unresolved."

## C4 — four-spin chain 4(S·S)(T·T): stands

Open DMRG with U(1)×U(1). Smid = 1.4689, 1.8365, 2.0415, and 2.1830 (L = 32, chi = 600, trunc 7e-7):

| pair | four-spin | SU(4) |
|---|---|---|
| (8,16) | 3.18 | 3.18 |
| (16,24) | 3.03 | 3.04 |
| (16,32) | 3.00 | 3.00 |
| (24,32) | 2.95 | 2.95 |

It is indistinguishable from SU(4)_1 to ±0.01 at every size, so c = 3, consistent with SU(4)_1 (or SU(2)_2 × SU(2)_2
with equal velocities); the entropy cannot tell these apart. It is not "2 + slow crossover": a c = 2 system would give
c_mid well below 2.5 by L = 32.

Literature: x = y = 0 lies below the SU(4) point x = y = 1/4 on the symmetric line. I did not open Itoi–Qin–Affleck, so
"region V" membership stays [recalled]. Treat the region-V membership as unverified; the c = 3 value itself is
supported numerically.

Wording: "c = 3 [numerical, open-chain DMRG L ≤ 32, matches the SU(4) calibration to ±0.01]; the IR CFT (SU(4)_1 vs
SU(2)_2²) is not identified."

## C5 — anisotropic SU(4) exchange: stands at Δ ≤ 0.5; "maximum" is heuristic

Open DMRG, U(1)³, chi = 400:

| Δ | c_mid(8,16) | (16,24) | (16,32) | (24,32) |
|---|---|---|---|---|
| 1 (SU(4)) | 3.18 | 3.04 | 3.00 | 2.95 |
| 0.5 | 3.22 | 3.07 | 3.02 | 2.94 |
| 0 | 3.36 | 3.18 | 3.13 | 3.04 |
| −0.5 | 3.40 | 3.14 | 3.06 | 2.96 |

All three drift down with L, as SU(4) does, and they sit within +0.13 of it. This is consistent with a c = 3 line for
Δ < 1. The larger excess at Δ = 0 and −0.5 is the kind of slower convergence a marginal Cartan coupling produces. It
is not a rising c: every row falls with L.

Unchecked:

* Δ > 1, where the claim is a marginally relevant gap.
* Δ ≤ −1, where an FM-like or first-order transition is possible.

"SU(4)_1 c = 3 is the maximum in that family" was not tested beyond Δ ∈ [−0.5, 2] at L ≤ 12 by the team and
Δ ∈ {−0.5, 0, 0.5} here. Required wording: "c ≈ 3 at Δ = 0.5, 0, −0.5 [numerical, open DMRG L ≤ 32]; that c ≤ 3 on the
whole line is [heuristic] (marginal Cartan deformation of SU(4)_1)."

## C6 — literature spot-checks

1. **Sp(4) integrable point h = −(2/3)P_0 − 2P_2** (J_0 : J_2 = 1 : 3).
   * The other sign, +(2/3)P_0 + 2P_2, is positive semi-definite. Its ring ground state at L = 8 is an exactly
     zero-energy, highly degenerate manifold (≥ 6 states at E = 0 found). It is frustration-free and FM-like, not a CFT.
     So the critical sign is the one the survey says.
   * Open DMRG for the critical sign: Smid = 1.3437 (L = 8), 1.7410 (16) and 2.1054 (32, chi 400, slightly
     truncation-limited). This gives **c_mid(8,16) = 3.44, c_mid(16,32) = 3.15**, against SU(4) 3.18 and 3.00 at the same
     sizes.

   **c = 2 is excluded at these sizes**, since a c = 2 chain would give c_mid near 2.1 to 2.3. The data are
   consistent with c = 3, i.e. the J_0 < J_2 gapless SU(4)_1-like phase of Hung–Wang–Wu. The extra excess and the faster
   drift are what the marginal Sp(4)-breaking current–current term produces. c = 5/2 cannot be strictly excluded from
   the drift alone, but nothing favours it.

   Martins' abstract (fetched in this session: "fundamental Sp(2N) integrable model … argued to be described in terms
   of 2N Majorana fermions") gives **no coupling ratio and no regime**. The survey's tag "[read]" for "c = 2 at
   J_0 : J_2 = 1 : 3" is therefore an over-read: the ratio and the sign are the survey's own identification. The survey's
   "tension" paragraph should be resolved in favour of c = 3 [numerical].
2. **KK region V, c = 3.** Not opened by me. Numerically, x = y = 0 gives c = 3 (C4), which is consistent. Keep [recalled]
   for the region-V attribution.
3. **Takhtajan–Babujian coefficients.** I did not recompute them independently in this session. The search_su2 TB
   calibration (c_half 1.807 against 9/5) is indirect support that the bond is right.
4. **"c ≤ log₂ d free-fermion cap" attribution.** This is the project's own result (lit.md §2(a) / C1), not a
   literature theorem. It should be tagged [own], with C1's scope caveat (JW-local free fermions only).

## C7 — headline wording: overstated

What was actually sampled:

* SU(2) spin-3/2: 180 coarse points at L ≤ 8, plus about 8 points at L = 12.
* SU(2)×SU(2): 150 coarse points.
* Ladders: 10 points.
* Random/ES search: about 50 evaluations in 3 symmetry classes.

That is out of a 255-dimensional bond space (up to scale and constant). Small rings mislabel phases near boundaries
(p4c). The ES runs were tiny.

Required wording: "In the sampled families (SU(2)-invariant spin-3/2; SU(2)×SU(2) spin–orbital; Z4 clock/AT;
XXZ-type ladders; U(1)³ anisotropic SU(4); JW free fermions) and in a small random/evolutionary sample (≈ 50
evaluations), no point gave a size-converged c estimate above the SU(4)_1 calibration at the same sizes and boundary
conditions. Readings above 3 (ring c_half 3.25 at p4c; Casimir and single-ring artefacts) did not survive a change of
boundary condition or estimator. Outside the SU(4)_1 neighbourhood the largest readings were consistent with c ≤ 2. In
the 1D cuts examined, no c increased monotonically with a parameter. This is a screen of symmetric families, not a
search of generic d = 4 bonds; [numerical, L ≤ 12 rings and L ≤ 32 open chains]."

## Update log

* p4c L = 24 at chi = 900 and L = 32 at chi = 800 were stopped at the end of the session because they were over budget
  (35 min, still running). So p4c c_mid at L ≥ 24 stays truncation-limited, biased low.

## C8 (added 2026-12-11, for labels_r3 C3): spin-3/2 Pauli-channel bond −(r Π₀ + Π₂) at r = w₀/w₂ = 1.5

Question from the main d = 4 thread: does the ring reading c_chord = 4.29 at r = 1.5 (labels_r3/composites C3) survive
the open-DMRG-vs-SU(4) protocol? `edring.py` registry name `sp4r:<r>`; `dmrg_open.py` with Sz charges, χ up to 600,
data in `data/dmrg_open.jsonl` and `data/sp4r_*.log`. r = 1 is exactly (P − 1)/2, the SU(4) point (calibration).

| r | L | χ | trunc | S(L/2) (centre bond) | S(L/2 ± 1) |
|---|---|---|---|---|---|
| 1 (SU(4)) | 8 / 16 / 32 | 600 / 600 / 200 | 1e−25 / 4e−10 / 2e−5 | 1.435 / 1.802 / 2.121 | 1.697 / 1.950 / 2.204 |
| 1.5 | 8 / 16 / 32 | 600 / 600 / 400 | 0 / 5e−12 / 1e−9 | 0.641 / 0.682 / 0.685 | 1.414 / 1.428 / 1.429 |
| 2 | 8 / 16 / 32 | 600 | ≤ 4e−14 | 0.268 / 0.285 / 0.287 | 1.393 / 1.398 / 1.398 |

c_mid = 6ΔS(L/2)/ln 2: SU(4) 3.18 (8→16), 2.76 (16→32, χ = 200 only, truncation-limited); r = 1.5: 0.36, 0.03;
r = 2: 0.15, 0.02. Off-centre bonds: r = 1.5 0.12, 0.01.

**Verdict: r = 1.5 is gapped and dimerised, c = 0 [numerical, open DMRG L ≤ 32, converged].** The bond entropies
alternate strongly (0.69 vs 1.43) and saturate by L = 16, as in a dimerised phase, consistent with the literature's
dimerised J₀ > J₂ side of the Sp(4) line (lit/SURVEY.md). The ring c_chord = 4.29 is explained by the two
near-degenerate dimer ground states (k = 0, π) of a dimerised ring, matching the near-degenerate ground state the
labels_r3 adversary found. The SU(4)_1 basin of the Pauli family ends between r = 1 and r = 1.5 (not located).
