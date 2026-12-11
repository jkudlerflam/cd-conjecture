# Adversary pass on nscaling/ and toy_calibration/

2026-12-11. Claude Opus 5.5 (team adversary of d8_chiral_stability) for Sal Pace. No human review. All checks below use
my own code in this folder. I import no teammate scripts. I take the transfer T from the pre-existing
`d8_arbitrary_chirality_20261207/audit_intervals.physical_transfer` and use tenpy for the toy. Tags are as in
CONTRIBUTING. [checked] means that I recomputed the claim independently and it agreed.

Verdict key: **stands** (no change needed), **corrected** (true after a wording or number change, which I applied to
the README and marked "(corrected after adversary, see adversary/ATTACK.md)"), **broken** (false as stated).

## Independent computations

| script | what | runtime |
|---|---|---|
| `adv_fermi.py n e beta [grid]` | Fermi points of h(k) = e^{ik}T + e^{−ik}Tᵀ + uI + iβuJ, found from sign changes of det h(k) on a k-grid and refined with mpmath findroot. This is a different method from nscaling's polynomial roots on \|z\| = 1. It also gives all quartic (pairs of distinct pairs) and sextic (disjoint triples) mismatches → `adv_fermi_*.json` | 3 s (n = 3) … 1 min (n = 5) |
| `adv_chi00.py n e beta N` | static orbital susceptibilities χ00(q), χ11(q) of the free rail (T = 0 Lindhard, N k-points) | s |
| `toy_band_adv.py` | toy band, μ at ν = 1/4, Fermi points, velocities, q(φ) | 1 s |
| `toy_idmrg_adv.py phi V chis out` | own tenpy iDMRG (Lu = 8, U(1)), cold start, χ ramp; E, ξ in charge sectors 0, 1, 2 → `data/idmrg_adv_*` | 2–12 min |
| `toy_seed_check.py phi_target V out` | unlocked seed rerun with explicit energy evaluation → `data/seedcheck_*` | ~20 min |
| `toy_seed_adv.py phi_seed phi_target V out` | two seeds: one unlocked, from φ = 0.3 at χ = 64, and one cold. Both are continued at the target φ with χ = 96, 128 and no mixer → `data/seed_adv_*` | ~15 min |

## A. nscaling/README.md

### A1. Independent Fermi data and "no exact resonance" (claims 2, 4, 5) — **stands for the listed members** [checked]

`adv_fermi.py` reproduces the following to every printed digit: the Fermi points, F, the velocities, the Fermi
weight on the last orbital (0.9993/0.9998 at n = 3), q4_min with its process, and q6_min. The members checked were
n = 2 e = 6; n = 3 e = 9, 10; n = 4 e = 14; and n = 5 e = 18 (all β = π/3). For example, n = 3 e = 10 gives
q4_min = 2.79913e-5 (L0R4←L1R3) and q6_min = 0.80867, and n = 5 e = 18 gives 1.19261e-5 (L1R5←L2R4). None of these
members has an exact non-forward quartic or sextic resonance.

### A2. "q_min ∝ χ exactly; always the chirality-split Cooper channel between partner points; not a coincidence quantity" (claims 3, 4) — **broken as stated; corrected**

I scanned β at fixed u (n = 3, e = 10). Partner points are k ↔ −k, i.e. 0↔5, 1↔4, 2↔3.

| β | q(L0R5←L1R4) partner | q(L1R4←L2R3) partner | q(L0R4←L1R3) **non-partner** |
|---|---|---|---|
| 0 (real) | 0 | 0 | +1.0141e-4 |
| 0.1 | −6.95e-6 | −7.07e-6 | +9.44e-5 |
| 0.25 | −1.738e-5 | −1.768e-5 | +8.39e-5 |
| 0.5 | −3.475e-5 | −3.536e-5 | +6.64e-5 |
| π/3 | −7.278e-5 | −7.405e-5 | **+2.799e-5** (= table 1's q_min) |

The partner (Cooper) channels are indeed ∝ χ. The reported minimum at β = π/3, however, is the **non-partner**
channel L0R4←L1R3. It has a non-chiral part ∝ u (an accidental near-equal spacing of the Fermi points, present
already in the real member), and the chiral part cancels it partially: q = u(a − bβ). The same holds at n = 5, e = 18:
L1R5←L2R4 is non-partner, with q = 4.15e-5 at β = 0.5 and 1.19e-5 at π/3. Table 1's own labels show non-partner
minima also at n = 10 e = 38 (L1R9←L3R7) and n = 12 (L0L1←L5R11, which is not even LR←LR). On the plateau, q_min ∝ u
at fixed β holds exactly: n = 3, e = 10…13 gives 2.799e-5, 2.770e-6, 2.769e-7, 2.769e-8.

**Exceptional slopes exist.** q(L0R4←L1R3) changes sign at **β\* ≈ 1.44219 (n = 3)**. At e = 12 it is 2.8e-12 at
β = 1.44219 and 4.2e-12 at 1.4422, against 1.0e-6 for the partner channels, and at e = 14 it is 4.5e-14. By continuity
there is an exact non-forward LR←LR quartic resonance on this chiral ray for every small u. The analogous zero at
n = 5 is near β\* ≈ 1.27 (linear interpolation, not refined) [numerical]. This does not contradict
d8_arbitrary_chirality: its theorem fixes the slope (π/3, or a rational slope accepted by an exact test) and excludes
finitely many u. It does contradict the sentence "chiral members (χ ≠ 0) have no exact non-forward resonance". It
also means that q_min/u at fixed β is the distance from β to the nearest exceptional slope (times a slope factor).
That *is* a coincidence quantity, and the number of candidate processes grows like F⁴.

Required edit (applied): claim 3 → "q_min ∝ u at fixed β on the plateau; in β it is affine, u|a − bβ|, and it is
∝ χ only for partner (k ↔ −k) Cooper channels. At n = 3, 5 (and per table 1 at n = 10, 12) the minimal channel is
non-partner, with a non-chiral part. Exceptional slopes with an exact resonance exist (n = 3: β\* ≈ 1.4422)." In
claim 4, "Generic counting ... is not what controls q" → "q_min is controlled by the distance of β from exceptional
slopes, not by F⁴ random sums". In claim 5, add "for the listed slopes; not for every chiral slope". The top-level
README sentence was also corrected.

### A3. t_c(n) ≈ 10^{−0.6n²} (claim 9) — **broken as a critical coupling; corrected to a validity bound** [checked]

* The external audit (sweep9/d8_fragility_nscaling.md) is **confirmed**. For every n ≥ 3 the "t_c estimate" column
  equals t_pert = √(0.1/(0.851|c01|)) to the printed digits (recomputed from the table's c01). The "with induced"
  column exceeds t_pert by a factor of 1.4, 18, 24–110, ~1e3, 6e4, 3e5–4e6, 6e6, 7e7 and 5e9 for n = 3, 4, 5, 6, 8, 10,
  11, 12, 14. log10 t_pert = −½ log10|c01| − 0.47, so the fit −0.6n² − 1.5n + 1.0 is just |c01(n)|^{−1/2}. Only at
  n = 2 is the estimate (1.5e-5, 2.5e-5) a flow result.
* χ00(π): my independent Lindhard sum gives **0.9005 (n = 2, e = 4 and 6) and 0.9011 (n = 3, e = 9 and 10)**, against
  the borrowed 0.851 (from the n = 2 COEFFICIENT member). This lowers t_pert by 3 %, which is immaterial.
* Orbital 1 was not considered. My χ11(π) = 1.1e4/|T00| (n = 2, 3; T11 = 2.27e-4 makes orbital 1 a narrow, deep band
  for n ≥ 3). The same criterion applied to orbital 1, |c01|t²χ11 < 0.1, would lower the window by ≈ 11× in t
  [heuristic]. The n-scaling is unchanged, but the prefactor is uncertain at this level.
* HF for n ≥ 4 (precision of order 1e-28 relative at n = 4) is still not done, as the audit says. I did not attempt it.

Required edit (applied): t_c(n ≥ 3) → "t_pert(n), the deep-orbital validity bound of the leading-band one-loop input.
No critical coupling is determined for n ≥ 3. The heuristic flow with the induced vertex finds no instability below
t_pert." Use 10^{−0.6n²} only as the scaling of that window.

### A4. "Nothing found kills the chiral members at a finite n" (claim 10) — **corrected (overstated)**

What survives is this: at one loop, for β = π/3, D = 4^{n+4}, the listed e and n ≤ 14, no exact resonance occurs and
λ_c shows no n-trend. The heuristic therefore supports gaplessness for t < t_pert(n). It is overstated because:
(i) above t_pert nothing is known, in either direction, so "t_c(n) → 0 like 10^{−0.6n²}" is the shrinking of a
validity window, not of a critical coupling; (ii) exceptional slopes give exact resonances (A2), so the statement is
slope-specific and q_min is not uniform in β; (iii) the super-exponential law is tied to D = 4^{n+4} (at fixed D it
is exponential, and whether small D keeps F_n is untested); (iv) the toy calibration (B below) shows that the
one-loop switch-off is optimistic, so every λ_c in table 2 is an upper estimate; (v) there is no HF for n ≥ 4.

### A5. Claims 1, 6, 7, 8 — **stand (not attacked independently)**

Claim 8 (c01 ∝ D^{−7}, n ≤ 5) was confirmed by the external audit. I did not re-run the flows (claim 6) or the
junction extraction (claim 7).

## B. toy_calibration/README.md

### B1. Band, Fermi points, q(φ) — **stands** [checked]

`toy_band_adv.py` gives, at φ = 0, μ = −1.70712 and k = ±0.9041, ±1.6895 with v = ±2.316, ±2.926 (order L R L R).
The pocket width is 0.785 = π/4 and the double-well minima are at cos k = 1/4 (k = ±1.318). The ratio q/φ is 1.3571,
1.3568, 1.3557, 1.3548, 1.3538 and 1.3495 at φ = 0.05, 0.1, 0.2, 0.25, 0.3 and 0.45, which reproduces the q-table.
The 16-fermion umklapp identity is 4(k0 − k1 + k2 − k3) = −4·(π/2) ≡ 0, exact for every φ.

### B2. Gapped/gapless diagnosis at V = −1.5 — **stands; the boundary bracket is confirmed** [checked]

Own iDMRG results (E per site; ξ in sites; ξ1 is the charge-1 sector):

| q (φ) | run | χ = 32 | 64 | 96 | 128 | verdict |
|---|---|---|---|---|---|---|
| 0.136 (0.1) | cold | ξ1 12.2 / ξ0 14.1 | 15.8 / 32.7 | 17.86 / 47.1 | 18.71 / 69.0 | locked; ξ1 saturates while ξ0 grows. E(96) = −0.6247577 and ξ1(96) = 17.86 equal toy's values |
| 0.203 (0.15) | cold | 12.2 / 14.0 | 15.8 / 32.7 | 17.87 / 47.1 | 18.72 / 69.0, E = −0.62459593 | locked |
| 0.203 (0.15) | **unlocked seed** (φ = 0.3, χ = 64: ξ1 = 100 > ξ0 = 60) | — | — | 17.93 / 47.1 | 18.74 / 68.9, E = −0.62459588 | **relaxes to locked**, same E to 5e-8 |
| 0.271 (0.2) | cold | 12.2 / 14.0 | 15.8 / 32.7 | 17.88 / 47.1 | 18.73 / 69.0, E = −0.6243596 | locked |
| 0.271 (0.2) | unlocked seed | — | — | ξ1 49.6 > ξ0 32.2; dmrg E −0.6243745, **explicit E −0.6241699** | ξ1 53 / ξ0 28; dmrg E −0.6248795, **explicit E −0.6238901** | non-canonical (norm_err 1e-2), stuck above locked |
| 0.339 (0.25) | cold | 12.2 / 14.0 (locked, metastable) | 15.8 / 32.7, E = −0.6240262 | ξ1 58.6 > ξ0 30.6, E = −0.6244786 | (non-variational jump, E = −0.62342; discarded) | unlocked, lower by ≈ 4e-4 than the locked branch |
| 0.406 (0.3) | cold | locked-looking | ξ1 100 > ξ0 60 | E = −0.6244046, ξ1 31 > ξ0 14 | — | unlocked |

So q_c(V = −1.5) > 0.203 is established by variational two-seed evidence (canonical runs, energies agreeing to 5e-8). On the unlocked side, q = 0.339 and 0.406 have ξ1 > ξ0 and a tenpy-estimated energy ≈ 4e-4 below the locked branch. That energy is the dmrg `info["E"]` estimate, which **I found unreliable for jumped/seeded runs** (next paragraph), so q_c < 0.339 is supported but not airtight from my runs. Against one-loop q_c^{1L} = 0.094, the ratio is **∈ (2.2, 3.6)**,
consistent with the claimed ≈ 2.9. The locked state at q ≤ 0.203 is not a finite-χ artefact: ξ1 converges
(increments 3.6, 2.1, 0.9 → ξ1(∞) ≈ 19.5) while ξ0 and ξ2 grow ∝ ξ_χ, and an unlocked seed decays into it. Finite χ
*does* produce spurious locking on the other side: at χ ≤ 64 the cold start at q = 0.339 and 0.406 sits in the
locked branch. I also reproduced the non-variational χ-jump pathology (q = 0.339, χ = 128). Both of these confirm
the README's warning that only two-seed energy comparisons count. The point estimate q_c = 0.27 rests on the
E∞ = E(χ) + a/ξ_χ² extrapolation (branch difference 3e-6 versus extrapolation corrections of about 1e-6) and is
softer than the bracket.

**Warning on energies (q = 0.271, `toy_seed_check.py`).** The unlocked seed continued at q = 0.271 became non-canonical
(norm_err ≈ 1e-2). Tenpy's returned iDMRG energy was −0.6248795 at χ = 128, apparently 5e-4 *below* the locked
branch. The explicit evaluation from ⟨c†c⟩, ⟨n n⟩ gives −0.6238901, 4.7e-4 *above* it (χ = 96: −0.6243745 against
−0.6241699 explicit). The dmrg-estimate error is therefore up to 1e-3, much larger than the 3e-6 branch degeneracy
that fixes q_c = 0.27 in the README. **Required action (toy agent):** recompute the branch energies in `branch.py` /
`compare.py` explicitly from expectation values (or after confirming a canonical form) before quoting q_c to better
than the bracket. My runs leave q = 0.271 undecided, because the unlocked seed got stuck. A caveat has been added to
the toy README.

### B3. Claims 1–8 numerics — **stand**, with one wording fix

Claim 5 says "q_c ξ₁(q=0) ≈ 6–8", and the caveat section says 7–8. From the table, q_c ξ₁ = 7.0–9.5 (V = −1.25),
6.2 (−1.5), 6.1–7.4 (−1.75) and 5.3–6.5 (−2.0), i.e. **≈ 5–9.5**. Edit applied. I did not re-run fragility.py
(claim 6) or HF (claim 8).

### B4. Claim 7 "one-loop switch-off optimistic, true q_c ≈ 3.1× one loop" — **stands in the calibration window; corrected scope**

The factor is a strong-coupling number (vertex 0.2–0.45, ℓ* ≈ 1–2.3). It combines two pieces. The first is
ξ_true/ξ^{1L} ≈ 2.2 at q = 0, which is a beyond-one-loop correction to the flow time. For a marginal flow,
dg/dℓ = g² + b g³ gives ℓ* = 1/g + b ln g + O(1), so this ratio is not a constant but ∝ g^{−b}, and it can grow
or shrink logarithmically as g → 0. The second is the C–IC factor q_c ξ ≈ 5–9.5, a property of the sine-Gordon
fixed point that depends on the relative-mode Luttinger parameter. The README's caveats say this. Required edit
(applied): state that 3.1 is calibrated only at ℓ* ≤ 2.3, and that the weak-coupling ratio is unknown up to a
factor e^{O(ln 1/g)}.

### B5. Claim 10 (t_c, n = 2: 1.13e-4 → 0.95e-4) — **corrected (an extrapolation; the scale argument is better put kinematically)**

The arithmetic is right: ℓ_eff = ln(3.1·0.41/1.92e-4) = 8.80 and √(6.25/8.80) = 0.84. Carrying a strong-coupling
factor to ℓ ≈ 6, g ≪ 1 is not justified quantitatively (B4). A more robust statement uses only the C–IC fact that the
Cooper phase locks iff the flow becomes strong at a momentum scale ≳ q/(5–9.5). This is the scale at which the
chiral_rg theorem's **Lemma 5** places its infrared cutoff, r₀ ≤ γ/8. Below that scale every non-forward quartic
vanishes kinematically, whatever the coupling. Lemma 5 is not affected by the calibration. It is pure momentum
conservation and holds for any kernel, given dressed shifts ≤ γ/16. What the toy calibrates is how far down the
*near-resonant* Cooper channel must be controlled. The toy says it must be controlled to ≈ q/7, i.e. to
ℓ_q + ln 7 ≈ ℓ_q + 2. The theorem's choice r₀ = γ/8 (ℓ_q + ln 8 = ℓ_q + 2.08) already includes this. So the toy
**supports the theorem's scale bookkeeping**. It refutes only the one-loop heuristic "switch off at ℓ_q" used for
numerical t_c. In the theorem, the ≈ 13 dyadic scales above γ/8 are "integrated with crude bounds". The calibration
implies that this crude step, not Lemma 5, is where the beyond-one-loop C–IC physics must be excluded: it needs
λ·(ℓ_q + 2) small, with a constant the toy cannot supply at weak coupling. Using ℓ = ln(8Λ/γ) = 8.33 for the n = 2
member gives √(6.25/8.33) = 0.87, so 1.13e-4 → ≈ 1.0e-4, the same size as the README's 0.95e-4. The HF margin
(≲ 4e-5) remains the binding bound for n = 2. Edit applied: the number is relabelled [extrapolation], and a sentence
on Lemma 5 was added.

### B6. Claim 9 (higher-order processes irrelevant) — **stands** (kinematics checked; B1)

## Summary of verdicts

| file | claim | verdict |
|---|---|---|
| nscaling | 1, 6, 7, 8 | stand (not independently attacked; claim 8 confirmed by sweep 9) |
| nscaling | 2, 4 (numbers), 5 (listed members) | stand [checked] |
| nscaling | 3 (q_min ∝ χ, partner Cooper, not coincidence) | **broken → corrected** (affine in β; exceptional slope β\* ≈ 1.4422 at n = 3) |
| nscaling | 5 (as a statement about chiral members generally) | corrected (slope-specific) |
| nscaling | 9 (t_c(n) ≈ 10^{−0.6n²}) | **broken as critical coupling → corrected to validity bound t_pert ∝ \|c01\|^{−1/2}**; χ00 = 0.90, not 0.851 (3 % effect) |
| nscaling | 10 (no finite-n kill) | corrected (overstated; window, slope, D, one-loop optimism) |
| toy | band, Fermi points, q ≈ 1.36φ | stands [checked] |
| toy | gapped diagnosis / q_c(−1.5) | stands: q_c > 0.203 [checked]; q_c < 0.339 supported; 0.27 point value needs explicit energies (dmrg E-estimate error up to 1e-3 in jumped runs); ratio 2.2–3.6 |
| toy | 5 (q_c ξ range) | corrected (5–9.5) |
| toy | 7 (factor 3.1) | stands in window; scope corrected |
| toy | 10 (t_c 0.95e-4) | corrected: extrapolation; kinematic restatement via Lemma 5 |
| top README | "chiral members have no exact non-forward resonance" | corrected |

## C. Round 2 (2026-12-11): velocity_scaling/README.md, toy withdrawal, top README

Same rules as above: my own code (`adv_hf_check.py`, new), no teammate scripts imported. Edits applied are marked
"(corrected after adversary round 2)".

| script | what | runtime |
|---|---|---|
| `adv_hf_check.py FERMI MODEL [nodes panels]` | first-order HF of the full t¹⁴ H4, independent of `hf_shift.py`: own Fermi points (findroot), own eigenvectors and Hellmann–Feynman velocities, correlators by Gauss–Legendre on panels with breakpoints at the Fermi points and geometric refinement at \|k\| = π/2 (where all bands −2T_jj cos k meet in nested avoided crossings), quasiparticle energy as the directional derivative of the one-junction Wick energy ⟨H4⟩(Γ) (central difference, exact for a quadratic). Also reports the shift of the minimal quartic mismatch and t_res where first-order HF closes it. Outputs `logs/advhf_*.json` | 1 s (n = 2) … 1 min (n = 3, 48×8) … 15–30 min (n = 4, 5) |

### C1. t-power bookkeeping (claim 9, table 3, verdict bullet 1) — **stands**

* Nothing payload-dependent below t¹² and no extra one-body term at t¹²: the whole t¹² one-body operator *is* the
  band h(k) (with u, χ scheduled ∝ τ = t¹²), so Fermi-point splittings and margins q at order t¹² are part of the
  definition of v and q, not a perturbation of them. In band units q is t-independent.
* HF of the t¹⁴ vertices gives one-body terms at t¹⁴, i.e. t² relative to the band, at fixed n. I checked the units
  directly: dE_a ≈ 13–16 t² (n = 2 e = 6) in units t¹²\|T00\|, against v ≈ 3e-4. The second-order (induced) terms are
  t⁴, t¹⁵ is t³ whatever its coefficient. So "every dimensionless coupling → 0 as t → 0 at fixed n" holds; the
  open t¹⁵ coefficient only moves t_*(n).
* "μ absorbs the common part": legitimate. Payload number is conserved, so μ is fixed by the filling,
  δμ = Σ_a dE_a/\|v_a\| / Σ_a 1/\|v_a\| over all 2F points (what `hf_shift.py` does). Only one combination is removed; the
  2F − 1 relative shifts are kept and reported. Moreover the minimal quartic mismatch is nearly μ-independent
  (Σ s_a/v_a ≈ 0 over its four points), so the conclusion does not depend on this step.
* Deeper orbitals: t_pert uses orbitals 0, 1 only. The proxy \|c_{jj'}\|/\|T_jj\| (coupling × inverse bandwidth) from
  the n = 4, 5 model files is 8e31 (orbital 1) vs 2e25 (orbital 2) at n = 4, and 6e45 vs 9e37, 1e30 (orbitals 2, 3)
  at n = 5. Orbitals 0, 1 bind. [numerical, proxy]

### C2. HF numbers (claim 7, table 4) — **stand for n = 2, 3 (one small correction); n = 4 agrees at my finest grid (2 %); n = 5 not reproduced**

δk_res/q per t² (max over Fermi points):

| member | hf_shift.py (N = 8192 midpoint) | adv_hf_check.py (finest grid) | t_HF (mine) | t_res/t_HF |
|---|---:|---:|---:|---:|
| n2 e4 | 2.27e8 | 2.27e8 (converged) | 3.32e-5 | 3.2 |
| n2 e6 | 2.03e7 (N = 4096: 4.8e7) | **2.38e7** (converged) | 1.02e-4 | 1.03 |
| n3 e9 | 2.17e14 | 2.18e14 (converged) | 3.38e-8 | 1.10 |
| n3 e10 | 4.44e14 | 4.55e14 (converged) | 2.34e-8 | 1.09 |
| n4 e14 | 1.42e20 (8.6 % high: midpoint jump error, plateaus at 1.29e20 for larger N) | **1.307e20** (converged on Typhon, 6 grids to 128×64 and independent adaptive quadrature; [typhon_n4_hf_convergence](../../typhon_n4_hf_convergence_20261211/README.md)) | 4.37e-11 | 1.02 |
| n5 e18 | 1.71e31 | not converged (48×8: 3.9e36); see note | – | – |

* n = 2 e = 6 is the member the README itself flagged (N = 4096 vs 8192 differ by 2.4×); the converged value is 2.4e7,
  t_HF = 1.0e-4 (not 1.1e-4). Edited in claim 7 and table 4. No ordering in table 4 changes.
* The per-point criterion \|δk\| < q/4 is not a safety factor: the four shifts add coherently, and first-order HF closes
  the minimal margin at t_res ≈ 1.01–1.10 t_HF (all but n = 2 e = 4). Stated in claim 7.
* n ≥ 4: the occupations of orbitals j ≥ 2 vary on scales ~ \|T_jj\| near \|k\| = π/2 and the HF residual is a
  cancellation to 1e-3 (n = 4) … 1e-8 (n = 5) between tier 0 and the rest (claim 8, confirmed from their json).
  Quadrature errors in deep-orbital occupations, multiplied by c01 ~ 1e28–1e42, dominate unless those features are
  resolved. My n = 4 value approaches theirs from far above as the grid is refined; for n = 5 my grids are not yet
  fine enough. The README's own N = 4096/8192 agreement (≤ 8 %) does not exclude a common unresolved feature narrower
  than both spacings (widths down to \|T_33/T_22\| ~ 2e-4 rad at n = 5, and smaller). So the n = 5 HF entries
  (4e36, 2e31 per t²; t_HF 2.4e-19, 1.2e-16) are [numerical, not independently reproduced]. Nothing in the verdict
  depends on them: for n ≥ 3 t_pert binds first by orders of magnitude.

### C3. "Fails in n at fixed t" — **corrected (wording)**

Verdict bullet 2 and "What this means" 2 could be read as an instability of the family. They are statements about
a single t across members; the coupling of each member can be chosen per n, and at t ≤ t_*(n) every member passes the
test. A clarifying sentence was added to both places. The cross-junction claim (0.06–0.43 per t², no trend) and the
vertex magnitudes were not recomputed (they rest on nscaling claim 7, already stood).

### C4. toy_calibration withdrawal — **clean after two edits**

Claims 5, 7, 10, the g_c table and the caveats state the withdrawal. Two places still asserted withdrawn numbers: the
end of claim 8 ("true V_c is −1.5 against −2.05 … factor 1.3–1.4 in V, 1.6–1.9 in q") and the "Branch selection"
examples ("this point is the transition", ΔE∞ values). Both are now struck/marked withdrawn, and the status line lists
what stands (q = 0 claims 1–3, 4, 6, 8 HF numbers, 9) and what is withdrawn.

### C5. Top README — **clean**

It never cited the ≈ 3× ratio (grep for 3×, 3.1, ratio). velocity_scaling was missing from the workstream list;
added, with a "Verdict so far" table.

| file | claim | verdict |
|---|---|---|
| velocity_scaling | 9 / table 3 / verdict 1 (t powers) | stands [checked bookkeeping] |
| velocity_scaling | μ step | stands (filling-fixed; mismatch nearly μ-independent) |
| velocity_scaling | 7 (HF) | n = 2, 3 reproduced, n = 4 agrees at finest grid (≤ 3 %; n2 e6 corrected 2.0e7 → 2.4e7); n = 5 not reproduced; q/4 criterion ≈ closing |
| velocity_scaling | 8 (tier 0 fails n ≥ 3) | stands (from their data) |
| velocity_scaling | verdict 2 (fails in n) | corrected (not a family instability) |
| toy | withdrawal | corrected (claim 8 tail, branch-selection examples) |
| top README | ≈ 3× | absent; verdict table added |
