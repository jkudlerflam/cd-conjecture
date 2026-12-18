# chiral_numerics: inputs and checks for a constructive-RG theorem for the n = 2 chiral (COEFFICIENT) member

**Status: complete for this round, not audited (December 11, 2026).** Workstream `chiral_numerics/` of
[d8_lemmaE_20261211](../README.md).

**Tags.**
- [exact]: exact given the stated inputs.
- [numerical]: floating point, with the grids stated.
- [heuristic RG]: one-loop patch RG, the static second-order induced vertex, or Hartree–Fock (HF) mean field.
- [estimate]: order-of-magnitude bookkeeping of proof constants.

**Model.** The n = 2 member of [COEFFICIENT.md](../../d8_microscopic_matching_20261207/COEFFICIENT.md):
- a = 4, w = 1/2, D = 64, termination 1;
- u = 1e-6|T00|, χ = 1.01u, |T00| = 5.487e-20 (in λ²g² units).

All coefficients come from `vertices/model_coef_n2.json`, which is identical to `d8_rg_matching_20261211/numerics/model_n2.json`. Energies are in band units t¹²|T00|. Nothing new is input.

## Summary

1. **Hypotheses [read + checked].** Lemma A, Lemma D, Theorems 1–3 and Corollary E apply to the COEFFICIENT member as written. Their constants change; their structure does not. The differences from the walk-1/8 wall family are listed in §1.

   The binding constant is quantitative. With the written rate counting (ρ = d^{4|X|}‖block‖, d = 8⁵, κ_* = 47.07), Corollary E's t₁ is about **1e-9** at n = 2 [estimate]. That is five orders of magnitude below every physical threshold below.
2. **Margins [numerical, heuristic].**

   **Margins at t = 0.** The pair-sum mismatch is Δ_ps = 1.9209e-4. It is exactly linear in χ (d ln Δ_ps / d ln χ = 1.0000). The k↔π−k mismatches are 0.02209, 0.02228 and 0.02247. The next mismatch is 0.825.

   **Shifts that μ cannot absorb.** With the single control μ tuned to fixed filling, first-order and self-consistent HF leave a residual |δk| = 70 t². The O(t²) term of size 1.25e5 t² is a common shift that μ absorbs. The binding one-body effect is the Fock term of the *induced* interaction: |δk| ≈ 1.8e13 t⁴.

   **When the Fermi points stay inside the margin.** The residual shift reaches Δ_ps/4 at **t = 4.1e-5** and Δ_ps at 5.8e-5. The dressed mismatch itself survives longer: it changes by 4% at 8e-5, 9% at 1e-4 and 36% at 1.5e-4.
3. **Flow with the induced vertex [heuristic RG].**

   | | value |
   |---|---|
   | t_c, first-order vertex only (reproduces rg) | 1.117e-3 |
   | t_c, with the induced vertex | **1.13e-4** |
   | t_c, with the audit's ½ normalisation | 1.34e-4 |

   Maximal dimensionless vertex over all scales (the "smallness constant"):

   | t | max over scales |
   |---|---|
   | 1e-5 | 1.1e-5 |
   | 3e-5 | 4.5e-4 |
   | 5e-5 | 3.3e-3 |
   | 8e-5 | 2.4e-2 |

   Growth along the flow is ≤ 16%.
4. **t¹⁵ [not computed].** The repo's tools cannot produce the λ³ code-diagonal block (§4). A structural argument suggests [heuristic] that its payload dependence vanishes at g⁰, which would push the first unknown payload-dependent term to t¹⁷. I give threshold tables instead.
5. **Window.** All physical conditions hold together for **0 < t ≲ 4e-5** (single μ, Fermi points as outputs, worst-case ball). If the proof controls the dressed mismatch directly, or uses χ as a second counterterm, they hold for 0 < t ≲ 1e-4. **So t ≲ 8e-5 is not internally consistent under the strict single-μ criterion; t ≲ 3e-5 is.** The rigorous chain as written (Corollary E) operates only for t ≲ 1e-9, which lies inside this window. No condition found bounds t from below, provided K is chosen large enough (§5).

---

## 1. Do Lemma A / Lemma D / Corollary E apply to the COEFFICIENT member?

**Lemma A and NORMAL_FORM.** NORMAL_FORM.md is stated for a = 4, 0 < w ≤ 1, D ≥ 1, termination 0 or 1, with an on-site uτ and an exchange iχτ, all fixed as t → 0, on the schedule g = t, λ = t⁵, U = t⁻³⁰. The member's (w, D, termination) = (1/2, 64, 1) is inside this range, and u, χ are fixed multiples of |T00|. So Lemma A holds with constants C(κ, n, controls). [read]

**Lemma D and the gap inputs of Corollary E.** These use the following:
- h_i ≥ ½(1−P_i). The row sum "2 + 1 + |g| against diagonal ≥ a = 4" does not depend on D or w, and a termination only adds a positive diagonal.
- d_i ≥ P_i − Z_i.
- ‖Y₁‖ ≤ Cλ, ‖Y₂‖ ≤ Cλ² and code terms ~ t¹².

Hence Δ_deep = ½, Δ_pin = λ and m = 2, as written. [read + checked]

**Theorems 1–3 and fermionic_ring Corollary R.** These use only (H1)–(H3), charge neutrality and the rates. They are member-independent. [read]

**Differences from the walk-1/8 wall family** (w = 1/8, D = 4096, termination 0, χ = 0, u = −e):

| | wall family | COEFFICIENT n = 2 | consequence |
|---|---|---|---|
| χ | 0 (time-reversal invariant, reciprocal) | 1.01u ≠ 0 | H_code has a complex Bloch symbol; no exact Cooper resonance (Δ_ps = 1.92e-4 ∝ χ). The endpoint-exchange rotation of NORMAL_FORM is active (generator ~ χτ/λ, negligible); it is absent for χ = 0. |
| \|T00\| | 2.39e-35 (n = 2) | 5.49e-20 | The comparison scale for 𝒲 and t¹⁵ is t¹²\|T00\|: 15 orders larger, so easier here. The "\|T00\| ≈ 5.5e-20 at n = 2" quoted in the Lemma E synthesis is this member's value. |
| giant one-cell term | W = 3.34e7\|T00\| | W = 4.57e5\|T00\| (right-cell XOR = parity) | The same structure, 70× smaller relative to the band. |
| Fermi points | ±k pairs, exact Cooper resonance | 4 points on orbital 1, weight 0.99974; v = ±1.82e-4, ±1.77e-4 | The infrared problem is chiral and non-resonant. |
| termination, D, w | 0, 4096, 1/8 | 1, 64, 1/2 | Only constants change. |

**Quantitative content of Corollary E [estimate, `constants.py`].**
- Constants: d = 8^{n+3} = 32768, x = log 4 + 2 + 3η = 3.41, and κ_* = 4 log d + log 12 + 3 = 47.07. That is 8.32(n+3) + 5.5, the "κ ≈ 8.3(n+3)" of the synthesis.
- The deep-anchor rate (R1) needs ‖Y₁‖_κ ≤ η/2 = 1/256. The leading term is the two-cell wall-pair term λA_X, with ‖A_X‖ ≤ ‖2I + [c,c†]‖ ≤ 10. This gives e^{2κ_*}·10·λ ≤ 1/256, so **λ ≤ 5e-45, i.e. t₁ ≈ 1.4e-9**.
- Counting matrix units directly ((3d⁴e^x)²) gives 2.0e-9. The pin anchor with ‖Ỹ‖ ~ λ² gives 2.5e-9.
- The Lemma A iteration gains a factor ~7.7e41 t⁵ per step, which is < 1 only for t ≲ 2e-9.
- n-dependence (same crude A): t₁ ≈ 5e-11 (n = 3), 6e-14 (n = 5), 2e-15 (n = 6) and 1e-22 (n = 11).

These t₁ are artefacts of the matrix-unit counting d^{4|X|} = 8^{20} per cell. A charge-resolved or norm-based count could raise t₁ by many orders, but as written this is the theorem's regime.

**𝒲 against the band.** The cluster activity per spacetime point is ≤ 4ε/λ with ε = ‖O_K‖_κ. As a vertex in RG units this is ≲ ε/(t¹²|T00|·2πv_F) = ε t⁻¹²/6.1e-23.

Since each Lemma A step multiplies ε by ≈ 7.7e41 t⁵, at t ≈ 1e-9 (gain ≈ 1e-3) one can reach ε ≪ 6e-23·t¹² by taking K finite (of order 60–100). This is a [estimate]; C_K was not tracked line by line. So no lower bound on t arises, but K must grow as t → t₁.

## 2. Margins and Hartree–Fock shifts (`margins_hf.py` → `margins_hf.json`, `summary.json`)

**Free Fermi data [numerical, root-refined].**

| | values |
|---|---|
| k | −2.717969, −0.412485, 0.412581, 2.717873 |
| v | −1.8225e-4, −1.7686e-4, +1.7686e-4, +1.8225e-4 |
| filling | 0.996454 |
| nearest separation | 0.8251 |

All non-forward quartic mismatches, smallest first [exact given k]:
- 1.92091e-4: pair sums (0,3)↔(1,2), the Cooper/pair-tunnelling channel;
- 0.022086 (0,0)↔(2,2), 0.022278 (0,1)↔(2,3) and 0.022470 (1,1)↔(3,3): the k↔π−k chords, i.e. 2k_L − 2k_R;
- then 0.8249.

There are no sextic resonances below 1e-3 (rg/extras.json).

**Schemes.**
- A: first-order HF at μ = 0.
- B: first-order HF with μ tuned to the free filling.
- C: self-consistent HF at fixed filling, NK = 2²⁰.
- D: C plus the Fock self-energy of the induced interaction V_ind of §3. This is the static approximation of the second-order self-energy, valid because the orbital-0 scales (≥ 0.04) are much larger than the narrow-band scales (1e-4).

| t | A: max\|δk\| (μ = 0) | C: max\|δk\| | C: δΔ_ps/Δ_ps | D: max\|δk\| | D: δΔ_ps/Δ_ps | D: v_F |
|---|---|---|---|---|---|---|
| 1e-5 | 1.25e-5 | 7.0e-9 | −1.3e-4 | 1.8e-7 | −1.3e-4 | 1.77e-4 |
| 2e-5 | 5.0e-5 | 2.8e-8 | −5.0e-4 | 2.8e-6 | −6.3e-4 | 1.77e-4 |
| 3e-5 | 1.1e-4 | 6.3e-8 | −1.1e-3 | 1.4e-5 | −1.8e-3 | 1.77e-4 |
| 5e-5 | 3.1e-4 | 1.8e-7 | −3.1e-3 | 1.1e-4 | −8.1e-3 | 1.77e-4 |
| 8e-5 | 8.0e-4 | 4.5e-7 | −8.0e-3 | **7.1e-4** | −4.0e-2 | 1.79e-4 |
| 1e-4 | 1.25e-3 | 6.9e-7 | −1.2e-2 | 1.7e-3 | −8.9e-2 | 1.83e-4 |
| 1.5e-4 | 2.8e-3 | 1.5e-6 | −2.8e-2 | 7.5e-3 | −0.36 | 2.07e-4 |
| 2e-4 | 5.0e-3 | 2.7e-6 | −4.8e-2 | 1.8e-2 | −0.82 | 2.68e-4 |

All runs keep 4 Fermi points. At fixed filling, self-consistent HF keeps F = 2 up to 2e-4. The F = 1 jump of rg_matching's hf_scan is at μ = 0 and t ≥ 2.5e-4.

**Readings.**
- **Most of the O(t²) shift is a common shift.** The parity term's 22 t² net shift, |δk| = 1.25e5 t², is absorbed by the single chemical-potential control. What remains after μ is 70 t², harmless up to t ~ 1e-3.

  The crude criterion of rg_matching, |δk|max < Δ_ps/4 ⇒ t < 2.0e-5, is reproduced here in scheme A as 1.96e-5. It holds only if μ is *not* re-tuned.
- **The induced (second-order) one-body term dominates for t ≳ 3e-6.** Its residual is |δk| ≈ 1.8e13 t⁴. The induced Fock energy V_ind(0)t⁴ = 2.1e11 t⁴ is 30% of the narrow-band edge (3.6e-5) at t = 1e-4. The velocities are renormalised by +3.5% at 1e-4 and +17% at 1.5e-4.
- **Single μ, Fermi points as outputs (PSS/BFM-style).** One physical counterterm cannot fix four Fermi points. The four interacting Fermi points are then outputs of an implicit-function step.

  A proof that runs the RG with mismatch-dependent constants uniform on a ball of radius max|δk| around the bare points needs max|δk| ≲ Δ_ps/4. That holds for **t ≲ 4.1e-5** (scheme D). The dressed mismatch itself changes far less (−4% at 8e-5, −9% at 1e-4), because the induced and HF shifts are nearly time-reversal symmetric. A proof that tracks Δ_ps directly would survive to t ≈ 1.0e-4 (10%) or 1.7e-4 (50%).
- **χ is a second physical control.** Δ_ps ∝ χ exactly, and χ leaves the filling unchanged to 1e-11. A counterterm δχ/χ = −δΔ_ps/Δ_ps (4% at 8e-5) pins the dressed mismatch. Together, μ and χ fix filling and Δ_ps. The remaining outputs have margins ≥ 0.022, i.e. a shift budget of 5.5e-3, which holds up to t ≈ 1.3e-4.

  This is the closest available analogue of one counterterm per Fermi point. Two of the four combinations are controlled, and they are the only ones with small margins.

## 3. One-loop flow including the induced second-order vertex (`chi00.py`, `flow_induced.py`)

**Induced vertex [heuristic RG].** Integrating out orbital-0 density fluctuations at second order in the giant coupling c n_R0 n_R1 (c = −2W = −9.1407e5 per t²) gives

  H_ind = ½ Σ_{x,y} V_ind(x−y) n_{x,1} n_{y,1}, V_ind(q) = −c² χ₀₀(q) t⁴,

where χ₀₀ is the full two-band Lindhard function (NK = 2¹⁸, 1024 q points).

Properties of χ₀₀:
- χ₀₀(0) = 0.160 and χ₀₀(π) = 0.851 (its maximum, from the half-filled wide band with its hybridisation gap).
- The low-energy narrow-band part is ≤ 1.6e-3. It is left in; at that size it is negligible.

Properties of V_ind:
- V_ind(r = 0) = −2.09e11 t⁴.
- Envelope decay length ≈ 22 cells; ‖V‖_ℓ¹ = 3.4|V(0)|.

The audit's script (sweep6 `induced.py`) used −(c²/2)χ₀₀. The standard second-order result (E₂ = −½g²φχφ) gives −c²χ₀₀, so I use the full value and report the halved value for comparison.

**Projected sizes.**

| | per t² (first order) | per t⁴ (induced) |
|---|---|---|
| max dimensionless | 5.994e4 | 5.02e14 |
| pair tunnelling \|Γ₀₃₁₂\| | 66.6 | 4.74e11 |

So the induced/first ratio is 7.1e9 t². It equals 1 at t = 1.2e-5, and from there the induced vertex dominates.

**Flow** (fragility.py unchanged, Λ = 0.1, ℓ_max = 7.25; the pair-sum entry switches off at ℓ = 6.25 and the k↔π−k entries at ℓ ≈ 1.5).

| t | max over scales, first order only | with induced | ℓ at max | growth along flow | ℓ*·max |
|---|---|---|---|---|---|
| 1e-5 | 6.0e-6 | 1.09e-5 | 0 | 1.00 | 7e-5 |
| 3e-5 | 5.4e-5 | 4.54e-4 | 1.5 | 1.001 | 3e-3 |
| 5e-5 | 1.5e-4 | 3.27e-3 | 1.5 | 1.009 | 0.02 |
| 8e-5 | 3.8e-4 | **2.39e-2** | 6.3 | 1.16 | 0.15 |

Critical t, where some coupling reaches 1 before the last switch-off:

| vertex | t_c |
|---|---|
| first order only | 1.117e-3 (rg/README reproduced) |
| with induced | **1.132e-4** |
| with audit ½ | 1.344e-4 |

This confirms audit item 54: t_c ≲ 1e-4. In my run, with the audit's own normalisation the runaway sets in only above 1.34e-4, slightly above the audit's "runaway at 1e-4".

The runaway is driven by the relevant pair tunnelling. It needs a bare dimensionless coupling of only ≈ 0.08, because ℓ* ≈ 6.3. So the smallness a constructive theorem needs is **λ̄ := max_{ℓ,entries}|Γ|/(2π|v|) ≲ 2.4e-2 at t = 8e-5**, or λ̄·ℓ* ≈ 0.15, with λ̄(t) ≈ 6.0e4 t² + 5.0e14 t⁴ (bare).

**Theorem inputs that are not one-loop.**
- The induced vertex has range ~22 cells. Weighted kernel norms Σ_r |V(r)| e^{κ'r} are finite only for κ' < 0.045.
- The flow ignores the HF/induced change of v_F. That change is ≤ 3.5% at t ≤ 1e-4.

## 4. The t¹⁵ payload-dependent diagonal terms: not computed

> **Superseded on December 18.** The [exact calculation](../../d8_cubic_20261218/README.md)
> refutes the scalar hypothesis below. A head leaving the emitting flank
> exposes the adjacent data bit. The window estimates in this file omit
> the resulting nonuniform field. They apply to the stated lower-order inputs.

**What is missing (precisely).**

- **The block.** NORMAL_FORM lumps all of order λ³ = t¹⁵ into R. Lemma A pinches its code-diagonal part into Y₂. Computing it needs the third-order Schrieffer–Wolff block Z(λ³ terms)Z on **three** cells (walls j, j+1). That is:
  - the pinched parts of [S₁,[S₁,V₁]]-type terms and of S†R V₁ R S, with V₁ = Σ_j(2I + [c_j, c_j†]) acting on the two-head intermediate states (heads from one wall reaching the flank of the next);
  - the endpoint-pin rotation G at this order;
  - the √(λ/U) wall-rotation pieces, which are t^{17.5} and not needed.
- **What the tools do.** `coefficient_check.py` and `vertices/junction.py` build only one wall pair on two cells (pair return −S†(K₀+gV)⁻¹S). Neither has three-cell word spaces, a second wall's source acting on excited states, or the pinching of third-order commutators. Adversary item 1* already noted this ("three-port sources are not implemented there"). Implementing it is a new exact computation; it was not attempted here.

**Structural observation [heuristic].**
- **At g⁰ the data are frozen.** The one-head walk graph in each cell is a tree, so the walk signs gauge away. The diagonals a, a+D and the termination do not depend on the data.
- **The flank operators of V₁ never see payload.** With a head in the cell, the far-end site holds either the unconsumed endpoint zero or the head itself.
- **So λ³g⁰ is payload-independent on the code** (a scalar times Z_X, absorbed into s(t) and μ). Payload dependence then starts at λ³g² = t¹⁷, besides λ²g⁶ = t¹⁶, which is computed: parity part 177|T00|, negligible.
- This sharpens the vertices README remark. Its weak point is heads crossing a wall through the L†R cross terms of [c,c†]. Those need two extra λ to return, so they are O(λ⁴) or higher. Not checked by computation.

**Thresholds [arithmetic, `constants.py`].** A payload-dependent term c_p t^p, with c_p in the absolute λ²g² units of |T00|, enters in band units as c_p t^{p−12}/|T00|.

Two conditions:
- (i) as an interaction, below 0.1 × 2πv_F;
- (ii) as a fully time-reversal-odd one-body shift, below Δ_ps/4. This is the worst case.

| p, c_p | (i) t < | (ii) t < |
|---|---|---|
| 15, 1e-6 (adversary's example) | 1.8e-6 | 7.8e-8 |
| 15, 1e-10 | 3.9e-5 | 1.7e-6 |
| 15, 1e-14 (≈ the t¹⁴ parity coefficient 2.5e-14) | 8.5e-4 | 3.6e-5 |
| 17, 1e-6 | 3.6e-4 | 5.4e-5 |
| 17, 1e-10 | 2.3e-3 | 3.4e-4 |

Reading:
- If the heuristic holds (no t¹⁵ payload dependence), t¹⁷ terms with c₁₇ ≲ 1e-6 are harmless in the whole window.
- If a t¹⁵ term exists with c₁₅ ≳ 1e-10, it would set the window.

Condition (ii) is pessimistic. A time-reversal-even uniform shift is absorbed by μ, as at t¹⁴.

## 5. Consistent window

Upper bounds on t (no condition found bounds t from below once K is chosen):

| condition | tag | t < |
|---|---|---|
| Corollary E rates as written (R1 deep, Y₁ two-cell term) | [estimate] | ~1.4e-9 |
| Lemma A per-step gain < 1 | [estimate] | ~2e-9 |
| t¹⁵, if c₁₅ ~ 1e-6 / 1e-10 / 1e-14 | [arithmetic, c₁₅ unknown] | 8e-8 / 1.7e-6 / 3.6e-5 |
| single-μ ball: residual max\|δk\| < Δ_ps/4 (HF + induced Fock) | [numerical/heuristic] | **4.1e-5** |
| same, < Δ_ps | | 5.8e-5 |
| one-loop flow, no runaway (induced vertex included) | [heuristic RG] | **1.13e-4** |
| dressed Δ_ps changes < 10% / 50% | [numerical/heuristic] | 1.0e-4 / 1.7e-4 |
| μ + χ counterterms, other margins (0.022) | [heuristic] | ~1.3e-4 |
| self-consistent HF keeps F = 2 (fixed filling / μ = 0) | [numerical HF] | ≥ 2e-4 / 2e-4 |
| perturbative orbital-0 integration (2Wt²χ₀₀ < 0.1) | [heuristic] | ~3.6e-4 |
| first-order vertex only (old t_c) | [heuristic RG] | 1.1e-3 |

**Verdict.**
- **Physical conditions.** These are the heuristic-RG conditions, assuming no large t¹⁵ payload term. They are jointly satisfied for **0 < t ≲ 4e-5**, with a comfortable margin at t ≤ 3e-5. There, λ̄ ≤ 4.5e-4 and the residual |δk| ≤ 1.4e-5 ≈ Δ_ps/13.
- **The regime t ≲ 8e-5** is consistent for the flow (λ̄ = 0.024, ×1.16 growth) and for the dressed mismatch (−4%). It is **not** consistent under a single-μ proof with Fermi points as outputs on a worst-case ball: there the residual shift of 7e-4 exceeds Δ_ps = 1.9e-4. It becomes consistent if the proof uses χ as a second counterterm, or controls Δ_ps directly.
- **The rigorous chain as written** (Corollary E with matrix-unit counting) needs t ≲ 1e-9. That is deep inside the physical window, where every margin holds by 4+ orders of magnitude (λ̄ ~ 6e-14). So a consistent window exists; there is no contradiction. The gap between 1e-9 and 4e-5 is purely a proof-constant issue (d^{4|X|} = 8^{20|X|}).

## Files and reproduction

Run from this folder with `OMP_NUM_THREADS=1` (numpy, scipy, mpmath). Order and run times:

| script | time | writes |
|---|---|---|
| `chi00.py` | 35 s | `chi00.json` |
| `flow_induced.py` | 1 min | `flow_induced.json` |
| `constants.py` | 5 s | `constants.json` |
| `margins_hf.py` | 18 min in one run (1.5–2.5 min per t); split it with e.g. `python3 margins_hf.py 3e-6,1e-5,2e-5,3e-5,5e-5` and `... 8e-5,1e-4,1.5e-4,2e-4` | `margins_hf.json` (log: `margins_hf.log`) |
| `summarize.py` | seconds | `summary.json` |

`common.py` holds shared helpers. It imports `d8_rg_matching_20261211/numerics/model.py` and `d8_fragility_20261211/rg/{fragility,apply}.py` unchanged.

## Provenance

Claude Opus 5.5 subagent (chiral_numerics workstream), December 11, 2026, for salpace. Not audited.

The adversary should check first:
- the normalisation of V_ind, which is a factor 2 above the audit's;
- the static approximation of the induced Fock term;
- the ‖A_X‖ ≤ 10 input to t₁;
- the heuristic g⁰ payload-independence of λ³.
