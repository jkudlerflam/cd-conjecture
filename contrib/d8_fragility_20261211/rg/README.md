# rg: do the F_n modes of the eight-state members survive at fixed small coupling?

2026-12-11. Sal Pace (salpace), with Claude Opus 5.5 (agent "rg" of the d8_fragility team) doing the computation and
the write-up. Nothing here has had human review. Tags: **[exact]** means exact given the stated inputs (kinematics,
projections, Gaussian dimensions). **[numerical]** means floating point. **[heuristic RG]** means the one-loop patch RG,
which is uncontrolled beyond weak coupling.

## Summary

1. **Tool (`fragility.py`).** The input is Fermi momenta, signed velocities, Bloch vectors at the Fermi points, and a
   lattice two-body interaction given as monomials. It produces:
   * (a) every quartic momentum-conserving process modulo 2π (and every sextic one), each with its mismatch, computed
     at 60 digits from 40-digit roots;
   * (b) the antisymmetrised projected vertex Γ_{ab;cd};
   * (c) the Luttinger matrix V_ab = |v_a|δ_ab + s_a s_b g_ab/2π with a positivity check. The scaling dimension of
     every resonant cosine is Δ(l) = ½ lᵀ W Wᵀ l, where W is the exact symplectic (signature-preserving) diagonalisation
     of V with unequal velocities;
   * (d) the one-loop patch RG for all marginal couplings at once (forward, Cooper/pair tunnelling, exchange,
     umklapp), with pp bubble 1/π(|v_a|+|v_b|) and ph bubble −1/π(|v_a|+|v_b|) for opposite chiralities and zero for
     equal ones. A vertex with mismatch q is switched off at ℓ_q = ln(Λ/q), with Λ = min(½ smallest Fermi-point
     separation, 0.1);
   * (e) critical couplings and crossover scales.
2. **Validation [numerical/exact] (`validate.py` → `validate.json`).** All of the following reproduce:
   * Dzyaloshinskii–Larkin: β ≡ 0 for a spinless R/L pair with unequal velocities.
   * The two-channel spinless invariant D² − 2(1+ρ)P² (Le Hur–Rice / d7), conserved to 1e-12. Its rates match
     dP = −DP and dD = −2(1+ρ)P² to 1e-8.
   * Spinful Hubbard: g₁(ℓ) = U/(1 + Uℓ/πv) to 1e-8, with g₂ − g₁/2 invariant. For U < 0 the spin gap appears, with
     a pole at πv/|U|.
   * Half filling: dg₃/dℓ = +g₃(2g₂ − g₁)/πv exactly, and runaway (charge gap) for U > 0.
   * The d7 cooper_flow pole: ℓ = 0.62017686 against the certified 0.6201768517 < s* < 0.6201768576, in the same
     2↔4 channel.
   * The n = 2 numbers of d8_rg_matching: the forward dimensionless maximum is 5.994e4 t² (theirs 6.0e4), and
     δΔ_J = −1.181e5 t² (theirs −1.18e5).
3. **Real (reciprocal) members flow to strong coupling at every t > 0 [heuristic RG, on exact vertices].** I used the
   actual order-t¹⁴ junctions from `../vertices/` (n = 2, 3, 4, 5 walk-1/8 members). In each case Cooper pair transfer
   ψ†_{Ra}ψ†_{La}ψ_{Lb}ψ_{Rb} is exactly resonant (the mismatch is ≤ 1e-90, i.e. zero by reciprocity) and relevant
   (first-order Δ − 2 < 0). The one-loop flow is homogeneous of degree two, so the coupling reaches O(1) at
   ℓ* = s*/(C t²), where C is the largest dimensionless vertex per t²:

   | member | F | C (per t²) | s* | channel | ξ (cells) ≈ Λ⁻¹ exp(s*/Ct²) | first-order vertex window (not the validity window; the induced vertex dominates above t ≈ 1e-7 for wall n = 2) |
   |---|---:|---:|---:|---|---|---|
   | wall n=2 | 2 | 7.68e6 | 0.500 | Cooper between pockets ±0.809 and ±2.332 | 10 exp(6.5e-8/t²) | t ≪ 3.6e-4 |
   | wall n=3 | 3 | 2.27e11 | 0.575 | Cooper between pockets ±0.389 and ±2.753 | 10 exp(2.5e-12/t²) | t ≪ 2.1e-6 |
   | wall n=4 | 2 | 4.72e15 | 0.500 | Cooper between pockets ±1.126 and ±2.015 | 10 exp(1.1e-16/t²) | t ≪ 1.5e-8 |
   | wall n=5 | 3 | 3.17e20 | 0.500 | Cooper between pockets ±0.822 and ±2.320 | 10 exp(1.6e-21/t²) | t ≪ 5.6e-11 |

   The near-resonant k → π − k umklapp terms (mismatch 1.9e-8, 9.5e-11, 8.8e-10 and 1.0e-12) switch off at ℓ ≈ 15–21 and do
   not change s* for small t. The value s* = 1/2 has a simple origin. The dominant Cooper channel starts with
   D = Δ − 2 = −2P, so dP/ds = 2P² and P has a pole at s = 1/2. **So at any fixed t > 0 the thermodynamic ground state of these members is not the
   F-mode Luttinger liquid: at least one relative pair phase is pinned. This is exponentially far out in length, but
   finite.**
4. **n = 6, 10 (no vertices yet) [heuristic RG].** The Fermi points carry ≥ 99.99% weight on the last orbital. I took
   generic short-range density–density interactions (V₁ n_{x,f}n_{x+1,f} of both signs, plus 6 random orbital-resolved
   intra-cell and nearest-cell sets of both signs). **Every direction runs away.** For n = 6, s* = 0.643 or 0.874 (12
   exact non-forward resonances). For n = 10, s* = 0.480 or 1.195 (30 exact resonances, plus 96 exactly resonant sextic
   terms). The dominant channel is Cooper. For n = 6 the channel is the pockets ±1.257 ↔ ±1.884 for both signs; for
   n = 10 it is the pockets ±1.374 ↔ ±1.768 for both signs. For n = 3 with generic interactions it is the pockets
   ±0.389 ↔ ±2.753 when V₁ > 0 (s* = 1.63), the same channel as the actual vertex, and ±0.389 ↔ ±π/2 when V₁ < 0
   (s* = 2.14). The gap scale is Δ ~ v_F Λ exp(−s*/(C t²)). The proxies (`PREDICTIONS.md`) agree: both signs of V run away for every
   real Fermi set.
5. **Chiral (non-reciprocal) members survive below an explicit coupling [heuristic RG].**
   * *n = 2 COEFFICIENT member (actual vertex):* there is no exact non-forward resonance. The pair tunnelling has
     mismatch 1.92e-4 and is relevant (δΔ = −1.18e5 t²), and is cut at ℓ* = 6.25 (Λ = 0.1). With the first-order vertex alone
     no coupling reaches 1 if t < 1.12e-3. **Corrected after the adversarial pass:** the second-order vertex induced
     through orbital 0, −(2Wt²)²χ00/2, equals the first-order one at t ≈ 1.7e-5 and dominates above it; with it
     included, survival holds only for **t ≲ 1.3e-4** (team adversary 1.35e-4; audit thread 8e-5), and Fermi-point
     shifts limit this further to t ≲ 4e-5 ([ATTACK.md](../adversary/ATTACK.md) §3,
     [audit](../../adversarial_audit_20261211/sweep6/d8_fragility.md)). If χ → 0 (the resonance made exact), the same vertex runs away at s* = 0.51. The stricter limits
     from Hartree–Fock and margins (t ≲ 2e-4, d8_rg_matching) still apply.
   * *n = 11 nine-mode member (generic interaction):* every non-forward quartic has mismatch ≥ 1.15e-4 and switches
     off by ℓ = 4.95 (Λ = 0.016). The critical dimensionless coupling is λ_c ≈ 0.30 for V₁ > 0, 0.50 for V₁ < 0 and
     0.49 for a random orbital-resolved set (`generic_chiral11*.log/json`). With V₁ = t²Γ (Γ in |T00| units),
     C = 7.4e39 Γ, so **t_c ≈ (6–8)e-21/√Γ**. [heuristic cross-family extrapolation, unverified; leaves out the induced second-order vertex] The actual vertices
     have Γ = C·2πv_F ≈ 54, 0.7, 7e-3 and 2e-4 at n = 2, 3, 4, 5, falling by a factor of 30–100 per step in n. That
     gives Γ(11) ~ 1e-16 to 1e-13 and t_c ~ 1e-14 to 1e-12. This must be replaced once vertices/ supplies n = 11. The sextic near-resonances (smallest
     mismatch 1.4e-5) have free dimension 3 and are irrelevant at weak coupling.
6. **Verdict [heuristic RG].** The members built to avoid gapping (separated pair sums) do survive at fixed small
   coupling at one loop. The flow is cut at ℓ* = ln(Λ/δ) ≈ 5–7, so survival is an ordinary weak-coupling condition,
   λ·ℓ*-type, and has no logarithmic accumulation. The coupling must be small in units of the tiny Fermi velocity,
   which pushes t_c down to ~1e-4 (n = 2, including the induced vertex) and, by cross-family extrapolation of the first-order vertex only, ≪ 1e-12 (n = 11). The real walk-1/8 members, including the
   theorem's members n = 3, 6, 10, are not robust: reciprocity makes Cooper pair transfer exactly resonant, and with
   the actual t¹⁴ vertices (n = 2, 3, 4, 5) or with any generic density interaction (n = 6, 10) it flows to strong
   coupling for every t > 0. Their c = F_n holds only below the crossover length ξ ~ exp(s*/Ct²). Above it, c drops
   by at least one per pinned relative phase; how many pin is beyond one loop.

## Files

| file | content |
|---|---|
| `fragility.py` | the tool: FermiSet (kinematics, vertices, Luttinger and dimensions, one-loop flow, critical scale) |
| `validate.py`, `validate.json` | validation suite (item 2) |
| `fermi.py`, `fermi_*.json` | Fermi points (40 digits), velocities and Bloch vectors from exact members (`effective_d8/members.py`) or `vertices/model_*.json` |
| `apply.py`, `run_models.py`, `models.json`, `models_extra.json` (n=4), `models_wall_n5.json`, `models*.log` | actual t¹⁴ vertices (item 3) |
| `run_generic.py`, `generic_*.json/log` | generic interaction directions (items 4, 5) |
| `extras.py`, `extras.json` | sextic resonances; the n=2 COEFFICIENT member with an exact resonance |
| `proxy.py`, `proxy2.py`, `proxy2.json/log`, `PREDICTIONS.md` | one-orbital band proxies, predictions for the DMRG team member |

Run with `OMP_NUM_THREADS=1` from this folder. `validate.py` takes 20 s. `fermi.py` takes seconds (chiral11 about
1 min). `run_models.py` takes about 1 min, `run_generic.py` 1–3 min per direction (chiral11 about 4 min per
direction), and `proxy2.py` about 5 min.

## Conventions and caveats

* H_int = ¼ Σ Γ_{ab;cd} ψ†_aψ†_bψ_dψ_c with c_{x,i} = Σ_a e^{ik_a x} u_a(i) ψ_a(x). The dimensionless vertex is
  Γ/(2π (|v_a v_b v_c v_d|)^{1/4}), and "strong" means its maximum over the active entries reaches 1. Energies are in
  |T00| (band) units, couplings per t², and lengths in cells.
* One loop with linearised patches. Hartree and Fock shifts of the Fermi momenta are not included. In real members
  reciprocity protects the exact Cooper resonance against them. In chiral members they can shrink the margin δ,
  which requires δk ~ t²·(one-body coefficients)/v_F < δ. For n = 2 this is the t ≲ 2e-5 to 4e-4 of d8_rg_matching.
* Λ is an O(1) convention. It shifts ℓ* by O(1) and ξ by O(1) factors, and changes the critical couplings by O(1).
* The number of modes that finally gap, and the fate of the total-charge mode, are outside one-loop control.
