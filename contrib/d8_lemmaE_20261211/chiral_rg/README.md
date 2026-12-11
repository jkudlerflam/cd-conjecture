# The infrared step for a chiral member: n = 2 COEFFICIENT member (reduction to a PSS/MP-type theorem)

**Status (December 11, 2026): complete for this round, not audited.** Part of
[d8_lemmaE_20261211](../README.md). Provenance: Claude Opus 5.5 subagent, December 11, 2026.
Nothing here has had human review.

**Tags.**
- [proved]: the full proof is in this file. It uses only statements tagged proved elsewhere in the repo, cited as [repo].
- [read]: taken from paper text fetched in this session (through WebFetch; arxiv.org is blocked for shell tools).
- [read-prev]: read by the literature agent of [d8_rg_matching literature](../../d8_rg_matching_20261211/literature/README.md) and not reopened here.
- [recalled]: from memory, not reopened.
- [numerical]: computed by `margins.py` in this folder.
- [heuristic], [assessment].

## Summary

**Goal.** An infrared theorem for the code model H_code^{(K)} − 𝒲 of a chiral member: 2F = 4 Fermi points,
unequal velocities, time reversal broken by χ. Combined with Lemma E (construction Corollary E,
fermionic_ring Corollary R), it would give the infrared statement for the physical chain in its selected
wall sector.

**Result.** This is a *reduction*, not an RG theorem. I prove five lemmas that put the n = 2 COEFFICIENT member inside the
hypothesis class of the Porta–Scola–Singh (PSS 2025) / Mastropietro–Porta (MP 2022) multichannel theorems:

- **Lemma 1** (fixed margins) [proved from the exact symbol + numerical]. h(k) is t-independent. The window is
  Δ = 3.546e-5, v_min = 1.769e-4, the Fermi separation is 0.825, and the PSS non-resonance gap is
  γ = 1.9209e-4 (set by χ). Two Fermi points have each velocity sign.
- **Lemma 2** (code part) [proved from repo]. In band units the code part is h + t²V_t, with ‖V_t‖_κ ≤ C
  uniformly in t.
- **Lemma 3** (Grassmann kernel class of 𝒲) [proved, given Corollary R and the Wick/Grassmann
  identification]. The defect vertices form an even, U(1)-neutral, translation-invariant Grassmann
  interaction. Its weighted norm, with weights in the number of fields, the spatial diameter and the
  time diameter, is ≤ 2C t^{K−12}/|T00|. The time decay rate is m_τ = t^{−7}/(256|T00|) in band units.
- **Lemma 4** (retarded vertices are instantaneous plus explicitly small irrelevant terms) [proved]. The
  remainder norm is ≤ 4/(e²θ' m_τ) times the input norm.
- **Lemma 5** (quantitative non-resonance kills every non-forward quartic on all infrared scales) [proved]. This holds once the
  Fermi-point cutoffs have momentum radius r₀ ≤ γ/8 and the dressed points move by ≤ γ/16. There is no resonant-sector
  treatment. The near-resonant Cooper channel lives only on the ≈ 13 dyadic scales between Δ and v·r₀. Those scales are
  integrated with crude bounds, at a cost absorbed in λ̄.

**Theorem C (conditional infrared theorem).** Assume three hypotheses:
- (H_K): the PSS/MP multiscale theorem extends to the kernel class 𝒦 of Lemma 3 (general even
  many-body, exponentially decaying, retarded). Status: method-level, not in print.
- (H_UV): Matsubara-UV determinant bounds. Status: Pedra–Salmhofer, [read-abstract].
- (H_G): the Grassmann identification of the A sectors. Status: [recalled]; P sectors are FR9.

Then there is t_* > 0 such that for 0 < t < t_*, in the two antiperiodic-time spin structures and uniformly
in J ≥ 3 and β ≥ β₀:
- the interacting model has 4 Fermi points k_ω(t) = k_ω + O(t²), two of each chirality;
- its velocities are v_ω(t) = v_ω + O(t²);
- its density/current Schwinger functions have the 4-channel Luttinger (reference-model) form.

For the **physical chain** one needs in addition (H_P): the periodic-time sectors are negligible in the limit
J → ∞ first. This is FR9-dependent. One also needs time-local sources in Lemma E (H_S) for time-resolved
correlations. Static (zero-frequency) correlations need no H_S.

**Audit item 54** (the induced second-order vertex) is automatically part of a constructive theorem: it is an
order-2 tree of the UV step. It only shows that t_* is small. A convergent-expansion proof realistically reaches
t ≲ 1e-5, the numerical one-loop + RPA survival threshold is ≈ 8e-5, and t_* is inexplicit [heuristic].

**"c grows."** For n = 2 this gives 2F = 4 gapless chiral modes (F = 2 per chirality) at fixed small t, and no
c. A growing family needs one chiral member per n with exact non-resonance (γ_n > 0), Lemma E at each n, and
H_K with N_f = 2F_n. The result is t_*(n) → 0 (superexponentially, through |T00(n)|, v_min(n) and γ_n) and a
mode count 2F_n → ∞. It is still not a central charge; see c_notion.

---

## 0. The object

From Corollary R [repo, fermionic_ring], for β ≥ β₀ = O(t⁻⁵ log 1/t), all J:

  Tr e^{−βH_phys} = e^{−βJs₀} · ½ Σ_{s=±} ( Z_{s,A} + s Z_{s,P} ),
  Z_{s,b} = ⟨T_F exp 𝒲^F_{s,b}⟩_{s,b} (twisted local fermion code H_s; b = A trace, b = P trace with (−1)^N).

**Band units.** Energy t^{12}|T00| (|T00| = 5.487e-20 at n = 2), length one cell, band time τ_b = t^{12}|T00| τ.
The code Hamiltonian is

  H_s/(t^{12}|T00|) = Σ_x [c_x† T c_{x+1} + h.c.] + uN + iχ Σ_x (c_{x0}†c_{x1} − h.c.) + t² V_t,

with T, u, χ from [model_n2.json](../../d8_rg_matching_20261211/numerics/model_n2.json) and the closing bond
twisted by s. By the Wick/Grassmann identification [recalled; FR9 for b = P],

  Z_{s,b} = ∫ P_{s,b}(dψ) e^{−t²V_t(ψ) − V_{def,s,b}(ψ)},

with P_{s,b} the Gaussian Grassmann measure of h(k) (space: antiperiodic for s = +, periodic for s = −; time:
antiperiodic for b = A, periodic for b = P) and V_{def,s,b} = −𝒲^F_{s,b}.

The task is the infrared analysis of this Grassmann integral at fixed member, for t small.

---

## 1. What the theorems say (hypotheses extracted)

### 1.1 Porta–Scola–Singh, arXiv:2509.08665 (2025) [read: arxiv.org/html/2509.08665v1, Sections 2–4.3]

- **Lattice and boundary conditions.** Γ_L ⊂ ℤ with periodic boundary conditions, M internal labels. Fermions are antiperiodic in time
  (k₀ ∈ (2π/β)(ℤ+½), eq. 4.2). Limits: L → ∞, then β → ∞, then η, θ → 0⁺. Finite-L counterterm equation
  (4.53) holds up to O(1/L).
- **Single-particle part.** Finite range, translation invariant (2.2–2.3).
- **Interaction (2.18–2.19).** λ Σ (n_x − ½) w(x;y)(n_y − ½): two-body density–density, finite range, ŵ real
  analytic. Instantaneous: the Grassmann form (4.12) carries δ(x₀ − y₀).
- **Assumption 2.1.**
  - (i) In the window (μ − Δ, μ + Δ) the spectrum is a union of strictly monotone branches e_ω.
  - (ii) e_ω(k_F^ω) = μ and v_ω ≠ 0.
  - (iii) The branches are non-degenerate and the Fermi points distinct.
  - (iv) (2.12): k_F^{ω₁} − k_F^{ω₂} = k_F^{ω₃} − k_F^{ω₄} mod 2π only for the trivial pairings. This is an *exact*,
    non-quantitative condition.
- **Counterterms.** ν_ω, |ν_ω| ≤ C|λ|, with e_ω(k_F^ω(λ)) − μ + ν_ω = 0 (4.53). μ is fixed, and the dressed Fermi points are
  outputs. Localization (Def. 4.2, 4.66) keeps the (2,0,0), (4,0,0), (2,0,1) and (1,1,0) kernels. The
  non-elastic quartic local parts vanish "by momentum conservation and by assumption (2.12)" (4.68).
- **Multiscale bounds.** (4.32), (4.52) are weighted L¹ bounds on kernels, ∫∏|x_i − x_j|^{n_ij}|W| ≤ βL·C (an
  "IR kernel" class: kernels non-local in time are allowed there). (4.62) is the power counting
  2^{h(2 − P_ψ/2 − …)}. Prop. 4.5 gives bounded flow (Z, v, λ) "as a deep consequence of the vanishing of the
  beta function for the reference model", citing [35] for many Fermi points.
- **Output.** Theorem 2.6 gives the linear response of densities/currents to adiabatic perturbations in the multichannel
  Luttinger form, with v_ω(λ) and Λ(λ). There is no free energy, and λ̄ is not explicit in v, γ, Δ.

### 1.2 Mastropietro–Porta, CMP 2022, arXiv:2108.13708 [read: accepted version air.unimi.it, through §7 and Thm 8.5]

- **Interaction.** Two-body density–density (2.6), finite range D (2.11–2.12).
- **Assumption 2.1(d).** Quantitative non-resonance (2.24–2.25): there is γ > 0 independent of L with
  |k^{ω₁} − k^{ω₂}| ≥ γ and the four-point combination ≥ γ for all non-trivial pairings. Velocities need not be
  distinct, and counter-propagating modes are allowed.
- **Cutoffs.** §6.3: "for δ small enough, momentum conservation implies Fermi momentum conservation"
  (citing 2.25). Hence (6.47): W^{(h)}_{4;ω} = 0 unless ω₁ = ω₂, ω₃ = ω₄ or ω₁ = ω₃, ω₂ = ω₄. **This is exactly the
  mechanism of Lemma 5 below**: the infrared cutoffs are chosen narrow compared with γ.
- **Theorem 4.1.** For |λ| < λ₀: edge conductance Σ sgn v_ω/2π. Schwinger functions are those of the reference
  multichannel Luttinger model plus remainders ((4.9), (4.15)). Limits: L → ∞, then β → ∞ (3.22).
- **Theorem 8.5.** Vanishing beta function of the reference model, |β^v_j|, |β^λ_j| ≤ C|s|²2^{θj}. No velocity
  hypotheses are stated. Remark 8.6 and §9 adapt it to arbitrarily many chiralities [read the statement; §9 not reached].
- **Constants.** λ₀ is not explicit in δ, γ or the velocities.

### 1.3 Others

- **BFM I (arXiv:1303.3681)** [read-prev]: exponentially decaying density–density interaction, two Fermi points.
  It shows that exponential (not finite-range) decay is within the method.
- **Pedra–Salmhofer, CMP 282 (2008), arXiv:0707.2810** [read: abstract and introduction via ar5iv]. Time-ordered
  many-fermion covariances have no Gram representation, but they satisfy determinant bounds strong enough for
  convergence of the first integration step without a Matsubara cutoff. The interaction enters through
  summability (L¹) norms. The visible text does not discuss time-nonlocal interactions.
- **Retarded interactions in Mastropietro's electron–phonon work** [recalled, not reopened]: phonon-mediated
  kernels with exponential time decay are handled by the same tree bounds.

---

## 2. Lemma 1: fixed margins of the n = 2 COEFFICIENT member [proved from the exact symbol; numbers numerical]

h(k) = e^{ik}T + e^{−ik}Tᵀ + uI + iχJ. T, u and χ are fixed as t → 0: NORMAL_FORM, "all these controls are fixed as
t ↓ 0" [repo, read]. So every quantity below is a property of the member, independent of t. `margins.py`
computes them at 50 digits from model_n2.json and agrees with
[fermi_coef2.json](../d8_fragility_20261211/rg/fermi_coef2.json) to 4e-16.

| quantity | value (band units) | enters as |
|---|---|---|
| Fermi points k_ω | −2.717969, −0.412485, +0.412581, +2.717873 | 2F = 4, simple |
| velocities v_ω | −1.82250e-4, −1.76861e-4, +1.76861e-4, +1.82250e-4 | two of each sign; unequal (TR broken) |
| v_min | 1.7686e-4 | PSS 2.1(ii) |
| window Δ (smallest \|critical value\| of either band) | 3.546e-5 | PSS 2.1(i) |
| gap between the two bands | 0.0384 (hybridization) | UV propagator |
| min Fermi-point separation | 0.8251 | MP (2.25) first bound |
| **non-resonance gap γ** = min over non-trivial (ω₁..ω₄) of \|k₁−k₂−k₃+k₄\| mod 2π | **1.92091e-4**, at (k₀+k₃) − (k₁+k₂) | PSS (2.12), MP (2.25) |
| next values of the combination | 0.02209, 0.02228, 0.02247, 0.8249 | — |
| mismatch energy v_min·γ | 3.40e-8 | — |
| r₀ = γ/8, entry energy v_min·r₀ | 2.40e-5 rad, 4.25e-9 | Lemma 5 |
| dyadic scales Δ → v_min r₀ / bandwidth → v_min r₀ | 13.0 / 29.8 | the "crude" UV scales |

Each band crosses μ = 0 twice: band 0 near ±2.718 (weight on orbital 1: 0.99974), band 1 near ±0.4125.
Within (−Δ, Δ) the spectrum is exactly the four monotone branches, because the band-0 maximum is +3.746e-5 and the band-1
minimum is −3.546e-5. So PSS Assumption 2.1 (i)–(iv) and MP Assumption 2.1 (a)–(d) hold with these margins.
Net chirality is zero.

**Proof status.** (i)–(iii) are certified by the 50-digit root finding (simple roots, |v| ≫ 1e-40). (iv) is
the exact non-resonance with the stated γ. The combination has finitely many values (4⁴ quadruples), all
computed at 50 digits; the smallest non-trivial one is 1.92e-4. [numerical at 50 digits; an interval
re-certification is routine and not done]

**The margins are t-independent.** The only t-dependence of the margins comes from the *dressing*: Fermi-point
shifts and velocity renormalization of order (coupling). In a constructive theorem these are outputs bounded
by C·λ. They are compared with the fixed margins (Lemma 5), so "t small at fixed member" is meaningful. The
first-order Hartree–Fock numbers ([rg_hf.json](../../d8_rg_matching_20261211/numerics/rg_hf.json)) give the scale.
The individual shifts are δk = 1.25e5 t², but the smallest non-resonance combination moves only by 256 t² (nearly
k → −k symmetric shifts). The quarter-margin condition is therefore met for t ≲ 4e-4 at first order. The crude
condition max|δk| < γ/16 needs t ≲ 1e-5.

## 3. Lemma 2: the code part [proved, given Lemma A and NORMAL_FORM]

Lemma A [repo, reduction §2] gives H_code^{(K)} = τk̂ + ΣE_X|_Z + O(t^{15}) in ‖·‖_κ for every κ > 0, with
t₀ = t₀(κ, K, n). The t^{14} part of E is the exact two-cell junction H4. In normal-ordered form it is one- and
two-body only [repo: numerics README §1, exact].

Hence, in band units,

  H_code^{(K)}/(t^{12}|T00|) = h + t² V_t,  V_t = H4 + R_t,  ‖R_t‖_κ ≤ C_{κ,K} t/|T00|,

uniformly for 0 < t < t₀. V_t is even, U(1)-invariant, translation invariant and exponentially decaying (κ arbitrary). It is
general, not density–density: it contains correlated and pair hopping. R_t contains the uncomputed t^{15}, t^{16}, …
code terms, many-body, and its constant includes 1/|T00| ≈ 1.8e19. So the bare coupling
λ_code(t) := t²‖V_t‖_κ → 0 as t → 0, but only for t ≪ |T00|^{1/3} is the remainder below H4 in norm.
The largest coefficient of H4 is the parity term, 9.14e5. [proved; numbers numerical]

## 4. Lemma 3: 𝒲 is a Grassmann interaction of class 𝒦 [proved, given Theorems 2–3, Corollary R, Lemma A]

**Kernel class.** Write the fields as x = (τ, i, a, ε): band time, cell, orbital, ±. For an even Grassmann polynomial
V = Σ_{m≥1} ∫ W_{2m}(x₁,…,x_{2m}) ψ_{x₁}⋯ψ_{x_{2m}} (kernels are measures in time) put

  ‖W_{2m}‖_{κ,m_τ} := sup_{x₁} ∫ dx₂⋯dx_{2m} |W_{2m}| e^{κ δ_s(x) + m_τ δ_τ(x)},
  ‖V‖_{κ,m_τ,θ} := Σ_m e^{θm} ‖W_{2m}‖_{κ,m_τ}.

Here δ_s is the length of the shortest cell interval containing all cells, and δ_τ the length of the shortest arc of
the time circle containing all times. 𝒦(λ; κ, m_τ, θ) is the class of even, U(1)-neutral, space- and
time-translation-invariant V with ‖V‖_{κ,m_τ,θ} ≤ λ. Instantaneous interactions have m_τ = ∞, i.e. δ_τ ≡ 0.

**Lemma 3.** Fix κ, θ > 0 and K ≥ 15. Let κ' := κ + n(log 2 + θ), and apply Lemma A with κ_A ≥ κ_* + κ'
(κ_* of Corollary E). Then there is t₂ > 0 such that for 0 < t < t₂, β ≥ β₀, all J and all four (s, b):

  V_{def,s,b} ∈ 𝒦(λ_def; κ, m_τ, θ),  λ_def = 2C_{K,κ_A} t^{K−12}/|T00|,  m_τ = ηλ/(2t^{12}|T00|) = t^{−7}/(256|T00|),

up to an additive constant (clusters with no code operator), which factors out of every correlation.

*Proof.*

1. **(R1), (R2) with extra weight.** Corollary E checked (R1), (R2) through Σρ(e)e^{x|X|} ≤ C‖·‖_{κ_A}, using
   κ_A ≥ κ_*. With κ_A ≥ κ_* + κ', the rates ρ'(e) := ρ(e)e^{κ'|X_e|} satisfy (R1), (R2) with the same η and ε := ‖O_K‖_{κ_A}.
   Theorems 2–3 use only (R1), (R2), so they hold for the activities ŵ'(γ) := ŵ(γ)∏_{e∈γ}e^{κ'|X_e|}, with
   P' ≤ 4ε/Δ_min and Q' ≤ 2ε.
2. **Cluster density.** KP with decay weight (construction §5, d = a/2, a' = a/2) gives, for each γ₁,
   Σ_{n} (1/(n−1)!) ∫ |φ^T(γ₁,…,γ_n)| ∏_{j≥2} ŵ'(γ_j)e^{d(γ_j)} ≤ e^{a'(γ₁)}. Multiply by ŵ'(γ₁)e^{d(γ₁)}
   and integrate over the γ₁ that have an event at (i, τ). The total weight (density in τ) of the clusters that
   contain a polymer with an event at (i, τ), each with its decay factor e^{a(𝒳)/2}, is
   ≤ ∫ŵ' e^{a} 1[event at (i,τ)] = Q' ≤ 2ε.
3. **Fermion polynomials.** By Corollary R, each event constituent is a code matrix unit on X_e, times segment-parity
   strings and twist signs. Each code matrix unit is a product over the n|X_e| modes of a factor in
   {1−n, n, c, c†}. Strings multiply some modes by (1−2n). Using n² = n, cn = c and c†n = 0, every mode factor
   is a polynomial in {1, n, c, c†} with ℓ¹ coefficient sum ≤ 2. So the constituent is a sum of fermion monomials
   with ℓ¹ weight ≤ 2^{n|X_e|} and at most 2n|X_e| fields. The Koszul and twist signs do not change absolute values.
   The Wick/Grassmann identification maps each operator monomial to one Grassmann monomial with the same
   coefficient and fields at the event time (equal-time order conventions) [recalled].
4. **Weights.** A cluster's footprint is connected. Every cell of it lies in some slice X_e (a cluster with no
   event has no code content), so δ_s ≤ Σ_e|X_e|, and δ_τ ≤ Σ_I|I|. The number of fields is
   2m ≤ 2nΣ_e|X_e|. So e^{κδ_s + θm} 2^{nΣ|X_e|} ≤ ∏_e e^{κ'|X_e|}, which is paid by ŵ'. Also e^{m_τ^{phys}δ_τ}
   with m_τ^{phys} = μ₁Δ_min/2 = ηλ/2 is paid by e^{a/2}.
5. **Collecting.** A field x₁ = (τ, i, ·) lies in an event at time τ with i ∈ X_e. So sup_{x₁}∫ over the rest of
   Σ_m e^{θm}|W_{2m}| with the weights is ≤ 2ε per unit physical time. Converting to band time divides by
   t^{12}|T00| and multiplies the rate by 1/(t^{12}|T00|).
6. **Symmetries.** Translation invariance, neutrality and evenness come from Theorem 1 and Corollary R. ∎

**Remarks.**
- λ_def → 0 as t → 0 for every K ≥ 13. At K = 15 the scale is C t³/|T00|, so 𝒲 is a small perturbation of the band only for
  t ≪ (|T00|/C)^{1/3} ~ 4e-7·C^{−1/3}. Larger K helps only through the explicit power, since C_K grows.
- In band units the retardation scale 1/m_τ = 256|T00|t⁷ is absurdly short (≈ 1e-45 at t = 1e-4). On the band
  time scale, 𝒲 is instantaneous to every practical purpose. Lemma 4 makes this precise.

## 5. Lemma 4: retarded vertices = instantaneous vertices + explicitly small irrelevant terms [proved]

Let V ∈ 𝒦(λ; κ, m_τ, θ). Define the time-localized kernel

  W^{loc}_{2m}(x) := ∏_{j≥2} δ(τ_j − τ₁) · ∫ W_{2m}(x₁, (τ'_2, ξ₂), …, (τ'_{2m}, ξ_{2m})) dτ'_2⋯dτ'_{2m},

with all fields moved to the time of the first one (ξ = (i, a, ε)), and V^{loc} := Σ_m ∫W^{loc}_{2m}ψ⋯ψ.

**Lemma 4.** For any fields with a time derivative (for example cut-off fields ψ^{(≤h)}), V = V^{loc} + V^{rem}, where:
- V^{loc} is instantaneous, even, U(1)-neutral and translation invariant, with ‖V^{loc}‖_{κ,∞,θ} ≤ ‖V‖_{κ,m_τ,θ};
- V^{rem} = Σ_m Σ_{j=2}^{2m} ∫ W^{(j)}_{2m} ψ⋯(∂_τψ)_j⋯ψ is a sum of kernels with exactly one time-differentiated field,
  for any 0 < m'_τ < m_τ and 0 < θ' < θ:

  Σ_m e^{(θ−θ')m} Σ_j ‖W^{(j)}_{2m}‖_{κ,m'_τ} ≤ (4/(e²θ'(m_τ − m'_τ))) ‖V‖_{κ,m_τ,θ}.

*Proof.* Telescope ∏_jψ(τ_j, ξ_j) − ∏_jψ(τ₁, ξ_j) = Σ_{j≥2} [ψ(τ₁…τ₁, τ_j, τ_{j+1}…) − ψ(τ₁…τ₁, τ₁, τ_{j+1}…)]
(Grassmann order kept). In the j-th term write ψ(τ_j) − ψ(τ₁) = (τ_j − τ₁)∫₀¹ds ∂_τψ(τ₁ + s(τ_j − τ₁)), with the
time difference taken along the short arc, so |τ_j − τ₁| ≤ δ_τ. The new kernel has the factor |τ_j − τ₁| ≤ δ_τ, and
δ_τ e^{−(m_τ − m'_τ)δ_τ} ≤ 1/(e(m_τ − m'_τ)). The interpolated time lies in the arc, so the arc only shrinks. Summing
over j gives a factor 2m, and 2m e^{−θ'm} ≤ 2/(eθ'). The bound on V^{loc} is the triangle inequality, since δ_τ(x^{loc}) = 0. ∎

**Use in the multiscale analysis.** On scale h the field derivative costs ~ 2^h (in units of the cutoff energy),
so V^{rem} is irrelevant, with explicit prefactor ≤ 4/(e²θ'm_τ) ≈ 1e3·|T00|t⁷. Note also that the PSS/MP
"IR kernels" (PSS 4.32, 4.52) are *already* non-local in time. Retardation is therefore not an obstruction in the
infrared; it enters only (a) the Hamiltonian-to-Grassmann identity (Lemma 3 step 3, H_G) and (b) the
Matsubara-UV step (H_UV), where only L¹ norms of kernels and determinant bounds of the covariance are used.

**Answer to 3(a).** At the first RG scale the retarded vertices are V^{loc} (instantaneous, local, general even,
in the same norm) plus V^{rem} (irrelevant, size O(λ_def/m_τ)). No separate "ultraviolet in time" step is
needed: m_τ ≫ every band scale, because the defect rate λ = t⁵ exceeds the band scale t^{12}|T00| by t^{−7}/|T00|.

## 6. Lemma 5: quantitative non-resonance on all infrared scales [proved]

Let k_ω(λ) be the dressed Fermi points (PSS 4.53), with |k_ω(λ) − k_ω| ≤ γ/16. Let the infrared fields on
scale h ≤ 0 be supported in |k − k_ω(λ)| ≤ 2^h r₀ with r₀ ≤ γ/8. This is achievable: PSS/MP choose the cutoff width δ
freely. Here v_min r₀ = 4.2e-9 ≪ Δ.

**Lemma 5.** For every h ≤ 0 and every non-trivial (ω₁,…,ω₄), meaning not (ω₁ = ω₂, ω₃ = ω₄) and not
(ω₁ = ω₄, ω₂ = ω₃) (the pairings for which k₁ − k₂ + k₃ − k₄ vanishes identically), the quartic term ∫Ŵ(k₁,…,k₄) ψ̂⁺_{ω₁}(k₁)ψ̂⁻_{ω₂}(k₂)ψ̂⁺_{ω₃}(k₃)ψ̂⁻_{ω₄}(k₄) δ(k₁ − k₂ + k₃ − k₄)
of the effective potential vanishes identically on infrared fields of scales ≤ h, for every kernel Ŵ. So does
every quadratic term with ω₁ ≠ ω₂.

*Proof.* Write k_j = k_{ω_j}(λ) + k'_j with |k'_j| ≤ r₀. Conservation mod 2π requires
|(k_{ω₁} − k_{ω₂} + k_{ω₃} − k_{ω₄}) mod 2π| ≤ 4r₀ + 4·γ/16 = 3γ/4 for the *bare* points. For non-trivial pairings this
quantity is ≥ γ by Lemma 1: with (a, b, c, d) = (ω₁, ω₂, ω₄, ω₃) it is the combination k_a − k_b − k_c + k_d that
`margins.py` minimizes over all 4⁴ ordered quadruples except (a = b, c = d) and (a = c, b = d), which are exactly
the two trivial pairings. The quadratic case uses the
separation 0.825 > 2r₀ + γ/8. ∎

**Consequence.** On all infrared scales the structure is exactly that of PSS (4.68) and MP (6.47). The localized quartic is
Σ_{ω,ω'} λ_{ωω'} n_ω n_ω' (forward only), with 2F = 4 counterterms ν_ω and 4 velocities. The near-resonant pair
tunnelling (k₀,k₃) → (k₁,k₂) **never appears in the infrared flow**. It lives only in the "UV/IR1" part of the
covariance (energies ≳ v_min r₀ = 4e-9). There it is integrated with crude bounds: one massive step of size
~1/(v_min r₀), as in PSS (4.52), or ≈ 30 dyadic scales without localization. Its growth on those scales, exactly the
"as if resonant" Cooper flow of d8_fragility for ℓ < ℓ* ≈ 6.3, is paid by the smallness of λ. The resulting
λ̄ = λ̄(Δ, v_min, γ, separations, κ, θ) > 0 is inexplicit.

**Answer to 3(d), second half.** At fixed member, the near-resonance is handled by a non-resonance condition with a
fixed gap. No resonant-sector treatment is needed for a "t < t_*" theorem. A resonant-sector treatment (the pair
tunnelling localized as a running coupling with dimension 2 − Δ_J, cut off at 2^h ~ vγ) would be needed only for two things:
- bounds uniform as γ → 0 (χ → 0, or a family with γ_n → 0);
- reaching the true one-loop/RPA threshold t ≈ 8e-5 instead of an inexplicit t_*.

## 7. The extension hypotheses and the conditional theorem

**(H_G) Grassmann identification** [recalled; standard]. ⟨T_F ∏ local fermion monomials⟩ for the quadratic code equals the
Gaussian Grassmann integral with covariance g_{s,b}, with equal-time order conventions. For b = A, g is
non-singular at finite β (|k₀| ≥ π/β). For b = P the k₀ = 0 mode can be singular at exact zero levels; that is FR9,
handled elsewhere.

**(H_UV) Matsubara UV** [read-abstract: Pedra–Salmhofer 2008]. The first integration step (the full covariance minus
its Fermi-point parts) converges for interactions in 𝒦 with small norm, uniformly in the Matsubara cutoff. This
is the same UV input that PSS need for their instantaneous interaction (they remove the cutoff N₀ → ∞). Only L¹ norms of
kernels enter, so retardation adds nothing.

**(H_K) Multiscale theorem in the class 𝒦** [assessment: method-level, not in print]. Let the free part satisfy
PSS/MP Assumption 2.1 with margins (Δ, v_min, γ, separations), and let the interaction lie in
𝒦(λ; κ, m_τ ≥ 1, θ). Then the conclusions of MP Theorem 4.1 / PSS Theorem 2.6 hold for |λ| < λ̄(margins, κ, θ).
The checklist against the published proofs:
- (i) the input bounds are weighted L¹ norms (PSS 4.32, MP 8.11–8.12): the class 𝒦 supplies them, with exponential
  weights;
- (ii) the localization and the vanishing of non-elastic quartics use only momentum conservation (Lemma 5): unchanged;
- (iii) the ν_ω counterterm fixed point is unchanged;
- (iv) the reference model and the vanishing beta function (MP Thm 8.5) do not see the lattice interaction:
  unchanged;
- (v) many-body kernels (m ≥ 3) are irrelevant by (4.62); 𝒦 gives e^{−θm} control of the combinatorics;
- (vi) lattice Ward identities: for correlated hopping and for retarded 𝒲 the lattice current acquires
  interaction terms, and for 𝒲 these are non-local in time with rate m_τ. These are needed only for the *universal relations*
  (Drude weight, conductance, Haldane relations), not for the Luttinger form of correlations. I have not checked them.
- (vii) the spatial twist s = ±: momenta in (2π/J)(ℤ + (1+s)/4) only shift the momentum lattice. Bounds use |kernels|
  and the periodic norm, so they are sign-blind. The finite-J counterterm equation holds to O(1/J) (PSS 4.53).

**Theorem C (conditional infrared theorem, n = 2 COEFFICIENT member).** Assume H_G (b = A), H_UV and H_K. Fix
K ≥ 15, κ, θ > 0. There is t_* > 0 such that for 0 < t < t_*, s = ±, all J ≥ 3 and β ≥ β₀ (band β_b = t^{12}|T00|β), the
antiperiodic-time Grassmann integrals

  Z_{s,A} = ∫P_{s,A}(dψ) e^{−t²V_t − V_{def,s,A}}

satisfy the following.
1. Their logarithms and Schwinger functions are analytic in the interaction, with bounds uniform in J, β.
2. There are dressed Fermi points k_ω(t), ω = 1..4, with |k_ω(t) − k_ω| ≤ Cλ(t), where λ(t) := λ_code(t) + λ_def(t) → 0.
   Two have each chirality, and they satisfy the non-resonance with gap ≥ γ/2.
3. There are dressed velocities with |v_ω(t) − v_ω| ≤ Cλ(t), so all are nonzero with the bare signs, and a symmetric forward matrix
   λ_{ωω'}(t) = O(λ(t)).
4. In the limit J → ∞ then β → ∞, the density and current Schwinger functions equal those of the 4-channel reference
   Luttinger model, with these parameters, plus remainders as in MP (4.9), (4.15). The fermion two-point function has
   anomalous exponents ϑ_ω = O(λ²).

*Proof.* We apply H_K with λ = λ(t). We need the following.
- *Hypotheses on the free part.* Lemma 1, t-independent.
- *Interaction in 𝒦.* Lemma 2 (instantaneous part, m_τ = ∞) and Lemma 3 (retarded part,
  m_τ = t^{−7}/(256|T00|) ≥ 1) put it in 𝒦(λ(t); κ, 1, θ).
- *Smallness.* λ(t) ≤ C(t² + t^{K−12}/|T00|) → 0, so λ(t) < λ̄ for t < t_*.
- *Margins under dressing.* The dressing bound Cλ(t) ≤ γ/16 is also enforced by t_*, which gives Lemma 5 and the gap ≥ γ/2.

Lemma 4 is not logically needed, since 𝒦 already contains retarded kernels. It shows that the retarded part is
instantaneous up to a term that is irrelevant with prefactor O(|T00|t⁷). ∎

**From Theorem C to the physical chain (selected wall sector).**
- *Static correlations.* Corollary E [repo] allows static code-local sources s_X (also spatially modulated)
  inside H_code. The KP bounds are uniform for small complex sources, so the physical generating function is analytic in them.
  Hence static (zero-Matsubara-frequency) correlations of code-local even observables, and through the
  quasi-local Lemma A rotation those of physical local observables up to O(t^5)-local corrections, are given by
  the code model. **Needs:** (H_P) below.
- *Time-resolved correlations.* These need time-local sources in Lemma E (H_S): insert source words as fixed events in the
  Theorem 1 expansion. This is not written out [assessment: routine].
- **(H_P), the spin-structure sum** [open; depends on FR9]. The physical expectation is
  Σ_{s,b} ε_{s,b} Z_{s,b}(O) / Σ_{s,b} ε_{s,b} Z_{s,b}, with ε_{s,P} = s (Corollary R). Theorem C controls the two A terms.
  In the order J → ∞ first, they give the same local limits, because the twist s enters only through O(1/J) terms and
  through kernels crossing the cut, which decay. What remains is to show |Z_{s,P}(O)| ≤ e^{−c(β)J} Z_{s,A}‖O‖ at fixed
  β. For free fermions, Z_P/Z_A = ∏_k tanh(βe_k/2) = e^{−J·c(β)} with c(β) ~ 1/(β²v) > 0. The interacting version
  needs the P-sector Grassmann integral (FR9) and a bound on the interaction correction to the free-energy-density
  difference, O(λ)·c(β). [heuristic sketch] Since Corollary R's s-terms are not individually positive traces for
  semionic defects (fermionic_ring §8), a convex-combination shortcut is not available.

## 8. Audit item 54 and the size of t_*

**What item 54 found** [repo: sweep6/d8_fragility.md]. The coef n = 2 model contains the right-cell parity term
a(n₀ + n₁ − 2n₀n₁)t² with a = 4.57e5. The Fermi-point orbital-0 weight is |u₀|² = 2.6e-4. Exchanging an orbital-0
fluctuation induces a second-order vertex −(2Wt²)²χ₀₀/2 that beats the first-order Fermi-point vertex already at
t ≈ 8e-6. Including it, the one-loop flow runs away before the cut at t = 1e-4 and survives at t ≤ 8e-5.

**How a constructive theorem accounts for it.** The orbital-0 (wide-band) part of the covariance sits at energies
≥ the hybridization scale ≫ v_min r₀, so it belongs to the UV/IR1 covariance. The induced vertex is an order-2 tree of
that step. It, and all higher trees (RPA chains), are included in the effective potential on which the infrared
analysis starts. The theorem needs only that the expansion of this step converges. Its expansion parameter is the
size of a t² (and of the other bare coefficients) times the L¹ norm of the UV covariance, so convergence holds for t small.

**What it implies for t_*** [heuristic]. A convergent-expansion proof cannot reach the regime where the second-order
tree dominates the first-order one by large factors and resummation matters. Realistically t_* ≲ 1e-5 for this
member, from the 4-coupling first-order margins (max|δk| < γ/16 needs t ≲ 1e-5) and from the induced-vertex
crossover t ≈ 8e-6. The remainder R_t of Lemma 2 (1/|T00| ≈ 1.8e19 times uncomputed coefficients) and λ_def
(C t³/|T00|) push the *provable* t_* far lower: t_* ≲ 1e-7 unless the t^{15} code coefficients are computed.
None of this contradicts "t_* > 0".

## 9. What this gives for "c grows"

- **n = 2.** Conditional on H_K, H_UV, H_G and H_P, the physical chain at fixed 0 < t < t_* has, in its selected wall
  sector, exactly 2F = 4 gapless modes in the infrared (F = 2 per chirality), with unequal dressed velocities.
  This is a **mode count**. It does not by itself give the T² coefficient, the Casimir energy or an entanglement
  logarithm: no constructive theorem produces these (c_notion §1). The coefficients would be
  B = Σ 1/|v_ω(t)| and A = Σ|v_ω(t)|, related to 2F by Lemma K. The certified velocity ratio here is
  m/M = 0.9704, so √(AB) is within 0.012 % of 2F = 4, if the T² theorem existed.
- **A growing family** needs, for an unbounded set of n:
  1. a chiral member with *exact* non-resonance, γ_n > 0. The repo claims distinct pair sums on the χ = βu ray
     (analytic.md, via the literature README, not re-checked), but γ_n = O(χ) is tiny (audit item 2). The
     non-reciprocal n = 11 member of d8_fragility has mismatch ≥ 1.15e-4 [repo];
  2. Lemma E at each n (Corollary E, R: t₁(K, n), κ ≈ 8.3(n+3));
  3. Lemmas 1–5 at each n, with margins Δ_n, v_min(n), γ_n. Lemmas 2–5 are n-uniform in form; only the
     constants change;
  4. H_K with N_f = 2F_n Fermi points: MP Thm 8.5 and §9 claim arbitrarily many chiralities [read the statement];
  5. FR9 / H_P at each n.

  The output is a sequence t_*(n) → 0. It is superexponentially fast, through |T00(n)| (≈ 1e-115 at n = 11),
  v_min(n), γ_n and κ(n). Each member has 2F_n → ∞ infrared modes. This is admissible for the conjecture (each
  member has its own t), but it is a **mode-count** statement, not a central charge. The caveats of c_notion
  stand: single velocity is absent, the full-chain c_T ≥ F_n/2 only holds along t_n → 0, and other wall sectors are unaddressed.
- **Real (reciprocal) members.** The theorem does not apply to them: γ = 0 exactly, because Cooper pair transfer is exactly
  resonant and relevant (d8_fragility rg). A real member would need a massive-sector analysis (a gapped relative mode),
  not this theorem.

## 10. Named hypotheses and status

| name | content | status |
|---|---|---|
| Lemma 1 | margins, PSS/MP Assumption 2.1, t-independent | [proved from the exact symbol; 50-digit numerical] |
| Lemma 2 | code part h + t²V_t, ‖V_t‖_κ ≤ C | [proved from Lemma A, NORMAL_FORM] |
| Lemma 3 | 𝒲 in class 𝒦, λ_def = 2Ct^{K−12}/\|T00\|, m_τ = t^{−7}/(256\|T00\|) | [proved, given Thms 2–3, Cor. R, H_G] |
| Lemma 4 | retarded = instantaneous + irrelevant, explicit 4/(e²θ'm_τ) | [proved] |
| Lemma 5 | quantitative non-resonance kills non-forward quartics on all IR scales | [proved] |
| H_G | Wick/Grassmann identification (A sectors) | [recalled; standard] |
| FR9 | P-sector Grassmann representation | open (other agent) |
| H_UV | Matsubara UV determinant bounds for L¹ kernels | [read-abstract, Pedra–Salmhofer 2008] |
| H_K | PSS/MP theorem for the class 𝒦 (general even, many-body, exponentially decaying, retarded) | [assessment] method-level, not in print; checklist §7 |
| H_P | P sectors negligible as J → ∞ | [heuristic sketch]; needs FR9 |
| H_S | time-local sources in Lemma E | [assessment] routine, not written |
| Theorem C | IR theorem for the A-sector code model | [proved, conditional on H_G, H_UV, H_K] |

## Files

| file | content |
|---|---|
| `margins.py` → `margins.json` | Lemma 1 margins at 50 digits, cross-check with fermi_coef2.json, H4 coefficient sizes, t-table of λ_def and m_τ in band units (5 s) |

## Sources

- Porta, Scola, Singh, arXiv:2509.08665 (html v1) [read]
- Mastropietro, Porta, CMP (2022), arXiv:2108.13708; accepted version at air.unimi.it [read §§2–7, Thm 8.5]
- Pedra, Salmhofer, CMP 282 (2008), arXiv:0707.2810 (ar5iv) [read abstract and introduction]
- Benfatto, Falco, Mastropietro, arXiv:1303.3681 [read-prev]
