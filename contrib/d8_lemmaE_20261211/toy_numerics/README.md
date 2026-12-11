# toy_numerics: is integrating out gapped defects a local correction? (Lemma E toys)

**Status:** finished for this session. December 11, 2026. Every result here is
**[numerical]** (exact diagonalization of small rings, J ≤ 16 cells). This is
evidence, not proof. Nothing has been independently checked yet.
Provenance: toy_numerics workstream, Claude Opus 5.5 subagent, December 11, 2026.
Context: [reduction/README.md §6](../../d8_rg_matching_20261211/reduction/README.md)
(Missing Lemma E).

## Question

Take a gapless, interacting "code" sector and couple it to gapped "defect"
states (cost λ per defect) through a small, local, off-diagonal term O. Is the
effect of the defects on the low-energy spectrum the same as a **local**
correction to the code Hamiltonian, uniformly in the ring length J? In
finite-size terms: if the code model is corrected by a local effective
Hamiltonian truncated at some order, is the leftover error in every finite-size
gap of order (small)/J? A local residual only renormalizes v and K, which gives
gap errors ∝ 1/J. A non-local or extensive defect effect would give gap errors
that do not decay like 1/J, i.e. J·δgap growing like J or J².

## Answer in one paragraph [numerical]

In every toy tested, including a d=8-style toy with charged heads and a grading
mismatch, and a two-channel toy, the answer is **local**. Two things show it.

1. **Perturbative regime (λ = 8τ).** The full model's ground energy and its
   gaps match a code model plus the order-n Schrieffer–Wolff (SW) correction,
   which is an exact local operator. The leftover error behaves like a local
   operator. δE0/J is constant in J. For the current mode and the charge gap,
   J·δgap changes by ≤ 15 % from J = 8 to 16. A J-independent gap shift would
   double it over that range, and an extensive one would quadruple it. Each SW
   order shrinks the error by a factor of 4–10, down to |J·δgap| ≈ 4·10⁻⁵ at
   order 5. Higher tower levels drift more at small J, by up to ×2 for
   k = 4π/J at order 3. That drift is explained in the next sentence. The J-dependence of
   the full-vs-SW error is reproduced, to within the next-order error, by the
   difference between two local models (SW order n vs order 5). That
   difference can be followed to J = 24 and saturates.
2. **Central charge.** c from the Casimir energy, with v taken from the current
   mode of the same model, comes out as c = 1.0000 (±10⁻⁴) for the full model
   and for every effective model. The method is calibrated on XX/XXZ, where it
   gives c = 0.99999 at J = 24.

The second point holds beyond the perturbative regime too. For λ = 2τ and λ = τ
(below the code bandwidth 4τ, mobile defects, a finite virtual-defect density
of 0.8–2.4 %), the SW series converges slowly or stops converging. The full
model is still a c = 1 Luttinger liquid: c = 0.9999 at λ = 2 and 0.9992 at
λ = 1 (J = 16), and the charge gap scales exactly as 1/J. At λ = 0.5τ a gapped
defect branch (gap ≈ 1.0) mixes with the code tower for J ≤ 16, so the J range
is pre-asymptotic there: c = 0.980, with v contaminated by an avoided crossing.
Nothing seen points to a non-local effect. The finite-J limits below still
apply.

## Models (all in spin/tensor-product language; `models.py`)

Ring of J cells. In spin language every term is strictly local and ED is exact.
The code sector is the Jordan–Wigner image of a local U(1) fermion chain: the
spin-periodic ring has fermion twist (−1)^{N−1}, as in reduction §1. All runs
are at half filling N = J/2 with even J. Couplings are given in units of τ = 1.

- **M1 (neutral defects).** Cell states are 0, 1 (code) and D (defect, charge 0).
  H = Σ_i [−τ(|10⟩⟨01|+h.c.) + V n n (between code cells) + λ[D] + ε(|DD⟩⟨00|+h.c.)
  + ε₁(|D⟩⟨0|+h.c.) − μ(|D0⟩⟨0D|+h.c.) − μ₁(|D1⟩⟨1D|+h.c.)].
  O = the ε and ε₁ terms: a pair source and a single-defect source, both local,
  charge-neutral and off-diagonal. μ and μ₁ make the defects mobile, and μ₁
  lets a defect pass through the payload. A defect cuts the code chain.
  V = 0.5 gives XXZ with Δ = 0.25 (K ≠ 1, interacting).
- **M2 (d=8 mimic).** Cell states 0, 1, A, B with charges (0, 2, −1, +1), the
  charges of the d=8 letters. Terms:
  - pair source 00 → AB and 00 → BA (ε), like the wall pair source;
  - conversion A1 ↔ B0 and 1A ↔ 0B (γ);
  - defect hopping (μ);
  - payload crossing a head, 1X ↔ X1, with amplitude −τσ_X, where σ_A = −1
    (A is fermionic relative to the payload) and σ_B = +1 (B is bosonic).

  The pair source therefore creates one "fermionic" and one "bosonic" head. In
  a fermion language with fermionic payload, O is fermion-odd: this is the
  Lemma C obstruction to a joint Grassmann representation. The control run
  `M2_pert_bos` uses σ_A = +1.
- **M3 (two channels, n = 2).** Cell states (n_a, n_b) ∈ {0,1}² plus D. Hoppings
  are τ_a = τ_b = 1, with on-site interaction U n_a n_b = 1 and inter-cell
  interaction V = 0.3. O is a pair source ε(|DD⟩⟨00,00|+h.c.) plus ε₁. The
  channels are taken mutually bosonic (a spin ladder), so that (N_a, N_b) are
  separately conserved and closed shells exist at every even J. U couples the
  channels, giving two different velocities v₁ ≈ 1.90 and v₂ ≈ 2.34.

## Method

- **ED** (`ed_core.py`): sectors of fixed charge and momentum. The basis is
  built by meet-in-the-middle enumeration with translation representatives,
  and the lowest states are found with Lanczos (`eigsh`), asking for few
  eigenvalues per sector. Checked against full dense ED at J = 6, which agrees
  over all 160 levels. Measured per J: E0 (k=0), the second k=0 level, the
  lowest levels at k = 2π/J and 4π/J, the k=π ground state (the ground state
  is always at k=0), and E0(N±1) (the charge gap). Largest sectors: M1 J=16,
  about 2·10⁵ per k; M2 J=14, about 4.6·10⁵; M3 J=10, about 4·10⁴.
- **Exact local SW** (`models.py: sw_effective, cluster_eff, eff_ring_terms`).
  The Bravyi–DiVincenzo–Loss SW series with H₀ = λN_def and V = everything
  else (code hopping included, as in Lemma A) is computed to order n = 2…5 as
  exact matrices on open clusters of r = n+1 cells. The translation-invariant
  ring term is G_r = F(r) − F(r−1)⊗1. Three checks:
  - the cluster eigenvalue error scales as s^{n+1} when V → sV (orders 2–5:
    measured exponents 2.99, 3.98, 5.03, 5.96);
  - **locality**: G₆ = 1⊗G₅ to 2·10⁻¹⁶ at order 4, so every connected term at
    order 4 has range ≤ 5 cells (a linked-cluster check);
  - ring ED with the local terms reproduces the full model to the expected
    order.

  `eff1` = P H P is the bare code model.
- **c extraction** (`cft_fit.py`). v_J = J(E_{k=2π/J} − E0)/2π is the current
  mode, scaling dimension x = 1 exactly. v_∞ is fitted as v + a/J² on the two
  largest J. Then E0(J) = e0 J − A/J + B/J³ is fitted on consecutive triples of
  even J, and c = 6A/(πv_∞). For M3, v̄ = (v₁+v₂)/2 from the two current modes,
  so c = 2 is expected.

## Calibration (`calibrate_c.py` → `calib_c.json`)

| chain | v (exact) | v (fit) | c (triples), J = 12 / 16 / 24 |
|---|---|---|---|
| XX, closed form | 2 | 2.0000000 | 0.99959 / 0.99990 / 0.99998 (J = 200: 1.0000000) |
| XX, ED | 2 | 1.999994 | 0.99959 / 0.99990 / 0.99999 |
| XXZ Δ=0.25, ED | 2.307693 (Bethe ansatz) | 2.307693 | 0.99955 / 0.99990 / 0.99999 |
| XXZ Δ=0.5, ED | 2.598076 | 2.598470 | 1.00009 / 1.00012 / 0.99999 |

The two-parameter Casimir fit, without the 1/J³ term, is biased by +1–2 % at
J ≈ 12–16 (XX, J = 16: 1.0104). Only the triple fit is quoted below. Its bias
at J = 16 is about 10⁻⁴.

## Results

### 1. Full model vs SW effective models (perturbative regime)

`M1_pert`: τ = 1, V = 0.5, λ = 8, ε = 0.5, ε₁ = 0.3, μ = 0.3, μ₁ = 0.2.
The norm of the order-n ring term is 1, 2.7e-2, 1.7e-3, 2.6e-4, 5.3e-5 for
n = 1…5.

The table gives the error δ = (effective − full) at J = 8 → J = 16
(`summary_M1_pert.txt`).

| order n | δE0/J | J·δg(k=2π/J) | J·δg(k=4π/J) | J·δ(charge gap) |
|---|---|---|---|---|
| 1 (bare code) | 6.69e-3 → 6.77e-3 | 6.67e-2 → 7.14e-2 | 8.6e-2 → 1.30e-1 | 7.52e-2 → 7.58e-2 |
| 2 | −9.87e-4 → −9.73e-4 | 1.47e-2 → 1.45e-2 | 2.84e-2 → 2.92e-2 | 5.10e-3 → 4.97e-3 |
| 3 | 1.36e-4 → 1.32e-4 | −3.25e-3 → −3.72e-3 | −3.2e-3 → −6.1e-3 | −2.46e-3 → −2.44e-3 |
| 4 | −1.93e-5 → −1.89e-5 | 4.30e-4 → 4.37e-4 | 7.85e-4 → 8.32e-4 | 3.75e-4 → 3.83e-4 |
| 5 | 3.59e-6 → 3.59e-6 | −4.5e-5 → −3.4e-5 | −8.6e-5 → −1.0e-4 | −3.6e-5 → −4.0e-5 |

Reading the table:

- **δE0 is extensive** (δE0/J is constant). That is expected: it is a shift
  of the local energy density.
- **Gap errors ∝ 1/J.** J·δg is flat. The largest drifts (order 3 at k = 4π/J;
  order 1) also appear, nearly exactly, in the difference between two *local*
  models, J·(g_eff3 − g_eff5). That difference can be followed to J = 24, where
  it saturates: −3.1e-3, −5.0e-3, −6.0e-3, −6.6e-3, −6.9e-3 at J = 8, 12, 16,
  20, 24. The drift is the usual finite-size crossover of a local perturbation
  (corrections from irrelevant operators), not a non-local effect. Full-vs-eff
  and eff-vs-eff5 agree to within the order-5 error (see the `proxy` blocks in
  `summary_*.txt`).
- **Size of the residual.** At this λ the residual is dominated by single
  virtual excursions that carry code dynamics, of order ε²τ^{n−1}/λ^n, rather
  than by ε⁴/λ³. Halving (ε, ε₁) (`M1_pert_half`) reduces every error by a
  factor of 3.2–6.3, typically about 4 (∝ ε²), at all orders. The question in
  the task, "J·ε⁴/λ³ vs ε⁴/(λ³J)", is therefore answered in its general form:
  the order-n residual in gaps is O(δ_n/J), with δ_n ≈ λ(V/λ)^{n+1} and no
  J-enhancement.

`M2_pert` (d=8 mimic, σ_A = −1; λ = 8, ε = 0.5, γ = 0.5, μ = 0.3; full ED
J ≤ 14) behaves the same way. From J = 8 to J = 14:

| order n | δE0/J | J·δg(k=2π/J) | J·δ(charge gap) |
|---|---|---|---|
| 1 | 3.69e-3 | 1.14e-1 → 1.23e-1 | 1.44e-1 → 1.45e-1 |
| 2 | −5.4e-4 | 1.01e-2 → 9.8e-3 | 3.53e-3 → 3.50e-3 |
| 3 | 8.3e-5 | −1.9e-3 → −2.5e-3 | −2.58e-3 → −2.54e-3 |
| 4 | −1.5e-5 | 4.0e-4 → 4.4e-4 | 4.99e-4 → 5.01e-4 |
| 5 | 3.0e-6 | −7.7e-5 → −7.6e-5 | −7.5e-5 → −7.7e-5 |

The local check passes for M2 as well: G₆ = 1⊗G₅ to 6·10⁻¹⁷. The grading
control `M2_pert_bos` (σ_A = +1) gives the same picture, with order-5
J·δg ≈ −3e-4, flat in J. **The fermion-odd pair source has no visible effect
on locality**, as expected: in the spin language every virtual excursion
starts and ends in the code and is a local even operator there.
(Note: ED cannot probe the Grassmann-representation question of Lemma C. It
tests only the operator-level statement.)

### 2. Central charge [numerical]

Casimir triples, J = 10/12/14/16 (J ≤ 14 for M2):

| run | v_∞ | c |
|---|---|---|
| M1_pert full | 2.2960 | 0.9988 / 0.9996 / 0.9999 / 1.0000 |
| M1_pert eff1 (bare code) | 2.3077 | identical to 4 digits; J = 24: 1.0000 |
| M1_pert eff2…eff5 | 2.2984 / 2.2955 / 2.2962 / 2.2961 | 1.0000 at J = 18–24 |
| M2_pert full | 2.2873 | 0.9988 / 0.9996 / 0.9999 |
| M2_pert_bos full | 2.2875 | 0.9988 / 0.9996 / 0.9999 |
| M1_lam4 full | 2.2823 | 0.9988 / 0.9996 / 0.9998 / 1.0000 |

The effective models converge to v_full order by order. The SW-order-4/5
velocities agree with the full model to 2·10⁻⁴. The universal ratio
(charge gap)/(current gap), which equals 2x_charge and carries K, agrees
between full and eff4 to 4 digits at every J (e.g. J = 16: 0.5851 vs 0.5851).
The whole tower, not only c, is reproduced.

**M3 (two channels, `summary_M3_pert.txt`).** Full ED J = 6/8/10, eff J ≤ 12.

- Velocities: v₁ = 1.84 / 1.88 / 1.90 and v₂ = 2.23 / 2.30 / 2.34 at
  J = 6 / 8 / 10, the same in full and eff to 2·10⁻³.
- c (triple, J = 10): full 1.9909, bare code 1.9894, eff4 1.9898; eff at
  J = 12: 1.9909. The about 0.5 % bias is the small-J calibration bias, shared
  by all models.
- SW errors: J·δg is flat for J = 6–10, and errors decrease with order more
  slowly (factor about 2.5 per order; U = 1 enters V).

### 3. Beyond perturbation theory: λ ≲ bandwidth, mobile and multiple defects

M1 with τ = 1, V = 0.5, ε = 0.5, ε₁ = 0.3, μ = μ₁ = 0.5; full ED J = 6…16
(`run_nonpert.py`, `summary_M1_lam*.txt`). The code bandwidth is 4τ.

| λ | ⟨N_def⟩/J (J=16) | SW orders 1→4: J·δg_k1 at J=16 | c (full, triples J = 12/14/16) | v_full |
|---|---|---|---|---|
| 4 | 0.27 % | 1.6e-1, 4.2e-2, −1.8e-2, 4.1e-3 (converging) | 0.9996 / 0.9998 / 1.0000 | 2.282 |
| 2 | 0.79 % | 3.5e-1, 1.2e-1, −1.2e-1, 5.7e-2 (slow) | 0.9995 / 0.9998 / 0.9999 | 2.252 |
| 1 | 1.9 % | 7.2e-1, 2.7e-1, −6.9e-1, 7.3e-1 (no convergence) | 0.9988 / 0.9991 / 0.9992 | 2.199 |
| 0.5 | 3.4 % | 1.3, 0.4, −3.5, 8.8 (divergent) | 0.9800 / 0.9803 / 0.9803 | 2.169* |
| 2, ε=1, ε₁=0.6 | 2.4 % | — | 0.9994 / 0.9998 / 0.9999 | 2.156 |
| M2, λ = 2 | 0.35 % | 0.55, 0.095, −0.10, 0.074 | 0.9987 / 0.9996 / 0.9999 (J = 10/12/14) | 2.219 |

- **Defect density is J-independent** (λ = 0.5: 3.2 % → 3.45 % from J = 6 to
  16). It is a local virtual cloud, not a condensate.
- **The SW series stops converging** once λ ≲ τ. The *full* model stays a
  c = 1 Luttinger liquid with 1/J scaling. The charge gap is the cleanest
  probe: J·(Ep + Em − 2E0) is constant to 10⁻³ for J = 8–16 at every λ, even
  λ = 0.5, where the full-vs-bare offset is a constant 0.918.
- **λ ≤ 1: gapped defect branch.** The full model then has a gapped
  mobile-defect branch: the second k=0 level sits at E0b − E0 ≈ 0.97,
  independent of J, at λ = 0.5. It lies below the code descendants for J ≲ 14.
  The lowest k = 4π/J and second k = 0 levels are then defect-branch states,
  which explains the large J·δg(k2, k0b) entries in those runs. At k = 2π/J
  (`lam05_k1.json`) two branches show an avoided crossing near J ≈ 12–14:
  - the current mode: J·gap/2π = 1.61, 1.81, 1.97, 2.04, 2.07 at J = 8…16, not
    yet converged;
  - the defect branch: gap → about 1.06.

  *For λ = 0.5, v_∞ and hence c = 0.980 are therefore unreliable at J ≤ 16.*
  The 2 % deviation is consistent with this pre-asymptotic crossover
  (J·Δ_def/v ≈ 7 at J = 16). It is not evidence for c ≠ 1, and it is not
  evidence for c = 1 either. Larger J (DMRG) would be needed there.
- **More, mobile defects** (ε = 1, λ = 2: 2.4 % defects; μ, μ₁ = 0.5):
  c = 0.9999.

### 4. What this does and does not show

- **It supports** the operator-level version of Lemma E in these toys. With a
  relative defect gap, integrating out defects to any finite order is a local
  correction that is uniform in J (J ≤ 16, with local-vs-local proxies to
  J = 24). No J-enhanced gap error, no shift of c and no change of the
  conformal tower (charge/current ratio) appear at the 10⁻⁴–10⁻⁵ level.
- **It does not test**:
  1. Effects that are non-perturbatively small in λ/τ, or that appear only at
     J ≫ 16. A possible obstruction of the type in reduction §6(c) (an
     energy-dependent Feshbach correction that is not a sum of local terms)
     would have to be smaller than about 10⁻⁵/J here, or set in beyond J = 16.
  2. The Grassmann/Euclidean form of Lemma E. Lemma C's grading problem is
     invisible in spin-language ED.
  3. Uniformity in β (T > 0).
  4. The true d=8 hierarchy (τ = t¹², λ = t⁵): the toy ratio τ/λ = 1/8 is far
     from t⁷.
- **No entanglement c**: TeNPy and quimb are not installed in this
  environment, so no DMRG was run. Entanglement c was not attempted.

## Files

- `ed_core.py`: sector ED.
- `models.py`: models M1/M2/M3, cluster SW and extraction of the local ring
  terms.
- `cft_fit.py`: v and Casimir fits.
- `calibrate_c.py` → `calib_c.json`.
- `run_scaling.py CONFIG` → `data_CONFIG.json`
  (M1_pert, M1_pert_half, M2_pert, M2_pert_bos).
- `run_nonpert.py CONFIG` → `data_CONFIG.json` (M1_lam{4,2,1,0.5}, M1_lam2_eps1,
  M2_lam2).
- `run_m3.py pert` → `data_M3_pert.json`.
- `check_lam05_k1.py` → `lam05_k1.json`.
- `analyze.py CONFIG` → `summary_CONFIG.json` / `.txt`.
- `analyze_m3.py pert` → `summary_M3_pert.json` / `.txt`.

Runtimes on 4 shared cores: M1_pert about 12 min (eff to J = 24), M2_pert
about 13 min, others 2–8 min. Requires numpy and scipy.
