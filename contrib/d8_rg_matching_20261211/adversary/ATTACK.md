# Adversarial audit of the December 11 RG-matching reports

**Status: audit, December 11, 2026.** Claude Opus 5.5 adversary subagent.
Targets: [numerics/README.md](../numerics/README.md),
[reduction/README.md](../reduction/README.md) and
[literature/README.md](../literature/README.md), as of the commit pulled at
the start of this audit. Tags: **[rerun]** means the teammate script was
re-executed; **[independent]** means a new script written here, in this
folder; **[line-check]** means a proof read line by line; **[read]** means the
paper text was fetched in this session; **[assessment]** marks judgment.

Verdict scale: CONFIRMED / CONFIRMED WITH CORRECTION / REFUTED / UNVERIFIABLE.

## Summary table

| # | Claim | Verdict |
|---|---|---|
| 1a | t¹⁴ junction has a ≈4.57×10⁵ \|T00\| odd right-cell parity term | **CONFIRMED** (real, not a basis artefact). Its t¹⁶ correction is small. Correction: it is *not* a channel-interference effect. |
| 1b | pair-sum gap 1.92×10⁻⁴; "relevant" Cooper tunnelling \|J\| = 66.6 t²; δΔ = −1.18×10⁵ t² | **CONFIRMED WITH CORRECTION** (charge-conserving; "relevant" means marginal with dimension pushed below 2; a heuristic t-scale, not an obstruction) |
| 1c | HF F = 2 → F = 1 at t ≈ 2–2.5×10⁻⁴ | **CONFIRMED WITH CORRECTION** (it is a first-order density jump. Retuning μ cannot avoid it.) |
| 1d | the n = 2 member meets the distinct-pair-sum hypothesis | **CONFIRMED**. The margin is O(χ) (TR breaking only). |
| 1* | "t¹⁴ truncation is the logical model at t ~ 10⁻⁴" | **UNVERIFIABLE / likely overstated**: unknown t¹⁵ code-diagonal terms |
| 2C | Lemma C (no letter-diagonal grading with odd payload) | **CONFIRMED** as stated; its relevance is overstated |
| 2A | Lemma A (finite-order block diagonalization, gain λ per step, J-uniform) | **CONFIRMED WITH CORRECTION** (at fixed t, K ≤ K_max(t)) |
| 2D | Lemma D (relative gap λ/2 per defect) | **CONFIRMED** (no cheaper defect exists; it is an operator inequality) |
| 2F | Theorem F, windows t^{K+3.5} ≪ T ≪ t¹², J ≪ t^{−(K−8.5)} | **CONFIRMED WITH CORRECTION** (exponents right; t-dependent constants and K_max(t)) |
| 3 | PSS Thm 2.6: unequal velocities, generic forward matrix, one ν_ω per Fermi point, μ fixed | **CONFIRMED** for PSS [read]. Mastropietro–Porta was **not re-read** here. |
| 3' | "2F Fermi points vs one control" worry | **Resolved** by 3, with a quantitative caveat |
| 4 | "Lemma E / hypothesis (X) is *the* bottleneck" | **CONFIRMED WITH CORRECTION**: it is the first *structural* gap, but three other gaps are independent of it (see §4) |

---

## 1. Numerics

### 1a. The right-cell parity term — CONFIRMED

[rerun] `extract_model.py` reproduces `model_n2.json`. All normal-ordered
coefficients are bit-identical, and the archived connected diagonal assert passes.

[independent] `parity_check.py` reads the 16 diagonal entries of
H4 = −(VRVRS)ᵀR(VRVRS) directly from `coefficient_check.py`. It uses exact
rationals and no monomial decomposition (`parity_check.json`). In units of |T00|:

- Right-cell dependence relative to 0000: 01 → +457054.60, 10 → +457047.23,
  11 → +36.68. This equals a·[N_R odd] up to O(10).
- Left-cell dependence is at most 0.064.
- The largest off-diagonal entry is 0.149.

The decomposition in the numerics README is therefore correct.

**Mechanism (correction to the reading).** I removed each source channel
(X_A,B) or (X_B,A) in turn and flipped their relative sign.

- Flipping the sign leaves H4 *unchanged*, so there is no interference between channels.
- Each channel alone carries a word-dependent energy of size ≈ 9.45×10⁹. The
  (X_A,B) channel needs a 0 next to B (B0→A1), and the (X_B,A) channel needs a 1
  next to A (A1→B0).
- The parity term is the 5×10⁻⁵ *relative mismatch* between these two mirror
  processes.

This is a Gram-matrix diagonal, so it is a sum of norms and is invariant under
any diagonal sign change of the pinned words. It is **not** a gauge, basis, or
missing-constant artefact.

**Can it be absorbed? Only in part.** Its one-body part a(n₀+n₁) is a uniform
shift of 4.57×10⁵ t² that a retuned data field u could absorb. The two-body
part −2a n₀n₁ is a genuine on-site attractive inter-orbital interaction
U = −9.14×10⁵ t² (band units), and no control removes it. The near-cancellation
+457054.6 − 457032.4 = +22.15 depends on ⟨n₀⟩ ≈ ½. I reproduced it [rerun
`rg_hf.py`].

**Series check [independent, `g6_check.py`].** The next pair-return
coefficient, λ²g⁶ = t¹⁶, has a parity part of only ≈ 177 |T00|, with scalar
−1.83×10⁶ and connected entry 0.018. The odd order g⁵ vanishes exactly. The
pair-return series for the parity term has ratio ≈ 4×10⁻⁴ per t². So the t¹⁴
parity term is the controlled leading term **of the pair return**.

### 1*. A gap the numerics README does not state — UNVERIFIABLE

NORMAL_FORM (2) lumps everything of order λ³ = t¹⁵ into R. That includes
*code-diagonal* third-order pieces, which Lemma A pinches into Y₂. Their
payload dependence has never been computed.

Because the band is anomalously small (|T00| = 5.5×10⁻²⁰, from long-distance
transport), any **local** payload-dependent t¹⁵ term of physical size c₁₅
enters in band units as c₁₅ t³/5.5×10⁻²⁰. Two consequences follow:

- It beats the parity term at t = 10⁻⁴ if c₁₅ ≳ 2.5×10⁻¹⁰.
- It beats the *band itself* unless t ≲ (5.5×10⁻²⁰/c₁₅)^{1/3}. For example,
  c₁₅ ~ 10⁻⁶ requires t ≲ 4×10⁻⁵.

The parity term already shows that local t¹⁴ coefficients exceed |T00| by
5 orders of magnitude. The statement "interaction/bandwidth ~ t²" therefore
fails on two counts:

- **Within the t¹⁴ model**, the numerics README already notes the hidden
  constants.
- **Across orders**, which the README does not note: the "physical n = 2
  model at t ~ 10⁻⁴" is **not established to be the t¹⁴ truncation**.

**Next check.** Compute the λ³ code-diagonal block on three cells. The
`coefficient_check.py` machinery is a starting point, but the three-port
sources are not implemented there.

### 1b. Pair-sum gap and "Cooper pair tunnelling" — CONFIRMED WITH CORRECTION

**Gap [independent, `pairsum_check.py`].** I computed the Fermi points as
unit-circle roots of z²det h(z) at 50 digits from the exact T in
`coefficient_check.json`. The results:

- k = −2.717969, −0.412485, 0.412581, 2.717873, identical to `rg_hf.py`.
- Smallest pair-sum gap: 1.920910×10⁻⁴, between pairs (0,3) and (1,2).
- Next gaps: 0.02209 and 0.02228.

**Symmetry.** quartic(a,b,c,d) is ψ_a†ψ_b†ψ_cψ_d, so the term **conserves
charge**. Exact U(1) is respected, and the term contains no anomalous
ψψ. "Cooper pair tunnelling" here means *inter-pocket* hopping of a
near-zero-momentum pair: (k₀,k₃) = (−2.718, +2.718) → (k₁,k₂) = (−0.412,
+0.413), with total-momentum mismatch 1.92×10⁻⁴.

- At χ = 0 the hopping is exactly time-reversal (TR) symmetric
  (h(−k) = h(k)* because T is real), so the mismatch would vanish.
- It is therefore **allowed by U(1)** and forbidden as an exact resonance only
  by lattice translation together with χ ≠ 0.

**"Relevant"** is loose wording. Every mixed-chirality quartic has tree-level
dimension 2, so it is marginal. The first-order forward-scattering shift
δΔ = Σ g_ij q_i q_j/(π(|v_i|+|v_j|)) is the right formula. I checked it
against the spinless Luttinger result Δ_pair = 1/K ≈ 1 + g₂/(2πv). It is
dominated by the TR-partner couplings −68.6 and −64.6, and the attractive
sign does push the dimension below 2.

At t = 10⁻⁴ the shift is −1.2×10⁻³ over ℓ* ≈ 6.3 RG steps. This is a
**smallness requirement on t₀, not an obstruction**: below the scale Δ_ps the
term is non-resonant and the PSS/MP machinery treats it as irrelevant (H4
of the literature table). Λ₀ = 0.1 is an assumption, but it is reasonable:
the linearization window is the band extremum over v, which is ≈ 0.2.

**Threshold.** "t ≲ 10⁻⁴" combines heuristic limits of 5.2, 3.7 and 2×10⁻⁴.
It is the right order but has no precision beyond a factor of a few. The
"crude" 2×10⁻⁵ margin should not be quoted: it uses |δk|_max for
uncorrelated shifts, while the actual gap change gives 4.3×10⁻⁴.

### 1c. HF F = 2 → F = 1 — CONFIRMED WITH CORRECTION

[rerun] `hf_scan.json` reproduces: F = 2 for t ≤ 2×10⁻⁴, and F = 1 with
filling 0.72 at 2.5×10⁻⁴.

**Attack.** Is the transition just a uniform level shift that the one physical
control (u) could undo? [independent, `hf_mu_check.py`] I scanned μ ∈
[−2, 2]×10⁻⁴ at t = 2.5×10⁻⁴ and 3×10⁻⁴:

- **Every μ gives 2 Fermi points.**
- The filling **jumps discontinuously** between μ = 0 and μ = 2×10⁻⁵:
  0.721 → 1.292 at t = 2.5×10⁻⁴, and 0.62 → 1.38 at t = 3×10⁻⁴.

So in HF no value of u recovers the F = 2 state near filling 1. The mechanism
is a **negative charge compressibility**: a first-order density jump, i.e.
phase separation at fixed charge, driven by the attractive −2a n₀n₁. That is
consistent with the README's loop-gain explanation.

**Correction.** "F = 2 → F = 1" is the μ = 0 grand-canonical label. The
canonical statement is that the uniform filling-≈1 state is
thermodynamically unstable (HF level). In either form, a theorem must have
t₀ ≲ 2×10⁻⁴ at this member, and the transition is *not* removable by
retuning u. HF remains mean-field, and 1* applies.

### 1d. Hypotheses at the published controls — CONFIRMED

The pair sums are distinct (exact mod-1009 certificate plus the 50-digit
roots above). The margin, though, comes entirely from the TR-breaking χ
(≈ 10⁻⁶): γ = 1.9×10⁻⁴ rad. Any theorem constant that depends on γ (PSS λ̄,
MP γ) is set by this.

### Other numerics claims, spot-checked

- The finite-size section is correctly reported as negative and
  uninformative.
- The free-EE c-fit of 3.8 at L = 128 shows the ξ_hyb ≈ 10² cell scale.
- No objection.

## 2. Reduction

### Lemma C — CONFIRMED (relevance overstated)

[rerun] `grading_check.py` gives output identical to the archive. It finds 8
even letter-diagonal gradings, all with p(1) = p(0), and a unique statistics
grading A, X_A odd and B, X_B even.

[line-check] The hand proof follows from P0↔QA and PB↔Q0, which give
p(A) = p(B) = p(P)+p(0)+p(Q). Conversion then forces p(1) = p(0).

- **Site-dependent gradings.** Walks and data swaps make relative letter
  grades translation invariant along the bulk, so site-dependent offsets do
  not help.
- **Non-diagonal gradings.** Gradings that do not commute with Q were not
  examined; they are unnatural here.

**Does it matter?** Less than §5–6 of the reduction suggest. The conserved
charge gives a well-defined Z₄ string e^{iπQ_{<x}/2} on *all* states.
Relative to it, heads are semions with respect to the payload. Each defect
excursion that starts and ends in the code is charge-neutral, so its
activity is an even Grassmann functional. Lemma C rules out a *naive* joint
Grassmann integral. It does not by itself block a polymer representation.
[assessment]

### Lemma A — CONFIRMED WITH CORRECTION

[line-check] Each step checks:

- (T2): [G_X, H_D] = −T_offdiag, using H_{D,X}Z_X = 0 and r_X H_{D,X} = 1−Z_X.
- (T3): G^p words on Y₁ stay inside 1−P. These are norm-Cε additions to Y₁,
  not O-type terms. This is correct, since they annihilate Z.
- Gains: G^q·Y₁ ~ λε, G^p·Y₂ ~ λε, G·O ~ ε²/λ ≤ λε.
- Double G^p words on Y₁ give ε²/λ, which is fine.
- (T4): the U-sized H_D never enters.
- J-uniformity follows from the sup-over-cells norms.

**Correction.** t₀ = t₀(K) and C_K ~ (CK)^K. At *fixed* t only
K ≤ K_max(t) ~ c t⁻⁵/log(1/t) is available. "For every K" must be read with
t < t₀(K), as the README's own Remark (c) says. The summary line "windows
open up arbitrarily as K grows" is false at fixed t.

### Lemma D — CONFIRMED

[line-check] It is an operator inequality whose parts are:

- the annihilator bounds a ≥ −‖a‖(1−Z_X) ≥ −‖a‖Σ(p_i+q_i);
- H_D ≥ Σ(½q_i + λp_i);
- coefficients λ − Cλ² − Ct¹² ≥ λ/2.

No defect configuration can be cheaper relative to 𝒟*(H_code). Cauchy
interlacing gives inf σ(H_code[S]) ≥ e_code. The only caveat is a
definitional one: the cost is measured against the *compressed* code energy,
not against the code's response to a defect, so no claim about defect
binding energies is implied.

### Theorem F — CONFIRMED WITH CORRECTION

[line-check] Each part checks:

- The Schur bound: u+u* ≥ −a u*u − a⁻¹(1−Z) gives
  O ≥ −4J‖O‖²/λ − (λ/4)N_def.
- The free-energy sandwich uses interlacing and (1+x)^J.
- Exponents: T²/v with v ~ t¹² against t^{2K−5} gives T ≫ t^{K+3.5}.
- Tower spacing t¹²/J against J t^{2K−5} gives J ≪ t^{−(K−8.5)}.

**Corrections.**

1. At fixed t, K ≤ K_max(t) (see Lemma A).
2. The constants hide |T00| (10⁻²⁰ at n = 2), so "t¹²" means t¹²|T00|. Item 1* above also limits which t are meaningful.
3. Only the selected wall sector is covered at T > 0; the README itself flags this.

## 3. Literature

**PSS arXiv:2509.08665 [read, via WebFetch of the arxiv HTML; shell access to arxiv is blocked].**

- Assumption 2.1 (i)–(iv) matches the README.
- The interaction (2.18) is two-body density–density. Internal labels are
  allowed.
- The ν_ω, with |ν_ω| ≤ C|λ|, are added and subtracted in the Grassmann
  action (4.48). The k_F^ω(λ) solve e_ω(k_F^ω(λ)) − μ + ν_ω = 0 (4.53), with
  μ fixed.
- Velocities may be arbitrary nonzero values with zero net chirality.
- Theorem 2.6 has **no TR or parity hypothesis**.

The literature claims 1, 2 and H5 are therefore CONFIRMED for PSS. Mastropietro–Porta
2108.13708 was **not re-fetched** here, so its parts stay as the literature
worker's [read].

**The "2F points vs one control" worry is resolved.** Fermi points are
outputs, not tuned: one ν_ω per point, each fixed by its own equation.
Nothing physical needs tuning.

**Caveat.** λ̄ depends on γ, v_min and Δ. At n = 2 these are 1.9×10⁻⁴ rad,
1.8×10⁻⁴ and 3.6×10⁻⁵ band units. The ν_ω-induced shifts must stay below γ/4,
and §1c shows HF shifts are 1.25×10⁵ t² per Fermi point but only 256 t² on
the critical pair-sum. The method is fine, but the PSS assumption (i) window
Δ < 3.6×10⁻⁵ is tight.

**H7 (general many-body interaction) is real.** E_X contains the on-site
n₀n₁ term and pair-hopping terms, not only density–density terms. This is a
method extension, as the README says.

## 4. Is "Lemma E / (X)" *the* bottleneck? — CONFIRMED WITH CORRECTION

(X) is the first *structural* gap in a proof of the IR statement. I find three
further gaps that are logically independent of it. Each would remain even if
(X) were proved.

1. **c is not an output of any theorem.** Literature H16 already says this.
   PSS gives response functions only. A "central charge" requires either
   - a T²-free-energy theorem with velocity weighting (Σ1/|v_a|, not c), or
   - the GNS/Wick hypothesis.

   This is a second open theorem, not a corollary.
2. **Wall-sector entropy at T > 0.** Theorem F and (X) are sector-restricted.
   Other wall sectors cost O(1) energy each but are exponentially many. Any
   T > 0 or c-from-free-energy route needs them controlled. This is not
   addressed anywhere.
3. **The higher-order coefficients relative to |T00|** (§1*). They make
   t₀ not just small but *uncomputed*. The t¹⁵ code-diagonal payload terms
   have no coefficient anywhere in the repo. Unless their payload dependence
   is ≲ 10⁻²⁰·t⁻³, the band picture itself (2F_n Fermi points of h(k)) fails
   at the t where the parity term is under control.

   This is quantitative rather than structural, because NORMAL_FORM is
   asymptotic. It is the bottleneck for *any numerical or explicit* claim
   at n = 2.
4. A minor point: the HF instability (§1c) shows that the physical n = 2
   member at t ≳ 2×10⁻⁴ is not in the multichannel class at all. Any proof
   has t₀(2) ≲ 2×10⁻⁴. If item 3 bites, t₀(2) is much smaller.

## Reproduction

From this folder (python-flint, numpy and scipy; mpmath comes with sympy):

```
python3 parity_check.py    # ~2 s, writes parity_check.json
python3 g6_check.py        # ~2 s, writes g6_check.json
python3 pairsum_check.py   # <1 s, writes pairsum_check.json
OMP_NUM_THREADS=2 python3 hf_mu_check.py   # ~10 min, writes hf_mu_check.json
```
