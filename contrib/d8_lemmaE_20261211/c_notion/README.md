# Which rigorous notion of "c grows" is available for the d = 8 family

**Status: first pass complete (December 11, 2026); awaiting adversary.** Workstream `c_notion/` of
[d8_lemmaE_20261211](../README.md). Provenance: Claude Opus 5.5 subagent,
December 11, 2026. Nothing here has been independently checked yet.

Tags (CONTRIBUTING.md): **[proved]** = complete proof in this file, relying
only on results tagged proved elsewhere in the repository and cited;
**[read]** = taken from a paper whose text was fetched in this session;
**[recalled]** = from memory, not reopened; **[heuristic]**; **[numerical]**.
Where a proof here uses Theorem F of
[reduction/README.md](../../d8_rg_matching_20261211/reduction/README.md),
the result inherits that theorem's status: proved by its author and
confirmed by the RG-matching adversary, but not independently checked. It
also inherits the caveat that t_0 depends on K.

## Summary

1. **None of the available constructive-RG theorems outputs a central
   charge, a T² free-energy coefficient, a Casimir energy or an entanglement
   coefficient for an interacting, non-integrable 1D lattice fermion model.**
   They output the following: correlation and response asymptotics,
   renormalised Fermi points and velocities (with counterterms), Ward
   identities and the Haldane relations, analyticity of kernels uniformly in
   β and L, and the Drude weight and susceptibility. The only non-integrable
   rigorous central charge is Giuliani–Mastropietro 2013 (c = 1/2,
   finite-size free energy of perturbed 2D Ising). That paper states that
   the c = 1 analogue is unproved. No rigorous entanglement-entropy
   logarithm for interacting gapless fermions was found. [read/searched, §1]
2. **The two coefficients that are natural to prove count different
   things.** The T² coefficient gives B = Σ_α c_α/|u_α| and the Casimir
   coefficient gives A = Σ_α c_α|u_α|, both summed over chiral normal
   modes. Lemma K (Cauchy–Schwarz and Kantorovich) gives
   (Σc_α)² ≤ AB ≤ (Σc_α)²(M+m)²/(4Mm). So √(AB) is a velocity-free *upper*
   bound on c_L + c_R. A *lower* bound needs the velocity ratio m/M; with
   m/M ≥ 0.68 it is within 1.9 %. [proved, §3]
3. **New rigorous result that needs no RG (Theorem W).** Theorem F plus an
   operator-norm sandwich gives the following. For each n, in a fixed-t
   temperature window C_n t^13 ≲ T ≲ c_n t^12 (physical units), the
   selected-sector free energy of the physical d = 8 chain is
   f − e = −(π/12)T² Σ_a 1/|v_a| · (1 ± η), with the 2F_n *bare* Fermi
   velocities. On compatible rings, the **full** chain (all wall sectors)
   has entropy density s(T) ≥ (π/12) T Σ_a 1/|v_a| (1 − η). The full-chain
   bound is one-sided, which is the direction "c grows" needs. The entropy
   of the other wall sectors (gap 2 of the RG-matching synthesis) does not
   enter. Combined with the certified bare velocity ratios, this is a
   rigorous, **intermediate-scale, thermal "c = F_n"** at fixed t. It grows
   without bound in n. [proved modulo Theorem F, §4] At n = 2 the window
   exists for t ≲ 1.4×10⁻⁷ (order-t¹⁴ interaction only). [numerical, §4.4]
4. **The one-sided variational route cannot reach T → 0.** The upper bound
   f ≤ s + f_code is exact and easy. A lower bound on the entropy also needs
   a *lower* bound on the interacting ground energy, accurate to
   o(T²B). A norm bound gives T ≳ t^13. Second-order analyticity of the
   ground energy, which is an RG output, would give T ≳ t^14. Nothing
   insensitive to relevant flows can do better, because a relevant flow can
   really open a gap and remove the entropy (audit item 2). [proved for the
   first, heuristic for the rest, §5]
5. **Scorecard.** Tables in §6 state, for each proxy, what holds now, what
   holds under (H1) together with the windowed Theorem F, under an
   exponentially-small-window transfer, and under full Lemma E. **The
   correlation outputs of (H1) and the spectral/free-energy outputs of
   (H2) do not compose directly.** Theorem F transfers eigenvalues and free
   energies. The RG theorems give correlations but not free energies. The
   strongest honest target is in §7.

## 0. Setting and notation

H_code = H_code^{(K)} is the n-orbital lattice fermion model of
reduction/ §1–2: one-cell translation invariant, exact U(1), JW twist
(−1)^{N−1}. Its leading part is quadratic, τ·(Bloch symbol h(k)) with
τ = t^12 (up to the |T00| scale). The rest is an even, U(1)-invariant
interaction W, of κ-norm ≤ C_n t^14 per cell, including O(t^15) tails.
The leading band has 2F_n simple Fermi points k_a, each with velocity
v_a = τ e_a'(k_a) in cells per unit time, F_n of each sign. Pair sums are
distinct.

Velocities are in cells per unit time and free energies are per cell.
Physical sites per cell are n + 3, so multiply velocities by n + 3 for
physical sites.

For a single compact unitary CFT with velocity v:
f(T) − e = −πcT²/(6v), and on a ring of length J,
E_0(J) − Je = −πcv/(6J).

For a multi-velocity Gaussian (multichannel Luttinger) theory with chiral
normal modes α = 1…N, chiral central charges c_α (= 1 for a U(1) current),
and speeds |u_α|, the corresponding values are:

- **(T²)** f − e = −(π/12)T² B, with B := Σ_α c_α/|u_α|.
- **(Cas)** E_0(J) − Je = −(π/12J)·A_J, with A_J := Σ_α c_α|u_α|·(1 − 12 δ_α(J)²).

In (Cas), δ_α(J) ∈ [−1/2, 1/2] are the zero-mode (twist/offset) terms.
For free fermions, δ_a = a_a − 1/2, where a_a ∈ (0,1] is the distance from
the Fermi point to the first occupied level in units of 2π/J. This follows
from the Hurwitz identity ζ(−1, a) = −(a² − a + 1/6)/2. The thermal and
Casimir conventions agree: c_chiral = 1 per Fermi point. [proved,
elementary]

**Free-fermion check.** A Fermi point of velocity v contributes
−T∫(dk/2π) log(1 + e^{−|v k|/T}) = −(π/12)T²/|v|.

## 1. What the rigorous theorems output (question 1)

| Source | Model class | Outputs | c-type output? |
|---|---|---|---|
| Porta–Scola–Singh 2025, arXiv:2509.08665, Thm 2.6 [read] | 1D lattice, N_f Fermi points, density–density | Dynamical density/current response. Renormalised k_F^ω(λ) with \|k_F^ω(λ) − k_F^ω\| ≤ C\|λ\| (counterterms ν_ω, finite-L error O(1/L)). Kernels analytic in λ uniformly in β, L. Limits L → ∞, then β → ∞, then η, θ → 0. The section on the free part of the two-point function states only convergence of the non-interacting propagator; no interacting two-point asymptotic is stated in the parts read. | **No**: no free energy, finite-size spectrum or specific heat in the text read (WebFetch, first 100k characters) |
| Mastropietro–Porta 2022 (multichannel edges) [read by literature/] | edge modes, any number of chiralities | conductance Σ sgn v_ω/2π, multichannel Luttinger correlations, Ward identities | No |
| Benfatto–Falco–Mastropietro 2014 I, II (arXiv:1303.3681, 1303.3684) [II read this session] | spinful Hubbard-type, two Fermi points | exponent relations 4η = K + K⁻¹ − 2, response Luttinger form, v² = D/κ; L → ∞ before β → ∞ | No; free energy appears only as a remark about the effective model |
| Bonetto–Mastropietro, "Non-integrable fermionic chains near criticality" (mp_arc 18-99) [read] | XXZ/Hubbard-type | D = Kv/π, κ = K/(πv), 2η = K + K⁻¹ − 2; T = 0 only, "finite temperature" called a challenge | No |
| Giuliani–Mastropietro 2013, arXiv:1211.3030 [read] | perturbed 2D Ising, λ ≥ 0 | f_ℓ = f_∞ + (cπ/6)/ℓ² + o(ℓ⁻²) at β_c(λ), c = 1/2. Needs a ferromagnetic correlation inequality and super-renormalisability. The paper says the c = 1 statement (8-vertex, Ashkin–Teller) is "unproved so far" | **Yes, but c = 1/2 only**; the method fails for marginal (Luttinger) flows as stated |
| Chubukov–Maslov–Saha, arXiv:0707.4422 [read] | g-ology | C(T) = (2πT/3v_F)[1 + …] | perturbative physics, **not rigorous** |
| Entanglement: Müller–Schulte arXiv:2004.02700 [read]; arXiv:2007.15908 [read, abstract] | quasi-free Fermi gas with potential; perturbative flow equations | log-enhanced area law for *quasi-free* states; perturbative O(U²) prefactor change | **No rigorous interacting result found** |

I recall, without re-checking in this session: Benfatto–Mastropietro
2010–2011 (Haldane relations, Drude weight of XXZ-type chains);
Giuliani–Mastropietro–Toninelli on interacting dimers (Haldane relation,
height fluctuations); and Antinucci–Giuliani–Greenblatt on non-integrable
Ising in a cylinder. All give exponents, amplitudes or energy correlations.
None gives a Luttinger-class T² coefficient, a Casimir coefficient or an
entanglement coefficient. [recalled]

**Answer to question 1.** For an interacting, non-integrable 1D *lattice
fermion* model with a Luttinger-class (marginal) infrared, I found no
rigorous theorem giving the T² free-energy coefficient, the ground-state
Casimir coefficient, or an entanglement logarithm. The free energy itself
is analytic in λ uniformly in β, L in these constructions. That is a
by-product of the tree expansion, and I recall it from BGPS 1994 and BFM.
PSS states analyticity for correlations, and I did not see a free-energy
statement in the text I read. The **T² coefficient** needs a
scale-by-scale finite-β analysis, as GM 2013 does for 1/ℓ². No one has
done this with a vanishing beta function. [read/recalled as tagged]

## 2. Proxies (question 2)

All proxies are for a sequence of rings, J → ∞ along compatible lengths,
in the stated sector.

- **(a) F_IR**: the number of chiral pairs. These are the singularities of
  the interacting ground-state two-point function or momentum distribution,
  meaning points k_a* where n(k) is non-analytic with the Luttinger form.
  This is the natural output of (H1) for the *code* model.
- **(b) B (thermal)**: B := (12/π) lim_{T→0} (e − f(T))/T². In a
  multi-velocity Gaussian IR, B = Σ_α c_α/|u_α| (u_α are the
  *normal-mode* speeds: eigen-speeds of A = KH in
  [MULTIVELOCITY_REVIEW](../../decisive_attack_20261028/exact/MULTIVELOCITY_REVIEW.md)
  Thm 1, not the dressed v_a*). The equivalent entropy form is
  s(T) = (π/6) T B + o(T).
- **(c) A (Casimir)**: A := limsup_J −(12J/π)(E_0(J) − J e). It equals
  Σ_α c_α|u_α| when every zero-mode offset can be made small along a
  subsequence. Otherwise it is only a lower envelope, c_eff-like
  (CONTRIBUTING: c_eff = c − 24h_min). For incommensurate Fermi points the
  limit along all J does not exist (offset terms are quasi-periodic in J),
  so only limsup is canonical. The repo's replacement bound
  Σ_a c_a v_a ≤ πM log₂ d (STATUS item 3) is a bound on *this* quantity.
- **(d) Combinations**: Lemma K below.
- **(e) c as Σ c_a.** For a product of CFTs with different velocities, the
  natural reading of Latorre–Sierra's "total central charge of the CFT(s)"
  is c_tot := (c_L + c_R)/2 = (1/2)Σ_α c_α, summed over independent chiral
  components. For a multichannel Luttinger liquid with 2F level-one chiral
  currents, c_tot = F. Interactions mix left and right fields, but the
  inertia of the current commutator matrix K (F positive, F negative) is
  invariant, so c_L = c_R = F (MULTIVELOCITY_REVIEW Thm 1). [read in repo]
  A *single* Virasoro algebra with one light cone exists only if all |u_α|
  coincide. Generically there are 2F commuting chiral Virasoro algebras
  (Sugawara per normal mode) with different speeds. c_tot = F is the sum
  of their central charges; no single stress tensor carries it.
  [heuristic/standard] The proxies weight the modes differently:
  B by 1/|u|, A by |u|, and entanglement by 1, independent of velocities:
  S(ℓ) = (c_tot/3) log ℓ for a multi-component Gaussian ground state, a
  standard physics statement. [recalled]
- **(f) S (entanglement)**: S := lim (3/log ℓ) S(ρ_ℓ) for the ground
  state (any pure vacuum). It is the only proxy that counts c_tot without
  velocity weights.

## 3. Lemma K (two coefficients pin the mode count)

**Lemma K [proved].** Let c_α ≥ 0 and 0 < m ≤ x_α ≤ M for α = 1…N. Put
C = Σc_α, A = Σc_α x_α and B = Σ c_α/x_α. Then

  C² ≤ AB ≤ C² (M+m)²/(4Mm).

Equivalently, 2√(Mm)/(M+m) · √(AB) ≤ C ≤ √(AB). Also A/M ≤ C ≤ A/m and
mB ≤ C ≤ MB.

*Proof.* Cauchy–Schwarz on (√(c_α x_α)) and (√(c_α/x_α)) gives C² ≤ AB.
Since (x − m)(M − x) ≥ 0, we have x + mM/x ≤ M + m. Multiplying by c_α and
summing gives A + mMB ≤ (M+m)C. AM–GM gives 2√(mMAB) ≤ A + mMB. Squaring
gives the upper bound. The single-coefficient bounds follow from
m ≤ x_α ≤ M. ∎

**Reading.**

- √(AB) is a **velocity-independent upper bound** on c_L + c_R, with
  equality iff all speeds are equal. So an "AB" measurement can only
  *over*-count c.
- To *lower*-bound c from (A, B) one needs r := m/M. The factor
  2√r/(1+r) is 0.9817 at r = 0.68 (audit item 16's worst ratio) and 0.99977
  at r = 0.9704 (the n = 2 model, window_n2.json).
- If the replacement bound A ≤ πM_bond log₂ 8 holds (STATUS item 3), then
  c_tot² ≤ (A B)/4 ≤ (3π M_bond/4)·B. So c_tot → ∞ in the d = 8 family
  *forces* B → ∞, i.e. vanishing speeds in bond units. This is consistent
  with v_F ∝ 10^{−6.4(n−1)} (audit item 16).
- For the d = 8 family the velocities are known: they are certified bare
  values, dressed by 1 + O(t²) under (H1). So in practice B alone, with
  the velocity bounds, gives 2F ∈ [mB, MB].

## 4. Theorem W: a fixed-t thermal window with no RG

### 4.1 Statement

Fix n, K ≥ 16 and t < t_0(K, n) (Theorem F). Write
H_code^{(K)} = H_0 + W on the code ring of J cells, where:

- H_0 is **any** one-cell translation-invariant quadratic, number-conserving
  fermion Hamiltonian with the same JW twist. For example, take the leading
  band plus all one-body O(t^14) terms plus any one-body counter-term.
- W := H_code − H_0.

Put w_+(J) := sup σ(W)/J, w_−(J) := inf σ(W)/J and δ := sup_J (w_+ − w_−).
If W = Σ_x τ_x(ω) for a bond operator ω, then δ ≤ max σ(ω) − min σ(ω). In
general δ ≤ 2‖W‖_κ ≤ C_n t^14. Let f, e be the physical free energy and
ground energy per cell in the prescribed wall sector, and f_0, e_0 those of
H_0. Then for all J ≥ 3 and T > 0:

**(W1) [proved]** |[f(T) − e] − [f_0(T) − e_0]| ≤ δ + C_K t^{2K−5} + T log(1 + 8^{n+3} e^{−λ/(4T)}).

**(W2) [proved]** On compatible rings with J ≥ J_0(t, n), the full chain
(all wall sectors and translates) satisfies:

- f_full(T) − e_full ≤ f_0(T) − e_0 + δ + C_K t^{2K−5};
- hence the entropy density obeys s_full(T) ≥ [e_0 − f_0(T) − δ − C_K t^{2K−5}]/T.

**(W3) [proved, elementary]** Suppose H_0's band has 2F simple Fermi
points with speeds |v_a| and no band edge, avoided crossing or other level
within energy D of μ. Then as J → ∞,
f_0(T) − e_0 = −(π/12)T² B_0 (1 + ρ(T)), with B_0 = Σ_a 1/|v_a| and
|ρ(T)| ≤ C_0 T² + O(e^{−D/(2T)}). Here C_0 depends on the band's derivatives up to
third order near the Fermi points.

**Corollary W [proved, modulo Theorem F].** For η ∈ (0, 1), let
T_+ := max{T : |ρ(T')| ≤ η/2 for all T' ≤ T}, and let T_− be defined by
δ + C_K t^{2K−5} = (η/2)(π/12) T_−² B_0. Then for T ∈ [T_−, T_+]:

- selected sector: f − e = −(π/12) T² B_0 (1 ± η);
- full chain: s_full(T) ≥ (π/12) T B_0 (1 − η).

With δ ≍ t^14 and B_0 ≍ 1/t^12 (physical units), T_− ≍ C_n t^13. With
T_+ ≍ c_n t^12, the window is nonempty for t < t_1(n). Since the bare
velocities lie in [m_n, M_n], this gives 2F_n ∈ [m_n B_0, M_n B_0], and
**c_T := (1/2)(thermal mode count) = F_n** to within the factor
(M_n/m_n)^{±1}. The factor is fixed by the certified velocity ratio
(0.68–1 across the family per audit item 16; 0.9704 at n = 2).

### 4.2 Proofs

*W1.* Theorem F(ii) gives, per cell,
−C_K t^{2K−5} − T log(1 + 8^{n+3}e^{−λ/4T}) ≤ f − s − f_code ≤ 0 for
every T > 0. Letting T → 0 at fixed J gives
−C_K t^{2K−5} ≤ e − s − e_code ≤ 0.

The operator inequalities H_0 + Jw_− ≤ H_code ≤ H_0 + Jw_+ give
f_0 + w_− ≤ f_code ≤ f_0 + w_+ (monotonicity of Tr e^{−H/T}) and the same
for ground energies. Subtracting gives both inequalities of (W1). The
constants s cancel. For the bond-operator case,
W = Σ_x τ_x(ω) ≥ J·min σ(ω), and likewise for the maximum. ∎

*W2.* The uniform-walls theorem says that on compatible rings with
J ≥ J_0 every ground state lies in a translate of the prescribed wall
sector ([d8_uniform_walls](../../d8_uniform_walls_20261207/README.md),
[read], tagged there "proved and independently AI-checked"). Hence
e_full = e. Also Tr_full e^{−H/T} ≥ Tr_sector e^{−H/T}, so f_full ≤ f.
Combine with the upper half of (W1).

For the entropy, f_full is concave in T with −f_full' = s_full ≥ 0
non-decreasing (s' = C_V/T ≥ 0), and f_full(T) → e_full as T → 0. Hence
e_full − f_full(T) = ∫_0^T s_full ≤ T s_full(T). ∎

The bound is one-sided only because the other wall sectors can add entropy
(gap 2 of the synthesis), which is the harmless direction here.

*W3.* With J → ∞ and μ = 0,
f_0 − e_0 = −T ∫(dk/2π) Σ_b log(1 + e^{−|ε_b(k)|/T}). This uses
−T log(1 + e^{−ε/T}) = min(ε, 0) − T log(1 + e^{−|ε|/T}). Away from the
Fermi points the integrand is ≤ T e^{−D/T}. Near k_a, change variables to
ε, with dk = dε/|v_a| (1 + a_1 ε + a_2 ε² + …). The odd term integrates to
zero against the even function log(1 + e^{−|ε|/T}). The integral
∫_ℝ log(1 + e^{−|x|}) dx = π²/6 gives the leading term, and the next term is
O(T⁴). The JW-twisted finite-J corrections are
O(e^{−c J T/v_max}) and vanish as J → ∞. ∎

### 4.3 What Theorem W is and is not

- It is a fixed-t, intermediate-scale statement. It says that between
  roughly t^13 and t^12 the physical chain's thermodynamics is that of
  2F_n free chiral fermions with the certified velocities, for every n.
  This is the "free-fermion window": the interaction energy per cell, δ,
  is small compared with the thermal energy T²B. It improves on the
  "t → 0 first on fixed windows" statement of
  [INFRARED.md](../../d8_microscopic_matching_20261207/INFRARED.md) in
  three ways: t is fixed, the window is explicit in t, and (W2) is a
  **full-chain** entropy bound, not tied to the selected sector.
- It says nothing below T ~ t^13. In particular it is blind to every
  infrared question of the RG-matching synthesis: pair tunnelling (audit
  item 2), HF phase separation, and the uncomputed t^15 terms. All of
  these act at or below the interaction scale.
- It is not the Latorre–Sierra c, which is an infrared quantity. It
  refutes nothing.
- It needs only K = 16 in Theorem F (2K − 5 = 27 > 26 = 2·13), so the K
  caveat (t_0 depends on K) is harmless here.

### 4.4 n = 2 numbers (`window_n2.py` → `window_n2.json`) [numerical]

Input: the n = 2 logical model of
[numerics/](../../d8_rg_matching_20261211/numerics/README.md), in band units
t^12|T00| and cells.

- H_0 = band + t²(one-body part of H4) + t²Q, where Q is the one-body bond
  operator minimising the spread of the two-body bond term.
- Raw two-body spread: 9.14×10⁵ t². After optimal Q: **δ = 4.570×10⁵ t²**.
  This is the right-cell parity term (−9.14×10⁵ n_R0 n_R1) with its
  mean-field part removed, which leaves ±|c|/4 eigenvalues.
- Fermi points: ±2.71797 and ±0.41253. Speeds: 1.8225×10⁻⁴ and
  1.7686×10⁻⁴. **B_0 = 2.2282×10⁴**, m/M = 0.9704.
- Exact free (f_0 − e_0) vs Sommerfeld: relative deviation ≤ 5 % for all
  T ≤ **T_+ = 5.6×10⁻⁶**. This is set by the narrow-band extrema at
  ±3.6×10⁻⁵, not by the hybridisation gap. The deviation is 7 % at 10⁻⁵ and
  48 % at 10⁻⁴.
- T_− = 39.6 t (η = 10 %, split 5 % + 5 %). The window exists for
  **t ≤ 1.4×10⁻⁷**. At that t, recomputing with the full quadratic H_0
  changes B by 8×10⁻⁷ (relative), and the Sommerfeld deviation is 2.8 % at
  T_+.
- The order-t^15 payload-dependent terms were never computed (synthesis gap
  3). In band units they enter δ as (C_15/|T00|) t³ with |T00| = 5.5×10⁻²⁰.
  So t_1(2) is **not certified**. Asymptotically, as t → 0, the t^14 term
  dominates.
- Runtime ≈ 15 s on one core: `python3 window_n2.py` (numpy, scipy). It
  reads `../../d8_rg_matching_20261211/numerics/model_n2.json`.

### 4.5 RG-free Casimir and entanglement windows

- **Casimir** [proved in outline; finite-J free-fermion asymptotics
  standard]. Theorem F(i) and the same sandwich give
  |E_0(J) − Js − E_0^{H_0}(J) − J w̄(J)| ≤ Jδ/2 + C_K J t^{2K−5}. Here
  E_0^{H_0}(J) = J e_0 − (π/12J)Σ_a|v_a|(1 − 12(a_a(J) − 1/2)²) + O(J⁻²).
  The unknown w̄(J) ∈ [w_−, w_+] stops one from isolating the 1/J term
  unless Jδ ≪ v/J, i.e. **J ≪ (v/δ)^{1/2} ≍ t⁻¹**. This window is also
  bounded below by J ≫ ξ_n (ξ ≈ 10²–10³ cells at n = 2, audit item 12).
  The offsets a_a(J) make the limit along all J nonexistent, so the proxy
  is A along offset-optimal subsequences. At n = 2 the window is
  ξ ≪ J ≪ 2×10⁻⁵/t.
- **Entanglement** [heuristic, three unchecked inputs].
  - Davis–Kahan: ‖P_code − P_0‖ ≤ 2Jδ/Δ_0(J), with Δ_0 ≳ πv_min/J on
    offset-good J.
  - Fannes–Audenaert on ℓ ≤ J cells.
  - A small-incremental-entangling bound for Lemma A's quasi-local unitary,
    [recalled; Mariën–Audenaert–Van Acoleyen–Verstraete] for exactly local
    generators, unchecked for exponential tails.

  Together these give S_phys(ℓ) = S_free(ℓ) + O(1) for
  J³ δ/v_min ≪ 1, i.e. **J ≪ (v/δ)^{1/3}**. S_free(ℓ) = (F/3) log ℓ + O(1)
  needs a Fisher–Hartwig/Widom asymptotic for the n×n *matrix* symbol with
  rank-one jumps on a finite ring. I could not confirm that this is proved
  for matrix symbols [recalled: proved for scalar symbols]. At n = 2 the
  window is ξ ≪ ℓ ≪ (10⁻⁹/t²)^{1/3}.

## 5. The one-sided variational route (question 4)

The task asked whether f ≤ s + f_code plus a quasi-free trial state gives
"c_eff ≥ growing" without RG. Answer: **yes, but only down to the
interaction scale, and the bottleneck is not where one expects.**

- **The upper bound is free.** Gibbs variational principle with the
  quasi-free Gibbs state ω_0 of H_0:
  f_full ≤ f_sector ≤ s + f_code ≤ s + f_0(T) + ω_0(W)/J. This holds
  exactly, since ω_0(O_K) = 0 because O_K is code off-diagonal. The
  first-order term ω_0(W)/J = w̄_0 + O(δ T²/v²) is T-dependent only at
  relative order δ/v ~ t². [proved]
- **The entropy bound also needs e from below.** s(T) ≥ (e − f(T))/T
  needs a *lower* bound on the interacting ground energy, accurate to
  o(T² B). Variational states only bound e from above. Concavity of
  λ ↦ e(λ) also bounds it only from above (e ≤ e_0 + λ w̄_0).
  - The norm sandwich gives e_code ≥ e_0 + w_−. This yields Theorem W,
    T ≳ (δ/B)^{1/2} ~ t^13.
  - Second-order analyticity, e_code ≥ e_0 + w̄_0 − C w²/v, would give
    T ≳ C w ~ t^14. At n = 2 that is T ≳ 4.6×10⁵ t² in band units, so the
    window exists for t ≲ 3×10⁻⁶ if C = O(1). [heuristic] This analyticity *is* a standard
    constructive-RG output for 1D fermions with two Fermi points
    [recalled: Benfatto–Gallavotti–Procacci–Scoppola 1994; BFM]. It would
    follow from (H1) once the vacuum (free-energy) part of the tree
    expansion is kept, which PSS do not state. The quasi-free (HF) trial
    state cannot do better, because it misses the correlation energy,
    which is O(w²/v), at every T.
- **No argument insensitive to the RG flow can reach T → 0.** If a
  relevant or marginally relevant coupling opens a gap Δ_g, then
  s(T) ≤ e^{−Δ_g/T}-small for T ≪ Δ_g. The audit's n = 2 pair tunnelling
  (first-order relevant, δΔ_J = −1.18×10⁵ t²) is such a candidate.
  - Lieb–Schultz–Mattis / Oshikawa–Hastings–Nachtergaele–Sims [recalled]:
    for non-integer filling per cell, U(1) and translation force
    gaplessness or degeneracy. This gives at most "at least one mode", not
    F.
  - Variational excitations ψ = Aψ_0 built on the true ground state
    (Feynman–Bijl / f-sum) bound energies from above. Their norms need a
    lower bound on the structure factor of ψ_0, which is again an
    infrared input.
- **Counting low-lying levels** (microcanonical c) at finite J by Weyl's
  inequality has the same window as Casimir, Jδ ≪ v/J.

**Conclusion of §5.** The one-sided route gives a rigorous full-chain
entropy *lower* bound with c_T-count F_n, for T ≳ t^13 now, and for
T ≳ t^14 with second-order RG analyticity of e. Below the interaction
scale every rigorous entropy lower bound needs the RG.

## 6. Scorecard (question 3)

The columns are:

- **now**: proved in this repository, given Theorem F as stated.
- **(i)**: (H1) multichannel RG for H_code, plus Theorem F windows
  T ≫ t^{K+3.5}, J ≪ t^{−(K−8.5)}.
- **(ii)**: (H1) plus exponentially-small-window transfer
  (truncation/ workstream), T, 1/J ≳ exp(−c t^{−5}).
- **(iii)**: (H1) plus full Lemma E.

**(a) F_IR (Fermi-point / two-point count).**

- *now:* nothing for physical correlations. Theorem F does not transfer
  eigenvectors or correlations.
- *(i):* **Gap.** Theorem F transfers f and eigenvalues, not correlations.
  A convexity transfer (Lemma T below) applied to code-diagonal
  translation-invariant sources would give static one-point data. An
  example is the smeared momentum distribution n_T(k), whose 2F steps
  smear on the scale T/v. This needs Theorem F for H + h·(source)
  [heuristic, unchecked] and (H1) at finite β with explicit β-dependence
  (in the proofs, not stated). The result would be an "F_T" in the window.
- *(ii):* same, with the exponential window.
- *(iii):* yes. 2F_n interacting Fermi points of the physical code-projected
  two-point function, at T = 0 and J = ∞.

**(b) B (T²).**

- *now:* **Theorem W**: B = B_0 (bare) for C t^13 ≲ T ≲ c t^12, two-sided
  in the sector and a one-sided entropy bound for the full chain.
- *(i):* needs **(H1')**, a GM-2013-type finite-β free-energy theorem for
  multichannel Luttinger with general even interactions. That is not
  (H1). With (H1'), B = B_* (normal-mode speeds) for
  t^{K+3.5} ≪ T ≪ t^12. With (H1) alone plus second-order analyticity of e,
  one gets the one-sided bound down to T ≳ t^14.
- *(ii):* with (H1'), down to exp(−c t^{−5}).
- *(iii):* with (H1'), the true lim_{T→0}. The full-chain upper side still
  needs wall-sector entropy control.

**(c) A (Casimir).**

- *now:* J ≪ t⁻¹ window, with bare speeds and offsets.
- *(i):* needs a finite-J spectral RG theorem (GM-type 1/J analysis, zero
  modes, JW twist). Then the window is J ≪ t^{−(K−8.5)}.
- *(ii):* the same with an exponential window.
- *(iii):* the same as J → ∞, as limsup over offsets.

**(d) √(AB), with Lemma K.** Each column inherits from (b) and (c).
Lemma K is unconditional.

**(e) c_tot = F as Σ c_α.** In every column it is a *reading* of
(a)–(c). It needs MULTIVELOCITY_REVIEW's Wick/GNS hypothesis for current
algebras, which no column supplies. Under (iii) and that hypothesis:
c_L = c_R = F_n.

**(f) S (entanglement).**

- *now:* heuristic window J ≪ t^{−2/3}, with three unchecked inputs
  (§4.5).
- *(i):* no. Theorem F does not transfer eigenvectors, and no interacting
  entanglement theorem exists.
- *(ii):* no.
- *(iii):* no rigorous route known. This would need a new theorem on the
  entanglement of interacting Luttinger ground states.

**Lemma T (convexity transfer) [proved].** Let g_1, g_2 be concave on
[−h_0, h_0] with |g_1 − g_2| ≤ ε, and let g_2 be C² with |g_2''| ≤ χ.
Suppose 2√(ε/χ) ≤ h_0. Then both one-sided derivatives of g_1 at 0 lie
within 2√(εχ) of g_2'(0).

*Proof.* Concavity gives g_1'(0+) ≥ (g_1(h) − g_1(0))/h
≥ (g_2(h) − g_2(0) − 2ε)/h ≥ g_2'(0) − χh/2 − 2ε/h. Take
h = 2√(ε/χ). The other side is symmetric, with h < 0. ∎

Free energies are concave in source strengths, so Lemma T turns a
free-energy transfer into a transfer of Gibbs expectations of
translation-invariant observables. This is the only route I see by which
the correlation outputs of (H1) and the free-energy outputs of (H2) meet.

## 7. The strongest honest statements for the d = 8 family

1. **Provable now (Theorem W + Lemma K; this file).** For every n there is
   t_1(n) > 0 such that for 0 < t < t_1(n) the physical eight-state chain
   satisfies the following on compatible rings in the thermodynamic limit.
   - Its entropy density obeys s(T) ≥ (π/12) T Σ_{a=1}^{2F_n} |v_a|⁻¹ (1 − η)
     for C_n t^13 ≤ T ≤ c_n t^12.
   - In the selected sector, the free energy equals that of 2F_n free
     chiral fermions with the certified velocities to relative accuracy η.
   - With the certified velocity ratios, the thermally counted mode number
     is 2F_n, so "c_T = F_n" at intermediate scales, unbounded in n.

   This depends on Theorem F (not independently checked) and on
   uniform_walls. It does not address the conjecture's infrared c.
2. **Target given (H1') and the exponential truncation.** The same
   statement with dressed normal-mode speeds, down to
   T ≳ exp(−c t^{−5}). This is a "prethermal-scale c". The missing analytic
   input is a finite-temperature free-energy theorem for multichannel
   Luttinger lattice models. It is the most direct c-type statement in
   reach, but it is a new constructive-RG theorem, comparable to
   extending GM 2013 to the marginal case.
3. **Only with Lemma E.**
   - F_n as the number of interacting chiral pairs of the physical ground
     state, J = ∞.
   - lim_{T→0} (e − f)/T² = (π/12) B_*.
   - c_tot = F_n in the Σ c_α reading, under the further Wick/GNS current
     hypothesis.

   A single-velocity Virasoro c is not expected: the speeds differ.

## Files

- `window_n2.py`, `window_n2.json`: the n = 2 window numbers of §4.4.

## Sources

- [Porta–Scola–Singh, arXiv:2509.08665](https://arxiv.org/html/2509.08665v1)
- [Benfatto–Falco–Mastropietro II, arXiv:1303.3684](https://arxiv.org/pdf/1303.3684)
- [Bonetto–Mastropietro, mp_arc 18-99](https://www.ma.utexas.edu/mp_arc/c/18/18-99.pdf)
- [Giuliani–Mastropietro, arXiv:1211.3030](https://ar5iv.arxiv.org/html/1211.3030)
- [Chubukov–Maslov–Saha, arXiv:0707.4422](https://ar5iv.labs.arxiv.org/html/0707.4422)
- [Müller–Schulte, arXiv:2004.02700](https://arxiv.org/pdf/2004.02700)
- [arXiv:2007.15908 (abstract)](https://arxiv.org/abs/2007.15908)
