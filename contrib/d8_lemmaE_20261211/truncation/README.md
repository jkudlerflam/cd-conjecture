# Weak Lemma E by optimal truncation (d = 8 family)

**Status: done (first version), not yet audited.** December 11, 2026.
Workstream `truncation/` of [the Lemma E folder](../README.md).

Tags: [proved] = full proof written here (inputs from the repository are cited
and tagged [read]); [read] = text fetched this session; [recalled] = from
memory; [heuristic]; [numerical]. Nothing here has been independently checked.

Setting and notation are those of
[NORMAL_FORM.md](../../d8_microscopic_matching_20261207/NORMAL_FORM.md) and
[reduction/README.md](../../d8_rg_matching_20261211/reduction/README.md):
schedule g = t, λ = t^5, U = t^-30, τ = t^12; cells i of a ring of J ≥ 3 cells
in the prescribed wall sector; P_i ≥ Z_i, p_i = P_i − Z_i, q_i = 1 − P_i,
N_def = Σ_i (p_i + q_i); H_D = Σ_i (h_i + λ d_i);
‖Φ‖_κ = sup_i Σ_{X∋i} e^{κ|X|} ‖Φ_X‖ and ‖Φ‖_0 its κ = 0 version.

## Summary

1. **Lemma A\* (optimal truncation) [proved, §1].** For fixed n, controls and
   κ > 0 there are t_0, c, C > 0, *independent of the order and of J*, such
   that for 0 < t < t_0 one quasi-local, charge-neutral, translation-covariant
   unitary (product of m + O(1) exponentials, m ≍ t^-5) gives
   H ≅ Js + H_D + Y_1 + Y_2 + O with ‖Y_1‖_{κ/2} ≤ Cλ, ‖Y_2‖_{κ/2} ≤ Cλ² and

   ‖O‖_{κ/2} ≤ ε_* := e C_0 λ³ exp(−c/λ) = e C_0 t^15 exp(−c t^-5),
   c = κ/(eΓ), Γ = 128 A_1 + 64 B_2 + 32,

   with A_1, B_2, C_0 the base-step constants of NORMAL_FORM at decay rate κ
   (definitions in §1). **No logarithm in the exponent**: every channel gains a
   full factor λ per step, and with a uniform κ-loss δ = κ/(2m) the
   combinatorial loss is only (Cm)^m. The adversary's correction "t_0 = t_0(K),
   K ≤ K_max(t)" is resolved: one t_0 serves all orders, and
   e^{−c t^-5} = t^K with K = c t^-5/log(1/t).
2. **Theorem F\* [proved, §2].** For all J ≥ 3, T > 0:
   (i) −4Jε_*²/λ ≤ e_j(H) − Js − e_j(H_code) ≤ 0 whenever
   e_j(H_code) < e_code + λ/4;
   (ii) −4ε_*²/λ − T log(1 + 8^{n+3} e^{−λ/(4T)}) ≤ f − s − f_code ≤ 0;
   (iii) GS fidelity: 1 − ⟨Ψ_0, Π_0 Ψ_0⟩ ≤ (4Jε_*²/λ)(1/g_J + 4/λ), and the
   expected virtual-defect number in any ground state is ≤ 16Jε_*²/λ².
   Consequences: the free-energy density transfers for
   T ≳ t^{18.5} e^{−c t^-5} (uniformly in J, so also in the thermodynamic
   limit); finite-ring towers transfer for J ≲ t^{−6.5} e^{c t^-5}.
3. **Gaps (item 3) [proved negative/structural results, §3].** Non-extensive
   gap transfer is *not* obtainable from the present tools. Proved: (a) a
   Feshbach reduction showing that all physical gaps are gaps of *one*
   operator H_code − W(E_0) up to a **relative** error L = 32Jε_*²/(eκλ²),
   with 0 ≤ W(E_0), ‖W(E_0)‖ ≤ CJε_*²/λ; (b) a sandwich
   e_j(H_code − W) ≤ e_j(H) − Js ≤ e_j(H_code) with W ≥ 0 a *local*
   translation-invariant code operator of κ/4-norm ≤ Cε_*²/λ (for
   Jε_* ≤ cλ). Neither improves the gap error below O(Jε_*²/λ), because the
   bounds are one-sided and because the residual question — do low-lying
   eigenvectors of the gapless interacting code respond identically, up to
   O(1), to a translation-invariant local perturbation? — is a property of
   H_code (local indistinguishability of low-lying states) for which no
   theorem exists. In the window J ≲ e^{c t^-5} the extensive error is
   already ≪ the level spacing; beyond it, the ground state contains
   ≳ 1 virtual defect and non-extensive control is equivalent in strength to
   Lemma E itself.
4. **"c grows" (item 4) [conditional, §4].** Under the hypothesis that the
   code model is a multichannel Luttinger liquid with Fermi velocities v_ω,
   the following become theorems for the physical eight-state chain at fixed
   small t: the T² law of the free-energy density with coefficient
   (π/12)Σ_ω 1/|v_ω| on e^{−c' t^-5} ≤ T ≪ t^12 (any J, including J → ∞);
   the Casimir term −(π/12J)Σ_ω|v_ω| and the conformal tower on rings
   3 ≤ J ≤ e^{c' t^-5}; ground-state local expectations on such rings. What
   stays open: T = 0 with J = ∞ (exponents, entanglement scaling at
   ℓ → ∞), a Virasoro c, and entropy of competing wall sectors.

## 1. Lemma A\* with explicit constants

### Tools (from reduction/README.md, re-proved where sharpened)

(T1) [proved, as in reduction §2] For 0 < κ' < κ,
‖[A,B]‖_{κ'} ≤ (4/(e(κ−κ'))) ‖A‖_κ ‖B‖_κ, labels X ∪ Y, no range assumption.
Iterating k times with steps δ/k and (k/e)^k ≤ k!:

  ‖ad_{A_1} ⋯ ad_{A_k} B‖_{κ−δ} ≤ k! (4/δ)^k ∏_i ‖A_i‖_κ ‖B‖_κ.   (1.1)

(T2) [proved] Reduced inverse. H_{D,X} commutes with Z_X and P_X, vanishes on
Z_X, is ≥ λ on P_X − Z_X and ≥ ½ on 1 − P_X [read: NORMAL_FORM, h_iP_i = 0,
h_i ≥ ½(1−P_i), d_i ≥ P_i − Z_i]. Let r_X be its inverse on 1 − Z_X. For a
term O_X with O_X = Z_X O_X (1−Z_X) + h.c. put G_X = r_X O_X Z_X − Z_X O_X r_X.
Since H_{D,X}Z_X = 0 and r_X H_{D,X} = H_{D,X} r_X = 1 − Z_X,
[G_X, H_{D,X}] = −O_X; H_{D,X^c} commutes with G_X, so [G_X, H_D] = −O_X.
G_X is block off-diagonal, so ‖G_X‖ = ‖r_X(1−Z_X)O_XZ_X‖. Splitting by
r_X(P_X−Z_X) (pin channel) and r_X(1−P_X) (deep channel),
G_X = G^p_X + G^q_X with ‖G^p_X‖ ≤ ‖O_X‖/λ, ‖G^q_X‖ ≤ 2‖O_X‖, and
G^p_X = P_X G^p_X P_X.

(T3) [proved in reduction §2, line-checked by adversary] If W_Y annihilates
P_Y on both sides then [G^p_X, W_Y] annihilates P_{X∪Y} on both sides. By
induction every pure-G^p word applied to such a W stays in this class 𝒜.

(T4) [proved] If ad_G H_D = −O then
e^{ad G}(H_D + D + O) = H_D + D + Σ_{k≥1} ad_G^k(D)/k! + Σ_{k≥1} (k/(k+1)!) ad_G^k(O).
(Expand e^{ad G}H_D = H_D − Σ_{k≥1} ad_G^{k−1}O/k! and collect.) The
U-sized norm of H_D never enters.

**Why no integer spectrum is needed.** ADHH [read: arXiv 1509.05386 via
ar5iv, Thm 3.1 and §3] require σ(N_x) ⊂ ℤ so that time-averaging over the
period 2π/ν removes *all* N-off-diagonal parts; they need an effective
Hamiltonian commuting with N in every sector. Here only the two-block split
Z_X ⊕ (1−Z_X) of a *commuting sum of single-cell terms* is eliminated: the
kernel of H_{D,X} is exactly Z_X and the rest is gapped (λ resp. ½), so the
local reduced inverse r_X exists, is strictly supported on X, and solves the
homological equation exactly. The (1−Z)(1−Z) block of the effective
Hamiltonian is never diagonalized; it is controlled by positivity (Lemma D:
it is small, Cλ resp. Cλ², against the local gap λ resp. ½). This is the
"local gap / frustration-free" variant of Schrieffer–Wolff (as in
Datta–Fernández–Fröhlich, Yarotsky [recalled]); it replaces the integer
spectrum assumption entirely.

### Base step [read]

NORMAL_FORM (1)–(2) at decay rate κ gives
H ≅ Js + H_D + Y_1^{(0)} + Y_2^{(0)} + O^{(0)} with Y_1^{(0)} = λA (annihilates
P), Y_2^{(0)} = λ²B + τk̂ + E + Σ_X 𝒟_X R_X (commutes with Z_X termwise),
O^{(0)} = Σ_X (R_X − 𝒟_X R_X) (Z_X-off-diagonal), 𝒟_X the Z_X-pinching.
Define the t-independent constants (for t below the NORMAL_FORM t_0)

  A_1 := ‖Y_1^{(0)}‖_κ/λ,  B_2 := max(1, ‖Y_2^{(0)}‖_κ/λ²),
  C_0 := ‖O^{(0)}‖_κ/λ³  (finite since √(λ/U) = t^{17.5} ≤ λ³).

### Statement

**Lemma A\* [proved].** Let Γ = 128A_1 + 64B_2 + 32, c = κ/(eΓ),
m = ⌊κ/(eΓλ)⌋. Suppose λ ≤ min{1/2, 1/C_0, eΓ/(32C_0), eΓ ln2/(26C_0), κ/(eΓ)}.
Then m further conjugations e^{G^{(j)}}, j = 0..m−1, with κ_j = κ − jκ/(2m),
give H ≅ Js + H_D + Y_1 + Y_2 + O with, termwise on labels X:
Y_{1,X}P_X = P_XY_{1,X} = 0, ‖Y_1‖_{κ/2} ≤ 2A_1λ;
[Y_{2,X}, Z_X] = 0, ‖Y_2‖_{κ/2} ≤ 2B_2λ²;
O_X Z_X-off-diagonal, ‖O‖_{κ/2} ≤ C_0λ³ e^{−m} ≤ e C_0 λ³ e^{−c/λ}.
All generators are charge neutral and translation covariant; constants are
independent of J.

*Proof.* Induction on j with hypotheses ε_j := ‖O^{(j)}‖_{κ_j} ≤ C_0λ³ e^{−j},
a_j := ‖Y_1^{(j)}‖_{κ_j}/λ ≤ 2A_1, b_j := ‖Y_2^{(j)}‖_{κ_j}/λ² ≤ 2B_2. Let
δ = κ/(2m), G = G^{(j)} from O^{(j)} by (T2): ‖G^p‖ ≤ ε_j/λ, ‖G^q‖ ≤ 2ε_j,
‖G‖ ≤ 2ε_j/λ (λ ≤ ½), and x := 4‖G‖/δ ≤ 16mε_j/(λκ) ≤ 16C_0λ/(eΓ) ≤ ½.
By (T4) the new terms are N_1 = Σ_k ad_G^k(Y_1)/k!, N_2 = Σ_k ad_G^k(Y_2)/k!,
N_3 = Σ_k (k/(k+1)!) ad_G^k(O). Expand ad_G^k into words in ad_{G^p},
ad_{G^q} and use (1.1):
- N_1 = N_1^𝒜 + N_1' with N_1^𝒜 the pure-G^p words (class 𝒜 by T3):
  ‖N_1^𝒜‖ ≤ Σ_k (4‖G^p‖/δ)^k ‖Y_1‖ ≤ x a_jλ. The words with ≥ 1 G^q:
  since (a+b)^k − a^k ≤ k b (a+b)^{k−1},
  ‖N_1'‖ ≤ (4‖G^q‖/δ)(1−x)^{−2}‖Y_1‖ ≤ 32 a_j λε_j/δ.
- ‖N_2‖ ≤ (x/(1−x))‖Y_2‖ ≤ 16 b_j λε_j/δ.
- ‖N_3‖ ≤ Σ_k x^k ε_j ≤ 16 (ε_j/λ²) λε_j/δ.
All norms are ‖·‖_{κ_{j+1}}. Set Y_1^{(j+1)} = Y_1 + N_1^𝒜; split each term of
N_1' + N_2 + N_3 into its Z-pinching (added to Y_2) and its Z-off-diagonal
part (the new O); both parts have norm ≤ the term's norm. Hence, using the
hypotheses and ε_j ≤ λ² (from λ ≤ 1/C_0),

  ε_{j+1} ≤ (64A_1 + 32B_2 + 16)(2m/κ) λ ε_j = Γ (mλ/κ) ε_j ≤ ε_j/e.

Channel check: the pin channel against Y_2 gives (ε/λ)·λ² = λε; the deep
channel against Y_1 gives ε·λ; G·O gives ε²/λ ≤ λε; the pin channel against
Y_1 gives *no* off-diagonal term at all (T3) — it only feeds Y_1. So every
channel gains λ; none gains less. Bounded Y-norms:
a_{j+1} ≤ a_j(1+x_j), so a_m ≤ A_1 exp(Σ_j x_j) ≤ A_1 exp(16m Σ_j ε_j/(λκ))
≤ A_1 exp(26 C_0λ/(eΓ)) ≤ 2A_1 (Σ_j ε_j ≤ 1.6 C_0λ³). The Y_2 increments
total ≤ Σ_j ε_j/e ≤ C_0λ³ ≤ B_2λ², so b_m ≤ 2B_2. ∎

Remarks. (a) *Exponent.* With m chosen in advance and uniform δ = κ/(2m),
the product of step ratios is (Γmλ/κ)^m, minimized at m ≍ κ/(eΓλ), giving
e^{−m}. Stopping instead after m' < m steps gives
‖O‖ ≤ C_0λ³(Γm'λ/κ)^{m'}, i.e. order t^{15+5m'} with constant (Γm'/κ)^{m'},
which is the adversary's C_K ~ (CK)^K. The final decay rate κ/2 is arbitrary:
ending at κ_f ∈ (0, κ) gives c = (κ − κ_f)/(eΓ).
(b) *Comparison.* ADHH [read, Thm 3.1]: n_* = ⌊ν/ν_0 (1 + ln ν/ν_0)^{-3}⌋ − 2,
remainder (2/3)^{n_*}, with the m-independent schedule κ_n = κ_0/(1+log(n+1))
and recursion v(n+1) ≤ T m(n) v(n)[d(n)+2v(n)], m(n) = 18/(δκ_n κ_{n+1}); the
log³ comes from that schedule ("combinatorial factors"). Our recursion has the
same structure (gain 1/ν ↔ λ, one power of 1/δ per step); fixing the number of
steps in advance removes the logarithm [proved here for our setting; that the
same holds for ADHH's static case is a heuristic reading]. Yin–Lucas
[read: arXiv 2209.11242 via ar5iv, abstract and main text] treat a general
gapped H_0 (no commuting, no integer spectrum) with filter functions and
Lieb–Robinson bounds, getting exp[(Δ/ε)^a], a < 1/(2d−1): stretched for
d ≥ 2, a < 1 in d = 1. Our H_D is a commuting sum with local kernel
projections, which yields the full exponent a = 1 without filter functions.
Else–Ho–Quirion (quasiperiodic drives, stretched exponents in the number of
frequencies) [recalled] are not needed.
(c) *Physical exponent.* c = κ/(eΓ) is positive but not computed: A_1, B_2,
C_0 are uncomputed NORMAL_FORM constants (and the adversary's §1* warns that
at n = 2 the relevant scales hide factors like |T00| ≈ 10^-20). The
exponent t^-5 itself is sharp *for this method*: the per-step gain is the
ratio (Y-strength)/(gap) in both channels, λ²/λ and λ/1.

## 2. Theorem F\* (transfer with exponentially small remainder)

Let H_code := the code block of Y_2 from Lemma A\* (a translation-invariant,
U(1), local lattice fermion model with n orbitals per cell and JW twist,
κ/2-norm ≤ 2B_2λ²; it differs from H_code^{(K)} of the reduction by
O(t^{K}) in κ/2-norm for each K). e_code = inf σ(H_code); g_J its first gap.
f, f_code as in reduction §4; η := 4Jε_*²/λ.

**Theorem F\* [proved].** For t < t_0 (Lemma A\* and Lemma D thresholds),
all J ≥ 3, T > 0:
(i) if e_j(H_code) < e_code + λ/4 then −η ≤ e_j(H) − Js − e_j(H_code) ≤ 0;
(ii) −η/J − T log(1 + 8^{n+3}e^{−λ/(4T)}) ≤ f − s − f_code ≤ 0;
(iii) for every normalized ground vector Ψ_0 of H (rotated frame), if the code
ground state is simple with projector Π_0 (embedded in ran Z):
1 − ⟨Ψ_0, Π_0Ψ_0⟩ ≤ η(1/g_J + 4/λ), and ⟨Ψ_0, N_def Ψ_0⟩ ≤ 4η/λ.

*Proof.* Lemma D [proved in reduction §3; adversary CONFIRMED] holds verbatim
for the Lemma A\* output, since it only uses ‖Y_1‖ ≤ Cλ, ‖Y_2‖ ≤ Cλ² with
the same structural properties: H_bd ≥ Js + 𝒟*(H_code) + (λ/2)N_def. Local
Schur [reduction §4]: with u_X = (1−Z_X)O_XZ_X and a_X = 4‖O‖_0/(λ‖O_X‖),
O ≥ −Σ_X a_X‖O_X‖² − Σ_X a_X^{−1}(1−Z_X) ≥ −4J‖O‖_0²/λ − (λ/4)N_def, using
(1−Z_X) ≤ Σ_{i∈X}(p_i+q_i) and Σ_X‖O_X‖ ≤ J‖O‖_0. Since ‖O‖_0 ≤ ‖O‖_{κ/2}
≤ ε_*, H ≥ B := Js + 𝒟*(H_code) + (λ/4)N_def − η. (i), (ii) then follow
exactly as in reduction §4 (upper bounds from the compression of H to ran Z,
which is Js + H_code because ZOZ = 0, ZY_1Z = 0; lower bounds from B,
sector decomposition of 𝒟*(H_code) and interlacing). The threshold λ/4
suffices: on sectors S ≠ ∅, B ≥ Js + e_code + λ/4 − η. (iii): write
Ψ_0 = ZΨ_0 + Z^⊥Ψ_0. 𝒟*(H_code) commutes with Z, equals H_code on ran Z and
is ≥ e_code (unital positive map). So
E_0 ≥ ⟨Ψ_0,BΨ_0⟩ ≥ Js − η + e_code + g_J‖(1−Π_0)ZΨ_0‖² + (λ/4)⟨N_def⟩,
while E_0 ≤ Js + e_code. Hence g_J‖(1−Π_0)ZΨ_0‖² + (λ/4)⟨N_def⟩ ≤ η, and
‖Z^⊥Ψ_0‖² ≤ ⟨N_def⟩ ≤ 4η/λ. ∎

**Explicit windows [proved from F\*].** Let ε_* = eC_0t^15e^{−ct^-5}.
- *Free energy, any J (hence also limsup/liminf as J → ∞).* The error per
  cell is ≤ 4ε_*²/λ + T 8^{n+3} e^{−λ/(4T)}. Against a T² term
  (π/12)T²S_{−1}, S_{−1} = Σ_ω|v_ω|^{−1} ≥ 1/(C_v t^12) (velocities ≤ C_v t^12),
  the relative error is ≤ θ provided
  T ≥ T_−(θ) := (48C_v/(πθ))^{1/2} t^6 ε_*/λ^{1/2} = O(θ^{−1/2} t^{18.5} e^{−ct^-5})
  and T ≤ λ/(4 log(12C_v8^{n+3}t^{12}/(πθT))) (automatic for T ≤ t^12 once
  t is small, because λ/(4T) ≥ t^{−7}/4 ≫ c t^{−5}).
- *Rings.* With tower spacing (2π/J)Δ, Δ ≍ t^12, the eigenvalue error
  η ≤ θ(2π/J)Δ iff J ≤ J_+(θ) := (πθΔλ/(2ε_*²))^{1/2} =
  O(θ^{1/2} t^{−6.5} e^{ct^-5}) (exactly the reduction's J ≪ t^{−(K−8.5)}
  with t^K ↦ e^{−ct^-5}).
- *Ground state.* Fidelity error ≤ η(J/(2πΔ) + 4/λ) ≤ θ + 16Jε_*²/λ² for
  J ≤ J_+(θ): ground-state expectations of bounded observables (in the rotated
  frame) agree with the code ground state up to 2‖A‖√(that). Undoing the
  quasi-local unitary maps a local A to a quasi-local one, which changes this
  only by tail terms [heuristic for the precise tail bookkeeping, which is as
  in LOW_ENERGY.md].

## 3. Can gaps be transferred non-extensively? (item 3)

The error in (i) is η = 4Jε_*²/λ for each level, hence also for gaps
E_j − E_0. Three rigorous facts and one obstruction.

**3a. Feshbach reduction to one operator [proved].** Let Z^⊥ = 1 − Z and
R(z) = (Z^⊥HZ^⊥ − z)^{−1} on ran Z^⊥. Since ‖Z^⊥OZ^⊥‖ ≤ Σ_X‖O_X‖ ≤ Jε_*,
Lemma D gives Z^⊥HZ^⊥ ≥ Js + e_code + λ/2 − Jε_* on ran Z^⊥ (N_def ≥ Z^⊥).
Assume Jε_* ≤ λ/8 and z ≤ Js + e_code + λ/8; then ‖R(z)‖ ≤ 4/λ. Since
ZOZ = 0, the Feshbach map is F(z) = Js + H_code − W(z), W(z) = ZOR(z)OZ ≥ 0.
For ψ ∈ ran Z, Oψ = Σ_X u_Xψ and ⟨u_Xψ, u_Yψ⟩ = 0 when X ∩ Y = ∅ (u_Xψ ∈
ran(1−Z_X), u_Yψ ∈ ran Z_X), so ‖OZ‖² ≤ Σ_{X∩Y≠∅}‖O_X‖‖O_Y‖ ≤ J‖O‖_{κ/2}²/(eκ/2)
=: Jε_*²·2/(eκ). Hence 0 ≤ W(z) ≤ 8Jε_*²/(eκλ) and 0 ≤ W'(z) = ZOR²OZ ≤
32Jε_*²/(eκλ²) =: L. By the isospectrality of the Feshbach map
[recalled: Bach–Fröhlich–Sigal; Griesemer–Hasler, with multiplicities],
E_j is the unique solution of μ_j(F(z)) = z below the threshold, and
μ_j(F(·)) is non-increasing with slope ≥ −L. Therefore

  (E_j − E_0)(1 + θ_jL) = μ_j(F(E_0)) − μ_0(F(E_0)), θ_j ∈ [0,1]:

**gaps of H equal gaps of the single operator H_code − W(E_0) up to a
relative error L ≍ Jε_*²/λ².** The additive comparison with H_code is still
|gap(H_code − W) − gap(H_code)| ≤ ‖W(E_0)‖ ≍ Jε_*²/λ (Weyl), no better than F\*.

**3b. Local one-sided bound [proved].** With A = (λ/4)N_def (ran u ⊂ ran A)
and u = Σ_X u_X: O = u + u^* ≥ −(λ/4)N_def − (4/λ)M, M := u^*N_def^{−1}u ≥ 0.
For θ > 0, M ≤ (1+θ)ZMZ + (1+θ^{−1})‖M‖Z^⊥, ‖M‖ ≤ (Σ_X‖O_X‖)² ≤ J²ε_*².
On ran Z, by the orthogonality above and since N_def = N_{def,X∪Y} on
u_Y(ran Z), ZMZ = Z K Z with K = Σ_{X∩Y≠∅} Z_{X∪Y}u_X^*(N_{def,X∪Y})^+u_YZ_{X∪Y},
a local code operator, K ≥ 0 on the code, ‖K‖_{κ/4} ≤ (8/(eκ))ε_*², charge
neutral and translation covariant. As 𝒟*(K) commutes with Z, equals K on ran Z
and is ≥ 0 on ran Z^⊥, ZKZ ≤ 𝒟*(K). With Lemma D, if (1+θ^{−1})J²ε_*² ≤ λ²/32:

  H ≥ Js + 𝒟*(H_code − W) + (λ/8)N_def,  W = (4/λ)(1+θ)K ≥ 0,
  ‖W‖_{κ/4} ≤ 32(1+θ)ε_*²/(eκλ),

so e_j(H_code − W) ≤ e_j(H) − Js ≤ e_j(H_code) for levels within λ/8 of the
bottom. The physical low spectrum is bracketed by **two lattice fermion
models of the same class, with no additive constant**, differing by an
exponentially small nonnegative local translation-invariant term.

**3c. Why this does not improve gaps, and the precise obstruction.**
(1) Both bounds in 3b are one-sided: a nonnegative extensive W lowers *every*
level by ≈ J⟨W⟩_density, so the bracket has width ≍ Jε_*²/λ and the gap error
from it is again extensive. To do better one needs two-sided bounds with
the *same* local operator up to o(1/J)-relative accuracy, which neither
local Schur (factor-4 mismatch between (4/λ)N_def^{−1} and the true r_X) nor
an exact Feshbach map (W(E_0) is non-local: R(E_0) contains defect hopping
and the global code dynamics) provides. (2) Even granting a local W in both
bounds, gap error = ⟨ψ_j,Wψ_j⟩ − ⟨ψ_0,Wψ_0⟩ + O(‖W‖²/g_J), and making this
O(‖W‖_κ) uniformly in J is **local indistinguishability of low-lying
eigenstates of the gapless interacting code model** — true in CFT heuristics
(excited tower states differ by O(1/J) per cell in local expectations)
[heuristic], proved for free fermions with quadratic W [recalled/standard],
but not known for interacting lattice fermions on finite rings (PSS-type
theorems give infinite-volume correlations, not finite-ring eigenvectors)
[recalled]. Expanding ⟨u_Xψ_0, R(E_0)u_Yψ_0⟩ in nested commutators with the
code (where the extensive part cancels because ψ_0 is an eigenvector) is an
asymptotic series in t^12/(λδ); optimally truncated it localizes W(E_0) up to
a relative e^{−ct^{−7}} [heuristic; this is the reduction's §6(c)], but still
leaves (2). (3) *Where it matters.* For J ≤ J_+, F\*(i) already makes the
gap error ≪ the level spacing, so nothing is lost. For J ≫ J_+ ≍ e^{ct^-5},
F\*(iii) shows the a-priori virtual-defect number 16Jε_*²/λ² is no longer
small: the ground state carries a dilute gas of virtual defects, and a
non-extensive statement there is a statement about a gapless interacting
medium with a finite density of local insertions — Lemma E in strength.
**Conclusion: no non-extensive gap improvement with current tools; the
obstruction is exactly (2) for J ≲ e^{ct^-5} (where it is not needed) and
Lemma E beyond.**

## 4. What "c grows" becomes rigorous (item 4)

Hypothesis (LL) on the code model H_code (lattice fermions, n orbitals/cell,
which is in the PSS class modulo the caveats in the RG folder): there are 2F
Fermi points with velocities v_ω = t^12 ṽ_ω, and for T in a code window
[T_1, T_2] with T_2 ≪ t^12, and rings J ≥ J_1:
(LL-T) f_code(T) = e_∞ − (π/12)T² S_{−1}(1 + r(T)), S_{−1} = Σ_ω|v_ω|^{−1};
(LL-J) e_0(H_code) = J e_∞ − (π/(12J)) S_1 + o(1/J), S_1 = Σ_ω|v_ω|, and
e_j − e_0 = (2π/J)Δ_j + o(1/J) with the multichannel tower Δ_j.
(For F channels with equal speed v, S_1 = 2Fv, S_{−1} = 2F/v, so both
coefficients equal those of c = F.)

**Corollary [proved from Theorem F\* + (LL)].** For the physical eight-state
chain, prescribed wall sector, fixed n and t < t_0:
1. f(T) − s − e_∞ = −(π/12)T² S_{−1}(1 + r(T) + ρ(T)) with
   |ρ(T)| ≤ 12(4ε_*²/λ + T8^{n+3}e^{−λ/(4T)})/(πT²S_{−1}), uniformly in J;
   so the T² law with the code's coefficient holds on
   max(T_1, e^{−c't^-5}) ≤ T ≤ T_2, any c' < c, J ≤ ∞.
2. For J_1 ≤ J ≤ θ^{1/2}t^{−6.5}e^{ct^-5}: e_0(H) − Js = Je_∞ − πS_1/(12J)
   + o(1/J) + O(θ/J), and the low levels form the code's tower,
   e_j(H) − e_0(H) = (2π/J)(Δ_j + O(θ)) + o(1/J).
3. On such rings, ground-state expectations of local (rotated-frame)
   observables equal the code's up to O(√θ + √(Jε_*²/λ²)).
Hence the multichannel content of the code — the number of Fermi points,
through S_1 and S_{−1} (by Cauchy–Schwarz S_1S_{−1} ≥ (2F)², with equality
iff equal speeds) and through the counting of tower levels below x/J — is a
rigorous property of the physical chain on scales T ≥ e^{−c't^-5},
J ≤ e^{c't^-5}, at fixed t. Exponentially large but finite rings and
exponentially small but positive temperatures; on any physically accessible
scale this is the full statement.

Not covered: T = 0 at J = ∞ (correlation exponents, entanglement
S(ℓ) ~ (c/3)log ℓ as ℓ → ∞ at fixed t); identification of a Virasoro c (no
theorem outputs c; separate gap, see the RG folder synthesis); entropy of
other wall sectors at T > 0 (Theorem F\* is sector-restricted); and the
truth of (LL) for H_code itself (literature/numerics workstreams; at n = 2
the adversary's quantitative caveats on t_0 apply).

## Provenance

Truncation workstream, Claude Opus 5.5 subagent, December 11, 2026.
Literature checks this session: ADHH arXiv 1509.05386 (ar5iv HTML, Thm 3.1,
Lemma 4.1, §4.3) [read]; Yin–Lucas arXiv 2209.11242 (ar5iv HTML, main text)
[read]. Everything else [recalled] as tagged. Needs adversary review,
especially the induction constants in Lemma A\* and the Feshbach
multiplicity statement in 3a.
