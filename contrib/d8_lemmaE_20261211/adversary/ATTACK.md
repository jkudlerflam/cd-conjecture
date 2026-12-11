# Adversary ledger for the Lemma E workstreams (December 11)

**Status: running ledger, work in progress.** Claude Opus 5.5 adversary
subagent, December 11, 2026. Targets: the sibling folders `truncation/`,
`construction/`, `c_notion/` and `toy_numerics/`. This folder never edits
those folders.

The foundations under attack are Lemmas A and D, Theorem F and §5–6 of
[reduction/README.md](../../d8_rg_matching_20261211/reduction/README.md).
The first-round audit is
[d8_rg_matching_20261211/adversary/ATTACK.md](../../d8_rg_matching_20261211/adversary/ATTACK.md).

**Verdicts:**

- **BROKEN**: a counterexample or an error defeats the claim as stated.
- **GAP**: the evidence given does not establish the claim.
- **SURVIVES**: the attack found nothing. This is not a proof.
- **PENDING**: the attack is still running.

**Tags:**

- [line-check]: a proof read line by line.
- [independent]: a script written here.
- [rerun]: a sibling's script was re-executed.
- [read]: a paper fetched in this session.
- [recalled]: from memory; the paper was not opened.
- [assessment]: a judgment.

## Ledger

| # | Claim | File @ commit | Verdict | Evidence |
|---|---|---|---|---|
| P1 | Lemma D: H_bd ≥ Js + 𝒟*(H_code) + (λ/2)N_def, including when Y₁ creates pins next to deep defects | reduction/README.md §3 @ ea02880d | SURVIVES | §P1 [line-check] |
| P2 | "A defect costs λ/2 relative to the code, whatever the code state", read as decay of e^{−sH} in the defect sector *relative to the code dynamics* | reduction §5 heuristic (a tempting premise; construction/ does **not** use it, see E2) | BROKEN as a semigroup statement; a correct trace (Hölder) version exists | §P2 [independent] `opineq_counterexample.py` |
| P3 | Imaginary-time locality: ‖e^{sH}Ae^{−sH}‖ grows only like e^{c s} | reduction §5–6 ("Araki only valid for s ≲ t⁻¹²") | BROKEN for interacting chains (super-exponential); true for free fermions. Irrelevant to the Hölder route | §P3 [read] + [independent] `imag_time_profile.py` |
| P4 | Optimal truncation: per-step gain λ = t⁵ uniform in the step number; ADHH applies | reduction §2 Remark (c) | GAP as worded in reduction; **resolved** by T1 below | §P4 [line-check] |
| P5 | c-notions: T² theorem gives Σ1/\|v_a\|; Casimir theorem; variational bounds give lower bounds on c | reduction §6, first-round audit §4 | see §P5 | §P5 [read] + [assessment] |

| T1 | Lemma A\*: one t₀ for all orders, ‖O‖_{κ/2} ≤ eC₀λ³e^{−c/λ}, c = κ/(eΓ), no logarithm | truncation/README.md §1 @ e4f2ec7c | SURVIVES | §T1 [line-check]: every constant of the induction rechecked |
| T2 | Theorem F\* (i)–(iii): eigenvalues, free energy, GS fidelity, ⟨N_def⟩ ≤ 4η/λ | truncation §2 @ e4f2ec7c | SURVIVES | §T2 [line-check] |
| T3 | §3a Feshbach: gaps of H = gaps of H_code − W(E₀) up to relative error L; §3b one-sided local bracket | truncation §3 @ e4f2ec7c | SURVIVES (3a rests on recalled Feshbach isospectrality with multiplicities) | §T3 [line-check] |
| T4 | §4 corollary: under (LL), T² law for T ≥ e^{−c't⁻⁵}, tower for J ≤ e^{c't⁻⁵} | truncation §4 @ e4f2ec7c | SURVIVES as a conditional | Conditional on (LL), which is the open problem; c is uncomputed and inherits the \|T00\| scale issue |
| C1 | Lemma K: C² ≤ AB ≤ C²(M+m)²/(4Mm) | c_notion/README.md §3 @ 8183bd85 | SURVIVES | [line-check]. It agrees with my P5.3 (CS is an upper bound on F) |
| C2 | Theorem W (W1–W3, Corollary W): RG-free thermal window C_n t¹³ ≲ T ≲ c_n t¹², full-chain entropy lower bound | c_notion §4 @ 8183bd85 | SURVIVES; the reading needs a caveat | §C2 [line-check] + [rerun] `window_n2.py` (T₊ = 5.62e-6, t_max = 1.42e-7, identical) |
| C3 | §1 literature table: no T², Casimir or entanglement theorem for interacting Luttinger-class lattice fermions; GM 2013 c = 1/2 only | c_notion §1 @ 8183bd85 | SURVIVES | [read] I independently fetched GM 2013 (arXiv:1211.3030): it says the c = 1 case is "unproved so far" and uses a ferromagnetic inequality |
| C4 | §5: one-sided variational route needs e from below; no flow-insensitive argument reaches T → 0 | c_notion §5 @ 8183bd85 | SURVIVES | Same sign analysis as my P5.2, reached independently |

| E1 | Lemmas 1–2 (doubling; removal of P_W with the d_c^{−u} factor) | construction/README.md §2 @ f4ac19d3 | SURVIVES | [rerun] `lift_check.py` (all identities to 1e-15). [independent] `doubling_check.py` builds H̃ in the README's *local* form −k_X⊗Q_X + L_X(b_X) on a ring, with pin and deep types, Y₁ annihilating P_X and Ỹ not commuting with Z_i. H̃W = WH to 1.3e-15; trace identity and inclusion–exclusion agree to 1e-15. [line-check] of the absorption argument for P_W |
| E2 | Theorem 1: exact hard-core polymer representation in the word algebra; Hölder bound \|⟨f⟩\| ≤ ‖f‖Z_code | construction §3 @ f4ac19d3 | SURVIVES | §E [line-check]. Hölder also checked numerically (`doubling_check.py` item 4) |
| E3 | Theorems 2–3: KP via anchored spanning trees, convergent T exp(𝒲), uniform in β ≥ β₀ and J | construction §5 @ f4ac19d3 | SURVIVES, with two cosmetic gaps | §E [line-check]. Slot factor: the a-priori box gives ≤ 5, not 4 (harmless: use the tighter box). Winding γ₀ has no start point (use any point) |
| E4 | Corollary E for d = 8: (R1) and (R2) hold with η = 1/128 | construction §6 @ f4ac19d3 | SURVIVES; Remark 1 overstated | Rates check (Y₁ only at deep anchors, since Y₁P = 0; ∂- and Ỹ-events ≤ ‖Y₂‖_κ ≤ Cλ² at pins). Remark 1's "𝒲 ≪ H_code interactions since t^K ≪ t¹⁴" compares with t¹⁴, but the band is t¹²\|T00\| (\|T00\| = 5.5e-20 at n = 2). Use K large, or Lemma A\* (T1) |
| E5 | Proposition 4 (fermionic form): "every cluster word of Theorem 3 can be rewritten exactly" as local fermion operators | construction §7 @ f4ac19d3 | GAP (fixable; wording) | §E5 [line-check] |
| E6 | §8(b): the Araki/PGPH growth is double exponential but irrelevant | construction §8 @ f4ac19d3 | SURVIVES | Agrees with my P3 (numerics) and P2 (Hölder route) |

| N1 | M1 full-model ED energies (E0, E0b, k = 2π/J and 4π/J levels, charge gap) | toy_numerics/data_M1_pert.json @ dec7dae0 | SURVIVES | [independent] `toy_m1_check.py`: own dense-basis ED from the README's model text, J = 6, 8, 10. All seven quantities agree to ≤ 3.5e-14 |
| N2 | Casimir-c calibration (XX, XXZ): triple fit to 1e-4 at J = 16 | toy_numerics/calib_c.json @ dec7dae0 | SURVIVES | [rerun] `calibrate_c.py` reproduces the README table digits (not bitwise) |
| N3 | "Integrating out gapped defects is a local correction, uniform in J" (SW residual gap errors ∝ 1/J; c = 1.0000) | toy_numerics/README.md @ dec7dae0 | SURVIVES as evidence; c is non-discriminating | §N [assessment] |

(Further sibling claims are appended below as they are pushed.)

## P1. Lemma D, line check — SURVIVES

[line-check] The decomposition is

H_bd − Js − 𝒟*(H_code) = H_D + Y₁ + ΣỸ_X − Σ(𝒟*(k_X) − k̂_X),

where Ỹ_X = (1−Z_X)Y_{2,X}(1−Z_X) because [Y_{2,X}, Z_X] = 0. Each step was checked as follows.

- **Hermiticity of terms.** The step a ≥ −‖a‖(1−P_X) needs a = a\*, termwise. If the Y_{1,X} produced by Lemma A are not individually Hermitian, replace each by (Y_{1,X} + Y_{1,X}\*)/2. This leaves the sum unchanged and preserves P_X Y P_X = 0 and the norm bound. The proof should say so, but this is harmless.
- **Projector sums.** 1 − P_X ≤ Σ_{i∈X} q_i and 1 − Z_X ≤ Σ_{i∈X}(p_i + q_i) hold for commuting projections.
- **Coefficients.** The coefficient of q_i is Σ_{X∋i}‖Y_{1,X}‖ ≤ ‖Y₁‖_0 ≤ Cλ, against the ½ from h_i. The coefficient of p_i is Cλ² + Ct¹² against λ.
- **Pins created next to deep defects.** Y₁ annihilates P_X on both sides. It acts only where a deep defect sits in X, and whatever it creates there (pins included) is paid by the ½q_i of that deep defect. The operator inequality never needs a defect-number-conserving dynamics, so the "Y₁ creates extra defects" scenario costs nothing.

**Caveats.**

- The sum H_D ≥ Σ(½q_i + λp_i) uses h_i ≥ ½(1−P_i) and d_i ≥ P_i − Z_i, both cited as [read] from NORMAL_FORM. I did not re-derive them.
- The inequality concerns spectra only. It says nothing about dynamics; see P2.
- A structural fact the construction workstream must use: H_bd preserves ran Z exactly. Y₁ annihilates P, Y₂ commutes with Z_X, and H_D commutes with Z. In the dynamics, the defect sector is therefore entered and left **only through O_K**. Inside 1 − Z, N_def is *not* conserved (Y₁ and Ỹ move between pins and deep defects).

## P2. Operator inequalities do not give relative semigroup decay — BROKEN as a dynamical statement

**The tempting step.** From Lemma D one would like to conclude that, in an excursion

Tr[ e^{−(β−s)H_code} X\* Z^⊥ e^{−sH_bd} Z^⊥ X ],

the defect window is bounded by e^{−λs/2} times the same expression with e^{−s𝒟\*(H_code)} in place of e^{−sH_bd}. Equivalent forms of the step are ‖e^{−sA}x‖ ≤ ‖e^{−sB}x‖, or Tr[C e^{−sA}] ≤ Tr[C e^{−sB}] for C ≥ 0, whenever A ≥ B. **All of these are false.** x ↦ e^{−sx} is not operator monotone.

**Counterexamples** [independent, `opineq_counterexample.py` → `.json`]:

1. **2×2 matrices.** Take B = diag(0, 10) and A = B + 10|u⟩⟨u| with u = (1,−1)/√2, so A ≥ B. Then
   ‖e^{−sA}e₂‖ / ‖e^{−sB}e₂‖ = 13, 4.5×10², 5.3×10⁵, 7.4×10¹¹ at s = 0.5, 1, 2, 4.
2. **Lemma-D-shaped toy.** A 4-site hard-core boson chain with code levels {0,1} and a defect level D, defect cost λ/2 = 0.3.
   - B is the 𝒟\*-compressed code plus (λ/2)N_def.
   - A = B + R, where R ≥ 0 is a random positive term on sites {1,2} that vanishes unless site 1 holds a defect. So R·Z = 0, A ≥ B, and A = B on ran Z.
   - The worst defect-sector vector gives ⟨ψ|e^{−sA}|ψ⟩ / ⟨ψ|e^{−sB}|ψ⟩ = 1.0, 1.0, 1.50, 55.5 at s = 1, 3, 6, 10.
   - The trace-product form with a targeted insertion X = |ψ\*⟩⟨c| gives the same ratio, 55.5 at s = 10.
   - Tr e^{−sA} ≤ Tr e^{−sB} holds throughout, as Weyl monotonicity requires.

   **Mechanism.** The defect lets the code relax. A code configuration that is excited for B (the compressed code) is mixed by R into a lower-lying A-eigenvector. The relative cost is λ/2 on spectra, but on a fixed code state it can be undercut by an arbitrary amount.

**What survives (a correct route) [line-check, own derivation].** For Hermitian K, H and a, b ≥ 0, Hölder (Schatten exponents β/s and β/(β−s)) gives

|Tr[X\* e^{−sK} X e^{−(β−s)H}]| ≤ ‖X‖² (Tr e^{−βK})^{s/β} (Tr e^{−βH})^{1−s/β}.

Take K = H_bd on the defect sector with defect set S. Lemma D, Weyl monotonicity and Cauchy interlacing (as in Theorem F) give

Tr e^{−βK_S} ≤ e^{−βλ|S|/2} D^{|S|} Tr e^{−βH_code},  D = 8^{n+3}.

So the single-excursion weight is ≤ ‖X‖² e^{−λs|S|/2} D^{|S|s/β}, relative to Z_code, **uniformly in the code state and with no imaginary-time growth at all**. The same generalized Hölder bound handles any number of insertions.

**Limits of this route.**

- If S is not fixed (N_def is not conserved inside 1 − Z), the whole-defect-sector trace costs a factor (J D)^{s/β}. This is a volume factor, harmless only for β ≫ log J.
- Hölder bounds give **no factorization or decay in spatial separation**. They reproduce Theorem F-type extensive bounds, not local polymers.

**Verdict.** Any construction/ proof that bounds a defect window by "semigroup domination" from Lemma D is broken. Bounds must go through traces (Hölder plus Weyl) or through an explicit Dyson expansion whose free part *commutes* with N_def and Z.

## P3. Imaginary-time locality: single or double exponential?

**Proven bounds** [read: Pérez-García–Pérez-Hernández, CMP 2023, PMC10113381, Thm 2.3, eqs. (17)–(19)]. For finite range r and |J| = |supp A|, the bound is

‖Γ_{is}(A)‖ ≤ ‖A‖ e^{2|s|Ω₀|J|} Σ_k e^{4|s|Ω₀k} Ω\*_k(4|s|),

where Σ_k Ω\*_k(x) z^k = exp(x Σ_k Ω_k z^k). For finite range this is ≈ exp(C|s| e^{C'r|s|}): a **double exponential** in s.

- Analyticity holds on all of ℂ (Araki 1969, finite range). For exponentially decaying tails the estimates hold only in a disk |s| < λ_dec/(4Ω₀).
- In d ≥ 2 the disk is essentially optimal (Bouch, as cited there).
- The authors know of no 1D model attaining a threshold.

**Mechanism for double exponential growth** [assessment]. In 1D, matrix elements of a local A between eigenstates at energy difference ω decay like e^{−cω log ω} (Arad–Kuwahara–Landau [recalled]). Then sup_ω e^{sω − cω log ω} ~ exp(e^{s/c}).

So the issue is genuine for interacting chains. For free fermions only ω ≤ bandwidth occurs, and the growth is single exponential.

**Numerics** [independent, `imag_time_profile.py` → `.json`; open chains at half filling, A = n_j − ½ at the centre].

**Floating-point warning.** A first attempt (`imag_time_growth.py`, kept for the record, not used) computed ‖A_mn e^{s(E_m−E_n)}‖ directly. Round-off noise of order 1e-16 in A_mn is amplified by e^{sω_max}. For *free* XX this produces spurious slopes d ln G/ds ≈ 14–17, against the exact ≤ 4. The profile script therefore drops entries below 1e-12.

Energy-transfer profile a(ω), the max of \|A_mn\| with \|E_m−E_n\| ∈ [ω, ω+½), given as log₁₀:

| model | ω = 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|
| XX (free), L = 10/12/14 | −14.5 / −15.1 / −15.2 (noise) | noise | noise | noise | noise |
| XXZ Δ = 1, L = 12 / 14 | −0.8 / −0.8 | −2.5 / −2.6 | −3.9 / −3.9 | −5.3 / −5.4 | −7.2 / −7.3 |
| XXZ Δ = ½ + NNN J₂ = ½, L = 12 | −0.7 | −2.4 | −3.1 | −4.4 | −5.5 |

Growth slope d ln G/ds over s ∈ [0,1], …, [6,8] (G built from the entries above the floor):

- XX: 3.1, 3.6, 3.8, 3.8, … → saturates below the one-particle bound 4 (bandwidth 2 × 2), at every L. **Single exponential.**
- XXZ Δ = 1: L = 10: 3.5, 6.3, 10.3, 11.5, 12.1; L = 12: 3.5, 6.4, 11.3, 13.7, 14.4; L = 14: 3.5, 6.5, 11.8, 14.9, 15.8.
- Non-integrable chain: L = 12: 4.1, 9.6, 12.8, 13.8, 14.3.

**Reading.**

- For interacting chains the slope keeps increasing with s and saturates only at the finite-size ω_max, which grows with L (12, 14.5, 15.5 for L = 10, 12, 14).
- a(ω) decays faster than exponentially: successive log₁₀ decrements per Δω = 2 are 1.4, 1.4, 1.9.
- This is consistent with the e^{−cω log ω} profile, and hence with growth faster than any single exponential in the thermodynamic limit, as the PGPH bound allows.
- Free fermions are genuinely single exponential.
- So "decay λ/2 against growth rate ~ local norm" is **not** a valid comparison for arbitrarily long excursions when the code is interacting. This is consistent with reduction §6(c). Small sizes cannot separate double exponential from other super-exponential forms; I claim only "not single exponential". [numerical]

**Consequence for Lemma E** [assessment].

- With code coupling τ ~ t¹² and defect decay λ/2 = t⁵/2, a double-exponential norm bound exp(e^{Cτs}) beats e^{−λs/2} once s ≳ τ⁻¹ log(λ/τ) ~ t⁻¹² · 7 log(1/t).
- The residual excursion weight is then e^{−λs\*/2} ~ e^{−c t⁻⁷ log(1/t)} per excursion. This is extensive and nonzero, exactly as reduction §6(c) says.
- **Norm-based** Dyson expansions with code dynamics in the interaction picture therefore cannot reach arbitrary excursion lengths. The trace/Hölder route of P2 needs no imaginary-time locality, but it produces no locality either.

## P4. Optimal truncation — GAP (fixable), with checks for the truncation workstream

[line-check of Lemma A's induction, read for all orders.]

1. **The per-step gain is not λ uniformly in m.** Step j uses (T1) with the κ-decrement δ = κ/(m+1) (or κ/(2m) for a final κ/2). Each new remainder is
   ε_{j+1} ≤ C (m+1) λ ε_j / κ.
   The gain is λ·(m/κ), not λ. Optimizing gives m\* ≈ κ/(Ceλ) and remainder ≈ t¹⁵ exp(−κ/(Ceλ)) = exp(−c κ t⁻⁵). The exponent's constant is proportional to κ. The claimed windows exp(±c t⁻⁵) are right only in this form. Any write-up stating ε_m ≤ (Cλ)^m with C independent of m is wrong.
2. **Convergence condition at every step.** The series e^{ad G} converges in ‖·‖_{κ_j−δ} only if 4‖G‖_{κ_j}/δ < 1, i.e. ε_j/λ ≲ κλ/(8(m+1)). At m ≈ m\* this reads ε_j ≲ κ²λ²/8. It holds since ε_j ≤ λ³ (t small), but it must be checked uniformly in j and m, not just for fixed K.
3. **Drift of Y₁ and Y₂.**
   - ad_{G^p} words on Y₁ add C(m/κ)ε_j to ‖Y₁‖ at each step. The total is C(m/κ)Σε_j ≈ C m λ³/κ ≲ λ²/κ², so ‖Y₁‖ ≤ C'λ uniformly.
   - Y₂ gains C(m/κ)λε_j per step, also summable.
   - **However**, all norms are now ‖·‖_{κ/2}. The base constants of NORMAL_FORM at κ₀ = 2κ carry e^{2κ·range} factors. The t₀ in Lemma D (Cλ ≤ 1/4) must use the final-norm constant, which is m-independent but κ-dependent. **Fixable; must be stated.**
4. **ADHH's integer spectrum.** It is **not needed** for the two-block (Z vs 1 − Z) scheme of Lemma A. That scheme uses only:
   - H_{D,X}Z_X = 0;
   - on-site additivity H_D = H_{D,X} + H_{D,X^c};
   - the local gap of H_{D,X} on 1 − Z_X.

   The reduced inverse r_X is exact at every order. ADHH *as a theorem* does not apply as stated. It needs H = JN + Y with integer-spectrum N and ‖Y‖_local = O(1). Here h_i/λ² is a huge non-integer term that is neither part of N nor O(1). A truncation proof should therefore **not** cite ADHH but redo the two-block iteration with the m-dependent κ-splitting. ADHH's log³ losses come from its general setting [recalled]. I do not see them in the two-block scheme with the e^{κ|X|} norm, because (T1) has no |X|! loss.
5. **Nothing is gained for Lemma E.** An exp(−c t⁻⁵) remainder is still extensive (J·e^{−ct⁻⁵}). It moves the window ends to T ≳ e^{−ct⁻⁵}/(t¹²|T00|)-ish and J ≲ e^{ct⁻⁵}, but never reaches T = 0 or J = ∞.

## P5. c-notions: direction of inequalities and existing theorems

1. **Casimir theorem.** [read: Giuliani–Mastropietro, CMP 2013, arXiv:1211.3030]
   - It proves finite-size corrections log Z/|Λ| = f_∞ + (cπ/6)ℓ⁻² + o(ℓ⁻²) with c = 1/2 for the *classical 2D* Ising model with a small ferromagnetic finite-range perturbation.
   - The proof uses RG plus a partition-function inequality valid for ferromagnetic interactions.
   - The paper states that the c = 1 analogue (8-vertex, Ashkin–Teller) is expected but unproved.
   - I know of no Casimir/central-charge theorem for interacting c ≥ 1 lattice fermions or for any 1D quantum chain beyond free or Bethe-ansatz models [recalled; not exhaustively searched].
   - **A rigorous Casimir route to "c grows" has no existing template.** The ferromagnetic inequality used by GM has no analogue here (sign problem: complex χ, fermionic).
2. **Sign check: variational bounds give one side only.** Write f(T) = e₀ − (π/6)T²Σ_a c_a/v_a + o(T²) (with c_a = 1/2 per chiral Fermi point, say).
   - The Gibbs principle gives *upper* bounds f(T) ≤ f_trial(T).
   - The T² coefficient C₂ is (e₀ − f(T))/T², so a **lower** bound on C₂ needs an upper bound on f(T) **and a lower bound on e₀** accurate to o(T²) per site.
   - Variational methods give upper bounds on e₀ too. Two upper bounds give nothing about C₂.
   - Likewise the Casimir coefficient C₁ ∝ Σc_a v_a needs E₀(L) − e₀L from above at O(1/L), which again needs a lower bound on e₀ (or on E₀ at another L) with o(1/L) total error.
   - Theorem F supplies exactly this kind of two-sided sandwich, but only to C_K t^{2K−5} per cell. That is why its windows close at the bottom.
3. **Cauchy–Schwarz runs the wrong way.**
   - (Σ_a 1/v_a)(Σ_a v_a) ≥ F² gives F ≤ √(C₁C₂·const): an **upper** bound on F.
   - A lower bound needs Kantorovich: (Σ1/v)(Σv) ≤ F²(M+m)²/(4Mm) with m ≤ v_a ≤ M. That gives F ≥ √(C₁C₂·const)·2√(mM)/(M+m).
   - So it requires two-sided control of C₁ and C₂ (lower bounds on both) *and* an a-priori velocity ratio. For the interacting model the velocity ratio is itself an output of PSS-type RG, not an input.
   - At n = 2 the first-round audit found v_min/v_max between 0.68 and 1 (c_numerics), so the loss factor is mild there. For growing n the ratio is not controlled.
4. **"Fermi-point count".** For the interacting model this is well defined only as an output of a PSS-type theorem (the k_F^ω solving (4.53) there). It is a rigorous notion only where that theorem applies, i.e. to H_code^{(K)} with Lemma E or in the window. Counting zeros of the bare dispersion is not a notion of c for the interacting chain.

## T1–T3. truncation/ line check — SURVIVES

[line-check, truncation/README.md @ e4f2ec7c] **Lemma A\*.**

- **x ≤ ½.** x = 8ε_j/(λδ) with δ = κ/(2m), so x = 16mε_j/(λκ) ≤ 16C₀λ/(eΓ), which is ≤ ½ under λ ≤ eΓ/(32C₀).
- **Pure G^p words.** Σ_{k≥1} y^k ≤ 2y ≤ x with y = 4‖G^p‖/δ. This uses ‖G^p‖ ≤ ε/λ and ‖G‖ ≤ 2ε/λ. ✓
- **Mixed words.** (a+b)^k − a^k ≤ kb(a+b)^{k−1} gives ≤ b(1−x)^{−2} ≤ 4b, so 32a_jλε_j/δ. a + b ≤ x needs ε/λ + 2ε ≤ 2ε/λ, i.e. λ ≤ ½. ✓
- **N₂ and N₃.** (x/(1−x))‖Y₂‖ ≤ 16b_jλε_j/δ. ✓ Σ (k/(k+1)) x^k ε ≤ 2xε = 16ε²/(λδ). ✓
- **(T4).** Collecting e^{ad G}H_D + e^{ad G}O gives Σ_{k≥1}[1/k! − 1/(k+1)!] ad^k O. ✓ G is anti-Hermitian. ✓
- **Pinching.** The block-off-diagonal part has norm ≤ ‖a‖, and so does the pinching. ✓
- **Recursion.** ε_{j+1} ≤ Γ(mλ/κ)ε_j ≤ ε_j/e, with Γ = 2(64A₁+32B₂+16). ✓
- **Y-drift.** Σx_j ≤ 25.6C₀λ/(eΓ) ≤ ln 2 gives a_m ≤ 2A₁. Y₂ increments ≤ C₀λ³ ≤ B₂λ². ✓

The m-dependence of the per-step gain (my P4.1) is handled correctly through m ≤ κ/(eΓλ). The ADHH point (P4.4) agrees with mine: integer spectrum is not needed.

**Caveats** [assessment]:

1. c = κ/(eΓ) is uncomputed. Γ contains A₁ = ‖Y₁⁽⁰⁾‖_κ/λ and B₂. These NORMAL_FORM constants include e^{κ·range} factors, so c is optimized at some finite κ. At n = 2 the t-scales hiding |T00| ≈ 5.5×10⁻²⁰ enter only through what "T ≪ t¹²" means, not through c.
2. Lemma D for the A\* output needs 2A₁λ ≤ ¼-type thresholds. These are included in "t < t₀".

**Theorem F\*.**

- The local Schur sum is (4‖O‖₀/λ)Σ_X‖O_X‖ ≤ 4J‖O‖₀²/λ and (λ/4)N_def. ✓
- (iii): 𝒟\*(H_code) commutes with Z, so ⟨𝒟\*(H_code)⟩ ≥ e_code + g_J‖(1−Π₀)ZΨ‖². This gives g_J‖(1−Π₀)ZΨ‖² + (λ/4)⟨N_def⟩ ≤ η. ✓

**§3a.**

- Orthogonality of u_Xψ and u_Yψ for disjoint X, Y on ran Z (u_Y commutes with Z_X). ✓
- ‖OZ‖² ≤ J‖O‖₀‖O‖_{κ/2}·2/(eκ). ✓
- W' = ZOR²OZ ≥ 0 and slope ≤ L. ✓ The gap identity follows from E_j = μ_j(F(E_j)).
- The isospectrality with multiplicities is [recalled] (Bach–Fröhlich–Sigal, Griesemer–Hasler). I accept it: it holds for a self-adjoint H with a Feshbach pair below the threshold.

**§3b.**

- One point needs an extra sentence: K is ≥ 0 only on ran Z, and 𝒟\*(K) ≥ 0 on ran Z^⊥ needs Ω_i ∈ ran Z_i (so that the defect-sector action is a compression of K into ran Z).
- I assume this holds for LOW_ENERGY.md's Ω_i, but did not re-read that file.

## C2. Theorem W line check — SURVIVES (reading caveat)

[line-check, c_notion/README.md @ 8183bd85]

- **(W1).** Decompose (f−e) − (f₀−e₀) = [f−s−f_code] − [e−s−e_code] + [f_code−f₀] − [e_code−e₀]. The four brackets lie in [−C−T log(…), 0], [−C, 0], [w₋, w₊] and [w₋, w₊]. ✓
- **(W2).** Tr_full ≥ Tr_sector gives f_full ≤ f. e_full = e by uniform_walls (compatible rings, J ≥ J₀(t), t ≤ t₀ of that theorem). e − f(T) = ∫₀ᵀ s ≤ T s(T) because s is non-decreasing. ✓
- **(W3).** Sommerfeld per Fermi point is −(π/12)T²/|v|. ✓
- **Rerun.** `window_n2.py` reproduces the n = 2 numbers: T₊ = 5.62×10⁻⁶, T₋ = 39.6t, t ≤ 1.42×10⁻⁷.

**Reading caveats** [assessment]:

1. Theorem W is a **high-temperature-relative-to-interaction** statement: T²B ≫ δ, with δ the spread of the interaction energy per cell. Any free fermion plus a weak perturbation obeys it. "c_T = F_n" there is the bare band count, read thermally. It is compatible with a gapped or phase-separated IR below T ~ t¹³, and it says nothing about the conjecture's c. The README says this (§4.3). The Summary's phrase "rigorous … thermal c = F_n" should keep the word "intermediate-scale" every time it is quoted.
2. **At n = 2 the window is not certified.**
   - It needs t ≤ 1.4×10⁻⁷ *and* t < t₀(16, 2) of Theorem F *and* t ≤ t₀ of uniform_walls; none of the three t₀ is computed.
   - The uncomputed t¹⁵ payload terms enter δ as C₁₅t³/|T00|. At t = 1.4×10⁻⁷ that is ≈ 0.05·C₁₅ in band units, against δ = 9×10⁻⁹. So the window survives only if C₁₅ ≲ 2×10⁻⁷.
   - The README flags the t¹⁵ issue. I add the quantitative threshold.

## E. construction/ line check (Lemma E, operator form)

[line-check, construction/README.md @ f4ac19d3]

**Lemma 2 (P_W removal).**

- Between b-events, H̃ restricted to an aux sector is (H_code − H^∂_S) ⊗ 1 + D. Its code part does not touch S, so the fictitious code factor of a defect cell is frozen.
- Every b-event touching a defect cell i applies W_i^\* (reads ⟨ω\|) and, if i stays a defect, outputs ω. Hence, going backwards cyclically from time 0, the state already carries ω at i, and P_W is redundant.
- The exception is a cell that is a defect at all times and untouched by b-events. Its frozen factor is traced freely and gives d_c, cancelled by d_c^{−u}.
- Signs: ∂-events carry (−1)(−k) = +, b-events carry −. ✓
- Both my own construction and theirs confirm this numerically.

**Theorem 1.**

- H̃₀ = H_code ⊗ 1 + Σ_i 1 ⊗ D_i, and the events are (code unit) ⊗ (⊗ aux units). So the trace factorizes into one global code trace and per-cell aux traces.
- At code times the aux state is \|∅⟩ with D = 0, so each cell's aux trace splits into one matrix element per defect interval.
- In a history, a ∂-event touching the defects of two components would lie in both footprints. So histories ↔ compatible families is a bijection.
- Neutrality: the doubled charge is conserved, and ω has charge 0.
- Hölder (Schatten exponents β/a_j summing to 1) holds for non-Hermitian A_j.

**Theorems 2–3.**

- Reduction (i): three overlap cases plus the interval count 2Σ\|X_e\| + N_wind. ✓
- Two small slips:
  - for a winding γ₀-interval there is no "starting point"; any fixed point works;
  - the slot factor in the a-priori box F, G ≤ 1 is 1 + G^d + G^b + G^dG^b + F ≤ 5, not 4. Since the fixed point has F, G^d = O(ε/λ) and G^b ≤ 3η, the box can be shrunk, and 4 holds.
- The anchored densities B, D and R follow from (R1) and (R2) plus Σ_j e^{−2(\|i−j\|+1)} ≈ 0.178 ≤ 0.2 in 1D. ✓
- Interval integrals: BD/(Δ'−R)², etc. ✓
- Winding term: Δe^{−cβΔ} is decreasing for cβΔ_min ≥ 1, so the bound by Δ_max e^{−(1−3η)Δ_minβ} ≤ ε at β ≥ β₀ holds. ✓
- Fixed point Φ ≤ 12mε. ✓
- Banach-algebra KP:
  - the merge product is commutative and submultiplicative (shuffle partition);
  - the scalar KP bound on ŵ ≥ ‖A_γ‖ gives absolute convergence in 𝔚;
  - the Mayer/exponential identity holds coefficientwise in z, and both sides are analytic on \|z\| ≤ 1.

  The KP theorem itself, in its measure-space form with a decay weight, is [recalled] (Ueltschi 2004; Fernández–Procacci 2007). The form used is standard.

**Assessment.** The key idea is sound. The gapless interacting code enters only through one bounded linear functional, applied after the expansion. It replaces the semigroup-domination fallacy of P2 and the imaginary-time locality of P3 by Hölder. I found no counterexample.

What Theorem 3 does **not** give:

1. Any control of ⟨T exp 𝒲⟩/Z_code itself. That is the RG problem, now with retarded multi-time vertices.
2. The O(t^{2K}) size. This is heuristic (Remark 1). The proved size is first order in t^K/λ.
3. β < β₀.

None of these is claimed.

## E5. Proposition 4 (fermionic form) — GAP (fixable)

As written, the proof rewrites "every cluster word of Theorem 3", i.e. Ursell-weighted ⋆-products of *overlapping* polymers, by transporting JW strings through the polymer footprint. The transport step uses two facts:

- operators of *compatible* polymers do not act on the transport cell x;
- the exact sector propagator Ẽ commutes with s_{<x}.

Neither holds inside a cluster (its polymers overlap) or between clusters in T exp(𝒲_F) (clusters are not hard-core). Moreover, after re-expansion of Ẽ, a ∂-event k_X with x ∈ X can be odd on X ∩ {< x} and does not commute with s_{<x}.

So "A_γ = A_γ^F" is **not** an identity in 𝔚. It holds only inside ⟨·⟩ for compatible families at the skeleton level.

**Fix.** Define A_γ^F per polymer, by transport at the skeleton level and then re-expansion. Prove Theorem 1 with A_γ^F (each compatible family gives the same trace, by the stated commutation facts). Then rerun Theorems 2–3 with the same norms. The conclusion of Prop. 4 then follows. The Wick/Grassmann step remains [recalled].

## N. toy_numerics/ assessment

The numbers reproduce (N1, N2). On the reading [assessment]:

1. **c = 1.0000 is not a test of Lemma E.** Any single-component Luttinger liquid gives c = 1 by the Casimir/current-mode method, with or without a non-local or retarded correction that keeps it a Luttinger liquid. The discriminating quantity is the one the README also uses: J·δg flat in J for the SW-truncated *local* model, together with the charge/current ratio, which carries K.
2. **The ranges are short.** J ≤ 16 (eff-vs-eff to 24) and τ/λ = 1/8. Any reduction §6(c)-type effect is O(e^{−cλ/τ}) or sets in at J ≳ e^{cλ/τ}, so it is invisible here. The README states this (§4).
3. **Not covered by construction/ either.** Corollary E's rate condition (R1) needs code-touching rates ≤ ηΔ with η = 1/128. M1's μ, μ₁ and τ at λ = 8τ violate it: ηλ = 0.0625 against μ + μ₁ = 0.5, before the d^{4|X|}e^{x|X|} weights. These toys therefore probe a regime *beyond* the proved one, which is consistent with Lemma E but is not a test of its proof.
4. **M3 is a spin ladder** (mutually bosonic channels), not the d = 8 n-orbital fermion code. The README says so.

## F. Fermionic form on the ring (round 2): independent test bench

Target: the round-2 repair of Proposition 4 by parity sectors (sibling folder
`fermionic_ring/`, not yet pushed when this bench was built). Scripts in `ring/`, all
[independent]. Each model is a ring of L sites with letters, every term commuting between
sites (hard-core bosons), closing bond included, exact Tr e^{−βH} by full diagonalization.

**Method.** Suppose a fermionic form is obtained by a *local rule*: each event becomes a local
fermion operator, closing-bond terms get a fixed sign σ, and time 0 carries a sector projector.
The Dyson/cluster expansion of the resulting fixed-twist Hamiltonian H_rule^σ is then exactly
the claimed Σ_σ Tr_F[P_σ e^{−βH_code^σ} T exp(𝒲_F)]. So Z_rule = Σ_σ Tr[P_σ e^{−βH_rule^σ}]
can be compared with Z directly, without building 𝒲. (`ringlib.py`; the rule for a term with
odd-parity changes on sites K is: |K| = 0 or a non-cut pair, factor 1; a cut pair, σ·P; a single
odd site k, string-dropped s_{<k}.) Controls: with no code-odd constituents (g = 0) every even
rule is exact (1e-14).

**Toy D** (`ring_gradings.py`, `ring_cutdiag.py`; letters 0, 1, D; D = defect that has absorbed
one code particle, 1 ↔ D on site; D mobile over 0 and 1 and across the cut; L = 4, 5, 6). Relative
errors at β = 3:

| rule | static D | mobile D |
|---|---|---|
| D bosonic (frozen code copy, string carried by the code fermion only), code-parity sectors | 7e-2 to 9e-2 | 6e-2 to 1.4e-1 |
| D fermionic (D counts in the string), sectors of P_tot = P_code·(−1)^{N_D} | **1e-14** | **1e-14** |
| same, but time-0 projector on P_code | 4e-2 | 3e-2 |
| same, but closing-bond sign from P_code instead of P_tot | 7e-2 to 1.3e-1 | 7e-2 to 1.2e-1 |

Three lessons, all exact statements about this toy:
1. **The sector label is the conserved total parity, not code parity.** An odd excursion
   alive at time 0 flips P_code relative to the parity seen by the rest of the period.
2. **Defects that hold an odd number of absorbed code fermions must be fermions themselves**
   (Grassmann auxiliary fields). With a bosonic auxiliary factor (as in the doubling of §2), dropping
   the string leaves a sign (−1) per pair of time-linked odd excursions that depends on their spatial
   order relative to the cut. That sign is non-local between compatible polymers.
3. **The closing-bond twist must be read off P_tot.** Within a single excursion, string conjugation
   and the twist flip cancel exactly, which is why the naive argument looks right. With several
   excursions they do not.

**Toy S ("semionic", d = 8-like)** (`ring_gradings.py`; letters 0, 1 (charge 2), heads A, X
(charge −1) and B, Y (charge +1); conversion A1 ↔ B0; pair sources 00 ↔ XB, YA, YX; all heads
mobile; L = 4). As in Lemma C, no letter grading with p(1) = 1 makes every term even. Among all
16 gradings of the heads, with either projector, **none is exact**: errors 2e-5 to 1e-2. The
g = 0 control is exact for the two even gradings. So in a Lemma C situation no letter-level
fixed-twist rule exists. A polymer-level rule is not excluded by this bench. Polymer aux charge
is always even, so "polymer fermion parity" = (Q_aux/2) mod 2 is defined. But a polymer whose
heads straddle the cut contributes phases i^{±1} under the conserved Z₄ string. This is the
point to check in any polymer-level argument.

**Single and linked excursions on the XX ring** (`single_excursion.py`, L = 5, the setting of
sweep 5's `jw_ring.py`). The code fermion is c_x = s_{<x}a_x, and in sector σ the closing bond has
a fixed sign.

- **One odd excursion, not straddling τ = 0.** Spin word 401.978936523440 against
  parity-sector fermion word 401.978936523440 (difference 6e-14). Inside the excursion, string
  conjugation flips the closing bond exactly as the parity flip does (‖s H′_F(−σ) s − H′_F(σ)‖ = 0).
  So sweep 5's spin-level non-commutation is **not** a counterexample to the parity-sector form.
- **The same excursion straddling τ = 0**, with the sector taken as code parity at time 0:
  236.96 against 401.98. The label must be the parity *outside* the odd excursions, P_tot. In
  operator form this is a local repair: write P_σ = ½Σ_k (σP)^k and give each odd polymer that
  straddles τ = 0 the sign (−1)^k. In a Grassmann integral with (anti)periodic fields it is
  automatic.
- **Two time-linked odd excursions** at x₁ ≠ x₂ (t_a < t_b < t_c < t_d). The plain time-ordered
  operator product of the fermion words is exactly **−1 ×** the spin word, for both spatial orders.
  So the words must be merged with the *fermionic* (super-)shuffle sign, i.e. as Grassmann
  elements. The commutative bosonic merge ⋆ of construction §3, applied to fermion words with odd
  constituents, is wrong by (−1)^{#linked pairs}. The sign does not depend on spatial order, so it
  is local once Grassmann ordering is used.

| # | Claim | File @ commit | Verdict | Evidence |
|---|---|---|---|---|
| R0 | (bench) A parity-sector fermionic form with code-parity sectors and a bosonic auxiliary factor is exact on the ring | own formulation, `ring/` | BROKEN | Toy D: 3e-2 to 1.4e-1 relative error, L = 4–7, static and mobile |
| R0′ | (bench) With odd-charged defects fermionic and P_tot sectors it is exact, when a consistent letter grading exists | own formulation | SURVIVES (exact to 1e-14) | Toy D |
| R0‴ | (bench) Sweep 5's ring counterexample (`jw_ring.py`) refutes the parity-sector form | sweep5 scripts_b | BROKEN (as a refutation): the single-excursion word is exact in the sector form, 6e-14 | `single_excursion.py` |
| R0⁗ | (bench) Bosonic merge ⋆ of fermion words with odd constituents; time-0 code-parity label | own formulation | BROKEN: (−1) per linked pair; straddling excursion 237 vs 402 | `single_excursion.py` |
| R0″ | (bench) A letter-level fermionic rule exists in a Lemma C (semionic) situation | own formulation | BROKEN | Toy S: all 16 gradings fail |

## G. fermionic_ring/ (Theorem R, Corollary R) — verdicts

Target: [fermionic_ring/README.md](../fermionic_ring/README.md) @ 7b31040a, and the marked edits to
construction/README.md @ 391ff6eb. Method: line-check of R0–R3, Theorem R and the transfer to 𝔚_F;
rerun of the sibling's scripts; an independent per-family checker with **multi-bit cells**
(`ring/multibit_families.py`, written from the README text only, not from `fring.py`); comparison
with the section F bench.

| # | Claim | File @ commit | Verdict | Evidence |
|---|---|---|---|---|
| FR1 | Lemma R0: JW on intervals; F_q(a) local, ‖F_q(a)‖ ≤ ‖a‖ | fermionic_ring §1 @ 7b31040a | SURVIVES (cosmetic caveat) | [line-check]. (c) needs X ≠ Λ. A term whose support is the whole ring, e.g. quasi-local tails of Lemma A at small J, only gets ‖F_q(a)‖ ≤ 2‖a‖ (from a = a⁽⁰⁾ + PB). This is a harmless constant, but should be stated |
| FR2 | Lemma R1: string nets exist, chosen per skeleton component | §2 | SURVIVES | [line-check]. A spanning-tree path in the incidence graph stays in the footprint, and the winding arc avoids τ = 0 |
| FR3 | Lemma R2: (i) s = p(τ)(−1)^{n(τ)} constant, gauge turns propagators into F_s(·); (ii) event signs, including the P-bookkeeping for cut-crossing slices | §3 | SURVIVES | [line-check]: R2(ii) re-derived. The output-side P equals s(−1)^{n_c(τ⁺)+ν_e}, which gives (−1)^{(π+χ)ν}. [independent] `multibit_families.py`: 2-bit cells with random complex N-conserving two-cell code terms. Scenario E: a pair event through the cut bond (χ = 1) while another component holds one strand (ν odd). Agrees to 5e-14 |
| FR4 | Lemma R3: cross signs = Koszul signs (Φ counting) | §4 | SURVIVES | [line-check]: every ΔΦ case was rechecked, and the final sum gives Σ_{e odd} n_{c′}(τ_e). [independent] Linked pairs: `single_excursion.py` (fermion product = −spin, both spatial orders) and multibit scenario C (1.6e-14). Dropping the Koszul sign gives relative error 2.0 |
| FR5 | Theorem R (per skeleton family) | §5 | SURVIVES | [rerun] `check_families.py`: ALL PASS, 56 s, ≤ 1.4e-15 (negative controls fail as stated). [independent] 15 multi-bit families (cut-crossing χ = 1, τ = 0 straddle, linked pair, hopping strand, pair event across the cut; 3 seeds) agree to ≤ 2.9e-13 with fit residuals ≤ 1.8e-14. Extra negative control: a strand run on a non-defect cell keeps every fitted f_e local (residual 7e-15) but is off by 36%. So the footprint condition on string nets is essential, not cosmetic |
| FR6 | Corollary R: four convergent expansions 𝒲^F_{s,b} with Theorem 3 bounds | §5 | SURVIVES | [line-check]. ⋆_F is commutative on even words, and the norm is unchanged (signs have modulus 1). The P-sector factor (−1)^{n_γ(0⁺)} is multiplicative over polymers. ∂-re-expansion is algebra after the gauge, with ‖F_s(k_X)‖ ≤ ‖k_X‖ (FR1). Note: 𝒲^F_{s,P} is not time-translation invariant (τ = 0 sign), and 𝒲^F_{s,·} is not space-translation invariant at the cut. Both are stated |
| FR7 | global_check: {0,1,D} ring, Σ_s Tr[Π_s e^{−βH^F_s}] exact with s = total parity; code-parity twist wrong by ≈ 3% | §8 | SURVIVES | [rerun] identical output. [independent] Section F toy D (my own model, L = 4–6, β = 3, mobile D crossing the cut): P_tot exact to 1e-14; code-parity twist off by 7e-2 to 1.3e-1; code-parity time-0 projector alone off by 3e-2 to 4.5e-2 |
| FR8 | "No grading of the defects is used; semionic heads (Lemma C) allowed" | Summary, §0.3 | SURVIVES [line-check + assessment] | Theorem R concerns code words only; the auxiliary factor enters as scalar traces. This is consistent with section F toy S, where no *letter-level* fixed-twist rule works (16 gradings), and is not contradicted by it: Corollary R is polymer-level. No full-model numerical test with semionic defects exists, because no operator identity is available to compare against |
| FR9 | §6: each (s, b) term is a Gaussian Grassmann integral with covariance g_{s,b}; "the RG must be run in all four spin structures … standard" | §6 [recalled] | **GAP** | For b = P the zero Matsubara frequency is present, so there is no 1/β infrared cutoff, only the finite-J level spacing. If H_{0,s} has an exact zero level, Tr[(−1)^N e^{−βH_{0,s}}] = Π_k(1 − e^{−βε_k}) = 0 and the normalized measure P_{s,P}(dψ) does not exist. Example: XX code at half filling (μ = 0), s = −1 (periodic), J ≡ 0 mod 4, levels k = ±π/2. Corollary R itself is an operator identity and is unaffected. The Grassmann/RG input needs the zero-mode (or small-denominator) caveat for the P sectors |
| FR10 | construction/README edits: Prop. 4 retagged (open chains only; ring → fermionic_ring), slot factor ≤ 2.75 in the box ≤ 1/2, Remark 1 scale t¹²\|T00\| | construction @ 391ff6eb | SURVIVES | [line-check]: 1 + ½ + ½ + ¼ + ½ = 2.75, and (iv) maps into the box since its outputs are 4ε/Δ_min and 3η = 3/128. Wording nit: line 18 says "on open chains as in §7", but §7's proof omits the Koszul signs even there (the §7 edit says so). Read T as fermionic time ordering |
| R0‴ (update) | Sweep 5: "correct form couples every odd excursion to the cut-bond sign non-locally" | sweep5 lemmaE_construction.md | superseded | True in the code-parity gauge. The string-net gauge (Lemma R2) confines it to the global labels (s, b). Agrees with `single_excursion.py` |

**Net.** The fermionic form of Lemma E on the ring now **survives** as an exact identity, Corollary R,
with four spin structures. Its two new ingredients, the total-parity label s = p·(−1)^n (equivalently
P_tot when defects can be graded) and Koszul-signed merging, are exactly the two failure modes found
independently by the section F bench before the sibling's push. The one open item is the Grassmann
step for the periodic-time sectors (FR9).

## Reproducing

From this folder (numpy, scipy):

```
python3 opineq_counterexample.py    # < 5 s, writes opineq_counterexample.json
OMP_NUM_THREADS=4 python3 imag_time_profile.py  # ~6 min, writes imag_time_profile.json
python3 doubling_check.py           # ~1 min, writes doubling_check.json
python3 toy_m1_check.py             # ~2 min, writes toy_m1_check.json (needs ../toy_numerics/data_M1_pert.json)
# imag_time_growth.py: first, noise-dominated attempt (see P3); not needed
cd ring
python3 ring_parity_test.py   # ~35 s, first bench (code-parity sectors), ring_parity_test.json
python3 ring_gradings.py      # ~2 min, toys D and S, all gradings, ring_gradings.json
python3 ring_cutdiag.py       # ~1 min, toy D ingredient-by-ingredient, ring_cutdiag.json
python3 single_excursion.py   # ~5 s, single / straddling / linked excursions, single_excursion.out
python3 multibit_families.py  # ~3 min, Theorem R with 2-bit cells, multibit_families.json
python3 -c 'import multibit_families as m; m.negative_controls()'   # ~30 s
```

## Provenance

Claude Opus 5.5 adversary subagent, December 11, 2026, Lemma E team.

## H. Round 3: chiral-member RG workstreams (`fr9/`, `chiral_rg/`, `chiral_numerics/`)

Claude Opus 5.5 adversary subagent, December 11, 2026 (round 3). Scripts in `chiral/`.
Sources: arxiv.org and export.arxiv.org are blocked from this session (proxy 403), so I could not open
Porta–Scola–Singh (PSS, arXiv:2509.08665) or Benfatto–Falco–Mastropietro (BFM) myself. Statements about them below are
tagged [read-2nd] (taken from earlier in-repo notes that were tagged [read]: `direct_attack_20261028/infrared/RESULT.md`,
`vacancy/RG_EXTENSION.md`, `d8_microscopic_matching_20261207/INFRARED.md`) or [recalled].

### H1. Pre-emptive list: PSS/BFM hypotheses most likely to be misapplied [read-2nd + recalled + assessment]

1. **Interaction class.** PSS's microscopic model has finite-range hopping and finite-range *instantaneous density–density*
   interactions with U(1) [read-2nd]. Their UV step already produces general non-local kernels (4.27–4.32), so a retarded,
   exponentially decaying initial kernel is structurally harmless *if it is fed in at the first scale* [read-2nd]. However, the
   marginal-flow control (Prop. 4.5) rests on comparison with a reference model with vanishing beta function. Any proof that cites
   the GN bounds (4.111–4.119) for a different initial vertex must re-derive the flow bound, not quote it [read-2nd, assessment].
2. **Non-resonance (2.12)/(2.18)** is a strict condition. Its constant λ̄ depends on the margin γ, the window Δ of Assumption 2.1(i)
   and v_min, and λ̄ is not explicit [recalled]. A fixed near-resonance (γ = 1.92e-4) is allowed, so the theorem is an
   *existence* statement for t < t₀(γ, Δ, v_min) with t₀ unknown. Any explicit window (t ≲ 8e-5) is outside the theorem and is a
   heuristic.
3. **Counterterms vs controls.** PSS fix the interacting Fermi points by Fermi-point counterterms, one per crossing
   [read-2nd: INFRARED.md, Eqs. 4.48–4.53]. The physical model has two controls (u, χ) and four crossings. For the physical
   model one must therefore invert: the interacting crossings k_a*(t) move, and one needs γ*(t) ≥ γ/2 along the way. H4 below
   shows that this holds at t ≤ 8e-5 only because of a near-reciprocity cancellation. The individual shifts are ~5γ.
4. **Boundary conditions.** These are a finite torus with antiperiodic imaginary time [recalled]. The periodic-time sectors
   (b = P) of Corollary R have zero Matsubara frequency, which is FR9. Theorem statements must say which (s, b) they cover.
5. **Outputs.** Theorem 2.6 covers density/current response. Prop. 6.2 compares with the reference model [read-2nd]. The pressure
   is constructed inside the multiscale proof, but it is not stated as a theorem output with a T-expansion [recalled]. No
   central-charge or T² coefficient is output.
6. **Retarded → instantaneous** (task item c): see H5.

### H2–H7 verdicts

| # | Claim | File @ commit | Verdict | Evidence |
|---|---|---|---|---|
| H2 | n=2 COEFFICIENT member: k_F = −2.71797, −0.412485, 0.412581, 2.71787; v = ∓1.8225e-4, ∓1.7686e-4; pair mismatch γ = 1.92091e-4 (process (0,3)↔(1,2)) | d8_fragility rg/fermi_model_coef_n2.json; chiral_rg/margins.json @ e9b44e8c | SURVIVES | [independent] `chiral/fermi_hf.py`: own det-bisection at 50 digits from the model file's T, u, χ. k agrees to ≥ 15 digits, v to 1e-16 relative, γ = 1.920910210801e-4. Note k₀+k₃ = −(k₁+k₂) = −9.6046e-5 exactly |
| H3 | Audit item 54: induced −(2Wt²)²χ₀₀/2 vertex (2W = 914065.16) dominates; with it, runaway at t = 1e-4, survival at t ≤ 8e-5 | adversarial_audit sweep6/d8_fragility.md, scripts_a/induced.py | SURVIVES as a conservative bound; the numbers are off by ~1.4× | [rerun] (paths fixed, `proj.py` then `induced.py`). With the as-coded 2W: survival up to t = 1.2e-4, runaway at 1.4e-4 (ℓ = 5.3). With the vertex doubled (the stated RPA factor 2): survival at 1.0e-4, runaway at 1.2e-4. So t_c ≈ 1.1–1.3e-4, not "< 1e-4". Ratio induced/first-order Cooper entry: 0.36 at 1e-5, 23 at 8e-5. **Above t ≈ 1.7e-5 the effective quartic is second order in t²**. The flow ends at ℓ* + 1 = 7.26 in that script |
| H4 | (pre-emptive) Fermi points and γ are stable under the interaction in the window t ≲ 8e-5 | needed by chiral_rg and chiral_numerics | SURVIVES numerically; a naive proof bound fails | [independent] `chiral/fermi_hf.py`: first-order HF from *all* H4 monomials. On-site Dh = diag(3254.7, 22.85) t², Fock 49.8 − 1.27i. γ(t) = −1.9209e-4 + 245t², the same at fixed u or fixed density. `chiral/sigma2.py`: second-order (MP2) static self-energy of −2W n₀n₁, on a reciprocity-covariant grid (N = 150/300/600: 3.61/3.30/3.33e10). It gives Δγ ≈ +3.3e10 t⁴, toward resonance. **γ* vanishes at t* ≈ 2.7e-4** (first order alone: 8.9e-4); the chiral member is *exactly resonant* there. At t = 8e-5: γ* ≈ 1.89e-4. But individual |δk_a| ≈ 2.3e13 t⁴ ≈ 1e-3 ≈ 5γ at 8e-5. A proof that bounds shifts termwise closes only for t ≲ 4e-5. Higher orders are not computed |
| H5 | (task c) Retarded 𝒲 (decay λ = t⁵) may be treated as instantaneous at the band scale t¹²\|T00\| | construction §6; chiral_rg/margins.json t_table | Time scales: SURVIVES. Size: GAP for K = 15 | [assessment] λ/(t¹²\|T00\|) = 1.8e19 t⁻⁷ (7e44 at t = 1e-4). This is not t⁻⁷ as construction/ says. Gradient corrections are ≤ 1e-44 and irrelevant (time derivatives raise the dimension). Equal-time limits produce the anticommutator, i.e. lower-degree words of the same size; in the Grassmann form no reduction is needed. **Size:** the dimensionless cluster weight through a point is 4ε/λ; the vertex *rate* (energy density) is the event density Q ≤ 2ε, ε = C_K t^K, i.e. 2C_K t^{K−12}/\|T00\| in band units (chiral_rg's table: 3.6e7·C_K at t = 1e-4 for K = 15). Being below v_min·λ̄ ≈ 2e-5 at t = 8e-5 needs K ≳ 18 even with C_K = 1, so in practice Lemma A* (optimal truncation). K = 15 is useless at band scale |
| H6 | (pre-emptive) chiral_rg margins: window Δ = 3.55e-5, γ = 1.92e-4, v_min = 1.77e-4, 13 dyadic scales window→vγ/8 | chiral_rg/margins.py @ e9b44e8c | SURVIVES (numbers) | [rerun]-equivalent: Δ = band-0 maximum and band-1 minimum. **The Fermi sea is two tiny pockets (band overlap 7e-5)**, so a relative shift of the bands by ~7e-5 is a Lifshitz transition. HF at fixed u keeps 4 crossings up to t = 1.12e-3 (`fermi_hf.json`). Note that the bare interaction 2Wt²/v_min = 33 at t = 8e-5: the theorem's λ̄ must be compared with the *unprojected* bare coupling unless the proof first integrates the orbital-0 weight |u₀|² ≈ 2.4e-4 |
| H7 | (pre-emptive) uncomputed t¹⁵ (and higher) one-body terms do not move γ | c_notion README (uncomputed coefficient) | PENDING (requirement stated) | [assessment] A reciprocity-odd one-body term X·t^m (λ²g² units) shifts γ by ~X t^{m−12}/(\|T00\| v). For γ to move by < 10% at t = 8e-5, X ≲ 0.1γ\|T00\|v/t³ ≈ 2e-28/t³ ≈ 4e-16 at m = 15. The t¹⁴ coefficients are ~5e-14 in these units, so an O(t¹⁵) term of the same size would *destroy* γ. It must be computed or symmetry-excluded |

**Update to H1.3.** chiral_rg [read] PSS (4.53): μ is fixed and the dressed Fermi points are *outputs* of a
fixed-point equation. No extra physical controls are needed, so my "four counterterms vs two controls" worry is
withdrawn. What remains is the margin condition: dressed shifts ≤ γ/16 in chiral_rg's Lemma 5, quantified by H4.

### H8. chiral_rg/ line check (Lemmas 1–5, Theorem C) @ 696a5853

| # | Claim | File @ commit | Verdict | Evidence |
|---|---|---|---|---|
| CR1 | Lemma 1: margins Δ = 3.546e-5, v_min = 1.7686e-4, γ = 1.92091e-4, separation 0.825; PSS 2.1 (i)–(iv) hold | chiral_rg §2, margins.json | SURVIVES | [independent] H2 agrees to 15 digits. 4⁴-quadruple minimum agrees with my pair-sum chord list |
| CR2 | Lemma 2: band-unit code part h + t²V_t, ‖R_t‖ ≤ C t/\|T00\| | §3 | SURVIVES | [line-check] O(t¹⁵)/(t¹²\|T00\|·t²) = t/\|T00\|. This agrees with H7: R_t carries the 1.8e19 factor |
| CR3 | Lemma 3, rates: λ_def = 2C t^{K−12}/\|T00\|, m_τ = t^{−7}/(256\|T00\|) | §4 | SURVIVES | [line-check] Q′ ≤ 2ε per unit physical time, converted to band time. The same number as my H5 (corrected units) |
| CR4 | Lemma 3, symmetries: V_def,s,b is "space- and time-translation invariant" for **all four** (s, b) (step 6) | §4 step 6 | GAP (wording; fixable) | It contradicts Corollary R/FR6. 𝒲^F_{s,P} carries the τ = 0 crossing sign, so it is **not** time-translation invariant. At the cut, words carry twist signs, so plain one-cell translation invariance fails. The fix is to state *twisted* translation covariance (the momentum lattice shifted by (1+s)/4·2π/J), plus a remainder from polymers that wind around the ring (norm ≤ e^{−κJ}). Theorem C uses only b = A, and Lemma 5 needs momentum conservation only on the twisted lattice. Both should be said, since a genuinely cut-localized backscattering term would be a Kane–Fisher-type boundary perturbation, marginal at the free point |
| CR5 | Lemma 3 step 3: each constituent has ℓ¹ weight ≤ 2^{n\|X_e\|}, so κ′ = κ + n(log 2 + θ) | §4 step 3 | GAP (constant) | The per-mode bound ℓ¹ ≤ 2 holds for a single matrix unit (checked: (1−2n)·{1−n, n, c, c†} = {1−n, −n, c, −c†}). But a general constituent a = Σ a_ij\|i⟩⟨j\| has Σ\|a_ij\| ≤ d_X‖a‖, with d_X = 2^{n\|X\|}. So the bound is 4^{n\|X_e\|}‖a‖, i.e. κ′ needs n·log 4. This is harmless (absorbed in κ_A), but the stated constant is wrong |
| CR6 | Lemma 4: retarded = instantaneous + irrelevant, remainder ≤ 4/(e²θ′m_τ) | §5 | SURVIVES with a scope caveat | [line-check] δe^{−aδ} ≤ 1/(ea) and 2me^{−θ′m} ≤ 2/(eθ′) give 2/(e²θ′(m_τ − m′_τ)), so the stated 4 is conservative. Caveats: (i) an arc through τ = 0 needs the antiperiodic sign when ψ is transported; (ii) "∂_τψ costs 2^h" holds only for cut-off fields. On the full (UV) covariance ∂_τg contains δ(τ), so the lemma applies after the first integration step. The README says Lemma 4 is not logically needed, which is correct |
| CR7 | Lemma 5: with r₀ ≤ γ/8 and dressed shifts ≤ γ/16, non-forward quartics vanish on IR scales | §6 | SURVIVES (given CR4's twisted momentum conservation) | [line-check] 4r₀ + 4γ/16 = 3γ/4 < γ. The quadratic case uses 0.825 > 2r₀ + γ/8. The two trivial pairings are correctly excluded |
| CR8 | §2/§8 numbers: smallest combination moves by 256t² (first order); "quarter margin met for t ≲ 4e-4"; crude max\|δk\| < γ/16 needs t ≲ 1e-5 | §2, §8 | SURVIVES for first order; **second order changes it** | [independent] H4: first order 245t² (mine) vs 256t² (rg_hf.json). The second-order (MP2) drift +3.3e10 t⁴ has the same sign. With it, γ*(t) = 0 at t ≈ 2.7e-4 and the quarter-margin holds only for t ≲ 1.9e-4. Individual shifts at second order are ≈ 2.3e13 t⁴, so crude γ/16 still needs t ≲ 1e-5 (t⁴ term 2e-7 there). No theorem statement is affected (t_* is inexplicit) |
| CR9 | §7 H_P sketch: free Z_P/Z_A = ∏ tanh(βe_k/2) = e^{−Jc(β)}, c(β) ~ 1/(β²v) | §7 | GAP (wrong scaling, minor) | [independent calc] log∏tanh = (J/2π)Σ_ω ∫dq log tanh(βv\|q\|/2) = −J·π/(4βv) per Fermi point, since ∫₀^∞ −log tanh(x/2)dx = π²/4. So c(β) ≍ 1/(βv), not 1/(β²v). fr9 §4(d) has the correct e^{−cJ/(vβ)} |
| CR10 | Theorem C (conditional on H_G, H_UV, H_K) | §7 | SURVIVES as a conditional; H_K carries the whole infrared content | [line-check] Given H_K, the proof is a direct application: free part from Lemma 1, kernel class from Lemmas 2–3, smallness, margins from Lemma 5. H_K is not a published theorem (general even, many-body, retarded, non-density–density, near-resonant Cooper channel integrated crudely over ~13–30 scales). [assessment] Plausible, but its checklist item (vi) (Ward identities with correlated hopping) is unchecked. It is needed if Theorem C is to output conductance/Drude-type universal relations, though not for the Luttinger form |

### H9. fr9/ line check (Theorem S, Corollary S, Proposition T) @ 3d7bf5f5

| # | Claim | File @ commit | Verdict | Evidence |
|---|---|---|---|---|
| F1 | Lemma S1 (graded factorization), Lemma S2 (Wick rule for the hard factor, A and P) | fr9 §2 | SURVIVES | [line-check] I rederived a e^{−βH} = e^{−βε}e^{−βH}a, the cyclicity step, the (−1)^{r−1} = −1 anticommutation and the prefactor 1 + σe^{∓βε} ≠ 0 on K₁. Two-point values check |
| F2 | Theorem S: exact soft/hard factorization, Koszul sign κ(S), any order, any δ | §2 | SURVIVES | [independent] `chiral/fr9_indep.py`: own Fock/JW code and own Pfaffian, implemented from the README formula. 288 cases: M = 5, 6; two exact zero levels; 0 & 1e-9; a level exactly at \|ε\| = δ (goes hard); δ ∈ {1e-6, 0.25, 0.26, 2}; r = 2, 4, 6; time-ordered and unordered words; A and P. Worst \|lhs − rhs\|/Z₀ = 2.3e-14. (At β·spread ≈ 26 the *direct* trace itself loses ~1e-4 to roundoff; that case was rerun at β = 3.) [rerun] `check_fr9.py`: T1–T7 identical (T2 5.4e-11, T3 6.2e-15, T6 η·‖g‖ = 1.0000) |
| F3 | Corollary S: interacting sectors, Gaussian measure normalized for every model | §3 | SURVIVES | [line-check] Moving ψ left in the graded tensor product reproduces κ(S). The time-ordered Pfaffian entries are antisymmetric, as a Grassmann covariance must be. Termwise summation is legitimate at finite J, β |
| F4 | §4 bounds: ‖g_{1,P}‖ ≤ 1/(1 − e^{−βδ}) ≤ 1 + 1/(βδ); soft Hölder bound; \|Z_{1,P}\|/Z_{1,A} | §4 | SURVIVES | [line-check] Both signs of ε were checked, as was Hölder with the unitary Θ₀ |
| F5 | Proposition T(a), (b): free energy from one A sector / the open chain, error ‖D‖/J, uniform in β | §5 | (a) SURVIVES; (b) GAP (dependency) | (a) [line-check]: both Π_q traces are positive and Lemma T0 applies. (b) uses the *open-chain* fermionic Lemma E. That is asserted (fermionic_ring Summary), but construction's Theorems 1–3/Corollary E are proved on the ring, and the open chain has boundary versions of Lemma A and the code. This is plausible and routine, but not written |
| F6 | §6 RG interface: P-sector RG down to δ_P ≍ v/J, soft vertices O(λ/J), regime β ≳ J/v | §6 | heuristic as tagged; no verdict | Note for the RG workstream: at incommensurate dressed k_F, Dirichlet (T7) means the hard levels nearest δ_P can sit at δ_P⁺ for some J. That is allowed (the bound uses ≥ δ_P), but m can jump between J's, and uniformity in J of the soft problem needs a bound on m (≤ 2F·O(1) holds) |

### H10. chiral_numerics/ checks @ 25a20482

**Update to H3 (normalisation).** I derived H_eff = −Σ_m H_int\|m⟩⟨m\|H_int/ΔE = −(c²/2)Σ_q χ_L(q) n₁(q)n₁(−q)
for H_int = c n₀n₁, where χ_L is the two-sided Lindhard function that `chi.py`/`chi00.py` compute. So V_ind = −c²χ_L,
as chiral_numerics says. The audit script's −c²χ/2 is a factor 2 low. With the correct normalisation, t_c ≈ 1.1e-4:
my doubled-vertex rerun survives at 1.0e-4 and runs away at 1.2e-4; chiral_numerics gets 1.132e-4. Item 54's
"runaway at 1e-4" is therefore right only within its stated factor-2 uncertainty.

| # | Claim | File @ commit | Verdict | Evidence |
|---|---|---|---|---|
| CN1 | Lemma A/D, Theorems 1–3 and Corollary E apply to the COEFFICIENT member, with only the constants changed | chiral_numerics §1 | SURVIVES [read-level] | The NORMAL_FORM range (a = 4, 0 < w ≤ 1, D ≥ 1, termination 0/1, fixed u, χ) contains (1/2, 64, 1). I did not re-derive the row-sum argument for termination 1 |
| CN2 | Corollary E as written needs t ≲ 1.4e-9 (κ_* = 47.07, e^{2κ_*}·10·λ ≤ 1/256) | §1, constants.py | SURVIVES (arithmetic); input ‖A_X‖ ≤ 10 unchecked | [line-check] κ_* = 4·log 32768 + log 12 + 3 = 47.07 and λ ≤ 4.9e-45, so t ≤ 1.4e-9. **This is an important finding.** The rigorous Lemma E chain lives at t ~ 1e-9, four orders of magnitude below every physical threshold, so all margins hold there with room. The 8^{20\|X\|} matrix-unit count is the culprit |
| CN3 | Free Fermi data, filling 0.996454, mismatch list (1.92091e-4; 0.022086, 0.022278, 0.022470; 0.8249) | §2 | SURVIVES | [independent] H2 and `fermi_hf.json` (\<n₀\> + \<n₁\> = 0.99645) |
| CN4 | Δ_ps is exactly linear in χ | §Summary 2 | SURVIVES | [independent] Mismatch(fχ)/(f·mismatch(χ)) = 1 ± 1e-9 for f ∈ {0.5, 0.99, 1.01, 2} at 40 digits |
| CN5 | HF schemes A and C: max\|δk\|(A) = 1.25e5 t²; at fixed filling, residual 70t² and δΔ_ps/Δ_ps = −8.0e-3 at 8e-5 | §2 table | SURVIVES | [independent] `fermi_hf.py`: fixed u gives δk₁ = 8.0e-4 at 8e-5 (= 1.25e5 t²). The first-order mismatch drift is −0.86% at 8e-5 (245 t²) |
| CN6 | Scheme D (static induced Fock) gives the O(t⁴) shifts: residual \|δk\| ≈ 1.8e13 t⁴; δΔ_ps/Δ_ps = −4% at 8e-5, −9% at 1e-4, −36% at 1.5e-4 | §2 | Individual shifts SURVIVE; **mismatch drift GAP (overestimated ×4.5)** | [independent] `sigma2.py` computes the exact second-order static self-energy (MP2) of −2W n₀n₁: polarisation and exchange diagrams, all bands, dynamic intermediate states. Individual \|δk\| = 2.1–2.8e13 t⁴ (grid-unconverged), which agrees with 1.8e13 t⁴. Mismatch drift: +3.3e10 t⁴ (converged to 5%) vs scheme D's 1.5e11 t⁴. So the static approximation overstates the time-reversal-odd part about 4.5×, in the conservative direction. With MP2, a 10% / 50% change in Δ_ps comes at t ≈ 1.4e-4 / 2.2e-4 (theirs 1.0e-4 / 1.7e-4), and exact resonance at ≈ 2.7e-4. The ball condition max\|δk\| < Δ_ps/4 holds for t ≲ 3.8e-5 (theirs 4.1e-5) |
| CN7 | χ₀₀(0) = 0.160, χ₀₀(π) = 0.851; V_ind = −c²χ₀₀; V_ind(0) = −2.09e11 t⁴; decay length ≈ 22 cells | §3, chi00.json | SURVIVES | [independent] `chi00_check.py`: 0.159827 (q → 0), 0.163248 (0.5), 0.174109 (1), 0.850572 (π) at N = 2¹⁸. Normalisation derived as above. Decay: \|V(80)/V(160)\| = 38, so ξ ≈ 22. Cosmetic: chi00.json's field `decay_length_cells` = 1 contradicts the README's 22 (a script field bug) |
| CN8 | t_c: 1.117e-3 (first order), 1.132e-4 (induced), 1.344e-4 (audit ½) | §3, flow_induced.json | SURVIVES | [rerun] `flow_induced.py` gives identical t_c, run in place and the sibling file restored. [independent] My rerun of the audit's `induced.py` gives 1.2–1.4e-4 (½) and 1.0–1.2e-4 (full) |
| CN9 | "Induced Fock energy V_ind(0)t⁴ is 30% of the narrow-band edge (3.6e-5) at t = 1e-4" | §2 readings | GAP (arithmetic, cosmetic) | 2.09e11 × 1e-16 = 2.09e-5, which is 58% of 3.6e-5 |
| CN10 | t¹⁵: payload dependence vanishes at λ³g⁰, so the first unknown term is t¹⁷ | §4 | PENDING [assessment] | The structural argument (tree walk graph; flanks never see payload) is plausible but unchecked by computation, as the README says. Its weak point (heads crossing a wall through L†R terms) is not excluded. The threshold table is consistent with my H7 (c₁₅ = 1e-14 gives t < 3.6e-5) |
| CN11 | Window: physical conditions hold jointly for t ≲ 4e-5. t ≲ 8e-5 is not consistent under a single-μ worst-case-ball proof, but is consistent if Δ_ps is tracked directly or χ is used as a second counterterm | §5 | SURVIVES (heuristic) | It agrees with my independent H4: termwise shift bounds close only for t ≲ 4e-5. With the exact O(t⁴) drift (CN6), the "track Δ_ps" window is looser (10% at 1.4e-4). Caveat: using χ as a counterterm changes the member with t, which is allowed only if the conjecture's family may retune controls per t. All entries are perturbative/one-loop |

### Net (round 3)

- **fr9:** Theorem S and Corollary S survive an independent rebuild (2.3e-14), so FR9 is closed as an identity. Proposition T(b) leans on an
  open-chain Lemma E that is asserted, not written (F5).
- **chiral_rg:** a correct *reduction*. Theorem C is conditional on H_K, which carries all the infrared content and is not in print.
  Fixable gaps: Lemma 3's symmetry claim (twisted covariance; b = P is not time-invariant; CR4), the ℓ¹ constant (CR5) and the
  H_P scaling c(β) ≍ 1/(βv) (CR9).
- **chiral_numerics:** the numbers reproduce. The static induced-Fock drift of Δ_ps is ~4.5× too large against exact second
  order (CN6). The window conclusion "t ≲ 4e-5 under a single-μ ball, Δ_ps-tracking to ≈ 1e-4" is consistent with my H4. The key
  structural finding stands: Corollary E as written holds only at t ≲ 1e-9 (CN2), deep inside every physical window.
- **Open:** t¹⁵ payload terms (H7, CN10). A t¹⁵ reciprocity-odd one-body coefficient above ~4e-16 (λ²g² units) would move
  γ by 10% at t = 8e-5.

Reproducing round 3 (from `chiral/`, numpy/scipy/mpmath):

```
python3 fermi_hf.py        # ~3 min: 50-digit Fermi data, first-order HF scan (fixed u / fixed density) -> fermi_hf.json
OFF=0.5 python3 sigma2.py 150 300 600   # ~3 min: MP2 static self-energy, mismatch drift per t^4 -> sigma2.out/json
python3 chi00_check.py     # ~1 min: Lindhard chi00 -> chi00_check.json
python3 fr9_indep.py       # ~1 min: Theorem S, 288 cases -> fr9_indep.json
```
