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
| P2 | "A defect costs λ/2 relative to the code, whatever the code state", read as decay of e^{−sH} in the defect sector *relative to the code dynamics* | reduction §5 heuristic; the premise of construction/ | BROKEN as a semigroup statement; a correct trace version exists | §P2 [independent] `opineq_counterexample.py` |
| P3 | Imaginary-time locality: ‖e^{sH}Ae^{−sH}‖ grows only like e^{c s} | reduction §5–6 ("Araki only valid for s ≲ t⁻¹²") | see §P3 | §P3 [read] + [independent] `imag_time_growth.py` |
| P4 | Optimal truncation: per-step gain λ = t⁵ uniform in the step number; ADHH applies | reduction §2 Remark (c) | GAP (fixable) | §P4 [line-check] |
| P5 | c-notions: T² theorem gives Σ1/\|v_a\|; Casimir theorem; variational bounds give lower bounds on c | reduction §6, first-round audit §4 | see §P5 | §P5 [read] + [assessment] |

(Sibling claims are appended below as they are pushed.)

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

**Numerics** [independent, `imag_time_growth.py` → `.json`]: PENDING (running; see §P3 results below when filled).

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

## Reproducing

From this folder (numpy, scipy):

```
python3 opineq_counterexample.py    # < 5 s, writes opineq_counterexample.json
OMP_NUM_THREADS=4 python3 imag_time_growth.py   # ~30 min (L = 14 sectors), writes imag_time_growth.json
```

## Provenance

Claude Opus 5.5 adversary subagent, December 11, 2026, Lemma E team.
