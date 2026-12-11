# FR9: the Grassmann step in the periodic-time sectors

**Status (December 11, 2026): complete for this round, not yet audited.** Part of
[d8_lemmaE_20261211](../README.md). It closes item FR9 of [adversary/ATTACK.md §G](../adversary/ATTACK.md)
against [fermionic_ring/README.md §6](../fermionic_ring/README.md).
Provenance: Claude Opus 5.5 subagent, December 11, 2026.

**Tags.** [proved]: full proof in this file. [read]: taken from a file of this project, cited.
[recalled]: standard fact from memory. [heuristic]: not proved. [numerical]: checked by
`check_fr9.py` (output in `check_fr9.json`, log in `check_fr9.log`).

## Summary

**The gap (FR9).** Corollary R [read] writes Tr e^{−βH} as a sum over four spin structures (s, b):
s = ±1 is the spatial twist and b ∈ {A, P} the time boundary condition. The sector terms are

  Z_{s,A} := Tr[e^{−βH_s} T_F e^{𝒲}],  Z_{s,P} := Tr[(−1)^N e^{−βH_s} T_F e^{𝒲}].

fermionic_ring §6 [recalled] then writes each Z_{s,b} as a *normalized* Gaussian Grassmann
integral. Take H_{0,s} = dΓ(h_s), the quadratic reference part, with levels ε_k. Its normalization
in the P sector is

  Tr[(−1)^N e^{−βH_{0,s}}] = ∏_k (1 − e^{−βε_k}).

This product vanishes if some ε_k = 0, and it is tiny if some ε_k is small. The P covariance has
Matsubara frequencies 2πℤ/β. The zero frequency is included, so the time direction gives no
infrared cutoff.

**Resolution.** Four options were evaluated.

**Option (1), the soft-mode factorization (Theorem S) [proved].** This is the one adopted.
- Fix any δ > 0. Split the one-particle space spectrally into soft levels (|ε_k| < δ, m of them) and hard levels.
- The hard levels are integrated with a normalized Gaussian measure. Its covariance has norm ≤ 1/(1 − e^{−βδ}) in sector P.
- The m soft levels stay as a 2^m-dimensional fermionic Fock space, in operator form.
- The identity is exact for every J, β, δ, every Hermitian h and both b. Its only sign is a Koszul sign between hard and soft factors.
- In Grassmann form: Z_{s,b} = Z_{1,b} · Tr_0[Θ_0 e^{−βH_0^{soft}} T ∫P_{g_1}(dψ) e^{−𝒱(ψ+φ)+𝒲(ψ+φ)}]. Here φ is the soft operator field and Z_{1,P} = ∏_{hard}(1 − e^{−βε_k}) ≠ 0.

**Option (2), avoiding the P sectors [proved, partial].**
- Thermodynamic quantities do not need the P sectors. The log of the ring partition function equals the log of an A-sector or open-chain quantity, up to β·O(1), uniformly in β (Proposition T). So the free-energy density is fixed up to O(1/J).
- The P sectors cannot be avoided for parity-resolved finite-size spectra.

**Option (3), regulator [proved, rejected].** A twist e^{iηN} gives a trigonometric polynomial
Z(η) → Z_P. The normalized covariance blows up like 1/η, so the RG cannot give uniform bounds.

**Option (4), restricting J [proved, rejected].**
- For XX at half filling, the P sectors are free of zero levels exactly when J is odd, and then min|ε| = 2 sin(π/2J) ≥ 2/J.
- For an incommensurate (or renormalized) Fermi momentum, no bound min|ε| ≥ c/J holds along all J (Dirichlet).

**What the RG gets** (§6):
- **Sectors (s, A):** the cutoff is π/β in time, unchanged.
- **Sectors (s, P):** after Theorem S, the hard field has |−iω + ε| ≥ max(δ, |ω|) with ω ∈ 2πℤ/β. The cutoff is δ, typically δ ≍ v/J, so the P-sector RG stops at scale 1/J. It hands a finite quantum-mechanics problem (m modes, retarded even vertices) to an exact finite-dimensional treatment.
- The P-sector RG is standard only for βδ ≳ 1, that is β ≳ J/v. For β ≪ J/v, use Proposition T instead.

**Checks [numerical].**
- *T1, zero-level rule.* For J = 3–40 the XX zero-level rule holds exactly, and so does 2 sin(π/2J) for odd J.
- *T2, random products.* 216 random products of elementary c, c† at random times and in random order were tested in six models: J = 4, 6, 8 XX with exact zeros, μ = 10⁻³ (near zero), a generic NNN model, and a random complex h with a forced exact zero. Both sectors and three δ were used. Theorem S reproduces the exact trace with worst relative error 5.4e-11. The words are non-time-ordered products of Heisenberg operators with norms up to e^{β max|ε|} ≈ e^{9}, so there is cancellation; the error is roundoff.
- *T3, interacting insertions.* 32 checks used products of three interacting local even insertions W = 1 + λQ (quartic, pair-hop, hop) and an exact e^{λ n_{J−1} n_0} across the cut. They include the J ≡ 0 mod 4 XX ring in sector (−, P). Worst relative error 6.2e-15.
- *T4, covariance bound.* The bound on the hard covariance holds in all 54 cases. The unsplit P measure does not exist (exact zero) in four of the six models.
- *T5, Proposition T(a).* Checked on spin XXZ rings, together with the four-term spin-structure sum (exact to 1e-10). This includes Z_{−,P} = 0 for XX at J = 8.
- *T6, T7.* These are the regulator and Dirichlet examples.

---

## 1. Setting

The setting follows fermionic_ring §§1, 5 [read].
- **Modes.** 𝔥 = ℂ^M is the one-particle space, with M = nJ: J cells of n orbitals. ℱ is the fermionic Fock space, with c_y, c_y^†, y ∈ {1, …, M}.
- **Hamiltonian.** For a fixed spin structure, H_s = dΓ(h) + V. Here h = h* is any reference one-particle matrix, which may include counterterms. V = H_s − dΓ(h) is an even polynomial in the c's.
- **Weights.** Θ_A := 1 and Θ_P := (−1)^N.
- **Twist.** The twist s enters only through h and V, via F_s on the cut-crossing terms, and plays no role below. In particular the hop across the cut is multiplied by −s, so s = −1 is periodic in space.

**Reduction to free elementary traces [proved].** Corollary R's Z_{s,b} is the sum of the convergent
cluster expansion 𝒲^F_{s,b} inside ⟨T_F exp(·)⟩_{s,b}. It is a finite-volume object: all operators
act on the 2^M-dimensional ℱ.
- *Expansion.* Expand every propagator e^{−uH_s} by Dyson's series in V around H_0 := dΓ(h). The series converges in norm, since ‖V‖ < ∞.
- *Linearity.* Expand every constituent of every word, and every V, into monomials in c, c†. Then Z_{s,b} becomes an absolutely convergent sum and integral of terms (coefficient) × Φ_b(x_1, …, x_r), where

    Φ_b(x_1, …, x_r) := Tr[Θ_b e^{−βH_0} x_1 x_2 ⋯ x_r],

  and each x_j is an **elementary factor**: c_y(t) := e^{tH_0} c_y e^{−tH_0} or c_y^†(t), with t ∈ [0, β).
- *Ordering.* Time-ordered products (the order T_F produces) are the case t_1 ≥ t_2 ≥ ⋯. Equal times keep the operator order inside a monomial. Theorem S below needs no ordering at all.

So it suffices to represent the linear functional Φ_b exactly. The interacting statement follows
term by term (§3).

## 2. Theorem S (soft/hard factorization)

Diagonalize h = Σ_k ε_k |u_k⟩⟨u_k|. Fix δ > 0. Then:
- K_0 := {k : |ε_k| < δ} are the *soft* levels, m := |K_0|;
- K_1 := the rest are the *hard* levels;
- 𝔥 = 𝔥_1 ⊕ 𝔥_0 is the corresponding spectral, h-invariant, orthogonal splitting;
- a_k := c(u_k) for k ∈ K_1 and b_k := c(u_k) for k ∈ K_0;
- H_1 := Σ_{K_1} ε_k a_k^†a_k and H_0^{soft} := Σ_{K_0} ε_k b_k^†b_k, so H_0 = H_1 + H_0^{soft}.

Every elementary factor splits as x = x^{(1)} + x^{(0)}. For example,
c_y(t) = Σ_{K_1} u_k(y) e^{−tε_k} a_k + Σ_{K_0} u_k(y) e^{−tε_k} b_k.

**Lemma S1 (graded factorization) [proved; standard].** Order the modes with K_1 first and use
Jordan–Wigner in the mode basis. This gives a unitary ℱ ≅ ℱ_1 ⊗ ℱ_0 under which:
- a_k ↦ a_k ⊗ 1 and b_k ↦ (−1)^{N_1} ⊗ b_k;
- H_0 ↦ H_1 ⊗ 1 + 1 ⊗ H_0^{soft};
- (−1)^N ↦ (−1)^{N_1} ⊗ (−1)^{N_0}.

*Proof.* The images satisfy the CAR: (−1)^{N_1} anticommutes with every a_k and squares to 1. They
act irreducibly on ℱ_1 ⊗ ℱ_0, with vacuum ↦ vacuum⊗vacuum. Also b_k^†b_k ↦ 1 ⊗ b_k^†b_k. ∎

**Lemma S2 (Wick rule for the hard factor) [proved].** Put
- Z_{1,A} := Tr_1 e^{−βH_1} = ∏_{K_1}(1 + e^{−βε_k}) > 0;
- Z_{1,P} := Tr_1[(−1)^{N_1} e^{−βH_1}] = ∏_{K_1}(1 − e^{−βε_k}).

Z_{1,P} ≠ 0, because |ε_k| ≥ δ > 0 on K_1. Define ω_b(X) := Tr_1[Θ_{b,1} e^{−βH_1} X]/Z_{1,b}.
Then for any y_1, …, y_r, each a linear combination of the a_k(t), a_k^†(t):
- ω_b(y_1 ⋯ y_r) = 0 for r odd;
- ω_b(y_1 ⋯ y_r) = Pf[ω_b(y_i y_j)]_{1≤i<j≤r} for r even.

The two-point values are:

  ω_b(a_k(t) a_k^†(t')) = e^{−(t−t')ε_k} / (1 + σ_b e^{−βε_k}),
  ω_b(a_k^†(t) a_k(t')) = σ_b e^{−βε_k} e^{(t−t')ε_k} / (1 + σ_b e^{−βε_k}),

with σ_A = +1 and σ_P = −1. All other pairs give 0.

*Proof.* For r odd the trace vanishes by the parity (−1)^{N_1}, which commutes with the weight.

For r even, use two commutation facts:
- a_k e^{−βH_1} = e^{−βε_k} e^{−βH_1} a_k;
- a_k Θ_{b,1} = σ_b Θ_{b,1} a_k.

With cyclicity of the trace they give ω_b(X a_k) = σ_b e^{−βε_k} ω_b(a_k X), and similarly
ω_b(X a_k^†) = σ_b e^{+βε_k} ω_b(a_k^† X).

By linearity, take y_1 = a_k(t) = e^{−tε_k} a_k and X := y_2 ⋯ y_r, which has r − 1 (odd) factors.
Anticommuting a_k to the right end gives

  a_k X = Σ_{j=2}^{r} (−1)^{j} {a_k, y_j} X_{ĵ} − X a_k.

Here {a_k, y_j} is a c-number and X_ĵ omits y_j. Taking ω_b and using the relation above:

  (1 + σ_b e^{−βε_k}) ω_b(a_k X) = Σ_j (−1)^j {a_k, y_j} ω_b(X_ĵ).

The prefactor 1 + σ_b e^{−βε_k} is nonzero on K_1. The case r = 2 identifies {a_k, y_j}/(1 + σ_b e^{−βε_k})
with ω_b(a_k y_j). So ω_b(y_1 X) = Σ_j (−1)^j ω_b(y_1 y_j) ω_b(X_ĵ), which is the Pfaffian expansion
along the first row. For y_1 = a_k^† the prefactor is 1 + σ_b e^{βε_k}, which is nonzero for the same
reason. Induction on r completes the proof. ∎

The proof uses ε_k ≠ 0 only through 1 − e^{−βε_k} ≠ 0. **This is exactly the step that fails for an
exact zero level in sector P.** Note that ω_P is not a positive functional.

**Theorem S [proved].** For all δ > 0, b ∈ {A, P}, r and elementary factors x_1, …, x_r:

  Φ_b(x_1, …, x_r) = Z_{1,b} Σ_{S ⊂ {1..r}} κ(S) · Pf[ω_b(x_i^{(1)} x_j^{(1)})]_{i<j; i,j ∉ S} · Tr_0[Θ_{b,0} e^{−βH_0^{soft}} ∏^{→}_{i∈S} x_i^{(0)}],

where:
- κ(S) := (−1)^{#{(i,j): i<j, i∈S, j∉S}} is a Koszul sign;
- ∏^→ keeps the original order;
- Θ_{P,0} = (−1)^{N_0} and Θ_{A,0} = 1;
- the soft factors are 2^m × 2^m matrices, with x^{(0)}(t) evolved by H_0^{soft}.

Only terms with |S| and r − |S| even contribute.

*Proof.* Expand ∏_j (x_j^{(1)} + x_j^{(0)}) over the set S of positions where the soft part is taken.
By Lemma S1, the hard part of x_j is A_j ⊗ 1 and the soft part is (−1)^{N_1} ⊗ B_j, with A_j and B_j odd.
So the S-term is

  (first-factor word) ⊗ (∏^→_{i∈S} B_i),

where the first-factor word has A_j at j ∉ S and (−1)^{N_1} at i ∈ S. Move each (−1)^{N_1} to the right
end. It anticommutes with each odd A_j, j > i, that it passes, which gives κ(S). The word becomes
κ(S)(∏^→_{j∉S} A_j)((−1)^{N_1})^{|S|}.

The weight factorizes as Θ_b e^{−βH_0} = (Θ_{b,1} e^{−βH_1}) ⊗ (Θ_{b,0} e^{−βH_0^{soft}}), so the
trace factorizes too.
- If |S| is odd, the soft trace of an odd operator against an even weight vanishes.
- If |S| is even, ((−1)^{N_1})^{|S|} = 1, and Tr_1[Θ_{b,1} e^{−βH_1} ∏ A_j] = Z_{1,b} · Pf by Lemma S2. ∎

**Remarks.**
1. δ is arbitrary. K_0 may be empty, which recovers the usual Gaussian formula whenever Z_{1,b} ≠ 0. K_0 may also be everything, which recovers the operator trace. Theorem S does not need an exact zero: near-zero levels can be put into K_0 too.
2. Nothing in the proof uses translation invariance, locality, N-conservation of V, or the size of β. h may be any Hermitian matrix, for instance the reference quadratic part with a counterterm fixing the dressed Fermi momentum.
3. The free-energy factor is explicit: Z_{1,P} = Z_{1,A} ∏_{K_1} tanh(βε_k/2), and |tanh(βε_k/2)| ≥ tanh(βδ/2) on K_1.

## 3. Grassmann form; the interacting sectors (Corollary S)

Write the hard factors as Grassmann generators. Let 𝒢 be the Grassmann algebra generated by
ψ^−_{y,t}, ψ^+_{y,t}, and form the graded tensor product 𝒢 ⊗̂ End(ℱ_0). In it, generators anticommute
with odd soft operators. Define ∫P_{g}(dψ): 𝒢 ⊗̂ End(ℱ_0) → End(ℱ_0) by

  ψ_{j_1} ⋯ ψ_{j_{2q}} ⊗ B ↦ Pf[g(j_i, j_l)] B.

This is the defining Wick/Pfaffian rule of the Gaussian Grassmann integral [recalled: standard].
Finite-dimensional or Matsubara-truncated realizations are the usual ones. Here the covariance is
g = g_{1,b}, the hard time-ordered two-point function of Lemma S2.

Map each elementary factor x_j to ψ_j + φ_j, where φ_j := x_j^{(0)} is the soft operator field.
Expanding ∏_j(ψ_j + φ_j) and moving the ψ's to the left produces exactly κ(S). So Theorem S reads

  Φ_b(x_1, …, x_r) = Z_{1,b} · Tr_0[Θ_{b,0} e^{−βH_0^{soft}} ∫P_{g_{1,b}}(dψ) ∏^→_j (ψ_j + φ_j)].

Both sides are multilinear in the x_j. Summing the Dyson and cluster series of §1 term by term (each
term is a finite sum, so the right-hand series is a rearrangement-free copy of the left-hand one)
gives the following.

**Corollary S [proved].** For each spin structure (s, b), all J, β ≥ β₀ (the range of Corollary R)
and all δ > 0:

  Z_{s,b} = Z_{1,b}(δ) · Tr_0[ Θ_{b,0} e^{−βH^{soft}_{0,s}} T ∫P_{g_{1,b}}(dψ) exp( −𝒱_s(ψ + φ) + 𝒲^F_{s,b}(ψ + φ) ) ],

where:
- 𝒱_s(ψ + φ) = ∫_0^β dt V_s(ψ(t) + φ(t));
- 𝒲^F_{s,b}(ψ + φ) is the cluster sum of Corollary R with each c replaced by ψ + φ;
- T orders the soft operators in time; the equal-time order is the monomial order;
- the identity holds as an identity of absolutely convergent series at finite J, β.

Every Gaussian measure that occurs is normalized and exists, for every J and every model.
Substituting into Corollary R:

  Tr e^{−βH} = e^{−βJs₀} ½ Σ_{s,b} ε_{s,b} Z_{1,b}^{(s)}(δ_{s,b}) Tr_0[⋯]_{s,b},

with ε_{s,A} = 1 and ε_{s,P} = s. δ may be chosen per sector. In sector A one may take δ = 0
(K_0 = ∅), which recovers fermionic_ring §6 verbatim for b = A.

**Status of fermionic_ring §6 after this.**
- The b = A statement of §6 is correct as written. It was [recalled]; it is now a special case of Corollary S [proved].
- The b = P statement holds if and only if Z_{0,s,P} := ∏_k(1 − e^{−βε_k}) ≠ 0, and then it is Corollary S with K_0 = ∅. In general it must be replaced by Corollary S with K_0 ⊇ {ε_k = 0}.

## 4. Bounds the RG inherits [proved]

Let 0 < τ < β, and write g(τ) := g_{1,b}(·, τ; ·, 0) as an M × M matrix. The other ordering is
−σ_b ω(a^†(0) a(τ)).

(a) **Real-time bounds.**
- Sector A: ‖g_{1,A}(±τ)‖ ≤ 1.
- Sector P: ‖g_{1,P}(±τ)‖ ≤ max_{K_1} 1/(1 − e^{−β|ε_k|}) ≤ 1/(1 − e^{−βδ}) ≤ 1 + 1/(βδ).

*Proof.* g is diagonal in the k basis, with entries from Lemma S2.
- For ε > 0 and τ ∈ (0, β), the P entry is e^{−τε}/(1 − e^{−βε}) ≤ 1/(1 − e^{−βε}).
- For ε < 0, the entry is −e^{−(β−τ)|ε|}/(1 − e^{−β|ε|}).
- The reversed ordering is analogous.
- The A entries are e^{−τε}/(1 + e^{−βε}) ≤ 1 and their analogues. ∎

[numerical T4: the sup over τ of ‖g_{1,P}(τ)‖ never exceeds the bound in 54 cases (six models,
β ∈ {1, 5, 40}, δ ∈ {0.05, 0.3, 1}). Without the split, the normalized P covariance does not exist
in four of the six models.]

(b) **Matsubara form [recalled, standard; equivalent to (a)].** g_{1,b}(τ) = β^{−1} Σ_ω e^{−iωτ}(−iω + h_1)^{−1}.
- For b = A, ω ∈ (2ℤ + 1)π/β, so |−iω + ε| ≥ max(π/β, |ε|).
- For b = P, ω ∈ 2πℤ/β, so |−iω + ε| ≥ max(δ, |ω|) on K_1.

(c) **Soft factor (Hölder) [recalled: Hölder for Schatten norms; as in fermionic_ring §5].**

  |Tr_0[Θ_0 e^{−(β−t_q)H^{soft}} B_q ⋯ B_1 e^{−t_1 H^{soft}}]| ≤ ∏‖B_i‖ · Tr_0 e^{−βH^{soft}} ≤ 2^m e^{−βE^{soft}_0} ∏‖B_i‖,

where E^{soft}_0 = Σ_{K_0, ε<0} ε_k.

(d) **Normalization.** |Z_{1,P}| = Z_{1,A} ∏_{K_1} |tanh(βε_k/2)|.
- Each factor lies in [tanh(βδ/2), 1) and is ≥ 1 − 2e^{−β|ε_k|}. So for βδ ≳ 1 the ratio is bounded below by tanh(βδ/2)^{n_β} · e^{−O(Σ_k e^{−β|ε_k|})}, where n_β := #{k ∈ K_1 : |ε_k| < 1/β}.
- Conversely, |Z_{1,P}|/Z_{1,A} ≤ tanh(1/2)^{#{k ∈ K_1 : |ε_k| ≤ 1/β}}. For β ≪ J/v, with about J/(vβ) such levels, this is e^{−cJ/(vβ)}: the familiar suppression of the P sectors at high temperature [proved for the free factor].

## 5. The other options

### Option (2): when are the P sectors needed? (Proposition T)

**Lemma T0 [proved].** Let A, B be Hermitian, and let Π be a projection commuting with both, with
Tr Π e^{−A} ≠ 0. Then

  |log Tr Π e^{−A} − log Tr Π e^{−B}| ≤ ‖A − B‖.

*Proof.* Put f(u) := log Tr Π e^{−B−u(A−B)}. By Duhamel and cyclicity,
f′(u) = −Tr[Π(A − B)e^{−⋯}]/Tr[Π e^{−⋯}]. This is an average of A − B in a Gibbs state on ran Π,
so |f′| ≤ ‖A − B‖. ∎

**Proposition T [proved].**

(a) **Code ring without defects (or whenever a global fermionization exists, as in fermionic_ring `global_check`).**
Let H_spin be a ring of even terms and H_± := F_±(H_spin). Then

  e^{−β‖D‖} Z_{+,A} ≤ Tr e^{−βH_spin} ≤ e^{β‖D‖} Z_{+,A},

with D := H_− − H_+ = −2Σ_{X crosses the cut} B_X and ‖D‖ ≤ 2Σ_{X∋J,1} ‖k_X‖.
So the free energy per site is (1/βJ) log Z_{+,A} + O(‖D‖/J), uniformly in β. Only one A sector is
needed.

*Proof.* By fermionic_ring Lemma R0(b) [read], Π_q H_spin = Π_q H_q, with Π_q = (1 + qP)/2 commuting
with H_q. So Tr e^{−βH_spin} = Σ_q Tr[Π_q e^{−βH_q}]. Apply Lemma T0 to the q = − term with A = βH_−
and B = βH_+, then add the q = + term. ∎

(b) **General model, including semionic defects.** Let H_∂ be the sum of the terms of the full
(spin, code + defect) Hamiltonian whose support crosses the cut bond. Then

  |log Tr e^{−βH_ring} − log Tr e^{−β(H_ring − H_∂)}| ≤ β‖H_∂‖

(Lemma T0 with Π = 1). On the open chain, the fermionic form of Lemma E has the single term
⟨T_F e^{𝒲^F}⟩_A, with no s and no P (fermionic_ring §7 [read]). So the free-energy density, the
ground-state energy density, and every quantity defined by J → ∞ at fixed β (for example a T²
coefficient) can be computed without P sectors. The error per site is ‖H_∂‖/J, uniformly in β.

*Cost* [heuristic]: (b) requires an RG on an open chain, which has boundaries and no translation
invariance. (a) is available on the ring only when the defects admit a global fermion grading.

(c) **Where the P sectors are indispensable.** Parity-resolved finite-size spectra are
Tr[Π_q e^{−βH_q}] = ½(Z_{q,A} + q Z_{q,P}). As β → ∞ at fixed J, the A and P terms cancel at
leading order whenever the lowest level of H_q has parity −q. Example: XX at J ≡ 0 mod 4 with
s = −1, whose ground space is degenerate across both parities.

[numerical T5: spin XXZ rings with (J, J_z, μ) ∈ {(8, 0, 0), (8, 0.7, 0.3), (7, 0.7, 0), (6, −0.4, 0.1)}
and β ∈ {0.5, 2, 8, 30}. Bound (a) holds in all 16 cases. The four-term spin-structure sum equals Z
to 1e-10. For XX at J = 8, Z_{−,P}/Z = 0 to machine precision.]

### Option (3): regulator [proved; rejected as a closure]

Every code term and every word of 𝒲 conserves N, since the words are code-neutral
(fermionic_ring §2 [read]). So Z(θ) := Tr[e^{iθN} e^{−βH_s} T_F e^{𝒲}] = Σ_N e^{iθN} Z_N is a
trigonometric polynomial, and Z_P = Z(π) = lim_{η→0} Z(π − η).

For η ∉ 2πℤ the twisted Gaussian measure exists: |1 − e^{iη} e^{−βε}| ≥ min(1, |sin η|) for real ε, and the
frequencies are (2πℤ + η)/β. But its covariance has norm 1/|1 − e^{iη}| ~ 1/|η| at an exact zero
level, and log Z(π − η) → −∞ when Z_P = 0. So no RG bound on the normalized quantities can be
uniform in η. Making the limit usable amounts to resumming the zero-frequency soft part exactly,
which is Theorem S.

[numerical T6: J = 8 XX, s = −1, β = 3. The covariance norm × η = 1.000 at η = 10⁻³, and
|Z(π − η) − Z_P| ∝ η².]

### Option (4): restricting J [proved; rejected as a general closure]

(i) XX ring, h = −(hops), μ = 0, with levels −2cos k:
- for s = −1 (periodic), k ∈ 2πℤ/J, and a zero level exists iff J ≡ 0 mod 4;
- for s = +1 (antiperiodic), k ∈ π(2ℤ + 1)/J, and a zero level exists iff J ≡ 2 mod 4.

So both P sectors are zero-free iff J is odd. Then min_k |ε_k| = 2 sin(π/2J) ≥ 2/J, since the nearest
admissible k is π/2 ± π/(2J).

(ii) For a Fermi momentum with k_F/π irrational, the ring levels near k_F are
v(2π(j + θ_s)/J − k_F) + O(J^{−2}). Dirichlet's theorem gives infinitely many J with
‖J k_F/2π − θ_s‖ < 1/J, and for these J·min|ε| = O(1/J) → 0. So "min|ε| ≥ c/J for all J" is false.

Moreover, in the interacting problem k_F is the dressed Fermi momentum, fixed only by the RG
counterterm. A J-restriction would have to be chosen after the RG, with simultaneous conditions on
all 2F Fermi points and both s.

[numerical T1 confirms (i) for J = 3–40. T7, μ = 0.3: J·min|ε| = 4.4e-4 at J = 772, and 8.1e-3 at J = 73.]

## 6. What the multiscale RG needs from this

1. **Sectors (s, A).**
   - The Gaussian measure exists for every h.
   - The time cutoff is π/β; the lowest scale is h_β ≈ log₂(π/β).
   - Real-time covariance norm ≤ 1.
   - This is unchanged from fermionic_ring §6, which is now [proved] (Corollary S with K_0 = ∅).
   - For β ≫ J one may still split off soft levels (Theorem S with b = A) to compute finite-size spectra.
2. **Sectors (s, P).** Choose δ_P ≍ v/J, for example half the level spacing at the Fermi points, so that m is bounded by 2F × O(1).
   - The hard field has |−iω + ε| ≥ max(δ_P, |ω|) with ω ∈ 2πℤ/β.
   - The RG runs from the UV down to scale δ_P ~ 1/J, not to 1/β.
   - Its real-time covariance norm is ≤ 1 + 1/(βδ_P).
   - The output is a soft problem: m modes, a 2^m-dimensional Fock space, the free soft Hamiltonian, and the RG's effective retarded even vertices in the soft fields. These are evaluated exactly in operator form, with the a priori bound §4(c).
   - Soft fields are plane waves (|u_k(y)| = J^{−1/2} for translation-invariant h). So vertices with soft legs are non-local but carry J^{−1/2} per soft leg.
   - [heuristic power counting] The effective soft vertices are O(λ/J), with memory time ~ 1/δ_P ~ J/v. The soft problem is therefore weakly coupled relative to its level spacing, with parameter λ/v.
3. **Regime.** The P-sector RG has standard 2D power counting only for βδ_P ≳ 1, that is β ≳ J/v.
   - [heuristic power counting] For β ≪ J/v, between scales 1/β and δ_P only the zero Matsubara frequency survives. That is a 1D static Grassmann field with covariance ~ (βε)^{−1}, whose quartic coupling grows like λ/(βδ_P) ~ λJ/(vβ).
   - So for β ≪ J/v the P sectors should not be computed by RG. Use Proposition T for thermodynamics. There, §4(d) shows the free P factor is suppressed by e^{−cJ/(vβ)}; the interacting version of this suppression is [heuristic].
   - Finite-size spectra live at β ≫ J/v, where item 2 applies.
4. **Interface with Lemma E.** The 𝒲 vertices are retarded and even, with exponential time decay at rate λ (construction Theorem 3 [read]). Substituting c → ψ + φ preserves evenness. At t = 0 the pieces are c_y^{(i)} = c(P_i e_y), with P_i the spectral projections, so ‖c_y^{(i)}‖ = ‖P_i e_y‖ ≤ 1 and the norm bounds survive the split (time evolution is kept in the sandwiched form of §4(c)). Their soft legs feed item 2.

## 7. Scope and caveats

- **Proved:**
  - Lemmas S1, S2, Theorem S, Corollary S and the bounds of §4(a), (c), (d);
  - Lemma T0 and Proposition T(a), (b);
  - the statements of options (3) and (4).
- **Recalled:** the Grassmann integral is used only through its Pfaffian rule, which is its definition. The Matsubara form §4(b) and Hölder §4(c) are recalled.
- **Heuristic:**
  - the power counting of §6, items 2 and 3;
  - the open-chain RG cost in Proposition T(b).
- **Not done:** the RG itself, and the exact treatment of the soft problem with retarded vertices beyond the a priori bound §4(c).
- **Numerics** use n = 1 orbital per cell and generic h. Theorem S is independent of n, locality and twist, so this costs no generality for the identity.

## 8. Files and reproduction

- `fr9lib.py`: ring one-particle matrices with twist s, Fock space, Pfaffian, the exact trace Φ_b, and the factorized right-hand side of Theorem S.
- `check_fr9.py`: tests T1–T7 (about 4 minutes on 1 core). Writes `check_fr9.json` and `check_fr9.log`.

```
python3 check_fr9.py
```

| test | content | result |
|---|---|---|
| T1 | XX zero-level rule for J = 3–40, both s; 2 sin(π/2J) for odd J | exact |
| T2 | 216 random elementary words; 6 models incl. exact and near zeros; A, P; δ ∈ {1e-6, 0.5, 1.2} | worst rel. err 5.4e-11 |
| T3 | 32 products of three interacting even insertions (n n, hop, pair hop, e^{λ n_{J−1} n_0}); J ≡ 0 mod 4 XX in (−, P) | worst rel. err 6.2e-15 |
| T4 | ‖g_{1,P}(τ)‖ ≤ 1/(1 − e^{−βδ}) | 54/54 |
| T5 | Proposition T(a); four-term sum | 16/16; 1e-10 |
| T6 | regulator: norm ~ 1/η; Z(π − η) → Z_P | as stated |
| T7 | Dirichlet: J·min|ε| → 0 along a subsequence (μ = 0.3) | 4.4e-4 at J = 772 |
