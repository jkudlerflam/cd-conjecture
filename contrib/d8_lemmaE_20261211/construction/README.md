# Lemma E: integrating out the gapped defects over a gapless code

**Status: complete for this round, not yet audited (December 11, 2026).** Workstream `construction/` of
[d8_lemmaE_20261211](../README.md).

**Tags.**
- [proved]: the complete proof is in this file. It relies only on statements of the repository that are tagged proved there, cited as [read].
- [read]: the paper text was fetched in this session.
- [recalled]: from memory; the paper was not opened in this session.
- [numerical]: checked by a script in this folder.
- [heuristic].

## Summary

The "Missing Lemma E" of [reduction/README.md §6](../../d8_rg_matching_20261211/reduction/README.md)
holds in operator form for the d = 8 model. It holds for all ring lengths J and all β ≥ β₀ = O(t⁻⁵ log 1/t). [proved, §§1–6]

It also holds in a fermionic (Jordan–Wigner) form with local vertices: on open chains as in §7; on the ring §7's Proposition 4 is wrong as stated, and the correct form (four spin structures, string nets, Koszul signs) is in [../fermionic_ring/](../fermionic_ring/README.md). [edited Dec 11, fermionic_ring]

The passage to a Grassmann integral is the standard Wick-rule identification. [recalled]

The Hamiltonian is H_bd + O_K of Lemma A, with any K ≥ 15. Its partition function is exactly

  Tr e^{−βH} = e^{−βJs} · Tr_code[ e^{−βH_code^{(K)}} · T exp(𝒲) ],

where:
- T is imaginary-time ordering;
- 𝒲 is a convergent sum of **local, charge-neutral (hence fermion-even), time-ordered words of code operators**. It is translation invariant in space (one cell) and in imaginary time.
- The clusters through any spacetime point have total norm ≤ 4ε/λ, with ε = C_K t^K. They decay exponentially in the number of cells they touch and in λ × (defect spacetime volume).

So excursions become retarded vertices whose kernels decay on the time scale 1/λ = t⁻⁵. That is a factor t⁻⁷ shorter than the code's own time scale t⁻¹².

**Defect motion is included.** Defects may hop, change type and multiply next to deep defects (the Y₁ and Ỹ terms). There is no static-defect assumption.

Three ideas make it work and remove the obstructions listed in reduction §6:

1. **Doubling (§2).** Each cell ℋ_i = 𝒞_i ⊕ 𝒟_i is embedded isometrically in 𝒞_i ⊗ (ℂ|∅⟩ ⊕ 𝒟_i). A defect cell keeps a *fictitious, frozen* code factor. The sector propagator e^{−u(H_code^{S^c} + D_S)} becomes exactly
   (e^{−u(H_code − H^∂_S)} on the full code) ⊗ (e^{−uD} on the auxiliary factor),
   where H^∂_S is the sum of the code terms that touch the defects. The doubled Hamiltonian is local: H_code ⊗ 1 + 1 ⊗ D^aux + Σ_X h̃_X.
2. **No imaginary-time locality bound for the code is needed (§§3–4).** The code propagators e^{−uH_code} are never moved onto local operators. They stay in one trace, which Hölder bounds:
   |Tr e^{−a₀H}A₁e^{−a₁H}⋯A_m e^{−a_mH}| ≤ ∏‖A_j‖ Tr e^{−βH}.
   Every excursion costs relative decay e^{−(1−O(η))Δs} against vertex rates O(η)Δ. The re-expanded boundary terms cost ‖H^∂‖ ≲ t^{12} ≪ λ per defect.
3. **Cluster expansion in a commutative Banach algebra (§5).** The activities live in the algebra of *time-ordered words* of code operators, with merge product and projective norm. This algebra is commutative and the norm is submultiplicative. The interacting, gapless code expectation is applied **once**, at the end, as a continuous linear functional. Kotecký–Preiss therefore needs only norm bounds on the activities, never decay of code correlations. This removes obstruction (a) of reduction §6.

   Obstruction (b) (Lemma C, no joint local grading) is also removed (§7), for two reasons:
   - The defects are traced at the operator level, in the auxiliary factor.
   - The odd code constituents of one cluster are paired by Jordan–Wigner strings. These strings are transported *inside that cluster's defect footprint*, where no compatible cluster can act.

**What remains** (§9): the multiscale fermionic RG for H_code^{(K)} − 𝒲. This is an extension of Porta–Scola–Singh / Benfatto–Falco–Mastropietro to:
- general even U(1) many-body interactions;
- retarded kernels that decay exponentially in time;
- n orbitals, 2F Fermi points and the JW twist.

The independent gaps of the [RG-matching synthesis](../../d8_rg_matching_20261211/README.md) are untouched: c from what, wall-sector entropy, and |T00|-scale quantitative issues. On the question raised in the task: the Araki / Pérez-García–Pérez-Hernández growth is double-exponential in imaginary time, but it is irrelevant here (§8).

---

## 1. Abstract setting

- **Cells and spaces.** Λ is a ring (or chain) of J cells. Supports X are intervals of cells, and |X| is their number of cells. Each cell has ℋ_i = 𝒞_i ⊕ 𝒟_i, with Z_i the projection onto 𝒞_i. Write d_c = dim 𝒞_i and d_𝒟 = dim 𝒟_i, and set d := d_c + d_𝒟.
- **Types.** 𝒟_i = ⊕_{a∈𝒯} 𝒟_i^a, with projections Π_i^a, for a finite set 𝒯 of defect types (m := |𝒯|).
- **Configurations.** A configuration is σ ∈ ({c} ∪ 𝒯)^Λ. Write Π_σ = ⊗_i Π_i^{σ_i} with Π_i^c := Z_i. The defect set is S(σ) = {i : σ_i ≠ c}.

The Hamiltonian is H = Σ_X k̂_X + Σ_i D_i + Σ_X b_X (plus a scalar, dropped), with the following hypotheses.

- **(H1) Code terms.** k̂_X = Z_X k̂_X Z_X, where Z_X = ∏_{i∈X} Z_i. Write k_X for k̂_X restricted to 𝒞_X, and set H_code := Σ_X k_X on 𝒞_Λ := ⊗_i 𝒞_i.
- **(H2) Defect energies.** D_i = (1−Z_i)D_i(1−Z_i) and [D_i, Π_i^a] = 0. Moreover D_i Π_i^a ≥ Δ_a Π_i^a, with Δ_a ≥ Δ_min > 0 and Δ_max := max Δ_a.
- **(H3) Vertices.** Each b_X is one of two kinds:
  - a "defect vertex" v_X with Z_X v_X = v_X Z_X = 0;
  - an "off-diagonal vertex" o_X = Z_X o_X (1−Z_X) + (1−Z_X) o_X Z_X.

  Neither kind is assumed to commute with the single-cell Z_i, so defects may hop, change type and multiply.

**Events.** Put H_ref := Σ k̂_X + Σ D_i. Then H_ref commutes with every Π_σ, because k̂_X Π_i^a = k̂_X Z_X Π_i^a = 0, and H_ref Π_σ = (H_code^{S^c} + D_S)Π_σ, where H_code^{S^c} := Σ_{X∩S=∅} k̂_X.

An *event* is one of the following sector-resolved blocks:
- Π_{σ'} b_X Π_σ (a "b-event");
- k_X with X ∩ S(σ) ≠ ∅ (a "∂-event", from H^∂_S := Σ_{X∩S≠∅} k_X).

An event with X ∩ S(σ) = ∅ is a *creation*. It is necessarily an o-event, since v_X Π_σ = v_X Z_X Π_σ = 0. Every other event is *anchored* at a cell α(X, σ) ∈ X ∩ S(σ), chosen by a fixed rule (for d = 8: a deep cell if there is one, else the leftmost).

**Rate.** The rate of an event is ρ(e) := d^{4|X|}‖block‖, where the block is Π_{σ'}b_XΠ_σ or k_X.

Fix x := log 4 + 2 + 3η.
- **(R1) Anchored rates.** For every σ and every i ∈ S(σ):
  Σ_{events e anchored at i, from σ} ρ(e) e^{x|X_e|} ≤ η Δ_{σ_i}.
- **(R2) Creation rate.** For every i: Σ_{creations with X ∋ i} ρ(e) e^{x|X_e|} ≤ ε.

Throughout, η ≤ 1/(64m), ε ≤ ηΔ_min/(64m), and

  β ≥ β₀ := (2/Δ_min) · log( d_𝒟 Δ_max / ε ).

These constants are not optimized.

---

## 2. Doubling (Lemmas 1, 2) [proved; numerical check `lift_check.py`]

**The doubled space.**
- Let 𝒜_i := ℂ|∅⟩ ⊕ 𝒟_i, 𝒦_i := 𝒞_i ⊗ 𝒜_i and 𝒦 := ⊗_i 𝒦_i = 𝒞_Λ ⊗ 𝒜_Λ.
- Fix a unit vector ω_i ∈ 𝒞_i (for d = 8: the all-zero code word Ω_i, of charge 0).
- Define the isometry W_i : ℋ_i → 𝒦_i by W_i c = c ⊗ |∅⟩ for c ∈ 𝒞_i, and W_i δ = ω_i ⊗ δ for δ ∈ 𝒟_i. Set W := ⊗_i W_i.
- For an operator b on ℋ_X put L_X(b) := W_X b W_X^*.

**The doubled Hamiltonian.** Let Q_X := 1 − ⊗_{i∈X}|∅⟩⟨∅|_i on 𝒜_X ("some defect in X"). Let D^aux := Σ_i D_i, acting on 𝒜_i, and set

  H̃ := H_code ⊗ 1 + 1 ⊗ D^aux + Σ_X h̃_X,   h̃_X := −k_X ⊗ Q_X + L_X(b_X) ⊗ 1_{X^c}.

**Lemma 1.** H̃ W = W H. Hence Tr_ℋ e^{−βH} = Tr_𝒦[P_W e^{−βH̃}], where P_W := WW^*.

*Proof.* Fix ψ in sector σ, with defect set S. Then Wψ has auxiliary configuration σ and code factor ω_S on S.

1. Σ_X k_X ⊗ Q_X acts on Wψ as H^∂_S ⊗ 1, since Q_X = 1 there exactly when X ∩ S ≠ ∅. So the code part of H̃ acts as (H_code − H^∂_S) ⊗ 1 = H_code^{S^c} ⊗ 1_{𝒞_S}. It leaves ω_S fixed and acts on the S^c code as H_code^{S^c} acts on ψ.
2. 1 ⊗ D^aux acts on the 𝒟_S factor as D_S.
3. L_X(b_X) W = W_X b_X ⊗ W_{X^c} = W b_X.

Summing, H̃Wψ = W(H_code^{S^c} + D_S + Σb_X)ψ = WHψ, since k̂_X Π_σ = 0 for X ∩ S ≠ ∅.

Consequently e^{−βH̃}W = We^{−βH}, and Tr[P_W e^{−βH̃}] = Tr[W^*e^{−βH̃}W] = Tr e^{−βH}. ∎

**Lemma 2 (removing P_W).** Expand e^{−βH̃} by Dyson's formula in Σh̃_X around H̃₀ := H_code ⊗ 1 + 1 ⊗ D^aux, resolving the auxiliary sectors at every event. Then

  Tr_ℋ e^{−βH} = Σ_{histories h} (−1)^{#b-events} d_c^{−u(h)} Tr_𝒦[ e^{−(β−τ_m)H̃₀} ĥ_m ⋯ ĥ_1 e^{−τ_1H̃₀} ].

Here:
- ĥ_j are sector-resolved blocks of the h̃_X;
- the sum over histories includes ∫_{0<τ_1<…<τ_m<β};
- u(h) is the number of cells that are defects at all times and lie in the support of no b-event.

*Proof.* Regroup the Dyson series of Tr[P_W e^{−βH̃}] by its b-events (the "skeleton"). Summing all ∂-events between consecutive b-events gives back the exact sector propagators

  Ẽ_σ(u) = e^{−u(H_code − H^∂_{S(σ)})} ⊗ e^{−uD^aux}Π^aux_σ.

These act as the identity on the code factor of every defect cell.

Now look at the time-0 insertion P_W = ⊗_i(1 ⊗ |∅⟩⟨∅| + |ω⟩⟨ω| ⊗ Π_{𝒟_i}).
- Its auxiliary parts are redundant, because the auxiliary sectors are resolved.
- Take a cell i that is a defect at time 0. Only b-events change its sector, so it is still a defect just before the first b-event after 0 (cyclically) whose support contains i. That event's input on cell i is W_i^*, which contains ⟨ω_i| on 𝒟_i. So |ω_i⟩⟨ω_i| at time 0 is absorbed: ⟨ω|·1·|ω⟩⟨ω| = ⟨ω|.
- If no b-event touches i and i is a defect throughout, the code factor at i is the identity at all times. Without P_W it contributes Tr_{𝒞_i}1 = d_c instead of 1.

Re-expanding Ẽ_σ in the ∂-events (each with sign +, since h̃ contains −k ⊗ Q) gives the formula. ∎

Equivalently, Tr_𝒦 e^{−βH̃} = Σ_U (d_c−1)^{|U|} Tr_ℋ[Π^{def}_U e^{−βH^{(U)}}], where H^{(U)} drops the b_X touching U.

**Check [numerical].** `lift_check.py` uses a random 3-cell instance with d_c = d_𝒟 = 2 whose v_X do not commute with Z_1 (‖[V, Z_1]‖ = 0.68). It confirms, to 10⁻¹⁵:
- H̃W = WH;
- the trace identity of Lemma 1;
- the identity just stated for Lemma 2.

---

## 3. Polymers and the word algebra (Theorem 1) [proved]

**Factorization of a history.** Each ĥ is a block of an operator on 𝒦_X. Expand it in matrix units |c⟩⟨c'| ⊗ (⊗_{i∈X}|a_i⟩⟨a_i'|), using a product basis with definite charge in each cell. Each coefficient is at most ‖ĥ‖, and there are at most (d_c(1+d_𝒟))^{2|X|} ≤ d^{4|X|} terms.

So every history becomes a sum of terms

  (time-ordered word of norm-1 code operators) × ∏_i (auxiliary word of cell i),

with total coefficient ≤ ∏_e ρ(e). Since H̃₀ is a code operator plus commuting single-cell auxiliary operators,

  Tr_𝒦 = Tr_code[word with propagators e^{−uH_code}] × ∏_i Tr_{𝒜_i}[auxiliary word with e^{−uD_i}].

**Footprint and polymers.** The *footprint* of a history is the closed spacetime set

  F(h) = ⋃_i {i} × closure{τ : i is a defect at τ} ∪ ⋃_e X_e × {τ_e}.

Every event meets the closure of the defect set at its own time:
- b-events and ∂-events require a defect in X on at least one side;
- a creation produces one.

A *defect interval* is a maximal time interval during which a cell is a defect of fixed type. A cell that is a defect of one type at all times is *winding*.

At a cell's code times the auxiliary factor is |∅⟩⟨∅|. So the auxiliary trace of a cell splits into matrix elements, one per defect interval, plus one trace over 𝒟_i for a winding cell.

The connected components γ of F(h) are the **polymers**. Each event, defect interval and auxiliary factor belongs to exactly one polymer. In particular, an event's auxiliary factor ⟨∅|·|∅⟩ on cells of X that are code at τ_e belongs to the event's polymer. The Dyson time integrals over the union of the polymers' event times factorize; ties have measure zero.

Conversely, take a family of polymers whose closed footprints are pairwise disjoint (*compatible*). Its union is a history whose components are exactly these polymers: a ∂-term touching the defects of two of them would put its slice in both footprints. The factor d_c^{−u} is a product over polymers.

**The word algebra 𝔚.** Let 𝔅 be the operators on 𝒞_Λ. Define

  𝔚 := ℂ ⊕ ⊕^{ℓ¹}_{m≥1} L¹(Σ_m; 𝔅^{⊗̂_π m}),   Σ_m := {0 ≤ t_1 < … < t_m < β},

with the projective tensor norm, so that ‖a_1⊗⋯⊗a_m‖ = ∏‖a_j‖.

The **merge product** f ⋆ g sums over the shuffles of the two time sets and places the factors in time order. It is commutative, associative and submultiplicative: the shuffles partition Σ_m × Σ_n, up to null sets, into measure-preserving copies of Σ_{m+n}.

The **code functional** is

  ⟨f⟩ := Σ_m ∫_{Σ_m} Tr_code[ e^{−(β−t_m)H_code} a_m ⋯ a_1 e^{−t_1H_code} ],

extended linearly from elementary tensors. By Hölder's inequality for Schatten norms,

  |Tr[e^{−a₀H}A_1⋯A_me^{−a_mH}]| ≤ ∏‖A_j‖ ∏_j ‖e^{−a_jH}‖_{β/a_j} = ∏‖A_j‖ Tr e^{−βH}.

Hence |⟨f⟩| ≤ ‖f‖ Z_code, with Z_code := Tr e^{−βH_code}.

**Theorem 1 (exact hard-core polymer representation).** Under (H1)–(H3), for every β > 0 and J:

  Tr_ℋ e^{−βH} = Σ_{compatible families Γ} ⟨ ⋆_{γ∈Γ} A_γ ⟩.

Here A_γ ∈ 𝔚 is the word of polymer γ: its code operators at its event times, multiplied by its auxiliary traces, its sign and d_c^{−u(γ)}. Polymers form a measure space (discrete data, Lebesgue measure on event times), and

  ‖A_γ‖ ≤ ŵ(γ) := ∏_{e∈γ} ρ(e) · ∏_{defect intervals I∈γ} e^{−Δ_{a(I)}|I|} · d_𝒟^{N_wind(γ)}.

Each A_γ is **code-charge neutral**, hence fermion-even. It is invariant under time translations mod β, and under spatial translations when H is.

*Proof.*
- *Representation.* Everything except the last three claims was shown above.
- *Norm bound.* An auxiliary matrix element over a type-a interval of length ℓ is a product of norm-1 matrix units with blocks e^{−uD_i}Π^a, each of norm ≤ e^{−uΔ_a}. A winding cell gives a trace over 𝒟_i, at most d_𝒟 times the same.
- *Neutrality.* H̃ commutes with the doubled charge, code charge plus auxiliary charge, because ω_i has charge 0 and W preserves charge. So only matrix units with Δ(code charge) + Δ(aux charge) = 0 occur. The per-cell auxiliary traces force zero net auxiliary charge, so each polymer's word is code-neutral. On the code, charge = 2N, so the word conserves N.
- *Time invariance.* Lemma 2 needs no time-0 insertion. ∎

---

## 4. A single excursion (the static-toy question, answered) [proved]

The task asked whether an excursion is "e^{−sH_code} dynamics plus a local even insertion with kernel ≲ ε²e^{−λs/4}". Theorem 1 says yes, with no static assumption.

Take the polymers made of one creation o_X at τ₁ and one annihilation at τ₂ = τ₁ + s of a single pin defect, with only ∂-events in between. Their total word has norm at most

  ρ(o_X)ρ(o_Y) · e^{−λs} · Σ_k (s Σ_∂ρ)^k/k! ≤ ρ(o_X)ρ(o_Y) e^{−(1−η)λs}.

The word sits inside the code trace, between H_code propagators. Its expectation is bounded by Hölder; no locality estimate for e^{sH_code} a e^{−sH_code} is used.

The only comparison needed is the rate Σ_{X∩S≠∅}‖k_X‖ ≲ t^{12} of the switched-off boundary terms against the defect gap λ = t⁵. Integrating over s gives ≲ ε²/λ per creation site, the order-ε² term of Theorem F.

---

## 5. Activity bounds and the cluster expansion (Theorems 2, 3) [proved]

**Theorem 2 (Kotecký–Preiss condition).** Assume (H1)–(H3), (R1), (R2) and the constants of §1. Put μ₁ := η and

  a(γ) := μ₁ ( Σ_{e∈γ} 3|X_e| + Δ_min Σ_{I∈γ}|I| + N_wind(γ) ).

Then for every polymer γ₀,

  ∫ dγ ŵ(γ) e^{a(γ)} 1[F_γ ∩ F_{γ₀} ≠ ∅] ≤ a(γ₀)/2.

Moreover:
- P := sup_{(i,τ)} ∫dγ ŵ e^{a} 1[γ has a defect interval through (i,τ)] ≤ 4ε/Δ_min (≤ μ₁/16);
- Q, the sup over (i,τ) of the density in τ of ∫dγ ŵ e^{a} 1[γ has an event at τ with X ∋ i], satisfies Q ≤ 2ε (≤ μ₁Δ_min/2).

*Proof.*

**(i) Reduction to P and Q.** Suppose F_γ meets F_{γ₀}. Then (up to null sets) one of the following holds:
- γ has a defect interval through a point (j, τ_e) of a slice X_e × {τ_e} of γ₀;
- γ has a defect interval through the starting point of a defect interval I of γ₀;
- γ has an event at a time τ ∈ I with X ∋ cell(I). This covers a γ-interval at that cell starting inside I, since it starts at such an event.

Hence the left side is at most

  Σ_{e∈γ₀}|X_e|P + Σ_{I∈γ₀}(P + |I|Q).

The number of defect intervals of γ₀ is at most 2Σ_e|X_e| + N_wind(γ₀). Each non-winding interval starts at an event, at one of its slots, with ≤ 2 intervals per slot. Therefore the left side is ≤ (μ₁/16)·(3Σ|X_e| + N_wind) + (μ₁Δ_min/2)Σ|I| ≤ a(γ₀)/2.

**(ii) Spanning trees with anchor edges.** For a polymer γ, let G(γ) be the bipartite incidence graph between events and defect intervals: an event e and an interval I are joined when cell(I) ∈ X_e and τ_e ∈ closure(I). G(γ) is connected.

The anchor edges {e, the interval at α(e) alive at τ_e^−} form a forest, since each event has at most one anchor edge. Extend this forest to a spanning tree T(γ). In T(γ), every anchored event is adjacent to its anchor interval, as parent or as child.

Root T at the interval through the given point (for P), or at the given event (for Q). The weight ŵe^{a} is a product of node weights:
- event e: ρ(e)e^{3μ₁|X_e|};
- defect interval I: e^{−(Δ_a−μ₁Δ_min)|I|};
- winding cell: d_𝒟e^{μ₁}.

Hence

  ∫ŵe^{a} ≤ Σ_{rooted trees} ∏_{nodes} (node weights),

where the right side keeps only the incidence constraints of tree edges. It also allows a non-tree incident interval to be absent. All weights are positive, and each γ appears at least once, through T(γ).

**(iii) Recursive bounds.** Define the following tree sums, with sup over cells and times:
- F_a: rooted at a type-a interval containing a given time in its interior;
- G^b_a: rooted at a type-a interval whose *birth* event is the parent;
- G^d_a: rooted at a type-a interval whose *death* event is the parent.

Set Δ_a' := Δ_a − μ₁Δ_min ≥ (1−η)Δ_a and Φ := Σ_a Δ_a max(F_a, G^d_a). Assume a priori that F, G^b, G^d ≤ 1; this is verified in (iv).

*Event subtrees.* Take an event whose parent is an interval.
- Each other slot carries at most one ending and one starting interval, or one passing interval. Its alternatives sum to 1 + G^d + G^b + G^dG^b + F, which is ≤ 5 (not 4) on the a-priori box F, G ≤ 1. [edited Dec 11, fermionic_ring, per ATTACK E3: run the induction in the box F, G^d, G^b ≤ 1/2, which (iv) preserves since its output is F, G^d ≤ 4ε/Δ_min and G^b ≤ 3η; there the slot factor is ≤ 2.75 ≤ 4, as used below.]
- The anchor, if it is not the parent, is a forced child. It is alive at τ_e^−, so its factor is F_c or G^d_c, where c is its type.

Write e^{x|X|} ≥ 4^{|X|}e^{2|X|}e^{3μ₁|X|}. A sum over the anchor cell j of e^{−2|X|} with X ∋ i, j is at most 0.2. Then (R1) and (R2) give the following densities per unit time, at a cell i inside a type-a interval I:

- births: B ≤ ε + ηΦ (creations, plus events anchored at another interval of type c, each weighted by ηΔ_c max(F_c, G^d_c));
- deaths: D ≤ ηΔ_a + ηΦ (anchored at I, or elsewhere);
- other incident events: R ≤ ηΔ_a + ηΦ.

*Interval subtrees.* Integrate the birth time s < τ and the death time f > τ, as arcs on the circle of length < β. Sum the other incident events using Σ_k(1/k!)(∫_s^f R)^k = e^{(f−s)R}. This gives

  F_a ≤ BD/(Δ_a'−R)² + d_𝒟e^{μ₁}e^{−(Δ_a'−R)β},
  G^b_a ≤ D/(Δ_a'−R),
  G^d_a ≤ B/(Δ_a'−R).

The second term in F_a is the winding option.

**(iv) Fixed point.** Assume Φ ≤ Δ_min. Then R ≤ 2ηΔ_a and Δ_a' − R ≥ (1−3η)Δ_a. Using β ≥ β₀ (so that d_𝒟Δ_max e^{−(1−3η)Δ_minβ} ≤ ε):

  Δ_aF_a ≤ 2η(ε+ηΦ)(1+Φ/Δ_min) + 3ε ≤ 4η(ε+ηΦ) + 3ε,
  Δ_aG^d_a ≤ 2(ε+ηΦ),
  G^b_a ≤ 3η.

Hence Φ ≤ m(6ε + 3ηΦ), so Φ ≤ 12mε ≤ Δ_min, which confirms the assumption. Also:
- F_a ≤ 4ε/Δ_min ≤ 1;
- G^d_a ≤ 3ε/Δ_min ≤ 1;
- G^b_a ≤ 1.

Rigorously: let F^{(n)}, G^{(n)} be the sums over trees of depth ≤ n. The recursion map is monotone and maps this box into itself, so by induction every F^{(n)}, G^{(n)} lies in the box. The tree sums are their monotone limits.

This gives P ≤ max_a F_a ≤ 4ε/Δ_min. Rooted at an event, Q ≤ ε + Σ_j Σ_c ηΔ_c max(F_c, G^d_c)·(slot factors) ≤ ε + ηΦ ≤ 2ε. ∎

**Theorem 3 (Lemma E, operator form).** Under the hypotheses of Theorem 2, for all β ≥ β₀ and all J:

  Tr_ℋ e^{−βH} = ⟨ exp_⋆(𝒲) ⟩ = Tr_code[ e^{−βH_code} T exp(𝒲) ],
  𝒲 := Σ_{n≥1} (1/n!) ∫ dγ_1⋯dγ_n φ^T(γ_1,…,γ_n) A_{γ_1} ⋆ ⋯ ⋆ A_{γ_n},

where φ^T is the Ursell function of the incompatibility graph. The series converges absolutely in 𝔚, and

  Σ_{clusters 𝒳 with a polymer through p} ‖φ^T ⋆∏A‖ e^{a(𝒳)/2} ≤ P ≤ 4ε/Δ_min,

uniformly in β ≥ β₀, J and the spacetime point p. Here a(𝒳) = Σ_i a(γ_i).

Each cluster term is a code-neutral word supported in the union of its footprints. Its weight e^{a(𝒳)/2} gives exponential decay in the number of cells its events touch and in Δ_min × (defect spacetime volume). In particular it decays in the time extent, because a connected footprint has time extent ≤ Σ|I|.

*Proof.* Apply the Kotecký–Preiss theorem for polymer systems on a measure space, in the form with a decay weight: if ∫ŵe^{a'+d}1[≁γ₀] ≤ a'(γ₀), then Σ_{𝒳∋γ₁}|φ^T|∏_{j≥2}ŵe^{d} ≤ e^{a'(γ₁)} [recalled: Kotecký–Preiss, CMP 103 (1986); Ueltschi, JSP 116 (2004), Thm 1; Fernández–Procacci, CMP 274 (2007)].

Take a' = d = a/2. The hypothesis is then Theorem 2. The theorem is a statement about the positive numbers ŵ(γ) ≥ ‖A_γ‖, and the cluster sums in 𝔚 are bounded term by term by submultiplicativity.

Next, introduce a complex parameter z multiplying every A_γ.
- Ξ(z) := Σ_Γ z^{|Γ|} ⋆∏A is entire in z with values in 𝔚, because ∫ŵ < ∞ at fixed β, J.
- exp_⋆(𝒲(z)) is analytic for |z| ≤ 1 by the bound above.

The Mayer identity Ξ = exp(Σφ^T∏A) holds coefficientwise in z in any commutative algebra (the exponential formula). So the two functions agree for |z| ≤ 1.

Finally, apply the continuous functional ⟨·⟩ to Theorem 1. ∎

No decay of code correlations was used: the gapless, interacting code enters only through ⟨·⟩, after the expansion.

---

## 6. Application to the d = 8 family (Corollary E) [proved, given the cited lemmas]

The input is the [reduction](../../d8_rg_matching_20261211/reduction/README.md) setting [read: Lemmas A and D, tagged proved there and CONFIRMED in [ATTACK.md](../../d8_rg_matching_20261211/adversary/ATTACK.md)]:

- **Types.** 𝒯 = {pin, deep}, with Π^pin = p_i and Π^deep = q_i. Then D_i = h_i + λd_i commutes with p_i and q_i, and D_i ≥ ½q_i + λp_i. So Δ_deep = ½, Δ_pin = λ = t⁵, m = 2 and d = 8^{n+3}.
- **Code terms.** k̂_X = Z_X Y_{2,X} Z_X.
- **Defect vertices.** v_X = Y_{1,X} + Ỹ_X, with Ỹ_X = (1−Z_X)Y_{2,X}(1−Z_X). Since Y_2 commutes with Z_X, Y_{2,X} = k̂_X + Ỹ_X exactly.
- **Off-diagonal vertices.** o_X = O_{K,X}.
- **Constant.** Js.

Because Y_1P_X = P_XY_1 = 0, a nonzero block Π_{σ'}Y_{1,X}Π_σ forces a deep cell in X. With the anchor rule "deep first", every Y_1-event therefore sits at a deep anchor.

Take κ ≥ κ_* := 4 log d + log 12 + 3 in Lemma A; the factor 3^{|X|} counts target sectors. Then:
- **Rates at a deep anchor:** ≤ ‖Y_1‖_κ + ‖Y_2‖_κ + ‖O‖_κ ≤ Cλ ≤ η/2.
- **Rates at a pin anchor** (no Y_1): ≤ ‖Y_2‖_κ + ‖O‖_κ ≤ C(λ² + t^K) ≤ ηλ. The bound ‖Y_2‖_κ ≤ Cλ² already contains the O(t^{12}) code terms.
- **Creation rate:** ε = ‖O_K‖_κ ≤ C_K t^K ≤ ηλ/128, since K ≥ 15 > 5.

So (R1) and (R2) hold with η = 1/128 for t < t₁(K, n).

**Corollary E.** For each fixed K ≥ 15 and n there is t₁ > 0 such that, for 0 < t < t₁, all J ≥ 3 and

  β ≥ β₀ = (2/λ) log(8^{n+3}/(2C_K t^K))  ( = O(t⁻⁵ log 1/t) ),

the physical partition function in the prescribed wall sector satisfies

  Tr e^{−βH_phys} = e^{−βJs} Tr_code[ e^{−βH_code^{(K)}} T exp(𝒲) ].

Here 𝒲 is a sum of code-neutral, local, time-ordered words, invariant under one-cell translations and under time translations. Its clusters through any spacetime point have total norm ≤ 4C_K t^K/λ, with the decay of Theorem 3.

The same holds with H_code^{(K)} replaced by H_code^{(K)} + Σ_X s_X, for static code-local sources s_X = Z_X s_X Z_X small enough to keep (R1). This covers generating functions of static code observables.

*Remarks.*
1. **Sharper size [heuristic].** The norm bound is first order in t^K. Every non-winding cluster contains at least one creation and one annihilation, because v-events never remove the last defect in X. So the true size should be O(t^{2K}/λ²) per point, i.e. O(t^{2K}/λ) per unit time and cell, the form quoted in reduction §6. The refinement of (iii) that separates annihilation rates was not written out. The first-order bound already gives convergence. [edited Dec 11, fermionic_ring, per ATTACK E4 and sweep 5: the comparison scale for 𝒲 is the band scale t^{12}|T00| (|T00| ≈ 5.5e-20 at n = 2), not t^{14}; 𝒲 (activity O(C_K t^K) per cell and unit time) is small against it only once C_K t^K ≪ t^{12}|T00|, i.e. for K > 12 and t below a threshold lowered by |T00|.]
2. **Why β ≥ β₀.** The restriction is used only for winding polymers, i.e. cells that stay defects for the whole period. For T ≳ λ/(K log 1/t), Theorem F of the reduction already controls the free energy.

---

## 7. Fermionic form (Proposition 4) [holds on open chains; ring: see ../fermionic_ring/]

> [edited Dec 11, fermionic_ring] On the ring the proof below fails twice: closing-bond terms of the propagator do not commute with s_{<x} (sweep-5 audit, XX ring L = 5), and odd operators of other polymers anticommute with the strings (signs between polymers). The correct ring statement, Corollary R of [../fermionic_ring/](../fermionic_ring/README.md), has four spin structures (s, b), string nets inside each polymer's footprint, and Koszul-signed even words; it is [proved] there with exact numerical checks. Even on open chains the inter-polymer signs are Koszul signs (fermionic_ring Lemma R3), which the proof below omits.

Work in a fixed sector of the code fermion parity, which every word preserves: Z = Σ_± Tr[P_± ⋯]. In that sector the Jordan–Wigner map sends each even code operator on an interval to an even local fermion polynomial on the same interval (closing-bond terms take a fixed sign).

An odd code matrix unit c at an event e can be written as c = s_{<x}·f. Here x is any cell of X_e, s_{<x} = (−1)^{N_{<x}} is the JW string, and f is a local fermion operator on X_e: s_{<x}s_{<left(X)} is the parity of a segment inside X_e, or, across the JW cut, its complement times the global parity, which is a sign in the sector.

**Proposition 4.** Every cluster word of Theorem 3 can be rewritten exactly as a product of local fermion operators at times in its own footprint, with the same norm bound. In each parity sector,

  Tr e^{−βH} = Σ_± Tr_F[ P_± e^{−βH_code} T exp(𝒲_F) ].

*Proof.* Work at the level of Lemma 2 skeletons, with the exact propagators Ẽ. A polymer word is code-neutral, so it has an even number of odd constituents. Pair them in time order. Join each pair by a path in the polymer's footprint, chosen by a fixed rule from the polymer's data. The path runs along defect intervals (vertical pieces) and inside event slices (horizontal jumps at event times).

Carry the string s_{<x(τ)} along the path. Two facts make this exact.
- *Vertical pieces.* x(τ) is a defect cell of the polymer. An operator of a compatible polymer acting at that time cannot contain x in its support, since otherwise the footprints would meet. So it is either left of x or right of x, and in both cases it commutes with s_{<x}. The exact propagator Ẽ has code part H_code^{S^c} ⊗ 1_S, whose terms do not touch S ∋ x, so it commutes with s_{<x} as well.
- *Horizontal jumps.* A jump from x to x' at an event time inserts s_{<x}s_{<x'}, the parity of a segment inside X_e. This is a local even operator at that time, merged into the event's operator.

After all pairs are joined, no strings are left. Then re-expand Ẽ in the ∂-events, which are even and local, exactly as before. The norm bounds are unchanged, since the parity insertions have norm 1. ∎

Equal-time factors keep their operator order (propagator at τ = 0⁻). With that convention, the standard Wick rule identifies ⟨T ∏ local fermion monomials⟩ for the free part H₀ of H_code with Gaussian Grassmann integrals. This gives the representation ∫P(dψ) exp(−V^{(K)}(ψ) − V_def(ψ)) of reduction §6, with V_def = −𝒲_F and V^{(K)} from the Dyson expansion of the interacting part of H_code^{(K)} [recalled: Benfatto–Mastropietro and Giuliani–Mastropietro–Porta conventions].

This is where Lemma C stops mattering. The "semionic" heads never appear as fermions: they live in the auxiliary trace. The code fermion number they carry is transported by a string confined to the cluster.

---

## 8. Answers to the specific questions of the task

**(b) Imaginary-time locality.** [read, Thm 2.3 formula: Pérez-García and Pérez-Hernández, "Locality estimates for complex time evolution in 1D", CMP 2023, fetched via PMC10113381; the double-exponential reading is mine]

For finite range, the truncation estimate is

  ‖Γ_J^L(s)A‖ ≤ ‖A‖ e^{2|s|Ω₀|J|} Σ_{k≤L} e^{4|s|Ω₀k} Ω_k^*(4|s|).

Summed over k, this is double-exponential in |s|: the effective support grows like e^{c|s|}.

With Ω₀ ~ t^{12}, the code energy scale, such a bound beats the relative gap e^{−λs/2} only for s ≲ t^{−12} log(1/t). That is the source of the extensive e^{−ct^{−7}} error noted in reduction §6.

The construction here never uses it. The excursion words are evaluated inside one trace, and Hölder gives bounds uniform in s. This is the essential difference from an interaction-picture or Feshbach expansion, which needs ‖e^{sH}ae^{−sH}‖.

**(c) Dynamic defects.** These are handled by the same theorem. The only estimate needed is the *anchored-rate* condition (R1): vertices touching a defect have total rate ≤ η × (gap of the defect they are charged to). In the d = 8 model this holds because:
- Y₁ ~ λ acts only at deep defects (gap ½);
- Ỹ ~ λ²;
- switched-off code terms are ~ t^{12};
- pin defects have gap λ.

Lemma D's operator inequality is not needed. Perturbative rate bounds suffice because every coupling is small relative to the gap of the defect it touches. No estimate is missing at the level of Lemma E.

**(d) Feshbach–Schur.** This route was not pursued. Theorem 3 makes it unnecessary for the free energy. For finite-ring *gaps*, one would need a β → ∞ (spectral) version of the RG output, which again belongs to §9.

**Special d = 8 structure used.**
- Charge neutrality of excursions makes the words even (Theorem 1).
- Lemma C plays no role.
- Defects need not be static.
- K = 15 (the base normal form) already suffices.

---

## 9. What remains (exact statement)

What is proved here gives the following.

> For t < t₁(K,n), β ≥ β₀ and all J, the physical partition function equals the code's Gibbs expectation of T exp(𝒲). 𝒲 is a convergent sum of local, even, U(1)-neutral, space- and time-translation-invariant time-ordered words. The clusters through a point have norm ≤ Ct^K/λ, decay exponentially in the number of cells, and decay in time at rate ∝ λ.

Still open:

1. **RG for H_code^{(K)} − 𝒲** (the next and main gap) [assessment]. The published multichannel theorems (Porta–Scola–Singh Thm 2.6; Mastropietro–Porta Thm 4.1, read by the literature workstream) assume two-body density–density, instantaneous interactions. The extension needed covers:
   - general even many-body U(1) interactions (E_X and higher);
   - retarded kernels, with exponential decay in time at rate ≳ λ, i.e. t⁻⁷ times the code bandwidth, and exponential decay in space;
   - n orbitals, 2F Fermi points, the JW twist and the parity-sector sum.

   Multiscale "short-memory" bounds only use weighted L¹ kernel norms, so retarded kernels with exponential time decay far above the infrared cutoff should enter as ordinary irrelevant/local terms [recalled]. This has not been checked line by line.
2. **Wick/Grassmann identification** of the words (§7, last paragraph) [recalled, standard].
3. **β < β₀.** Winding polymers are not expanded. This only matters at T ≳ λ/(K log 1/t), where Theorem F already applies.
4. **Correlations of physical observables.** The un-rotation by the Lemma A unitary mixes code and defects. Time-dependent sources act as hard-core obstacles for clusters, the standard treatment, but this was not written out. Static code sources are covered.
5. **The O(t^{2K}) refinement** of Remark 1 [heuristic].
6. **Unchanged.** The independent gaps of the RG-matching synthesis:
   - no theorem gives c from the T² free energy;
   - wall-sector entropy at T > 0;
   - the |T00| ~ 10⁻²⁰ scale and the uncomputed t^{15} code-diagonal coefficients.

## Reproducing

`python3 lift_check.py` (numpy, scipy; about 20 s) writes `lift_check.json`. On a random instance with moving defects it checks:
- (a) H̃W = WH;
- (b) Tr e^{−βH} = Tr[P_W e^{−βH̃}];
- (c) Ẽ_σW = WE_σ;
- (d) the d_c^{u} inclusion–exclusion of Lemma 2.

## Provenance

Construction workstream, Claude Opus 5.5 subagent, December 11, 2026. Not yet audited. The adversary should check first:
- the spanning-tree relaxation in Theorem 2(ii)–(iv), in particular the slot counting and the anchor-adjacency device;
- Lemma 2's removal of P_W;
- the string transport of §7.
