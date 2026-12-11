# labels_r3/domain_types: domain-wall (kink) type labels at d = 4

Status: WIP (draft of results; numerics still running). Claude Opus 5.5 for Sal Pace, 2026-12-11. Nothing here has
had human review. Tags: [proved] = argument given here; [numerical] = finite check, script named; [heuristic] = not
controlled; [read] = cited.

## Verdict

**Wall-type labels give no growing label set at fixed d = 4 NN.** A label carried by the *type* of a wall needs
q(n) → ∞ degenerate phases. At d = 4 these phases are either related by an on-site symmetry, and then there are at
most a bounded number of them for every bond (A1), or they are translates of a period-q order, and then the wall type
is a phase shift, i.e. a residue, and the round-2 obstruction applies (A2), or they are accidental, and coexistence
of many phases is not generic (A3). Among wall types, the good kind is the **abelian shift kink**: its passing rule
is exactly a permutation of kink types, at the hop order, label-blind (B2). With an internal Z_q this needs a site with
q states, so at d = 4 it stops at the SU(4)-type chain (c = 3). Potts (S_q) walls are worse: their types are not
conserved, and the label sector of the resulting kink liquid is degenerate or ordered rather than an SU(q−1)-type
liquid; c does not grow with q (B3).

| # | Statement | Status |
|---|---|---|
| A1 | For every d = 4 NN bond h, the on-site symmetry group Sym(h) = {u ∈ U(4): [u⊗u, h] = 0} has at most 2·3³¹ connected components. Phases related by an on-site symmetry and each invariant under its identity component number at most 2·3³¹ (×2 with antiunitaries). Bounded for all bonds: no family. | proved |
| A1′ | Concretely: a diagonal Z_q acts on two sites through one of finitely many pair-charge laws, so for large q the bond is also invariant under a torus containing Z_q, and the q "phases" either coincide or break a continuous symmetry. | proved |
| A1″ | Frustration-free bonds: uniform product phases α^⊗L that are isolated zero-energy states number at most 8. | proved |
| A2 | Translation-related phases (period-q orders): the wall type is a shift s ∈ Z_q. Two walls pass by moving the middle domain by s₂ − s₁ sites; for one-object-per-period orders this is one object moving min(|s₂ − s₁|, q − |s₂ − s₁|) sites, which needs effective range > ⌊q/2⌋ for all pairs, order k ≳ q/6 around a classical face. Same structure as round 2 (residue labels). | proved for one-object-per-period orders; heuristic in general |
| A3 | Accidental coexistence of q unrelated phases costs q − 1 tunings in a normalised bond space of real dimension 254: generically q ≤ 255, and any growing family needs ever-higher codimension. | heuristic |
| B1 | Domain-variable (3-site) wall models are exactly NN chains in kink variables s_j = φ_{j+1} − φ_j (up to a Z_q flux sector). | proved + numerical (1e-14) |
| B2 | Abelian (Z_q) walls: the passing rule φ_j → φ_{j−1} + φ_{j+1} − φ_j is the swap of kink types, and hopping is the same rule. Label-blind; stoquastic sign is ferromagnetic (O1), frustrated sign gives the SU(q)-type chain (c = q − 1 expected). | proved (mapping) / numerical (c at q = 3, 4) |
| B3 | Potts (S_q) walls, q ≥ 4: types not conserved (only kink number and Z_q). Frustrated sign: frustration-free with degenerate ground space (q = 4: E₀ = −L exactly; q = 5: degeneracy 14, 51, 119, 326 at L = 3..6). Stoquastic sign: c reading falls with L and with q (q = 4: 1.0 → 0.68 with gap ∝ 1/L²; q = 5: c_half → 0.13, gap closing exponentially). **c does not grow with q.** | numerical |
| B4 | Literal d = 4 Potts-wall bond (candidates/r3_dw_potts_kinks.py) matches the first-order kink model in every N-kink band with error ≈ (7–23)·Γ²/J (n = 3, 4; Γ = 0.01, 0.02; all levels, L = 6). These bands are excited: kink number is not protected. | numerical |
| C | Walls with internal zero modes: a wall of width w has ≤ 4^w internal states; protection needs Sym(h) (A1) or growing w; this is obstruction O2's regime (labels visible only through R − 1 sites). | heuristic |

Requirements (1)–(3) per construction: see §D.

## A. Where q(n) → ∞ degenerate phases could come from

**A1 [proved].** Sym(h) is the set of u ∈ C^{4×4} ≅ R^32 with u†u = 1 and (u⊗u)h − h(u⊗u) = 0: real polynomial
equations of degree ≤ 2. By Milnor's bound (Milnor 1964: a real algebraic set in R^m cut out by polynomials of degree
≤ D has at most D(2D − 1)^{m−1} connected components), Sym(h) has at most 2·3³¹ components. Let ψ be a ground state
(or a symmetry-broken phase, as a state on the quasi-local algebra) invariant under the identity component G₀; then
its orbit is G/Stab(ψ) with G₀ ⊂ Stab(ψ), so it has at most |G/G₀| ≤ 2·3³¹ elements. Antiunitary symmetries at most
double this. If ψ is not G₀-invariant, a continuous symmetry is broken: in a 1D quantum ground state this requires a
conserved order parameter (ferromagnet-like), the ground states form a continuum and walls between them are not
topologically protected. ∎ The constant is useless numerically; the point is that it does not depend on h, so no
family h_n can have q(n) → ∞ symmetry-related discrete phases.

**A1′ [proved].** Why, concretely: a diagonal u = diag(ω^{a_1}, …, ω^{a_4}) enters the bond only through which of the
equalities a_i + a_j ≡ a_k + a_l (mod q) hold (the pair-charge law; nogo A3 counts 83 uniform and 175 further Z_N
laws for N ≤ 12). The diagonal unitaries obeying the equalities that h needs form the kernel of an integer matrix
with entries in {−2,…,2} acting on T⁴, i.e. T^k × F with |F| bounded by that matrix's torsion, independent of q. The
image of Z_q in F has order ≤ |F|, so a subgroup of Z_q of order ≥ q/|F| lies in the torus T^k: for large q most of
Z_q is part of a continuous symmetry of h, and phases related by it coincide unless T^k is broken.

**A1″ [proved].** If h ≥ 0 and α^⊗L is a zero-energy state, then α⊗α ∈ K = ker h, i.e. α is a common zero of the
quadrics ⟨k̄|α⊗α⟩ = 0, k ∈ K^⊥, in P³. If this variety is finite it has at most 2³ = 8 points (Bézout inequality;
Heintz 1983, Fulton Ex. 8.4.6); otherwise there is a continuum of product ground states. Periodic product phases
(α₁⊗α₂⊗…) come from pairs (α, β) with α⊗β ∈ K, a subvariety of P³ × P³ cut out by (1,1)-forms; if finite it has at most
C(6,3) = 20 points, so isolated periodic product phases have total period ≤ 20. (Exponentially many words appear only
when the pair graph has two cycles through a vertex: a liquid, not a set of phases.)

**A2 [proved for one-object-per-period orders; heuristic in general].** If the q phases are the translates of one
period-q order, a wall between translates φ and φ + s carries s ∈ Z_q (mod q; as an integer when the order is a
density wave with one object per period, wall = a gap of q + s). Two walls pass iff the middle domain changes from
φ + s₁ to φ + s₂ (B2 below: that is the only passing rule that keeps the outer domains). For one object per period,
with the walls adjacent, this is one object moving by s₂ − s₁ sites: an effective Hamiltonian of range R moves objects
by at most R − 1 sites, and the cheapest representative of a shift difference in Z_q is up to ⌊q/2⌋ sites, so all
pairs pass at the same order only if R − 1 ≥ ⌊q/2⌋, i.e. order k ≥ ⌊q/2⌋/3 around a classical face (nogo D1: R ≤ 3k + 1). The passing amplitudes then differ by powers of the small parameter between
near and far shifts: label-dependent exchange, which is the round-2 situation (labels are positions mod q).
General period-q patterns whose translates are locally distinguishable in a short window (de Bruijn-type crystals,
window ~log₄ q) would evade the linear bound, but selecting such a crystal as an isolated ground state of an order-k
effective model needs 4^{3k+1} ≳ q (an isolated periodic ground state of a range-R classical model has period ≤ its
number of windows), so k ≳ log₄ q / 3 and the kink velocities are a power of q small. [heuristic; same as
obstruction O2 and nogo D1(b)]. Classical d = 4 NN faces themselves have isolated periodic phases of period ≤ 4 only
(nogo A1: disjoint cycles of K4°) [proved].

**A3 [heuristic].** Phases not related by any symmetry are degenerate only on a codimension-(q − 1) set (Gibbs phase
rule). The normalised d = 4 NN bond space has real dimension 254 (256 minus constant and scale), so q is generically
≤ 255, and a family with q(n)
→ ∞ needs an emergent or non-on-site symmetry (not covered by A1: MPO/non-invertible symmetries, e.g. self-dual
points, and symmetries of an effective model at order k; the latter fall under A1 applied to the order-k effective
model, whose site dimension grows with k).

## B. Kink models (effmodel_kinks.py)

**B1 [proved; numerical check].** Let φ_j ∈ Z_q be the phase of site j, s_j = φ_{j+1} − φ_j the kink variable on bond
j (s = 0: no kink). A move of φ_j at fixed (φ_{j−1}, φ_{j+1}) is the NN move (s_{j−1}, s_j) → (s_{j−1} + δ, s_j − δ).
Kink number is an on-site U(1) charge of s. On a ring, the φ-model in the N-kink sector is the union over k ∈ Z_q
of the s-model with Σ s ≡ 0 and the phase ω^{kδ} on the wrap-around bond (a move of φ₀ shifts the global offset).
`python3 effmodel_kinks.py` checks all levels for q = 3, 4, 5, N = 2..6, both kinds and signs: max error 3e-14
(data/effmodel_check.txt).

**B2 [proved].** For abelian phases, the unique rule that lets two walls (s₁, s₂) pass while keeping the outer
domains is φ_j → φ_{j−1} + φ_{j+1} − φ_j (the middle domain takes φ_L + s₂). In kink variables it is the swap
(s_{j−1}, s_j) → (s_j, s_{j−1}); applied when one of the two is 0 it is the hop. So a label-blind abelian wall gas
with hop = passing amplitude is H = ±t Σ_j (P_{j,j+1} − diag P_{j,j+1}) on Z_q kink variables: requirement (2) holds
exactly, (2′) holds (no like/unlike energy at all), sign −1 is stoquastic and therefore ferromagnetic (obstruction
O1), sign +1 is the XY-anisotropic SU(q) chain. Numerics [numerical; c_scan.py, data/c_nu1.txt]: q = 4 at full kink
density (pure 3-flavour label chain) reads c_half(9→12) = 2.10, c_chord 2.24 (expected 2 = c of SU(3)_1).
For internal Z_q this needs q states per site: at d = 4, q ≤ 4 and the chain is candidates/r3_dw_kinkvars4.py,
c = 3 at best (the starting-points thread reads c ≈ 3 for the Δ = 0 anisotropic SU(4) chain). For translation Z_q,
see A2.

**B3 [numerical].** Potts (S_q-symmetric) walls: the transverse term moves φ_j to any colour that keeps the local
kink number. In kink variables: (x, y) → (x′, y′) with x + y ≡ x′ + y′ and the same number of nonzeros. For q = 3 this
coincides with B2 (Z_3 = S_3 kinks are ±1); for q ≥ 4 a short middle domain is *recoloured* among q − 2 colours,
which changes the kink types: only kink number and Σ s mod q survive. So there is no conserved label content and no
SU(q − 1)-type structure.
* Frustrated sign (+), full kink density: every bond's local spectrum has minimum −1 (complete-graph blocks), and the
  ring reaches E₀ = −L exactly for q ≥ 4: frustration-free. On s-rings (all Σ s), q = 4: ground degeneracy 1, 6, 2, 7, 3, 8 for L = 3..8
  (linear in L, gap ∝ L^{−2}-like: a ferromagnet-like multiplet); q = 5: 14, 51, 119, 326 for L = 3..6 (exponential).
  A degenerate label manifold, not a liquid.
* Stoquastic sign (−), full density: unique ground state; q = 4: c_chord 1.32, 1.19, 1.09, 1.00 and
  c_half 1.00, 0.85, 0.68 for L = 6..12, k = 0 gap ×L² ≈ 11.6, 11.2, 10.3 (z ≈ 2, ferromagnet-like);
  q = 5: c_half 0.35, 0.13 (L = 6→8→10), gap 0.135, 0.048, 0.018 (exponential: ordering).
* So for Potts walls the label sector reads c ≲ 1 and falls with q, against q − 2 for the SU(q − 1) count.

**B4 [numerical].** Literal d = 4 Potts bond h = −J Σ_a |aa⟩⟨aa| − (Γ/2)(X⊗1 + 1⊗X) (n ≤ 4 phases): every level of
the N-kink band (N = 2, 3, 4; L = 6) equals −J(L − N) + Γ·(first-order kink model) up to (7–23)·Γ²/J
(check_literal.py, data/check_literal.txt). The ground state is the N = 0 ordered state; kink number is not
protected, so this is a control only.

## C. Walls with internal states [heuristic]

A wall of width w carries at most 4^w internal states, and at fixed order k only R − 1 ≤ 3k sites at a contact are
visible (obstruction O2). Protected internal multiplets need Sym(h): finitely many components (A1) and a G₀ of rank
≤ 3; G₀-multiplets of growing dimension give G₀-symmetric label chains, whose c is not SU(n)-like generically
(spin-S chains: c ≤ 3S/(S+1) < 3 at the Takhtajan–Babujian point, else 0 or 1). Not pursued further.

## D. Requirements per construction

| construction | (1) growing protected labels | (2) exchange at label-diagonal order | (2′) no like preference | (3) no locking | family at d = 4? |
|---|---|---|---|---|---|
| abelian walls, internal Z_q (r3_dw_kinkvars4, shift) | protected (U(1)^{q−1}) but q ≤ d = 4 | yes, exactly (swap = hop) | yes (label-blind) | sign +: yes (SU(q)_1-like) | no: n = 4 fixed, c ≤ 3 |
| abelian walls, translation Z_q (period-q orders) | yes if the order exists | no: passing amplitude depends on |Δs| (A2) | — | — | no (round-2 obstruction) |
| Potts walls (r3_dw_potts_kinks; B3) | no: types recoloured, only kink number | — | — | label sector degenerate or ordered | no (n ≤ 4, and c falls with q even for q > 4) |
| symmetry-protected discrete phases | ≤ 2·3³¹ for every bond (A1) | — | — | — | no |
| walls with zero modes | needs width ~ log₄ n (C) | power-law small (O2) | — | — | not excluded; velocities ~ power of n |

## Files

* `effmodel_kinks.py` — kink bonds (`kink_bond(q, 'potts'|'shift', ...)`), 3-site domain model, exact map check.
* `c_scan.py` — ring ED (numerics/tools SectorQ) in kink variables, entanglement c estimates → `data/c_*.txt`.
* `check_literal.py` — literal d = 4 Potts-wall bond vs first-order kink model → `data/check_literal.txt`.
* `../../candidates/r3_dw_potts_kinks.py` (control), `../../candidates/r3_dw_kinkvars4.py` (d = 4 ceiling, n = 4).
