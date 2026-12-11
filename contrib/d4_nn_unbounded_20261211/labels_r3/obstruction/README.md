# labels_r3/obstruction: what any d = 4 label mechanism must evade

Status: WIP (v2: proofs written; awaiting adversary). Claude Opus 5.5 for Sal Pace, 2026-12-11. Nothing here has had
human review. Tags: [proved] = argument given here; [numerical] = finite check, script named; [heuristic] = not
controlled; [read] = from a cited source.

## Summary

The obstruction is a sign statement plus a visibility statement. Labels that the leading dynamics cannot tell apart
are ferromagnetic (or frozen) whenever their exchange is sign-free. Labels that it can tell apart are limited in
number by the range of the leading model.

| # | Statement | Status |
|---|---|---|
| O1 | **Sign obstruction (lattice Eisenberg–Lieb).** In a labelled-configuration basis, suppose that within a class of labels every amplitude and contact energy is label-blind, labels ride along with every move, and all off-diagonal amplitudes are ≤ 0 (up to a label-blind sign gauge). Then in every content sector the ground energy is ≥ the energy with that class polarised (one label only). The Hamiltonian has an exact U(n_c) symmetry. If objects can pass each other (the distinguishable-object problem is irreducible), the unique ground multiplet is fully symmetric, i.e. a **ferromagnet**, and other irreps lie strictly higher. If they cannot pass, all label orders are exactly degenerate (frozen labels). | proved; checked (`checks.py`) |
| O1′ | **Stoquasticity is inherited.** If the microscopic Hamiltonian is stoquastic in an orthonormal basis that contains a basis of the low-energy space, the exact (Feshbach) effective Hamiltonian S(E) is stoquastic for every E below spec(QHQ). So is every truncation of its Brillouin–Wigner series, and Schrieffer–Wolff through order 2. Order-3 Schrieffer–Wolff need not be stoquastic term by term. | proved; checked |
| O2a | **Visibility, word objects.** Let the leading dynamics be a range-R operator on a product basis (R ≤ 3k+1 at order k around a classical face, nogo D1). Take objects that are words whose label data (inert core) lies ≥ R−1 sites from both ends and is touched by no off-diagonal term. Then labels of equal length with equal (R−1)-prefix and (R−1)-suffix are **exactly label-blind** at that order: same contacts with everything, same move amplitudes, no transfer amplitude. Hence ≤ N_H(R−1)² ≤ 4^{2(R−1)} pairwise-distinguishable classes per object length. | proved |
| O2b | **Visibility, general objects (rank/packing).** For any objects that are unentangled with each other at leading order, the like-minus-unlike contact energy is Γ_ab = u_aa + u_bb − u_ab − u_ba = tr[(ρ^s_a − ρ^s_b) ⊗ (ρ^p_a − ρ^p_b) h_c] (ρ^s, ρ^p: reduced states on the last/first R−1 sites). So among n labels, min_{a≠b} \|Γ_ab\| ≤ 9‖h_c‖ n^{−1/d^{2(R−1)}}. | proved; identity checked |
| O3 | **Combination.** Around a classical face, with a stoquastic perturbation and inert-core word labels, labels that mix pairwise (not ferromagnetic, not frozen) at order k number ≤ 4^{6k} per object length. A growing mixing label set therefore needs **either a sign problem in the exchange loops or a growing order** k ≥ log_4 n / 6, with label-distinguishing scales O(ε^k) = n^{−log(1/ε)/(6 log 4)}. | proved (counting) / heuristic (scale reading) |

Numerical sanity check of O1 (`checks.py`; two-leg ladder, 4 rungs, 3 objects, 3 labels, 4 random draws of
label-blind amplitudes: leg hops, rung hop (passing), plaquette exchange, three contact types). With bosonic signs,
E(3,0,0) = E(2,1,0) = E(1,1,1) to 10⁻⁶, a ferromagnetic multiplet. With fermionic (Jordan–Wigner) signs,
E(1,1,1) < E(2,1,0) < E(3,0,0) in every draw, e.g. −5.09 < −3.99 < −2.47, the Lieb–Mattis side [numerical].

### Evasion list (what the theorems do NOT cover; ordered by promise)

1. **Fermionic exchange (non-stoquastic passing loops) with label-blind amplitudes.** This is the Lieb–Mattis /
   Sutherland / SU(n)-Hubbard route. Label-blindness is then *harmless*: the U(n) symmetry is still exact, and the
   most mixed irreps are lowest (check above), so c_label = n − 1 if the labels form a liquid. O2 is irrelevant here,
   because labels may be completely invisible. Gauge-invariant requirement: every configuration-space cycle that
   exchanges two objects carries flux π relative to non-exchanging cycles, for every passing route. By O1′ the bond
   must be non-stoquastic in every on-site product basis containing the label configurations. Composites of j
   microscopic fermions have mutual exchange sign (−1)^{jj′}, so the objects must contain an **odd** number of
   microscopic fermions. A d = 4 chain can host them locally, e.g. a Hubbard-type {0, ↑, ↓, ↑↓} site encoding is
   local at NN. Nothing here excludes this route. Its open costs are protection and the passing mechanism:
   *[heuristic]* if objects are bound words of mobile letters that pass letter by letter, letter-level passing
   inside a word scrambles the label. The passing channel must therefore tell intra-object from inter-object
   passing, and at d = 4 there are no spare states for markers.
2. **Unlike-favouring contacts with pairwise-distinct contact classes** (stoquastic but not label-blind). Allowed by
   O1 and capped by O2: the number of contact classes, hence R and the order k, must grow with n. The scale that keeps
   the worst pair miscible is ≤ 9‖h_c‖ n^{−1/d^{2(R−1)}} (O2b), and exactly 0 for word objects beyond the pigeonhole
   count (O2a).
3. **Labels whose amplitudes depend on the core** (non-inert cores: label-dependent internal dynamics, mass or
   shape). O2a does not apply. O2b still bounds the like/unlike contact balance. O1 applies to any coarser class on
   which the dynamics is blind.
4. **Labels protected by an exact on-site symmetry G ⊂ U(4)** (multiplets of composites). Exchange is then a
   G-invariant operator, not a permutation, so O1 and O2 do not apply as stated. G has rank ≤ 3 and dim ≤ 15. In
   known cases G-symmetric label chains have c bounded by G-data (spin-S SU(2): c = 3S/(S+1) < 3) [heuristic].
5. **Non-perturbative or gapless starting points.** O2 needs a finite effective range R. A critical background
   mediates power-law (Casimir/RKKY) interactions, so contact classes are unbounded. O1 and O1′ still hold wherever
   the labelled problem is stoquastic and label-blind.
6. **Position labels** (residues j mod m, round 2) and **domain-type labels** with a constrained (height) structure.
   These are not passive words. Round 2's reach argument covers NN ladders. On a single chain, domains with conserved
   content cannot pass, so their order is frozen (O1, case "cannot pass"). Mixing domain types needs domain
   creation/annihilation, and then the labels are not conserved species [heuristic: such S_q domain gases look like
   Potts/height models, critical only for small q].
7. **Growing object size and order.** This is never excluded. O1–O3 force only s ≥ log_4 n (trivial counting) and,
   in route 2, k ≥ log_4 n / 6. These theorems force no growth of the order in route 1.

## 1. Setting and definitions

*Labelled configuration space.* A Hilbert space ℋ with orthonormal basis {|g, a⟩}: g runs over unlabelled
configurations of N objects, the objects of each g are listed in a canonical order (e.g. by position, then leg), and
a ∈ [n]^N assigns a label to each object. The refined content N_ℓ(a) = #{i : a_i = ℓ}. ℋ is the low-energy space of
some degenerate starting point (or an exactly invariant sector), and H is the operator whose spectrum we study: a
truncated effective Hamiltonian, Feshbach's S(E), or the exact Hamiltonian on an invariant sector.

*Moves.* H = Σ_{g,a} E(g, a)|g,a⟩⟨g,a| + Σ_{m∈ℳ} Σ_a t_m(a) |g′_m, a∘π_m^{−1}⟩⟨g_m, a|, where each move m takes g_m to
g′_m (≠ g_m) with an object bijection π_m. *Labels ride along.* Two different moves may have the same endpoints,
e.g. passing vs reflection.

*Classes.* κ : [n] → B. H is *κ-blind* if t_m(a) and E(g, a) − Σ_i ε(a_i) depend on a only through κ∘a, for some
one-body label energies ε. One-body terms are constant on refined content sectors.

*Stoquastic.* t_m(a) ≤ 0 for all m, a, possibly after a sign gauge |g,a⟩ → s(g, κ∘a)|g,a⟩. Gauge-invariant form for
a real H: every cycle of nonzero off-diagonal matrix elements has Π(−H_ij) > 0.

## 2. O1 [proved]

**Theorem O1.** Let H be κ-blind and stoquastic. Fix a refined content (N_ℓ) and pick representatives ℓ*_c ∈ κ^{−1}(c).
Let (N̄_ℓ) be the polarised content, in which all M_c = Σ_{ℓ∈κ^{−1}(c)} N_ℓ objects of class c carry ℓ*_c. Then

 E_0(N) − Σ_ℓ N_ℓ ε(ℓ) ≥ E_0(N̄) − Σ_ℓ N̄_ℓ ε(ℓ).

*Proof.* Write H′ = H − one-body. For ψ in the refined sector set χ(g, b) = (Σ_{a: κ∘a = b} |ψ(g,a)|²)^{1/2}. This is a
vector on the coarse space {|g, b⟩} with ‖χ‖ = ‖ψ‖, and the coarse space is identified with the polarised sector by
b ↦ ℓ*∘b. Each move m maps the fibre over (g_m, b) injectively into the fibre over (g′_m, b∘π_m^{−1}), with the same
amplitude t_m(b) ≤ 0. By Cauchy–Schwarz, Σ_{a in fibre} |ψ(g′, aπ^{−1})| |ψ(g, a)| ≤ χ(g′, bπ^{−1}) χ(g, b). Hence

 ⟨ψ|H′|ψ⟩ ≥ Σ E′(g,b) χ(g,b)² + Σ_m Σ_b t_m(b) χ(g′,bπ^{−1}) χ(g,b) = ⟨χ|H̄′|χ⟩,

where H̄′ is exactly H′ restricted to the polarised sector. Moves with equal endpoints add there, which is how they
act on identical labels. Minimise over ψ. ∎

**Symmetry and ferromagnetism.** For fixed (g, b), the fibre is ⊗_c (C^{n_c})^{⊗M_c}. Moves act on it as permutation
operators times t_m(b), and they map class-c objects to class-c objects. Hence H commutes with ∏_c u_c^{⊗M_c},
u_c ∈ U(n_c): this U(n_c) symmetry is exact. By Schur–Weyl duality, the lowest energy in the U(n_c)-irrep λ equals the
lowest energy of the *distinguishable-object* Hamiltonian H_dist (all labels distinct) in the S_{M_c}-isotypic
component λ. H_dist is stoquastic. If it is irreducible (objects can be brought into every order, i.e. they pass),
Perron–Frobenius gives a unique, positive ground state. A relabelling of objects commutes with H_dist and maps
positive vectors to positive vectors, so the ground state is relabelling-invariant. It therefore lies in the trivial
S_M component, i.e. the fully symmetric U(n_c) irrep, and every other irrep lies strictly higher. If H_dist is
reducible because objects can never pass, every label order is a separate invariant sector with identical spectrum
(labels ride passively), so the labels are frozen and exactly degenerate. ∎ This is the lattice version of
Eisenberg–Lieb (Phys. Rev. Lett. 89, 220403 (2002)) [read/recalled]: spin-independent bosons are polarised.

*Reading.* Within a blind class there is never an antiferromagnetic (SU(n)_1-type) or multicomponent-Luttinger
label liquid. The ground state is either a ferromagnetic multiplet, whose label excitations are type-B,
quadratically dispersing magnons [heuristic identification], or frozen. A κ-breaking perturbation of size δ decides
between demixing (like favoured) and mixing (which needs u_ab < u_aa, i.e. distinct classes) only at scale δ.
*Caution for numerics:* a ferromagnetic multiplet has logarithmic Dicke-state entanglement that can mimic c > 0 in
entropy fits.

## 3. O1′ [proved]

Let H be real symmetric with off-diagonal entries ≤ 0 in an orthonormal basis 𝔅. Let P be spanned by a subset of 𝔅,
Q by the rest, and E < λ_min(QHQ). Then QHQ − E is a positive-definite symmetric Z-matrix, i.e. a nonsingular
M-matrix, so (QHQ − E)^{−1} ≥ 0 entrywise. Since PHQ ≤ 0 entrywise,

 S(E) = PHP − PHQ (QHQ − E)^{−1} QHP

has off-diagonal entries ≤ those of PHP ≤ 0. Every eigenvalue of H below λ_min(QHQ) is a fixed point E ∈ spec S(E).
When the diagonal of QHQ − E is positive, expand (QHQ − E)^{−1} = Σ_j (D^{−1}W)^j D^{−1}, with D the diagonal part and
W ≥ 0 the negated off-diagonal part. Every term is entrywise non-negative, so each Brillouin–Wigner truncation is
stoquastic. Second-order SW, −PV Q(H_0 − E_0)^{−1}Q V P + PVP, is stoquastic by the same sign count. Third-order SW
contains +½ PV R² V PVP and diagonal QVQ insertions of either sign. `checks.py` finds off-diagonal entries up to
+0.90 in random stoquastic instances (10 states, 4 degenerate), so it is not stoquastic term by term. The exact
low-energy problem, which S(E) represents, is stoquastic. ∎

*Use.* With h_* diagonal (classical face) and V stoquastic in the product basis, the face configurations span P, so
the leading label model is stoquastic. Any route through O1 therefore needs a microscopic sign problem (evasion 1)
or κ-breaking (evasion 2). The sign test is gauge-invariant: an on-site diagonal sign or phase gauge does not change
cycle fluxes.

## 4. O2 [proved]

**O2a (inert cores).** Let H = Σ_x h_x, with h_x supported on sites x … x+R−1, act on a product basis. Consider
objects that are words w_ℓ of length s, separated by background, and let Λ be a set of labels with common length s,
common (R−1)-prefix and common (R−1)-suffix. The distinguishing sites D(Λ) = {i : w_ℓ(i) not constant on Λ} then
lie in [R−1, s−R]. Assume *inertness*: no h_x with a nonzero off-diagonal element on the relevant configurations has a
window meeting D(Λ). Then:
(i) every window meeting D(Λ) lies inside the object, since it reaches at most R−1 sites from a distinguishing site.
Its (diagonal) energy is part of the one-body ε(ℓ).
(ii) every other window reads only non-distinguishing sites. So contacts with anything (other objects, background,
at any gap) and every move amplitude are identical for all ℓ ∈ Λ. H is Λ-blind, and O1 applies to Λ.
(iii) a transfer |w_ℓ w_ℓ′⟩ → |w_ℓ′ w_ℓ⟩ (ℓ ≠ ℓ′ ∈ Λ) changes distinguishing sites, so it has zero amplitude in H.
Counting: the classes are (s, prefix, suffix), at most N_H(R−1)² ≤ 4^{2(R−1)} per length. ∎
Inertness is natural when the label is "written" in a part of the object that the leading dynamics does not
touch, e.g. objects that move by changing their ends only. Without it the label is a sector of internal dynamics
(evasion 3).

**O2b (general objects).** Suppose that at leading order the state of two objects in contact is ψ_ℓ ⊗ ψ_ℓ′
(unentangled), and that the label-dependent pair energy comes from the windows meeting both objects, h_c. At gap g
these act on at most the last R−1−g sites of the left object and the first R−1−g of the right one. Then
u_ℓℓ′ = tr[(ρ^s_ℓ ⊗ ρ^p_ℓ′) h_c], and expanding gives Γ_ab = tr[(ρ^s_a − ρ^s_b) ⊗ (ρ^p_a − ρ^p_b) h_c], so
|Γ_ab| ≤ ‖h_c‖ ‖ρ^s_a − ρ^s_b‖₁ ‖ρ^p_a − ρ^p_b‖₁. The points z_a = (ρ^s_a, ρ^p_a) lie in a product of two trace-norm
unit balls, each of real dimension D² (D = d^{R−1}). A δ-separated set in the max-norm product has at most
(3/δ)^{2D²} points (volume bound, δ ≤ 1). So n > (3/δ)^{2D²} forces a pair with both distances ≤ δ, and

 min_{a≠b} |Γ_ab| ≤ 9 ‖h_c‖ n^{−1/D²} = 9‖h_c‖ n^{−1/d^{2(R−1)}}. ∎

The exponent is tiny (d = 4, R = 4: n^{−1/4096}), so O2b is qualitative. It shows that the like/unlike balance cannot
stay uniform as n → ∞ at fixed order, for any object type. The word version O2a is sharp: Γ = 0 beyond the
pigeonhole count.

## 5. O3 and quantitative reading

Hypotheses: (i) the label model is the order-k effective model around a classical d = 4 face (range R ≤ 3k+1,
nogo D1, which needs the linked-cluster form, i.e. SW, so take k ≤ 2 for an unconditional stoquastic statement, or
Feshbach S(E) with its locality assumed); (ii) V is stoquastic in the product basis; (iii) labels are inert-core
words. Then labels in a common O2a class are blind (O2a), hence ferromagnetic or frozen (O1). A family with n
pairwise-mixing labels of one length needs n ≤ N_H(R−1)² ≤ 4^{6k}, i.e. k ≥ log_4 n / 6 [proved for k ≤ 2 as
stated; for general k given SW locality and stoquasticity of the order-k model]. Reading [heuristic]: the
label-distinguishing data then enter at order ε^k, so the miscibility and exchange scales are ≤ ε^{log_4 n/6} =
n^{−log(1/ε)/(6 log 4)}, a power of n. This is the scaling of nogo D1(b), now extended to composite objects of any
size, but only for stoquastic dynamics.

## 6. Relation to earlier results

* nogo D1(b) (single-block labels) is essentially the case s ≤ 2(R−1) of O2a. O2a with O1 removes the
  "composite labels escape" caveat, at the price of the stoquastic and inertness hypotheses.
* Round-1/2 demixing (like residues preferred) is what O1 predicts for sign-free label-blind passing, though
  residue labels are position labels and are not formally covered. The round-2 m = 3 window used unlike-favouring
  contacts (evasion 2) at offset ±1, the only classes NN reach allows.
* Multicritical F1/H2 (Fermi-point counting) concern band counts, not label energetics. They are complementary.

## Files

* `checks.py` → `checks.json` (~1 s): O1 ladder test (bosonic vs fermionic signs), O1′ Feshbach / BW / SW-order
  checks, O2b identity.
