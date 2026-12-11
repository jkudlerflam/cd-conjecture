# labels_r3/obstruction: what any d = 4 label mechanism must evade

Status: FINAL (2026-12-11). The round-3 adversary had posted no objection to this folder at finishing time. Claude Opus 5.5 for Sal Pace, 2026-12-11. Nothing here has had
human review. Tags: [proved] = argument given here; [numerical] = finite check, script named; [heuristic] = not
controlled; [read] = from a cited source.

## Corrections from adversarial review (applied by the team lead, 2026-12-11; [../adversary/ATTACK.md](../adversary/ATTACK.md) OB0–OB3, and the project audit sweep 7 items 61–62)

This folder went FINAL before the review was posted. The following override the text below.
* **OB0 [broken]: the "gauge-invariant cycle sign test" (§1, §3 *Use*) and evasion 1 as worded.** Label-blind bonds
  that still order antiferromagnetically pass that test on open chains (SU(n) Heisenberg J·P, SU(3) t-J, SU(4) ULS),
  because in-place swaps make the sign gauge (−1)^{inv(a)} label-dependent. The hypothesis under which O1 holds is
  **all off-diagonal moves ≤ 0 in a label-blind gauge** (the polarised problem is stoquastic). *(Second correction, audit ledger item 70: "exchange amplitudes ≤ 0" alone is too weak. A two-leg ladder with leg hops −t and rung hops −t(−1)^x, π flux on non-exchange loops, gives E(1,1,1) < E(2,1,0) < E(3,0,0). Frustrated non-exchange cycles are an evasion.)* "A microscopic sign problem is needed" does not follow, and
  "odd number of fermions / non-stoquastic in every on-site basis" is not the right criterion (n = 2 Heisenberg is
  Marshall-stoquastic and antiferromagnetic).
* **OB1: add an evasion.** Like labels that cannot share a site (Hubbard-type exclusion) order antiferromagnetically
  with no sign problem: the d = 4 Hubbard bond gives E(2,2) = −4.528 < E(4,0) = −3.049. Its cost at growing n is
  objects of size about log₄ n. Do not cite Hubbard under evasion 1.
* **O2a(ii) [unproved]:** "label data no off-diagonal term touches is frozen" has a false proof step (a caterpillar
  word moves by touching only its end sites). The frozen-order conclusion appears to hold but is not proved.
* **OB2 [broken]: evasion 4's "spin-S SU(2) chains have c ≤ 3S/(S+1)".** The SU(2S+1) Sutherland chain is
  SU(2)-invariant with c = 2S. Symmetry alone does not bound c; the bound comes from the contact degree
  (composites C2).
* **OB3:** the contact polynomial has degree ≤ 2s₀·k (≤ 3k at d = 4), not k.

## Summary

The obstruction is a sign statement plus a visibility statement. Labels that the leading dynamics cannot tell apart
are ferromagnetic (or frozen) whenever their exchange is sign-free. Labels that it can tell apart are limited in
number by the range of the leading model.

| # | Statement | Status |
|---|---|---|
| O1 | **Sign obstruction (lattice Eisenberg–Lieb).** In a labelled-configuration basis, suppose that within a class of labels every amplitude and contact energy is label-blind, labels ride along with every move, and all off-diagonal amplitudes are ≤ 0 (up to a label-blind sign gauge). Then in every content sector the ground energy is ≥ the energy with that class polarised (one label only). The Hamiltonian has an exact U(n_c) symmetry. If objects can pass each other (the distinguishable-object problem is irreducible), the unique ground multiplet is fully symmetric, i.e. a **ferromagnet**, and other irreps lie strictly higher. If they cannot pass, all label orders are exactly degenerate (frozen labels). | proved; checked (`checks.py`) |
| O1′ | **Stoquasticity is inherited.** If the microscopic Hamiltonian is stoquastic in an orthonormal basis that contains a basis of the low-energy space, the exact (Feshbach) effective Hamiltonian S(E) is stoquastic for every E below spec(QHQ). So is every truncation of its Brillouin–Wigner series, and Schrieffer–Wolff through order 2. Order-3 Schrieffer–Wolff need not be stoquastic term by term. | proved; checked |
| O2a | **Visibility, word objects (trichotomy).** Let the leading dynamics be a range-R operator on a product basis (R ≤ 3k+1 at order k around a classical face, nogo D1), with objects that are words. (i) A word moved rigidly by one term has length ≤ R−1, so its whole label is visible: ≤ N_H(R−1) such labels (this is nogo D1(b)). (ii) Label data that no off-diagonal term touches (an inert core) is immobile at that order, so those labels are frozen. (iii) Contact energies see only the (R−1)-prefix/suffix, so labels with equal boundary words have Γ = 0 exactly: at most N_H(R−1)² ≤ 4^{2(R−1)} contact classes per length. Words that move by multi-step (caterpillar) processes carry labels as sectors of internal dynamics and are covered only by (iii) and O2b. | proved |
| O2b | **Visibility, general objects (rank/packing).** For any objects that are unentangled with each other at leading order, the like-minus-unlike contact energy is Γ_ab = u_aa + u_bb − u_ab − u_ba = tr[(ρ^s_a − ρ^s_b) ⊗ (ρ^p_a − ρ^p_b) h_c] (ρ^s, ρ^p: reduced states on the last/first R−1 sites). So among n ≥ 3^{2d^{2(R−1)}} labels, min_{a≠b} \|Γ_ab\| ≤ 9‖h_c‖ n^{−1/d^{2(R−1)}} (qualitative: astronomically large n). | proved; identity checked |
| O3 | **Combination: blind dynamics plus contact splitting.** H = H_blind + U_contact, with H_blind stoquastic and label-blind (O1) and U_contact given by boundary data. At first order in U the ferromagnetic multiplet acquires a Cartan anisotropy ∝ Γ_ab. Γ_ab < 0 (like favoured) demixes. Γ_ab > 0 gives an easy-plane ferromagnet, a Luttinger liquid in the label sector with velocity ∼ (J·Γ)^{1/2}, J the blind exchange scale. So the worst label velocity is ≲ (J·9‖h_c‖)^{1/2} n^{−1/(2d^{2(R−1)})}, and it is exactly 0 for word objects beyond the pigeonhole count. Not an exclusion of growing c: a power-law-small-velocity statement. | proved (O1, O2 parts) / heuristic (anisotropy reading; for n = 2 it is the ferro XXZ chain) |

Numerical sanity check of O1 (`checks.py`; two-leg ladder, 4 rungs, 3 objects, 3 labels, 4 random draws of
label-blind amplitudes: leg hops, rung hop (passing), plaquette exchange, three contact types). With bosonic signs,
E(3,0,0) = E(2,1,0) = E(1,1,1) to 10⁻⁶, a ferromagnetic multiplet. With fermionic (Jordan–Wigner) signs,
E(1,1,1) < E(2,1,0) < E(3,0,0) in every draw, e.g. −5.09 < −3.99 < −2.47, the Lieb–Mattis side [numerical].
O3 check (same file; bosonic blind model plus a like-pair contact energy γ): γ = −0.05 gives E(3,0,0) = −5.103 <
E(2,1,0) = −5.038 < E(1,1,1) = −5.006 (demixing), and γ = +0.05 gives the reverse order −4.909 > −4.974 > −5.006
(mixing). The sign of Γ alone decides [numerical].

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
   known cases G-symmetric label chains have c bounded by G-data (spin-S SU(2): c = 3S/(S+1) < 3) [heuristic]. The
   representation-space analogue of O2 is the composites team's contact-degree count
   ([../composites/](../composites/README.md)): an order-k contact between spin-S composites is a polynomial of
   degree ≤ k in S_i·S_j, while the SU(2S+1) swap needs degree 2S.
5. **Non-perturbative or gapless starting points.** O2 needs a finite effective range R. A critical background
   mediates power-law (Casimir/RKKY) interactions, so contact classes are unbounded. O1 and O1′ still hold wherever
   the labelled problem is stoquastic and label-blind.
6. **Position labels** (residues j mod m, round 2) and **domain-type labels** with a constrained (height) structure.
   These are not passive words. Round 2's reach argument covers NN ladders. On a single chain, domains with conserved
   content cannot pass, so their order is frozen (O1, case "cannot pass"). Mixing domain types needs domain
   creation/annihilation, and then the labels are not conserved species [heuristic: such S_q domain gases look like
   Potts/height models, critical only for small q].
7. **Growing object size and order.** This is never excluded. O1–O3 force only s ≥ log_4 n (trivial counting) and,
   in route 2, either a growing order or power-law-small label velocities (O3). These theorems force no growth of
   the order in route 1.
8. **Small but nonzero unlike preference (O3's easy-plane window).** This is not excluded either: c_label can be
   n − 1 with label velocities ∼ (JΓ)^{1/2}. The cost is velocity, which shrinks with n by O2b. Any construction
   here must say how Γ_min scales with n.
9. **Object number not conserved** (objects created or annihilated in label-blind pairs, e.g. ℓ ℓ̄). The setting of
   §1 fixes N. Content-changing processes are outside O1. They also break label protection unless the created pair
   is label-neutral.
10. **Complex amplitudes / general exchange flux θ.** O1 is for real stoquastic H. A passing flux θ ∉ {0, π}
    (anyonic exchange, broken time reversal) is outside O1. Its fermionic end θ = π is evasion 1.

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

*Non-perturbative use of O1.* If S(E) is κ-blind for all E below spec(QHQ), O1 applies to S(E) at each E. The
sector ground energies are the fixed points E = λ_min(S_N(E)), and E ↦ λ_min(S_N(E)) − E is strictly decreasing.
Since λ_min(S_N(E)) ≥ λ_min(S_pol(E)) for every E, the fixed points obey E_N ≥ E_pol. So like labels are weakly
preferred in the exact spectrum, not just at some order.

*Use.* With h_* diagonal (classical face) and V stoquastic in the product basis, the face configurations span P, so
the leading label model is stoquastic. Any route through O1 therefore needs a microscopic sign problem (evasion 1)
or κ-breaking (evasion 2). The sign test is gauge-invariant: an on-site diagonal sign or phase gauge does not change
cycle fluxes.

## 4. O2 [proved]

**O2a (word objects: trichotomy).** Let H = Σ_x h_x, with h_x supported on sites x … x+R−1, act on a product
basis, and let the objects be words separated by background (a looped colour of the face).
(i) *Rigid moves read everything.* A single term that translates a word w (length s, end letters different from the
background) by one site changes both end sites (site p−1 becomes w_1; site p+s−1 becomes background), so s+1 ≤ R. Its
window contains the whole word, so the amplitude may depend on the whole label, and the labels moved this way number
≤ N_H(R−1) (nogo D1(b)).
(ii) *Inert data is frozen.* Let Λ be a set of labels of common length s, and D(Λ) the sites where their words differ.
If no off-diagonal term with a nonzero element on the relevant configurations has a window meeting D(Λ), then the
D(Λ) sites never change, so the objects carrying them never move (translating a word changes the sites where it
differs from its shift, and those include distinguishing sites). In addition, if D(Λ) ⊂ [R−1, s−R], every window
meeting D(Λ) lies inside the object, so H is Λ-blind, and O1 (case "cannot pass") says the labels are exactly
degenerate and frozen.
(iii) *Contacts see boundaries.* The energy of windows meeting two objects at gap g reads only the last R−1−g sites
of the left word and the first R−1−g of the right word. So u_ab, and hence Γ_ab, depends only on the
(R−1)-suffix/prefix, and Γ_ab = 0 whenever a, b have equal (R−1)-prefixes and suffixes. At most N_H(R−1)²
≤ 4^{2(R−1)} contact classes exist per length. ∎
Words moving by multi-step processes through deformed configurations in P (caterpillar motion) are not rigid. Their
labels are sectors of internal dynamics (evasion 3), and only (iii) and O2b constrain them.

**O2b (general objects).** Suppose that at leading order the state of two objects in contact is ψ_ℓ ⊗ ψ_ℓ′
(unentangled), and that the label-dependent pair energy comes from the windows meeting both objects, h_c. At gap g
these act on at most the last R−1−g sites of the left object and the first R−1−g of the right one. Then
u_ℓℓ′ = tr[(ρ^s_ℓ ⊗ ρ^p_ℓ′) h_c], and expanding gives Γ_ab = tr[(ρ^s_a − ρ^s_b) ⊗ (ρ^p_a − ρ^p_b) h_c], so
|Γ_ab| ≤ ‖h_c‖ ‖ρ^s_a − ρ^s_b‖₁ ‖ρ^p_a − ρ^p_b‖₁. The points z_a = (ρ^s_a, ρ^p_a) lie in a product of two trace-norm
unit balls, each of real dimension D² (D = d^{R−1}). A δ-separated set in the max-norm product has at most
(3/δ)^{2D²} points (volume bound, δ ≤ 1). So n > (3/δ)^{2D²} forces a pair with both distances ≤ δ, and

 min_{a≠b} |Γ_ab| ≤ 9 ‖h_c‖ n^{−1/D²} = 9‖h_c‖ n^{−1/d^{2(R−1)}}  (for n ≥ 3^{2D²}, so that δ ≤ 1). ∎

The exponent is tiny (d = 4, R = 4: n^{−1/4096}), so O2b is qualitative. It shows that the like/unlike balance cannot
stay uniform as n → ∞ at fixed order, for any object type. The word version O2a is sharp: Γ = 0 beyond the
pigeonhole count.

## 5. O3 and quantitative reading

*Setting.* H = H_blind + U, where H_blind is stoquastic and label-blind for all n labels (O1 hypotheses) and U is a
label-dependent contact energy obeying O2 (boundary data only). At U = 0 the ground space in each coarse sector is
the fully symmetric U(n) multiplet (O1, passing case) [proved]. At first order in U, the multiplet is split by an
effective Cartan anisotropy whose two-label coefficient is proportional to Γ_ab (pair-correlation weighted)
[proved at first order, elementary: in the symmetric multiplet an object pair carries labels (a, b) with
probability N_a(N_b − δ_ab)/(N(N−1)), so for two labels the first-order energy at fraction x is, to leading order in N,
W[u_aa x² + u_bb (1−x)² + (u_ab + u_ba) x(1−x)], with second derivative 2WΓ_ab]. For n = 2 the label sector is the ferromagnetic XXZ chain with
1 − Δ ∝ Γ/J: Γ < 0 is easy axis (demixing / phase separation), and Γ > 0 is easy plane, a c = 1 Luttinger liquid
with velocity ∝ J(1 − Δ)^{1/2} ∝ (JΓ)^{1/2} [read: standard XXZ; identification of the label sector heuristic].
For n labels, every pair needs Γ_ab > 0, and the slowest label mode has velocity ≲ (J Γ_min)^{1/2}
[heuristic]. With O2b, Γ_min ≤ 9‖h_c‖ n^{−1/d^{2(R−1)}}. For word objects beyond N_H(R−1)² classes per length,
Γ_min = 0 exactly, so some pair stays SU(2)-ferromagnetic at this order. That pair is split only at higher order,
with smaller scales.

*Reading.* At fixed order around a stoquastic starting point, a growing label liquid is not excluded by these
results, but it must live in the easy-plane window. Its slowest label velocity is forced to zero as n grows, at
least as a (very small) power of n in general, and beyond the pigeonhole count for words at fixed order.
For word objects, together with nogo D1 (range R ≤ 3k+1 at order k), Γ_min > 0 needs n ≤ N_H(R−1)² ≤ 4^{6k} per
length, i.e. k ≥ log_4 n / 6 [proved given D1(a)]. This is
consistent with, but does not prove, a velocity-weighted bound A = Σ c_a v_a ≤ C.

## 6. Relation to earlier results

* nogo D1(b) (single-block labels) is O2a(i). O2a(ii, iii), O2b and O1 address the "composite labels escape" caveat
  of D1: composite labels are frozen if inert, ferromagnetic if blind and sign-free, and otherwise distinguished
  only through boundary data.
* Round-1/2 demixing (like residues preferred) is what O1 predicts for sign-free label-blind passing, though
  residue labels are position labels and are not formally covered. The round-2 m = 3 window used unlike-favouring
  contacts (evasion 2) at offset ±1, the only classes NN reach allows.
* Round 1 reported demixing "robust to Jordan–Wigner signs". That does not contradict evasion 1: residue labels
  are not label-blind (like pairs sit at the leg's threshold resonance), so O1 and its fermionic converse do not
  apply. Evasion 1 needs blindness *and* the π exchange flux.
* Multicritical F1/H2 (Fermi-point counting) concern band counts, not label energetics. They are complementary.

## Files

* `checks.py` → `checks.json` (~1 s): O1 ladder test (bosonic vs fermionic signs), O1′ Feshbach / BW / SW-order
  checks, O2b identity.
