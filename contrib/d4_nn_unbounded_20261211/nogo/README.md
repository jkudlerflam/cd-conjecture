# nogo: classical d=4 NN starting points and no-go results for well-defined classes

Status: FINAL (Claude Opus 5.5, 2026-12-11, for Sal Pace). Claims tagged [proved] / [numerical] / [heuristic] /
[read]. Nothing has had human review. Microscopic d = 4 everywhere (one 4-state site, no markers or vacancies).

## Verdict

No construction lead was found; no classical d = 4 face carries a growing label set.

| # | Statement | Status |
|---|---|---|
| A1 | Ground manifolds of diagonal d = 4 NN bonds = closed walks in a "cycle-union" subgraph H of the looped K4: 27007 faces, 1247 up to S4, 1236 of them exponentially degenerate. Valid on rings with tr A_H^L > 0. | proved + exhaustive check (adversary reproduced counts) |
| A2 | Run lengths carry no finite label (unlooped colour: length 1; looped: free). Elementary particle alphabet ≤ 2^{|U|}−1 ≤ 7, attained only by the increasing-word face. Every other finite datum is a colour sequence and every unbounded datum is a position or a bulk liquid. | proved |
| A3 | Generic NN perturbations interconvert species at first order. Species protected by a uniform U(1)^k freeze their order at first order (exponential fragmentation), which partly lifts at second order. Z_N and staggered laws not surveyed (staggered pair-flip: unbounded protected strings with conserved order). | numerical, L = 6, 8 |
| B | Quadratic fermions with 2m Majoranas per site, NN: c = N/4 ≤ rank(B)/2 ≤ m ≤ log2 d; at d = 4, c ≤ 2, sharp. | proved + numerical check |
| C | Every d = 4 class with a proved velocity-weighted bound already has bounded c. The U(1) qubit proof (Bethe) does not transfer: U(1) d = 4 bonds form a 39-dim normalised family, U(1)² a 31-dim one. Precise statement of what compactness + a velocity bound imply. | proved (C1, C3) / heuristic (C2) |
| D | At fixed perturbative order k around a classical h_*, the effective model is a range ≤ 3k+1 chain on the face, so it resolves ≤ N_H(3k+1) ~ ρ^{3k+1} label species. Growing single-block labels need growing order, with power-law-small label velocities. Not a bound on c; composite (fragmentation) labels escape it but have frozen order. | (a) proved given linked clusters / (b),(c) heuristic |

## A. Classical (diagonal) d = 4 nearest-neighbour bonds

Bond h = Σ_{a,b} E(a,b)|ab⟩⟨ab| on C^4 ⊗ C^4, 16 arbitrary reals (fields absorbed, no reflection symmetry assumed).
Ring energy = Σ_i E(s_i, s_{i+1}) = weight of the closed walk s_1 → … → s_L → s_1 in the complete digraph K4° with
loops.

**Theorem A1 (faces) [proved; exhaustive check].** Let λ be the minimum mean weight of a cycle of K4°, and G(E) the
*critical graph*: the edges that lie on some minimum-mean simple cycle.
1. Every directed cycle (and every closed walk) inside G(E) has mean weight exactly λ.
2. On a ring of length L with tr A_G^L > 0, the ground configurations are exactly the closed walks of length L in
   G(E), with energy Lλ. (If tr A_G^L = 0 the ring is frustrated, its ground energy exceeds Lλ and this
   description does not apply; e.g. a single 2-cycle with L odd.)
3. The possible critical graphs are exactly the nonempty *cycle-union* subgraphs H of K4° (every edge of H lies on a
   directed cycle of H). Each is realised by the witness bond E = 1 − 1_H. Distinct H give distinct sets of tight
   cycles, so these are the faces of the cycle polytope (whole graph = zero bond).
4. There are **27007** faces, **1247** up to S4 relabelling (782 if spatial reflection, which reverses edges, is
   also used). **1236** of the 1247 classes have exponential degeneracy (ρ(A_H) > 1); the 11 others are disjoint
   unions of simple cycles (bounded degeneracy). Entropy ranges over 184 distinct values up to log 4.

Proof. Karp/LP duality: λ = max{μ : ∃p, E(a,b) + p(a) − p(b) ≥ μ ∀(a,b)}; fix an optimal potential p and the
reduced weight r(a,b) = E(a,b) + p(a) − p(b) − λ ≥ 0. Along a minimum-mean cycle the r's sum to 0, so each vanishes;
hence every critical edge has r = 0 and every cycle of G has total r = 0, i.e. mean λ (1). A ring configuration has
energy Lλ + Σ r ≥ Lλ, with equality iff it uses only r = 0 edges; a closed walk of r = 0 edges decomposes into
simple cycles of r = 0 edges, which are minimum-mean, so all its edges are critical (2). For (3): a critical graph
is a union of cycles by definition; conversely for E = 1 − 1_H, λ = 0 and the 0-weight cycles are exactly the
cycles of H, whose union is H. ∎ Exhaustive certificate: `faces4.py` enumerates the 2^16 edge sets, finds the
27007 cycle-union graphs, checks every class's witness by brute force over all 4^L ring configurations for
L = 2..9 (ground count = tr A_H^L, and ground energy > 0 exactly when tr A_H^L = 0), and checks 300 random integer
bonds (critical graph from simple-cycle means vs brute-force ground states at L = 8). Zero mismatches. The adversary
reproduced the counts independently (adversary/faces_count.py: 27007, 1247 by Burnside, 184 growth rates).

**Theorem A2 (labels on classical faces) [proved].** Fix a face H. Call a colour *looped* if (a,a) ∈ H (set Λ) and
*unlooped* otherwise (set U).
1. *Run lengths.* In every ground configuration a maximal run of an unlooped colour has length exactly 1, and a run
   of a looped colour can be given any length ≥ 1 independently of the rest. So at d = 4 NN a run length carries
   **no finite label at all** (range-3 qubits allowed two values, {1,2}); every finite datum is a colour sequence,
   every unbounded datum is a position.
2. *Particles.* If H[U] (the subgraph on unlooped colours) is acyclic, then Λ ≠ ∅ and every ground configuration is
   an alternating sequence of looped runs (background domains, positions only) and *particles*: maximal U-words,
   which are directed paths of the DAG H[U] entered from Λ and left into Λ. A path in a DAG is fixed by its vertex
   set (topological order), so the particle alphabet has at most 2^{|U|} − 1 ≤ 7 species. The bound 7 is attained
   by exactly one class, the **increasing-word face** H_inc = {00} ∪ {0→x, x→0 : x = 1,2,3} ∪ {1→2, 1→3, 2→3}
   (ground states: between zeros, nonzero letters strictly increase; species 1,2,3,12,13,23,123; ρ = 2.6297).
   Species counts over all 738 acyclic-U classes: 0:101, 1:324, 2:149, 3:140, 4:13, 5:7, 6:3, 7:1.
3. *Loopless phases.* If H[U] contains a cycle (509 classes), the U-words are unbounded; they contain domains of a
   loopless periodic pattern (a 2-, 3- or 4-cycle of H[U]) whose lengths are again positions; if moreover
   ρ(H[U]) > 1 the U-words form a liquid with extensive entropy (internal states ~ρ_U^ℓ for a word of length ℓ),
   i.e. bulk degrees of freedom, not a finite label.

Consequence. **No classical d = 4 NN face carries a growing set of elementary labels**: there are finitely many
faces, the elementary label alphabet (particle species) is at most 7, and at most one finite value per colour is
carried by a run. The only classical "growing label sets" are composite words: on any face with ρ > 1 the H-words of
length ℓ (about ρ^ℓ of them) are exactly degenerate. Whether such composite labels are *protected* and *mobile* is a
perturbative question, examined next. Proof of 1–3: a run of colour a uses the edge (a,a) between its sites and
leaves the boundary edges unchanged when its length changes; the DAG statement is elementary; the bound 7 and the
counts are from `faces4.py` (field `n_species`). ∎

**A3. First- and second-order dynamics on the faces [numerical, small rings; `sectors4.py`, `summary.py`].**
Perturbation V = Σ v_{i,i+1}, v a two-site operator (one-site terms included). First order P V P connects ground
configurations differing on one adjacent pair; second order (generic coefficients, arbitrary intermediate state)
connects configurations differing inside a 4-site window by a composition of two allowed pair replacements on
linked pairs. Classes of V: generic, and every diagonal abelian conservation law v ↔ q(s_i)+q(s_{i+1}), q ∈ Z^4.
A law is the set of allowed replacements (a,b)→(a',b'); there are **exactly 83 non-trivial uniform laws** (stable for
|q| ≤ 3, 6, 9; count confirmed by the adversary), and they include every uniform U(1)^k, since several charges act
like one generic combination. **Not covered** (adversary N2): Z_N laws (175 further sets for N ≤ 12) and
sublattice-staggered laws q(a) − q(b) (83 sets). The generic staggered law is the d = 4 pair-flip class
(aa → cc), whose first-order Krylov sectors on the zero-bond face are exponentially many and mostly not frozen, with
a conserved irreducible string of unbounded length: an unbounded *protected but order-conserved* composite label set
at first order. Krylov sectors were counted for all 1246 classes (zero bond omitted) × 84 classes of V (83 laws +
generic) at L = 6, 8 (order 1)
and L = 6 (order 2). Findings:

* Generic V: 1081 of 1246 classes are a single sector at first order (L = 6), 1185 at second order. Most
  multi-sector cases at order 2 are faces whose graph has several strongly connected components (distinct phases,
  e.g. an isolated uniform state 3333…, which no local move reaches); 22 classes have more sectors than SCCs at
  L = 6, order 2, with 2–5 sectors each: 6 have ρ = 1 (translated copies of a rigid crystal) and 16 have ρ ≤ 2,
  mostly loopless (sublattice/period invariants that a 4-site window cannot change on L = 6). None shows a growing
  number of sectors from labels. **Without a symmetry, no species label survives first
  order**: on every face with particles, a one-site term converts 0x0 ↔ 0y0 whenever both are ground.
* With a conservation law, species can be protected, but then the label *order* fragments the dynamics. On the
  increasing-word face H_inc (7 species) and on the 3-species blockade {00, 0↔1, 0↔2, 0↔3} (ρ = 2.30), the laws that
  give the three nonzero colours distinct charges produce exponentially many first-order sectors, mostly frozen
  (H_inc, q = (−3,−2,−1,1): 69 sectors / 52 frozen at L = 6, 271 / 227 at L = 8; blockade, q = (−3,−2,−1,0): 64/55
  and 183/163). Second order merges a large part (H_inc: 24/12; blockade 13/3 at L = 6), as on the range-3 ANNNI
  face. Over all (face, law) pairs with ≥ 10 first-order sectors at L = 6 (92846 pairs), 42948 lose at least half of
  their sectors at second order and 11681 are unchanged.

Reading [heuristic]: classical d = 4 starting points reproduce the range-3 picture with a slightly larger alphabet
(≤ 7 elementary species instead of 2 domain-length values). Labels are either unprotected (generic V) or protected
by a conserved charge, and then their order is frozen at first order and released at higher order (the U = ∞
Hubbard situation of NN.md requirement 2). Since a d = 4 site has rank-3 Cartan, at most 3 independent species
numbers are protected by a uniform U(1)^k; any further protected structure we found is fragmentation with conserved
order (e.g. the staggered pair-flip class, adversary N2), i.e. labels that are protected but not exchanged.

## B. Free fermions at d = 4

**Theorem B (quadratic fermions, any d = 2^m, in particular d = 4) [proved; numerical check].** Let a
translation-invariant chain carry 2m Majorana operators per site and a nearest-neighbour quadratic Hamiltonian
H = (i/4) Σ_j [γ_j^T A γ_j + 2 γ_j^T B γ_{j+1}], A real antisymmetric, B real, both 2m×2m (pairing allowed; no
number conservation assumed). Hypothesis (IR): the ground state is critical with finitely many Fermi points and
every band crossing zero does so with nonzero slope; c is the Virasoro central charge of the resulting free
Majorana theory. Then

  **c = N/4 ≤ rank(B)/2 ≤ m**,   N = number of zero crossings of the Bloch eigenvalue branches on (−π, π].

At d = 4 (m = 2): **c ≤ 2**, attained by two decoupled XX chains (c = 2 from the entanglement slope in `ff4.py`).

Proof. Bloch matrix h(k) = i(A + Be^{ik} − B^T e^{−ik}) is Hermitian, analytic in k, with spec h(−k) = −spec h(k). By
Rellich's theorem its eigenvalues are analytic branches λ_j(k) and det h(k) = Π_j λ_j(k); a branch crossing zero with
nonzero slope contributes a simple zero, so N ≤ (number of zeros of det h on the circle, with multiplicity). Each
crossing is one chiral Majorana–Weyl fermion (c = 1/2 of one chirality), and lattice doubling (Nielsen–Ninomiya)
balances the chiralities, so c_L = c_R = N/4. Put z = e^{ik}: det(A + zB − z^{−1}B^T) is multilinear in columns;
a term taking p columns from zB and q from −z^{−1}B^T carries z^{p−q} and vanishes unless p, q ≤ r = rank B
(more than r columns from a rank-r matrix are dependent). So P(z) = z^r det(…) is a polynomial of degree ≤ 2r. If
P ≡ 0 there is a flat zero band (excluded by the IR hypothesis); otherwise it has ≤ 2r roots on |z| = 1. Hence
N ≤ 2r. Finally, 2m Majoranas per site need local dimension ≥ 2^m (the CAR algebra of mL modes acts faithfully only
on dimension ≥ 2^{mL} ≤ d^L), so m ≤ log2 d. ∎

So at nearest neighbour **every quasi-free chain obeys c ≤ log2 d**; this generalises §9.134 (m = 1, c ≤ 1) and is
the free-fermion counterpart of A ≤ 2M (§9.71). Covered spin chains: any d = 4 bond that becomes such a quadratic
form under a Jordan–Wigner map ordering the two modes of each site (bond acts on two sites, so the JW strings stay
inside the bond), and its conjugates by on-site unitaries u⊗u. Not covered: hidden free fermions (non-local maps
other than JW), parafermions, interacting perturbations.
Check (`ff4.py`): for 900 random bonds (m = 1, 2, 3, random rank of B) the Laurent exponents of det lie in
[−rank B, rank B] and N ≤ (zeros of P) ≤ 2 rank B; random m = 2 bonds give N ∈ {0, 4} (c ∈ {0, 1}), entanglement
slope of a random gapless one 1.004 vs N/4 = 1; two XX chains N = 8, entanglement c = 2.000. [numerical]

## C. Velocity-weighted bound at d = 4

What is proved at d = 4 [read from REPORT §9.71, §9.207 (C201)]: A = Σ_a c_a v_a ≤ C·M holds on (i) the quasi-free
class with 2 modes per site (A ≤ 2M); (ii) the C201 exchange class with site space H0 ⊕ H1 of dimensions (1,3),
(2,2), (3,1) (A ≤ 2M at V = 0, constant 1682 for 0 ≤ V/2t ≤ 1); (iii) decoupled stacks of two U(1) qubit chains
(constant ≤ K_max log2 d); (iv) the critical Q = 4 ferromagnetic Potts chain (L(Le0 − E_L) ≤ 560.7 M).

**Observation C1 [proved for (i); read/recalled for (ii)–(iv)].** In each of (i)–(iv) c is already bounded
directly: c ≤ 2 by Theorem B; in (ii) the internal register enters only as a boundary twist (C201 Theorem B), leaving
one XXZ-type sector, c ≤ 1; in (iii) each U(1) qubit chain is a twisted XXZ chain in a field, c ≤ 1 from its Bethe
solution [recalled], so c ≤ 2; Q = 4 Potts has c = 1. So no d = 4 class with a proved
velocity-weighted bound is one in which c could a priori grow; the bound has not been tested where it would matter.

**Observation C2 [heuristic, with a count].** The §9.207 proof does not extend to U(1) d = 4 bonds by the same method:
every U(1) NN qubit bond is a twisted XXZ chain (Bethe integrable), while the U(1)-symmetric d = 4 bonds with charge
q = (0,1,2,3) form a 39-dimensional normalised family (commutant of q⊗1 + 1⊗q: blocks 1,2,3,4,3,2,1, real dim 44;
minus constant and 3 diagonal telescoping terms, minus scale; 37 after also removing the on-site diagonal-phase
gauge u⊗u, adversary N4), whose integrable points have measure zero. With
U(1)×U(1) (two qubits per site, q = (0,1,0,1), (0,0,1,1), blocks of total charge (Q1,Q2) of sizes 1,2,1,2,4,2,1,2,1)
the commutant has real dimension 36, normalised dimension 31 (30 modulo the diagonal-phase gauge). No extension was attempted.

**What a velocity bound would give (Proposition C3) [proved given the hypotheses].** Hypotheses: (H1) h_n ∈ K_4
(normalised so M(h_n) = 1; with M ≤ 1 the limit could be the zero bond, adversary N4) with c(h_n) → ∞; (H2) A(h_n) ≤ C for all n (the velocity-weighted bound in some class
containing the family). Then (a) a subsequence converges to some h_* ∈ K_4 (compactness, COMPACTNESS.md); (b) the
central-charge-weighted mean velocity v̄_n = A_n/c_n ≤ C/c_n → 0, and by Markov at least half of c_n sits in sectors
with v_a ≤ 2C/c_n. Not implied without further hypotheses: that h_* itself has a degenerate or gapless ground space,
or that its low-energy physics controls that of h_n. That step needs (H3) a continuity statement, e.g. that a
bond with a unique gapped ground state (or with a stable CFT and nonzero velocities) has a neighbourhood with
bounded c; under (H3), h_* must be "singular" (degenerate ground space, possibly extensive, or zero velocity) and
the family is described by degenerate perturbation theory on h_*'s ground space. If h_* is diagonal, that ground
space is one of the faces of Theorem A1, and section D applies.

## D. Fixed-order perturbation theory about a classical face

Setting. h_n = h_* + ε_n V_n with h_* diagonal (face H), V_n NN in a compact set, ε_n → 0, on rings with
tr A_H^L > 0. Order-k Schrieffer–Wolff / Kato effective Hamiltonian on the ground space P = span X_H(L):
H_eff^{(k)} = Σ_{ℓ≤k} ε^ℓ (P V R V … R V P + lower corrections), R the reduced resolvent of the diagonal h_*.

**Proposition D1 [proved given the standard linked-cluster form of Schrieffer–Wolff; elementary].** (a) H_eff^{(k)} is a translation-invariant operator on span X_H of range ≤ 3k+1. Reason:
by the linked-cluster property of Schrieffer–Wolff (Bravyi–DiVincenzo–Loss) only connected products survive; because
h_* is diagonal NN, two V-terms are connected if their supports overlap or are separated by one bond (the energy
denominator is non-additive across that bond), so k NN terms span ≤ 3k−1 sites, and the denominators read one more
site on each side. Blocking 3k+1 sites, it is a NN chain on an alphabet of at most N_H(3k+1) ≤ 4^{3k+1} letters
(N_H(ℓ) = number of H-words of length ℓ). (b) [heuristic; corrected after adversary N3] Hence a label that is a *single block* of the order-k model, i.e. a
local degree of freedom it can distinguish and move, lives in an alphabet of size ≤ N_H(3k+1) ~ ρ_H^{3k+1}. A label mechanism needing N distinct exchangeable species
therefore needs order k ≥ (log N / log ρ_H − 1)/3 ≥ (log_4 N − 1)/3. (c) Exchange of two labels then costs amplitude
O(ε^k), so in the label-mechanism picture the label velocities are ≤ const·ε^{(log N/log ρ_H − 1)/3}, a negative power of N, i.e. they decay as
a power of N — consistent with (not a proof of) A = Σ c_a v_a bounded.

Composite labels need not be single blocks: the first-order (k = 1) staggered pair-flip model protects irreducible
strings of unbounded length (adversary N2/N3). Those labels have conserved order, so they are not exchangeable; (b)
should be read as a statement about exchangeable single-block labels only.

What is and is not covered. D1 is not a bound on c: the order-k model is again a NN chain at larger local dimension,
whose c is the same open problem. It says only that (i) a family that accumulates on a classical h_* and whose
growth of c is produced at a fixed perturbative order k uses at most ~ρ^k label species, so growing c by labels at
fixed k is impossible *unless* the order-k model itself has unbounded c (recursion); (ii) a growing label set forces
the relevant order to grow with n, with power-law small label velocities. Not covered: families accumulating on
non-diagonal h_*; non-perturbative regimes; families where c comes from something other than independent label
species (e.g. a single interacting sector with large c).

## Files

* `summary.py`: prints the A3 numbers from the sector files.
* `faces4.py` → `faces4.json`: face enumeration, labels, witnesses, brute-force checks (~1 min).
* `sectors4.py L order [rho_max]` → `sectors4_L{L}_o{order}.json`: first/second-order Krylov sectors for every face
  and every uniform diagonal abelian conservation law (83 laws + generic).
* `ff4.py`: free-fermion checks for section B (~20 s).

## Responses to the adversary (adversary/ATTACK.md N1–N5)

* N1 (frustrated rings): already stated in A1(2); all sector counts use L = 6, 8 where the faces' cycle lengths allow it
  or report 0 ground states.
* N2 (law count and scope): accepted; 83 non-trivial uniform laws + generic; Z_N and staggered laws declared out of
  scope; the staggered pair-flip example is cited in A3.
* N3 (D1(b) overclaim): accepted; (b) is now heuristic and restricted to exchangeable single-block labels. On (a) we
  use the more conservative range 3k+1 (V-terms separated by one bond are linked through the non-additive energy
  denominator), which only weakens the numbers.
* N4: gauge-reduced counts 37 and 30 added; normalisation M(h_n) = 1 adopted in C3.
* N5 (free fermions): no change needed; the adversary's hill-climb found max N = 8 (c = 2).
