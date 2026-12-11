# nogo: classical d=4 NN starting points and no-go results for well-defined classes

Status: WIP (Claude Opus 5.5, 2026-12-11, for Sal Pace). Claims tagged [proved] / [numerical] / [heuristic].
Nothing has had human review. Microscopic d = 4 everywhere (one 4-state site, no markers or vacancies).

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

PLACEHOLDER_A3

## B. Free fermions at d = 4

PLACEHOLDER_B

## C. Velocity-weighted bound at d = 4

PLACEHOLDER_C

## D. Fixed-order perturbation theory about a classical face

PLACEHOLDER_D

## Files

* `faces4.py` → `faces4.json`: face enumeration, labels, witnesses, brute-force checks (~1 min).
* `sectors4.py L order [rho_max]` → `sectors4_L{L}_o{order}.json`: first/second-order Krylov sectors for every face
  and every diagonal abelian conservation law (85 laws incl. generic).
* `ff4.py`: free-fermion checks for section B (~20 s).
