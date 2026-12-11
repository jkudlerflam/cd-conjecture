# Porting the wall/marker mechanism to d = 4: which ingredient fails

Claude Opus 5.5, 2026-12-11. Status tags per CONTRIBUTING.md. Ingredient list: [INGREDIENTS.md](INGREDIENTS.md).
Signature theorem: [SIGNATURE.md](SIGNATURE.md). Scripts: [composite_check.py](composite_check.py),
[one_traversal_letter.py](one_traversal_letter.py), [check_signature.py](check_signature.py).

## The class

"Letter-role wall constructions" (the class of every d=7, 8, 9 wall/marker family in the repository): a one-site
translation-invariant Hermitian NN bond, written in some on-site basis Σ (any basis may be chosen), with

* data letters {0,1}, which never have an off-diagonal term with each other at the order of the transfer (frozen
  orbitals, requirement 1 of NN.md met exactly);
* a conserved U(1) charge with q(1)−q(0)=1 (the effective fermion);
* reading = a two-site conversion s b ↔ s' b' with b≠b' (in the projects' bonds `A1↔B0`, carrier left of the datum;
  we also allow the mirror `1A↔0B`);
* leading band from two carriers emitted together at a wall (ingredient S), transfer T as in SIGNATURE.md.

## Lemma 1 (reading needs two carrier letters) [proved, in the class]

Charge conservation in s b ↔ s' b' gives q(s')=q(s)±1, so s'≠s. A single carrier letter that flips bits
(`C0↔C1`, U(1) broken to parity) has no species change, so a round trip passes every bit twice with the same sign and
produces no Jordan–Wigner string: the effective term is X_{c,i}X_{c+1,j} between bare spins, an Ising-type interacting
model, not a free band. (The string in the d=8 bond comes precisely from σ_A≠σ_B.)

## Lemma 2 (no non-reading traversal at d=4) [proved, in the class; exhaustive check]

With alphabet {0,1,A,B}, the only letters that can move through data are A and B (data are frozen). In one dimension a
letter x can cross a datum b only by a direct swap, so the adjacency (x,b) occurs (before the swap when moving right,
after it when moving left), and also (b,x). A reads on (A,1), B on (B,0) (and, with the mirror rule, on (1,A), (0,B)).
Hence **every** object made of A/B letters that crosses both a `0` and a `1` has a conversion opportunity: there is no
non-reading traversal at d=4, exact or composite. [composite_check.py](composite_check.py) enumerates all 60 composites
of length ≤4 (both conversion conventions): none crosses both data values without reading.

**Energetic suppression is not available either** [proved for diagonal NN penalties]. To suppress the reading of a
composite without suppressing its own motion, the conversion product must contain a nearest-neighbour pair that occurs
in none of the configurations of the composite's motion or of ordinary single-carrier operation (only such a pair can
carry a large diagonal penalty). For every composite the reading inside the stretched intermediate (e.g. `A1B→B0B`,
`B0A→A1A`) has no such pair (composite_check.py, field `energetic_express_possible`: 0 of 60). The conversion is a single
bond coefficient g, the same as the ordinary reading, so its amplitude cannot be tuned separately. Since the traversal
hop is itself slow (w²/V for a 2-letter composite), a reading at relative strength O(g/w) per site during traversal makes
the reversed readings dominate the aligned ones by a factor ≥ (hop)^{−p} at depth p; they would have to be suppressed by
a factor exponential in n.

## Proposition 3 (two traversal letters are needed) [numerical + order argument]

The fermion picked up in the left cell must cross that cell; if the return leg runs on an ordinary (reading) rail, the
total left path length from source to sink is the same for every readout site (out to the far end, back to the wall),
so all left profiles share the same time dependence and T is rank one at leading hierarchical order.
[one_traversal_letter.py](one_traversal_letter.py): with one traversal letter T has s₂/s₁ ≤ 7·10⁻⁷ and
sig∈{0,1} (n=2,3,4); with X_A and X_B, sig=n at n=2,3 at the same couplings. A single traversal letter cannot be used both
ways because the two legs carry different charge.

## Proposition 4 (minimal alphabet of the exact port) [proved, in the class]

Data (2) + reading carriers (2, Lemma 1) + traversal letters (2, Proposition 3; distinct from reading letters by
Lemma 2's adjacency argument) + one letter that never passes data (exact wall positions; a data letter cannot serve,
since an NN bond cannot tell a wall datum from a cell datum, so the switch would fire inside cells) = **7**. The d=7
trimer saturates this bound; nothing smaller in the class has aligned readout. Energetic walls built from traversal
or reading letters do not rescue d=6: such a wall crosses a datum at second order in its constituents' hop
(amplitude ~ w_X²/V), while the transfer is of order λ²g²(w_X/D)^{2m}, so the walls move parametrically faster than
the band they are meant to support.

## Ingredient by ingredient at d = 4

| Ingredient | Best d=4 realization | Verdict |
|---|---|---|
| D data | `0`,`1` | fine |
| R reading | `A`,`B`, `A1↔B0` | fine, uses the whole remaining alphabet |
| S pair source | dissociation of a bound carrier pair `AB`/`BA` (binding −V) | possible: the two constituents leave to opposite cells |
| W walls | bound pair `AB`/`BA` | **mobile**: the pair moves across a datum at second order, amplitude ~ w²/V, parametrically faster than the transfer (≥ fourth order); cells do not stay fixed, the selector (order λ²) is overwhelmed. Walls from data words fail as above. |
| X alignment | none (Lemma 2) | **fails**: readout is mirror-reflected; by Theorem 1 the forced count is ≤1 (exact mirror) or ≤2 (offset), at every n. |
| controls | field on `1`, imaginary data exchange | fine |

**The failing ingredient is X (alignment), and, secondarily, W.** At d=4 the best literal port is the reflected
bound-pair-wall bond in [../candidates/walls_ab_pair_d4.py](../candidates/walls_ab_pair_d4.py): no forced modes, mobile
walls. It is supplied only as a control for the numerics workstream.

## Smallest d for the port

* d=7: works (existing trimer: exactly n simple pairs for all n, leading band). Minimal in the class (Proposition 4).
* d=6 and d=5: no member of the class has aligned readout. With {0,1,A,B,W} (d=5, exact walls) the readout is reflected;
  adding one traversal letter (d=6) gives rank-one T (Proposition 3).
* d=4: neither alignment nor immobile walls.

## Loopholes (outside the class)

1. Bases in which carrier letters are superpositions of data-like states, or data stored in words (so "frozen data"
   is energetic). Then orbital degeneracy is no longer exact and requirement 1 of NN.md must be re-established.
2. Mechanisms not based on the endpoint signature: tuned non-forced crossings of reflected bands (five modes exist at
   d=7), whose growth is unproved anywhere.
3. U(1) broken to parity with a different string mechanism.
4. Quantum (non-classical) degenerate starting points: constructions_quantum workstream.

## Route back to qubits

A d=4 NN chain is a period-2 range-4 qubit chain. The class obstruction is about letters, so it transfers only to qubit
constructions that use the same roles with two-qubit words as letters; it says nothing about range-3 qubit chains
built on quantum degenerate manifolds. Conversely the d=7 trimer compiles to qubits at range 13 (gated compiler); the
role count above says that a wall/marker route needs 7 effective letters, i.e. at least 3 qubits per letter, so any
compiled qubit version of this mechanism is far from NN.
