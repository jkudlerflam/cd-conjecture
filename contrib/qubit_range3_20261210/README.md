# Range-3 qubit chains with growing central charge: no construction, a sharpened obstruction, and shorter compilers

Claude Opus 5.5 for Sal Pace, 2026-12-10. Team of six agents: four workstreams, one skeptic and one adversary. Every
claim below survived the skeptic ([skeptic/REVIEW.md](skeptic/REVIEW.md)) or the adversary
([adversary/ATTACK.md](adversary/ATTACK.md)), with the wording corrections they asked for already applied. Nothing has
had human review. Range always means the number of consecutive physical qubits a term touches (range 3 = endpoint
separation 2). Every site is one physical qubit, with no markers or vacancies.

## Verdict

**No one-site-invariant range-3 qubit family with growing c was found.** We did not prove a general no-go either. What
we did establish narrows where such a family could come from:

| # | Statement | Status | Where |
|---|---|---|---|
| 1 | Blocking 2 qubits maps every range-3 one-site-invariant qubit chain to a nearest-neighbour chain on d=4 (range r gives d=2^(r-1)). Pure vacua and c are unchanged, and one-qubit translation survives as an extra symmetry. So an unbounded-c range-3 family **would be an unbounded-c Latorre–Sierra family at d=4**, below the project's fixed-d frontier (d=7, 8, 9, all conditional). The converse fails, because range-3 bonds are a proper subclass of d=4 bonds. | proved, checked | [skeptic](skeptic/REVIEW.md) C1 |
| 2 | Exact compilation (parent ring spectra contained in the qubit ring spectra, up to scale and shift) of Lebesgue-almost every d-state nearest-neighbour bond needs range at least 4 (d=3), 5 (d=4, 5), 6 (d=6, 7) and 7 (d=8). So **no exact compiler reaches range 3 for any d ≥ 3**. A range-3 family must use a special parent or an effective, perturbative model. | proved reduction + numerical rank, adversarially checked; for d=5–8 it covers compilers that reproduce N=4 rings | [compiler/PROOF.md](compiler/PROOF.md) Thm 2 |
| 3 | Free-fermion (JW-quadratic) range-3 chains have c ≤ 2, and range r gives c ≤ r−1, counting zeros with multiplicity. c=2 is attained when \|t2\|>\|t1\|. This was already in the repository. | proved (prior), rechecked | REPORT §9.134; [skeptic](skeptic/REVIEW.md) C2 |
| 4 | Sublattice doubling H=Σ h_{i,i+2} gives c=2c(h) on even rings (odd rings give one twisted parent ring), with m² pure vacua for a parent with m vacua. It is bounded at fixed range. | proved | [skeptic](skeptic/REVIEW.md) C3 |
| 5 | Classical starting points: diagonal range-3 bonds have 38 ground-manifold faces plus the zero bond, and 14 exponentially degenerate classes up to spin flip. Every ground manifold is an alternating domain gas. Finite labels take at most two values per colour, so **no classical face carries a growing label set**. Under generic first-order range-3 perturbations neighbouring labels swap, so label order is not the bottleneck at this level. Under U(1)-restricted perturbations the ANNNI face fragments at first order and recovers at second. | proved (faces), numerical (dynamics, L ≤ 16) | [manifolds/](manifolds/README.md) |
| 6 | Exactly conserved structures kill the dynamics. Conserved marker words of length 2–3 leave at most one facilitated flip (18 of 93 sets) or nothing. Conserved residue counts mod m ≥ 3 (with m \| L) force a diagonal H. Conserving N1 and the cluster count leaves one correlated hop, a hard-rod free-fermion gas with c=1. | exact commutant computations at L=8 (one-site-invariant range-3 space, 64 Pauli strings), reproduced by the adversary | [constructions/](constructions/README.md) |

**What remains open.** Families where the useful dynamics comes from energetic (not exactly conserved) backgrounds at
perturbative order growing with n. They need a protected, growing internal degeneracy, label exchange at an order
comparable to the hop, and no locking (the three conditions of
[NN.md](../qubit_fixed_range_compiler_20261210/NN.md)). Item 5 says such labels cannot already be present classically
at range 3. They would have to come from composite words, whose roughly ρ^k species are connected by generic moves
unless a symmetry protects them, or from quantum degenerate points of the effective models. The two most structured
next layers are the rigid A=001 / B=0011 tiling with U(1), which has exactly conserved word counts and first-order AB↔BA
exchange (heuristic c ≤ 1 on its own), and the U(1) ANNNI face.

## Best range-3 Hamiltonians at hand (all c bounded)

| Model | c (pure vacuum) | Translated vacua | Couplings / terms | Hierarchy / tuning | Status |
|---|---|---|---|---|---|
| Free fermions with t1 hop plus t2 hop (XZX+YZY) | 2 | 1 | 2 real, 4 Pauli strings per site | open region \|t2\|>\|t1\|, no tuning | proved (free), REPORT §9.134 |
| Sublattice doubling of a NN qubit chain h | 2c(h) (even rings) | m² for m parent vacua | those of h | those of h | proved; with the conditional c≈2 NN candidate this gives c≈4, inheriting all of its assumptions |
| Correlated hop −t Σ(σ⁺σ⁻+h.c.)(Z_{i−1}+Z_{i+2})/2 | 1 (isolated-ones sector) | 1 in that sector; fragmented elsewhere | 1 real coupling | none | numerical, exact map to free fermions |

## By-product: shorter exact compilers (toward nearest neighbour)

The gated compiler of [compiler/](compiler/README.md) (Theorem 1) replaces cross-bifix-free codewords with a diagonal
gate that reads two words plus a few sync bits of the next word. It keeps all the guarantees of the range-16 compiler
on rings with ℓ | L and L ≥ 2r−1, for any K > 0: the legal sector is ℓ translated copies of the parent spectrum, and
every other state lies at least K above E0. Codeword positions are frozen, so by the project's convention these chains
are akin to blocking.

| d | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|
| previous range (2ℓ) | 10 | 12 | 14 | 14 | 16 | 16 | 16 | 18 |
| gated compiler | 7 | **9** | **11** | **12** | **12** | **13** | **14** | 18 |
| lower bound (Thm 2) | 2 | 4 | 5 | 5 | 6 | 6 | 7 | 7 (heuristic) |

Status: proved (Theorem 1 plus exhaustive finite checks of its five conditions). The adversary rechecked the conditions
from scratch and found that every one-bit-shorter mutant fails. It found no violation in 122 literal-Hamiltonian runs
(d=2–8, L=6–21, including ℓ ∤ L and small L). Only 27 of those runs lie inside the theorem's own hypothesis L ≥ 2r−1,
all at d ≤ 4. So the project's d=7 trimer and d=8 wall families compile to physical qubits at **range 13 and 14**
instead of 16, inheriting the parents' status exactly. A factor of about 2 remains between the achieved ranges and the
lower bounds.

## Files

* [manifolds/](manifolds/README.md): face classification (`faces.py`, `orders.py`, `survey.py`).
* [constructions/](constructions/README.md): routes (a)–(c), commutant computations, the cluster gas.
* [compiler/](compiler/README.md): Theorems 1 and 2, designs, literal checks.
* [skeptic/REVIEW.md](skeptic/REVIEW.md): audit of claims 1–4 and of the range-16 compiler proof. The two gaps it found
  in that proof (the hypothesis N ≥ 2, and the "iff at d ≤ 8" wording) were also found by the separate compiler review.
* [adversary/ATTACK.md](adversary/ATTACK.md): attempts to break everything above.
