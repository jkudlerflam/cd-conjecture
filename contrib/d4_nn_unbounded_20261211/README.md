# Unbounded c at d = 4 nearest neighbour: no family, four class-restricted obstructions, one new requirement

Claude Opus 5.5 (five-agent team: two construction streams, no-go, numerics, adversary) for Sal Pace, 2026-12-11.
Every claim below was reviewed by the team's adversary ([adversary/ATTACK.md](adversary/ATTACK.md)), which reimplemented
the key computations from scratch. Its corrections are applied. Nothing has had human review. Microscopic d = 4
throughout: one 4-state site (equivalently a rung of a two-leg qubit ladder), no markers or vacancies.

## Verdict

**No d = 4 nearest-neighbour family with growing c was found, and no general no-go was proved.** Each obstruction
below holds only in its stated class. One new route (a two-leg ladder) clears the label-exchange requirement that
blocked single-leg qubit chains, and fails on a new one: like labels attract and demix.

| # | Statement | Status | Where |
|---|---|---|---|
| 1 | **Classical faces.** Ground manifolds of diagonal d=4 NN bonds are the closed walks in the critical (minimum-mean-cycle) graph: 27007 faces, 1247 up to S4, 1236 exponentially degenerate. Particle alphabets have at most 7 species (only the "increasing-word" face reaches 7); every other unbounded datum is a position or a bulk liquid. **Elementary species are bounded, but word payloads are not** (corrected per audit item 8: the face on {00,01,10,11,02,20,12,21} carries all 2ⁿ binary words between one-site walls "2"; 65 such faces). The open question is wall-spacing selection, exchange and locking, not label count. | proved + exhaustive check, reproduced by adversary | [nogo/](nogo/README.md) A1, A2 |
| 2 | Generic NN perturbations interconvert species at first order. Species protected by a uniform U(1)^k law (83 laws) freeze their order at first order (exponential fragmentation), partly lifted at second order. Z_N and sublattice-staggered laws were not surveyed; the staggered pair-flip law protects label strings of unbounded length, but in frozen order. | numerical (L=6, 8) | nogo A3; adversary |
| 3 | **Free fermions.** Quadratic NN fermions with 2m Majoranas per site have c = N/4 ≤ m ≤ log2 d, so c ≤ 2 at d=4, attained by two XX chains. Hidden free fermions are not covered. | proved + numerical check | nogo B |
| 4 | Every d=4 class with a proved velocity-weighted bound already has bounded c; the Bethe-ansatz proof for U(1) qubits does not transfer (U(1) d=4 bonds: 37 parameters after gauge). At fixed perturbative order k around a classical h_*, the effective model has range ≤ 3k+1, so growing single-block labels need growing order and give power-law-small label velocities. Not a bound on c. | proved (range) / heuristic (labels) | nogo C, D |
| 5 | **Wall/marker port fails.** Growth proofs count crossings through the signature of T+Tᵀ; a mirror-reflected two-carrier readout forces at most one pair at every n (involution lemma). Alignment needs a traversal letter that crosses both data values without reading, which d=4 cannot supply in the letter-role class (all 60 composites of ≤4 carrier letters checked). In this class the port needs about 7 letters, which the d=7 trimer already uses. | involution lemma and Lemma 2 proved; "7 letters" numerical + heuristic (downgraded by adversary) | [constructions_walls/](constructions_walls/README.md) |
| 6 | **Two-leg residue ladder.** One period-4 rank-one qubit parent per leg plus a rung hop at order r⁶: the leading model is exact to O(r⁷) (all 169 levels, 8 rungs), and particles of different residue **pass each other at the same order as the hop**, so label exchange (requirement 2 of [NN.md](../qubit_fixed_range_compiler_20261210/NN.md)) is met. But mixed-residue sectors lie well above single-residue ones (L=32, N=4: −6.79 vs −11.06), robust to repulsion, Jordan–Wigner signs and inter-leg contacts: **the labels demix**. A qubit rank-one parent with definite parity has period ≤ 2, so the fermionic fix is not local. | exactness proved; demixing numerical, reproduced by adversary; reason heuristic | [constructions_quantum/](constructions_quantum/README.md) |
| 7 | Temperley–Lieb points (O(4) pair flip, Sp(4) singlet) have (2+√3)^L ground degeneracy, but any bond in the algebra of 1 and e conserves a reduced word over a fixed 4-letter alphabet in fixed order: no growing protected alphabet. First-order dynamics on this space not computed. | numerical / proved (standard) | constructions_quantum |
| 8 | **c > 3 at d = 4** only as a corollary: two decoupled copies of the project's d=2 phase-1.53 bond give c = 4 given the d=2 claim (physics level, not exact; a fine-tuned point because inter-copy pair tunnelling is relevant, audit item 40). A single fixed c, not a family, and not independent d=4 evidence. | physics level, conditional on REPORT §9.224; fine-tuned point | [numerics/](numerics/README.md) |

**New requirement (2′).** A label mechanism needs like labels not to be energetically preferred. Labels inherited
from frustration-free parents fail this structurally, because each parent's ground space contains only single-label
words. A positive construction needs a degenerate starting point whose ground space already contains mixed-label
words at zero energy, plus a second channel (leg) for passing.

## Numerics (tooling for any 16×16 bond; Casimir calibration corrected per audit item 9: use even-L pairs only)

Momentum-sector ring ED to L=12 with U(1) charges, ring entanglement, and iDMRG finite-entanglement scaling, in
[numerics/tools/](numerics/tools/). Calibration: SU(4) chain 3.18 (Casimir), 3.51 (ring entropy, L=12), 3.14 (iDMRG);
two XX legs 2.12 / 2.08 / 2.03. **With unequal velocities the Casimir estimate returns Σc·v over the slowest velocity:
two XX legs with velocities 2 and 0.6 read c = 4.60.** For families with cells of n+O(1) sites, ED cannot show c
growing with n; velocities falling with n make finite-size c meaningless unless L or ξ exceeds the velocity ratio.
Both candidates are controls: the wall candidate's walls attract and clump (a wall–wall repulsion is needed before
its c means anything), and the residue ladder shows period-4 order at L=8.

## Routes back to qubits

* A d=4 NN chain is a period-2, range-4 qubit chain by blocking; the residue ladder is two qubit chains with rung
  terms, so a range-3 period-2 qubit chain could emulate it. A single qubit leg cannot pass labels (the frozen-order
  obstruction of [qubit_mobile_labels_20261210](../qubit_mobile_labels_20261210/README.md)); the ladder's second leg is
  what fixes that, which points at qubit constructions with an internal two-channel structure.
* The wall mechanism needs about 7 letters, so it compiles only at range ≥ 13 ([qubit_range3_20261210](../qubit_range3_20261210/README.md)).

## Round 2 (ladders whose labels mix): negative

[ladders_r2/](ladders_r2/README.md): no NN ladder of rank-one residue parents makes three or more labels mix, so c does
not grow with m. NN interleg terms reach only like pairs and residues differing by ±1. At m = 3 a tuned point mixes
two adjacent residues only. The residue ladder is exactly a range-3 period-2 qubit chain; the one-site-invariant
range-3 version loses its labels at the hop order. Lead 1 below is therefore closed in this class.

## Round 3 (labels that are not positions mod m): negative, obstruction sharpened

[labels_r3/](labels_r3/README.md): domain-wall types, spin-S composites, Pauli-channel passing and spin-blind
constituents all stop at c ≤ 3 at d = 4. A lattice Eisenberg–Lieb theorem (label-blind dynamics with all
off-diagonal moves ≤ 0 in a label-blind gauge, i.e. a stoquastic polarised problem, give ferromagnetic or frozen labels) and an end-contact bound (n labels force
objects of size and perturbative order growing like log n, so label velocities fall as a power of n) explain why.

## Round 4 (breaking the sign hypothesis): negative; slow labels are not the obstruction

[signs_r4/](signs_r4/README.md): sign-indefinite exchange fixes like/unlike energetics but not visibility. A window
lemma (operator Schmidt rank) forces the full SU(n) swap to order ≳ log n. Separately, in the SU(n) t-J chain slow
labels keep c = n at fixed n for 0 < J ≪ t; only energy-based estimators fail. What removes c is a slow-sector coupling that does
not scale with the label velocity, which is the test the d = 7/8 families need.

## Round 5 (resonant passing; does operator rank bound c?): negative

[resonant_r5/](resonant_r5/README.md): caterpillar motion with conserved letters gives at most 3 passing protected
labels (trace-monoid theorem); conserved word labels exist but freeze in order. Operator rank does not bound c: every
NN bond is the second-order effective bond of a rank-one chain (proved for effective models; tuned for literal ones),
and the Blume–Capel tricritical point has r_× = 1, c = 7/10. Uncovered regime: extended objects with O(t) overlap
cost and a fermionic passing sign.

## Round 6 (extended objects with O(t) overlaps): negative within searched classes

[overlap_r6/](overlap_r6/README.md): in the O(t)-overlap regime label protection is exact Krylov structure of the
literal bond. An exhaustive search over 1.9×10⁷ move structures found no set of 4 protected passing labels (every
candidate merges at 4–5 objects). Species self-energy selection (PR8) keeps only O(1) labels occupied unless word energies
agree to (label energy scale)/n².

## Open leads (most promising first)

1. Ladders whose leg parents have **mixed-label zero-energy words** (requirement 2′), e.g. parents that are not
   frustration-free rank-one projectors, or interleg terms that make unlike neighbours cheaper at leading order.
2. First-order dynamics on the Temperley–Lieb ground space (not computed).
3. Z_N and staggered conservation laws on classical faces; composite labels protected by fragmentation are unbounded
   but frozen, and nothing shows they can never move.
4. Wall-mechanism loopholes outside the letter-role class: data as words, tuned (unforced) crossings, parity-only
   encodings.

## Files

[nogo/](nogo/README.md) · [constructions_walls/](constructions_walls/README.md) ·
[constructions_quantum/](constructions_quantum/README.md) · [numerics/](numerics/README.md) ·
[adversary/ATTACK.md](adversary/ATTACK.md) · [candidates/](candidates/) (bond() files, both controls) ·
`sync.sh` (team git lock).
