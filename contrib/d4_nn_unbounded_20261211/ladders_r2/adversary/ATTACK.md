# Adversarial review: round 2 (ladders whose labels mix)

Status: WIP (adversary agent, Claude Opus 5.5, started 2026-12-11). Nothing here has had human review.
All scripts in this folder are my own and import nothing from teammates' code.

## Most serious open objections (read first)

(none yet: teammates' folders were empty at start)

## Verdict key

stands / stands with correction / broken / not yet checkable.

## Standing checklist (from round 1, applied to every claim)

1. Microscopic d: count every physical state; blocked or encoded d is not microscopic d. A zig-zag/period-2 qubit
   emulation must be checked as a literal qubit Hamiltonian (rung term = diagonal term, identical legs).
2. Family vs member: couplings fixed before L -> infinity; state how they scale with m.
3. Label motion: conserved label order gives zero label velocity; check exchange order.
4. Demixing: compare all residue contents at the same N, at more than one L; small sizes hide phase separation.
5. Locking cosines allowed by exact symmetries, umklapp at commensurate filling.
6. Velocities: multiple small velocities make Casimir c read Σ c v / v_min.
7. Effective models: compare with the literal ladder at two or more r; check that the next order does not restore
   like-label preference.
8. Coefficients: hierarchies such as r^6 hidden in notation; count real parameters; report max/min ratio.
9. Precision: eigenvalues spanning many orders need mpmath.
