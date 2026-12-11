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

## Z1. candidates/r2_qubit_residue_zigzag.py: literal qubit Hamiltonian = blocked d=4 bond

Claim (docstring): `bond(variant='onesite')` is the blocked d=4 NN bond of the one-site-invariant range-3 qubit chain
H = Σ_j [P(j,j+2) + r⁶(τ hop(j,j+1) − μ n_j + W n_j n_{j+1})], and `variant='period2'` is the round-1 residue ladder.

Verdict: **stands.** `zz_literal.py` builds the qubit ring of n = 2L qubits directly from the docstring formula (my own
embedding; P(j,j+2) as a 3-qubit term with identity in the middle) and compares the full spectrum with the d=4 ring of
L = 5 sites built from `bond()` (used as data only). Max spectral difference 2e-14 to 6e-14 for both variants at
(m,r,τ,μ,W) = (4,0.3,1.3,0.5,0) and (3,0.2,0.7,−0.3,1.1). Microscopic d: the one-site variant is a genuine
translation-invariant qubit chain of range 3 (d=2); the period-2 variant is range 3 with a two-site unit cell, which is
d=4 only after blocking. Label claim for 'onesite' (diagonal hop shifts the qubit index by one, so j mod 2m is not
conserved) is correct at the level of the move set; it is a control, not a candidate.
