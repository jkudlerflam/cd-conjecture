# Adversarial review: round 4 (signs, frustration, hierarchy at d = 4)

Status: WIP (adversary agent, Claude Opus 5.5, 2026-12-11). Nothing here has had human review.
All scripts in this folder are my own and import nothing from teammates' code (candidate files are used only as data).

## Most serious open objections (read first)

1. **hierarchy (pre-emptive, P1): a growing label set from words needs the word self-energy spread to be ≲ J.**
   Labels are conserved, so a word's self-energy acts as a species chemical potential. Species whose self-energy lies
   more than O(J_label) above the lowest are expelled from the ground state. For words of length ~log₄ n, generic
   self-energy differences arise at low order, while the label exchange J is suppressed with word length. A growing
   set of degenerate words therefore needs n − 1 tuned conditions or a symmetry whose orbit grows with n. A
   fixed 16×16 bond has ≤ 256 real parameters, and on-site symmetry orbits of fixed G give SU(4)-type multiplets
   that fall under the contact-degree bound C2. See P1 below.

## Verdict key

stands / stands with correction / broken / not yet checkable.

## Standing checklist (rounds 1-3)

1. Microscopic d = 4: count every physical state; blocked/encoded d is not microscopic d.
2. Every term NN on the d = 4 chain (one 16x16 bond, translation invariant, Hermitian).
3. Family vs member: what changes with n? A family at fixed d is a sequence of 16x16 bonds h_n (or one bond with an
   n-indexed sector/density choice; then the ground state, not the author, chooses the words).
4. Label motion: conserved label order gives zero label velocity.
5. Demixing/binding: all label contents at the same N, finite density, several L.
6. Locking, dimerisation, umklapp.
7. Velocities: Casimir c reads sum c v / v_min; use entanglement estimators.
8. Effective models vs literal ED at >= 2 small-parameter values.
9. Sign/gauge: test the gauge on the literal bond, not on copies built by in-place swaps.
10. [recalled] literature checked against solvable points.

Toolkit: `advtools.py` (sector ED, entanglement, CC fit); `selftest.py` reproduces the round-3 d = 4 Hubbard numbers
(L = 6, N = 4, U = 4, OBC: E(4,0) = -3.0489, E(3,1) = -4.1228, E(2,2) = -4.5283).

---------------------------------------------------------------------------------------------------------------------

## Pre-emptive objections

### P1. Word self-energy spread vs label exchange (applies to any "objects of size log n" hierarchy)

Verdict: heuristic objection with a numerical scale check. `p1_spread.py` (own SU(3) t-J ring at d = 4, hard-core
hop −t, J(P − 1) on occupied pairs, N odd so fermion and boson rings agree) gives species 3 an on-site energy δ.
δ_c is the value above which the ground state holds no species-3 object:

| L, N | J = 0.3 | J = 0.1 | J = 0.03 |
|---|---|---|---|
| 9, 5 | δ_c = 0.165 (0.55 J) | 0.093 (0.93 J) | 0.036 (1.2 J) |
| 11, 7 | 0.390 (1.3 J) | 0.189 (1.9 J) | 0.080 (2.7 J) |

δ_c is O(J). The drift of δ_c/J upward at small J is a finite-size effect: at J ≲ t/L² the boundary twist of the
charge sector splits label contents by an amount of order t/L², which is independent of J. This is a second warning (P2).

Consequence: in any hierarchy construction, report (i) the self-energy of each word type to the order at which
J arises, and (ii) why their spread is ≤ J. If degeneracy comes from a symmetry, name it and give its orbit size
as a function of n.

### P2. Small-J finite-size readings are dominated by charge-twist splittings

At fixed L, label contents and spin states on a ring are split by spin-charge coupling through the boundary
twist (order t/L²), even at J = 0. For J ≲ t/L², finite-size "label" levels, and hence chord/Casimir c, measure that
splitting and not the label CFT. Any J/t → 0 scan at fixed L has to show J·L² ≫ t, or use OBC, where the twist
is absent but the J = 0 degeneracy n^N is exact and c(J → 0, fixed L) is meaningless.
