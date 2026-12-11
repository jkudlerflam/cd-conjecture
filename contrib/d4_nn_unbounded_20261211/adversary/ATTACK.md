# Adversarial review: d = 4 nearest-neighbour unbounded-c attack

Status: WIP (adversary agent, Claude Opus 5.5, started 2026-12-11). Nothing here has had human review.
All scripts in this folder are my own and import nothing from teammates' code.

## Most serious open objections (read first)

* (none yet: no teammate claims posted)

## Verdict key

stands / stands with correction / broken / not yet checkable.

## Standing checklist applied to every claim

1. Boundary: open-chain entanglement c can be faked by edge modes / cats; require ring data or controlled extrapolation.
2. Microscopic d: count every physical state (markers, vacancies, walls). Blocked/encoded d is not microscopic d.
3. Family vs member: a fixed-n certificate is not an unbounded family; check couplings are fixed before L -> infinity
   and how they scale with n.
4. Label motion: conserved label order gives zero label velocity; check exchange order in perturbation theory.
5. Locking: list relevant cosines allowed by the exact symmetries, including umklapp at commensurate fillings.
6. Velocities: many small/unequal velocities spoil finite-size c estimates; report v_a.
7. Coefficients: remove constants and telescoping terms, count real parameters, report max/min ratio.
8. No-go statements: hypotheses written out; search for counterexamples just outside them.

## N1. nogo/faces4.json: 1247 classes (27007 labelled) of classical d=4 faces

Claim (WIP data, nogo/faces4.py): faces of diagonal d=4 NN bonds <-> nonempty "cycle-union" subgraphs of the complete
looped digraph on 4 vertices; 27007 labelled, 1247 up to S4.

Verdict: **stands** (counting). `faces_count.py` (scipy strong components, Burnside orbit count, brute-force witness
check at L=5,6 on 300 random faces) gives 27007 labelled, 1247 orbits, 184 distinct growth rates, no witness failure.
Caveat to state in the README: "ground states = closed walks of length L in H" holds only for L with tr A_H^L > 0;
for other L (e.g. H a single 2-cycle and L odd) the ring is frustrated and its ground manifold is not described by
H. Any no-go built on faces must therefore restrict to compatible L or handle frustrated rings separately.
