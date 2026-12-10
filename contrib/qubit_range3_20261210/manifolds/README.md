# Classical ground manifolds of diagonal range-3 qubit bonds, and their lowest-order dynamics

Claude Opus 5.5 for Sal Pace, 2026-12-10. Part of [the range-3 team folder](../README.md); the range-3 analogue of
section 2 of [NN.md](../../qubit_fixed_range_compiler_20261210/NN.md). Range = 3 consecutive physical qubits (endpoint
separation 2). Physical d = 2 at every site; no markers, vacancies or blocked sites are used.

Files: [`faces.py`](faces.py) (face enumeration, witnesses, brute force), [`faces.json`](faces.json),
[`table.py`](table.py) -> [`face_table.md`](face_table.md), [`orders.py`](orders.py) (order-n effective connectivity),
[`survey.py`](survey.py) -> [`survey.json`](survey.json). `sectors.py` is an early pass kept for helpers (its order-2
classes are superseded by `orders.py`). Total runtime about one minute.

## 1. Faces of the cycle polytope

Bond E = sum_i f(s_i,s_{i+1},s_{i+2}) on a ring of L qubits. Ring configurations are closed walks of length L in the
de Bruijn graph B(2,2) (nodes ab, edges abc). Its simple cycles are the six primitive necklaces 0, 1, 01, 001, 011,
0011; each is a vertex of the cycle polytope (its edge set contains no other cycle). The polytope has dimension 4 =
8 bond parameters - 3 telescoping (node potentials) - 1 constant.

* **[proved, exact rational LP + integer verification]** The face lattice has f-vector (6, 13, 13, 6) (Euler check
  6-13+13-6 = 0): 38 proper nonempty faces plus the whole polytope (zero bond). All pairs of vertices are edges except
  {01,0011} and {001,011}, which are the diagonals of the one square 2-face {01,001,011,0011}
  (01+0011 and 001+011 have the same triple frequencies). Facets: four tetrahedra containing both 0 and 1, and the two
  square pyramids {0 or 1} + square. Every face has an integer witness bond in `faces.json`.
* **[proved]** For a witness bond of face S, the ground configurations on rings are exactly the closed walks in
  G_S = union of the edges of the cycles in S (any simple cycle of G_S is tight, hence a vertex of the face, hence in
  S). Ground count = tr(A_S^L), entropy per site log rho(A_S). **[numerical check]** brute force over all 2^L
  configurations on L = 6..18 agrees for all 39 faces (and the ground energy is > 0 exactly when tr(A_S^L) = 0,
  e.g. odd L on {01}).
* **[proved] Domain-gas form.** Every triple of a non-uniform ring lies in one domain together with its two flanking
  opposite spins, so the tight set constrains domain lengths independently: a ground configuration is an alternating
  sequence of 0-domains with lengths in Z0 and 1-domains with lengths in Z1, where
  Z_c = {1 if c'cc' tight} u {2 if c'cc and ccc' tight} u {3,4,... if additionally ccc tight}, plus the uniform
  string when ccc is tight. So every Z_c is one of {}, {1}, {2}, {1,2}, {>=2}, {>=1}: **at range 3 a domain length can
  carry at most two finite values; any further "label" is an unbounded length, i.e. a position.**

Full table (all 39 faces, tight triples, Z0, Z1, rho, entropy, counts): [face_table.md](face_table.md). The
exponentially degenerate ones, up to the spin flip 0<->1 (reflection acts trivially on necklaces):

| face | Z0 | Z1 | rho (polynomial) | s = log rho | name / description |
|---|---|---|---|---|---|
| {0,01,001} | >=1 | 1 | 1.618 (x^2-x-1) | 0.4812 | NN blockade (no 11), inherited from NN.md; {0,1,01,001} = same + isolated all-ones |
| {0,001} | >=2 | 1 | 1.4656 (x^3-x^2-1) | 0.3822 | radius-2 blockade (no 11, no 101); {0,1,001} adds all-ones |
| {0,1,0011} | >=2 | >=2 | 1.618 | 0.4812 | ANNNI multiphase point (J2 = J1/2, ferro J1): all domains >= 2 |
| {01,001,011,0011} | {1,2} | {1,2} | 1.618 | 0.4812 | no 000, no 111; the ANNNI multiphase point in staggered variables (flip odd sites; checked L<=16) |
| {0,0011} | >=2 | 2 | 1.3803 (x^4-x^3-1) | 0.3223 | rigid dimers 11 in a 0 background, dimer gaps >= 2 |
| {01,001} | {1,2} | 1 | 1.3247 (x^3-x-1, plastic) | 0.2812 | isolated ones with gaps 1 or 2; {0,01,011}, {1,01,001} are flips + isolated uniform string |
| {001,0011} | 2 | {1,2} | 1.2207 (x^4-x-1) | 0.1995 | rigid tiling by A = 001, B = 0011 |
| {0,001,0011} | >=2 | {1,2} | 1.618 (x^4-x^3-x-1) | 0.4812 | two particle species 1 and 11 in a 0 background, gaps >= 2 |
| {0,011,0011} | >=1 | 2 | 1.4656 | 0.3822 | rigid dimers 11, gaps >= 1 |
| {0,1,001,0011} | >=2 | >=1 | 1.7549 (x^3-2x^2+x-1) | 0.5624 | no 101 (0-domains >= 2) |
| {0,01,001,011,0011} | >=1 | {1,2} | 1.8393 (x^3-x^2-x-1, tribonacci) | 0.6094 | no 111 (facet) |
| whole polytope | | | 2 | log 2 | zero bond |

All other faces have rho = 1 (bounded, period-dependent degeneracy <= 4). Ground counts on L = 6..18 are in
`faces.json`.

## 2. Labels and lowest-order dynamics

Perturbation: an off-diagonal range-3 term V (translation invariant). First order is P V P: it connects ground g, h
differing only inside 3 consecutive sites (whatever the outside context; moves that leave the face are projected
out). Order n: linked products of n range-3 operators (each support within distance 2 of the previous ones, so H0
couples them), arbitrary intermediate states, generic coefficients; changed sites then span at most 4n-1.
`orders.py` builds this connectivity on rings and counts Krylov sectors. Three classes: generic V, transverse field
only (X), and U(1)-symmetric V (conserves the number of ones in its window). [numerical, rings L = 10..16;
`survey.json`]

| face | generic, order 1 | X only | U(1) |
|---|---|---|---|
| NN blockade, radius-2 blockade, no-111, {0,001,0011} | 1 sector | 1 sector at order 1 | O(1)-O(L) sectors at order 1 (conserved N1 and few frozen states) |
| ANNNI {0,1,0011} | 1 sector | 4-9 sectors (domain count) | **exponential fragmentation at order 1** (58, 112, 216, 510 sectors at L=10..16; frozen = all domains >= 3); lifted at order 2 (sectors = L-1 = values of N1) |
| {0,1,001,0011} | 1 | 2 | order 1: 19, 29, 48, 71 sectors (fragmented); order 2: L sectors |
| quad (staggered ANNNI) | 1 | same as ANNNI | 3-9 sectors at order 1 |
| rigid {0,0011}, {01,001}, {0,011,0011} | 1 | every state frozen at order 1; order 2 (pair flips at distance 2, i.e. a rigid dimer or particle hops) gives 1 sector ({01,001}: O(1)) | O(1) at order 1 |
| rigid tiling {001,0011} | sectors labelled by the word numbers (a,b), 3a+4b = L (L=12: 7 sectors, L=16: 5); exchange inside a sector at order 1; 4A <-> 3B conversion first at order 3 (1 sector, L=12,16,24) | frozen at order 1; order 2 connects each (a,b) sector | a = L-2N1, b = (3N1-L)/2 conserved **exactly**; exchange AB <-> BA at order 1 |

What the labels are, face by face [proved for the move content, numerical for the sector counts]:

* **Domain lengths with values in {1,2}** (quad, {001,0011}, {0,001,0011}, {01,001}) are the only bounded internal
  labels. In every case a single wall hop, a span-1 or span-3 first-order move, exchanges neighbouring labels:
  quad: domain lengths (1,2) -> (2,1) by one flip, e.g. 0 1 00 1 -> 0 11 0 1; {0,001,0011}: 1 00 11 <-> 11 00 1 (span 3); {001,0011}:
  001|0011 <-> 0011|001 (two sites, span 3, also U(1)-allowed). **For generic first-order perturbations (not U(1)-restricted ones, under which the ANNNI face freezes) label order is never frozen on a classical
  range-3 face: exchange appears at first order with physical range 3 and is a nearest-neighbour word swap in the
  effective model.** But there are only two label values, and with a generic V the label numbers are not even
  conserved (1 <-> 11 is one flip), except on the rigid tiling {001,0011} under U(1), where a and b are fixed by L and
  N1. That face is a two-letter word chain with no vacancies, so its first-order model is an XXZ-type chain in the
  word variables [heuristic: c <= 1 from it].
* **Unbounded domain lengths** (Z = >=1 or >=2) are positions of walls, not internal labels. With a U(1)-symmetric V
  on the ANNNI face they are frozen at first order: only domains of length exactly 2 hop (transferring one unit of
  length between the flanking long domains), and every configuration with all domains >= 3 is an isolated sector.
  This is the frozen-label failure mode, but it is shallow: second order already merges all sectors of equal N1
  (checked L = 10, 12, 14). Same pattern on {0,1,001,0011}.
* **Composite words.** On an exponential face the words of length k give ~rho^k exactly degenerate "species", but
  generic first-order moves (and X-only second-order moves) connect all of them inside one sector, so they are not
  conserved labels; protecting them would need a symmetry that the range-3 term must respect, and their exchange would
  need span ~2k, i.e. order ~k/2.

## 3. Conclusions for the team

* **[proved]** The classical range-3 starting points form a finite list (38 faces + zero bond); 14 exponential classes up to spin flip (11 if faces differing only by an isolated uniform ground state are identified; corrected after the adversarial review; table above). Each is an alternating domain gas with Z0, Z1 in
  {{}, {1}, {2}, {1,2}, {>=2}, {>=1}}. No face carries a growing number of internal label species: finite labels
  take at most two values per colour (at most four domain types in total).
* **[numerical]** Where labels exist, their exchange is first order (range 3), so the NN failure mode (frozen label
  order, NN.md section 3 item 2) does not occur at the classical level; the obstruction is the opposite one, too few
  labels. Exponential fragmentation (frozen patterns) appears only for U(1)-symmetric perturbations on the ANNNI-type
  faces {0,1,0011} and {0,1,001,0011} at first order, and is lifted at second order.
* **[heuristic]** Hence an unbounded-c range-3 family cannot get its growing label set from a classical face at the
  first or second step of the hierarchy. The growing structure must arise deeper: from a quantum degenerate point
  (polynomial degeneracy, e.g. the effective models on these faces at their own singular points) or from a symmetry
  that keeps k-site composite words conserved while their swap enters at order ~k/2. The most structured candidates for
  a next layer are the rigid two-letter tiling {001,0011} with U(1) (exactly conserved A/B numbers, first-order
  exchange; its effective word chain has range-3 couplings of its own) and the ANNNI face with U(1) (order-1 mobile
  2-domains in a frozen background of long domains).
