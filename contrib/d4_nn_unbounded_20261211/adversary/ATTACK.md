# Adversarial review: d = 4 nearest-neighbour unbounded-c attack

Status: WIP (adversary agent, Claude Opus 5.5, started 2026-12-11). Nothing here has had human review.
All scripts in this folder are my own and import nothing from teammates' code.

## Most serious open objections (read first)

* **nogo A3 coverage gap.** The "84 laws include every abelian law" covers only *uniform* integer charges
  q(a)+q(b). It misses Z_N laws (175 extra sets for N <= 12) and **sublattice-staggered** laws q(a)-q(b) (83 sets,
  none uniform). The generic staggered law on the zero-bond face is the d=4 pair-flip model, with exponentially many
  first-order Krylov sectors that are mostly *not* frozen (L=8: 6877 sectors, 313 non-frozen) and an unbounded
  conserved label string. Restate the scope or add these laws (N2).
* **nogo D1(b) overclaims.** "A label mechanism needing N species needs order k >= log N/log rho - 3" is true only for
  labels that are single letters of the blocked order-k model. Composite labels protected by fragmentation exist at
  first order with unbounded length (pair-flip example). Order stays conserved there, which is consistent with the
  reading but does not prove it. Tag (b) as heuristic, or restrict it to single-block labels (N3).
* nogo C3: needs M(h_n) = 1, not <= 1, or h_* can be 0, the zero bond (N4).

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

## N2. nogo/README.md A3: Krylov sectors on faces under "every diagonal abelian conservation law"

Claim: "there are **exactly 84 non-trivial laws** ... and they include every U(1)^k"; counted for "1246 classes x 85 laws".

Verdict: **stands with correction (count and scope).**
* Count: `laws_check.py` finds **83** non-trivial uniform laws. nogo's `laws()` returns 84 *including* 'generic'. So it
  is 83 non-trivial plus generic = 84 classes of V, not 84 + 1 = 85. Their "includes every U(1)^k" is right: a generic
  integer combination of k charges has the same allowed set.
* Scope: missing laws (`laws_check.py`, `sectors_mine.py`, my own sector counter):
  - Z_N charges (q(a)+q(b) = q(c)+q(e) mod N): 257 sets for N <= 12, **175 not uniform-U(1)**. On H_inc and the
    blockade face they give few or moderate sectors (Z3 on blockade: 22 at L=6, 42 at L=8). Nothing alarming, but
    not covered.
  - Staggered charges Σ(-1)^i q(s_i), allowed replacement q(a)-q(b) = q(c)-q(e), well defined on even rings:
    83 sets, **none** equal to a uniform law. Generic staggered q, i.e. q Sidon, allows exactly the pair flips aa->cc.
    That is the d=4 pair-flip/Temperley-Lieb class. On the zero-bond face it gives 793 sectors (L=6) and 6877 (L=8),
    of which 61 and 313 are **non-frozen**, the known exponential Krylov fragmentation, with a conserved
    irreducible string of unbounded length. On H_inc and the blockade face staggered laws freeze everything.
  My independent counter reproduces their numbers for the uniform laws: H_inc q Sidon 69/52 (L=6), 271/227 (L=8);
  blockade 64/55, 183/163.
* Consequence for the reading: the pair-flip class is a first-order model with an **unbounded protected label set**
  (the irreducible string). Its order is conserved, so "protected => frozen order at first order" survives. But the
  sentence "any further protected structure is fragmentation" should cite this class explicitly, since it is the
  d=4 NN example of unboundedly many protected composite labels.

## N3. nogo D1 (fixed-order perturbation theory)

(a) range <= k+3: **stands** (linked clusters on k+1 sites; diagonal denominators read one more site on each side).
(b) "any label an order-k model resolves lives in an alphabet of size <= N_H(k+3)" and "N species need order
k >= log N/log rho - 3": **broken as a general statement, stands for single-block labels.** Emergent labels of the
order-k model need not be single blocks. Counterexample to the general reading: the first-order (k=1) pair-flip model
of N2 protects irreducible strings of arbitrary length, so it has unboundedly many protected composite labels at
fixed k. These labels are *not exchangeable* (string order conserved), so the claim may survive with "exchangeable"
made precise. As written it is a heuristic, not [proved].
(c) is tagged as consistent-with only: fine.

## N4. nogo C1–C3

* C1: stands (c bounded in every class with a proved A bound).
* C2 counts: commutant dims 44 and 36 and normalised 39 and 31 **reproduced** (`param_count.py`). Modulo the on-site
  diagonal-phase gauge u(x)u (which preserves all spectra), the counts are **37** and **30**. Report those as the
  number of physical parameters (AGENTS.md: wrong parameter counts).
* C3: the Markov step is correct (sum over v_a > 2C/c_n of c_a < c_n/2). Compactness needs the normalisation
  **M(h_n) = 1**. With M <= 1, h_n -> 0 is allowed and the limit is the zero bond, which is the full face and gives
  no information.

## N5. nogo B (free fermions, c <= rank(B)/2 <= log2 d)

Verdict: **stands.** Independent attack `ff_attack.py`: hill-climb maximising the number of zero crossings of
eigenvalue branches over 40 random starts (4 Majoranas per site, my own k-grid counter). The maximum found is N = 8
(c = 2, never above). The free-fermion entanglement of the best bond on a 400-site ring gives c = 2.015. The degree
argument is correct: multilinearity in columns, and more than r columns from rank-r B vanish. Scope as stated (site-local JW Majoranas; hidden free fermions not
covered) is honest. Note that a 4-dim site carries *five* mutually anticommuting on-site gamma matrices, but the fifth
cannot be extended to an anticommuting chain algebra (its JW-dressed version commutes with later sites), so the
bound m <= 2 is right.
