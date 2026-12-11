# Adversarial review: d = 4 nearest-neighbour unbounded-c attack

Status: FINAL (adversary agent, Claude Opus 5.5, 2026-12-11, about 3.2 h). Nothing here has had human review.
At finishing time nogo, constructions_walls and constructions_quantum were FINAL. numerics was still WIP; its claims were
reviewed as of commit 8609bfc0 and its later edits already take up X2.
All scripts in this folder are my own and import nothing from teammates' code.

## Most serious open objections (read first)

Still open at FINAL (must appear in the team report):
1. constructions_walls (FINAL before W1/W2 were posted): Prop. 4 "7 letters [proved, in the class]" rests on
   numerical Prop. 3, so it should be [numerical/heuristic]. Prop. 3 and the single-rail signatures were computed in double
   precision on matrices whose eigenvalues span 10^4 to 10^28. In 50–80-digit arithmetic the one-letter
   result and the single-rail result (n <= 6) hold, but the two-letter "aligned" control gives sig = 2, not 4, at
   n = 4. Lemma 1's "Ising-type, not free" is a heuristic. The headline needs "in the letter-role class".
   Walls of the d=4 control also attract (numerics X2), which adds to "mobile".
2. numerics §4: c = 4 at d = 4 from two decoupled copies of the d=2 bond is exact but entirely conditional on d=2,
   a single fixed c and not a family.
3. No workstream produced a growing-c family. All no-go statements are class-restricted (diagonal faces with
   uniform-U(1) laws; quadratic site-local Majoranas; the letter-role class; frustration-free rank-one parents).

Resolved during the review (kept below for the record):

* **nogo A3 coverage gap.** The "84 laws include every abelian law" covers only *uniform* integer charges
  q(a)+q(b). It misses Z_N laws (175 extra sets for N <= 12) and **sublattice-staggered** laws q(a)-q(b) (83 sets,
  none uniform). The generic staggered law on the zero-bond face is the d=4 pair-flip model, with exponentially many
  first-order Krylov sectors that are mostly *not* frozen (L=8: 6877 sectors, 313 non-frozen) and an unbounded
  conserved label string. Restate the scope or add these laws (N2).
* **nogo D1(b) overclaims.** "A label mechanism needing N species needs order k >= log N/log rho - 3" is true only for
  labels that are single letters of the blocked order-k model. Composite labels protected by fragmentation exist at
  first order with unbounded length (pair-flip example). Order stays conserved there, which is consistent with the
  reading but does not prove it. Tag (b) as heuristic, or restrict it to single-block labels (N3).
* nogo C3: needs M(h_n) = 1, not <= 1, or h_* can be 0, the zero bond (N4). (nogo items all addressed in FINAL.)
* **walls Prop. 4 tag.** "7 letters [proved, in the class]" rests on Prop. 3, which is [numerical + order
  argument]. Downgrade. Prop. 3's transfer eigenvalues span 1e-18..1e-69, so its double-precision signatures are not
  evidence. In 80-digit arithmetic the one-letter result holds (sig 0, 1, 0), but **the two-letter control gives
  sig = 2, not n, at n = 4** (W2).
* numerics §4 "c = 4 > 3 at d=4" from two decoupled copies of the d=2 phase-1.53 bond: exact, but entirely
  conditional on the d=2 claim and a single fixed c, not a family (X2). It must not be reported as independent d=4
  evidence.
* constructions_quantum: no objection of substance. Ladder demixing reproduced independently and holds for
  τ = 0.1..10 (Q1).
* **walls single-rail numerics** at n = 7..10 were run in double precision. Hierarchical eigenvalues make that
  unreliable. Confirmed in 50-digit arithmetic for n = 2..6 only (W1).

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

## N1b. nogo A2 (species on acyclic-U faces)

**Stands.** `species_check.py` recomputes the histogram over the 738 acyclic-U classes from scratch, counting DAG
paths entered from and left into looped colours: 0:101, 1:324, 2:149, 3:140, 4:13, 5:7, 6:3, 7:1, identical to
nogo. The unique 7-species class is H_inc = {00, 0<->x, 1->2, 1->3, 2->3}. Realisability of each path inside a closed
walk follows because consecutive edges share vertices and therefore lie in one strongly connected component.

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

## N6. nogo FINAL responses (checked 2026-12-11)

nogo/README.md (FINAL) took up N2–N5: count 83+generic, Z_N/staggered scope, D1(b) now heuristic and limited to
exchangeable single-block labels, gauge-reduced counts 37/30, M(h_n)=1. **All nogo verdicts now stand as worded.**
Minor: D1(a) now uses range <= 3k+1, which is valid but loose. Two NN terms whose supports are disjoint and not
adjacent ({i,i+1}, {i+3,i+4}) touch different h_* bonds, so their denominators are additive and they are unlinked.
The tighter bound is 2k+2 (k terms span <= 2k sites, plus one site on each side). An upper bound that is too large is
still correct.

## W1. constructions_walls/SIGNATURE.md Theorem 1 (involution lemma) and corollaries

Verdict: **stands.** Proof re-read: the path M_t keeps a positive-definite symmetric part, and
v^T Π(ΠM_t + M_t^TΠ)v = v^TM_tv + (Πv)^TM_t(Πv) > 0 for v != 0. Inertia at t=0 is that of 2Π, giving sig = number of
fixed points. The mirror corollary gives |sig| = n mod 2, and the offset corollary gives |sig| <= 2 by interlacing.
Both are correct.

**Single-rail numerical extension ("|sig| <= 1 in all 2,693 samples")**: **stands, but double precision is not
adequate.** The eigenvalues of T+T^T are strongly hierarchical. With my own time-integral implementation, at
n = 5 and moderate couplings they span 1.5e-3 down to 7e-15 (`sig_control.py`, 50-digit mpmath). A double-precision
rerun of my random sampler (`signature_attack.py`) produced spurious values, for example sig = 0 at odd n and one
sig = +2 at n = 6, which are all rounding artefacts. In 50-digit arithmetic (`sig_random_mp.py`, 30 random two-sided
rails per n, offsets 0/1, sign-random hops) I get **n even: 0, n odd: −1 in 150/150 samples, n = 2..6**, matching the
claim. For n = 7..10 the double-precision data should be described as unverified, or redone in extended precision.
The aligned control (Π = I, same carrier) gives sig = −n in 50-digit arithmetic, which confirms the sign conventions.

## W2. constructions_walls/D4_PORT.md Lemma 1, Lemma 2, Propositions 3 and 4

* **Headline scope.** "The wall/marker port fails at d=4" holds **in the letter-role class**: frozen data letters,
  an exact U(1), a two-site conversion, and diagonal NN penalties as the only suppression tool. The README does say
  "in the class" for Lemma 2. The one-paragraph result should carry it too. Loopholes 1–4 are listed honestly.
* **Lemma 1**: first half (s' != s) **stands**. The second half ("Ising-type interacting model, not a free band") is a
  heuristic: transverse-field Ising is itself free. It should not carry [proved].
* **Lemma 2, adjacency part**: **stands** (trivial within the class). I checked the adjacency logic by hand: a letter
  crossing a frozen datum by NN swaps meets both (x,b) and (b,x).
* **Lemma 2, energetic part, "[proved for diagonal NN penalties]"**: **stands as scoped.** I did not reimplement the
  60-composite enumeration. By hand: every reading product inside a composite is a carrier–datum or datum–datum pair,
  and all of these are in the "ordinary" set, so a fresh pair could only be a carrier–carrier pair, and readings never
  create one. Not excluded, and should be listed as a loophole: off-diagonal suppression, meaning destructive
  interference between two reading paths of a composite bound state, e.g. a pair in a superposition (AB ± BA).
* **Proposition 3 (one traversal letter gives rank-one T)**: **stands at n = 2, 3, 4 (sig) and only as shown.** I
  reimplemented the geometry independently in 80-digit arithmetic (`traversal_mp.py`, eigenbasis resolvent). Single
  X: sig = 0, +1, 0 at n = 2, 3, 4 for both coupling sets, rank-one structure confirmed. **But the eigenvalues of
  T+T^T lie between 1e-18 and 1e-69**, with spreads of 10^4 to 10^16 inside one matrix, so the script's
  double-precision signatures are luck rather than evidence. Also, **the two-letter control gives sig = +2, not 4,
  at n = 4** (eigenvalues -1.75e-53, 1.5e-49, 3.2e-45, 6.1e-41 at w = 0.5, D = 1e3, and similarly at w = 0.3,
  D = 1e4). The text claims sig = n only at n = 2, 3, which is correct. Its control geometry therefore does **not**
  reproduce full alignment at n = 4 with these couplings, which weakens the contrast "one letter: rank one, two
  letters: sig = n" as evidence.
* **Proposition 4 ("7 letters, [proved, in the class]")** depends on Proposition 3, which is [numerical + order
  argument]. So Proposition 4 and the statements "d = 5, 6 cannot align" can be no stronger than
  [numerical/heuristic]. The tag must be downgraded. The wall-mobility argument (w_X²/V against λ²g²(w_X/D)^{2m}) is
  a power-counting heuristic, and fine as such.
* **W ingredient at d=4 (bound-pair walls move at w²/V)**: heuristic, and plausible. The control candidate
  `candidates/walls_ab_pair_d4.py` is labelled a control and not a counterexample, which is correct.

## Q1. constructions_quantum §1: two-leg ladder of resonant rank-one parents

* **Literal bond** (candidates/quantum_residue_ladder.py): I rebuilt it from the README formula with my own qubit
  embedding (`quantum_checks.py`). It agrees to 0.0 at default and at non-default (m=3, r=0.2, tau=0.7, mu=-0.3,
  W=1.1) parameters and is Hermitian. It is NN on d=4 (rung = site, legs couple only through the on-site rung term),
  with no hidden markers. **Stands.** Hierarchy: blockade scale 1 against dynamics r^6, so r = 0.3 gives a ratio of
  about 1.4e3. The candidate docstring states this.
* **1a (leading model, O(r^7) error)**: the error ratios 0.53 : 0.27 : 0.135 are linear in r, so they are consistent
  with O(r^7). **Stands** as [numerical].
* **1b (exchange at leading order via the other leg)**: **stands.** The legs interact only through the on-site rung
  term, so leg-B constraints do not see leg-A particles, and the detour τ · hops · τ is all at order r^6.
* **1c (demixing)**: **stands; reproduced and extended.** My own implementation of the leading ladder model from its
  definition (`ladder_mine.py`, no import from their code) reproduces their numbers to all printed digits (L=32,
  N=4, τ=3: −11.0646 single residue, −6.7938 one of each). A τ scan over 0.1, 0.5, 1, 3, 10 (L=32 with N=2, and
  L=24 with N=4, contents 4000/2200/2020/1111/3100) **always** puts the single-residue sector lowest and 1111 highest.
  At τ=0.1 the gap between 4000 and 1111 is 2.3, so the gap does not close at small τ either. Mechanism, as I read
  it: like residues sit exactly at the ferromagnetic-Heisenberg threshold, so their interaction energy is zero, while
  unlike residues are impenetrable on a leg and pay confinement. That is structural, as the README says.
* **"Statistics cannot be changed [proved]"**: the parity dichotomy is fine. The conclusion is moot anyway, because
  `scan_ferm.py` imposes the fermionic signs directly and the order does not change.

## Q2. constructions_quantum §2: Temperley–Lieb points

Kernel dimensions 15, 56, 209, 780, 2911 (L=2..6, open) **reproduced** for both O(4) ψ = Σ|aa⟩ and the Sp(4) singlet by
full diagonalisation (`quantum_checks.py`). The recurrence a_L = 4a_{L−1} − a_{L−2} matches. The conservation of the
irreducible word under span{1,e} is correct: e annihilates |ab⟩ for a != b and maps aa to Σ bb. **Stands.** This is the
same class as my N2 staggered/pair-flip example, and both workstreams now state it consistently.

## W3. candidates/walls_ab_pair_d4.py sanity line

"ring L=10, sector N_c=2, N_f=4 (9450 states): ground energy 0.41594, weight 0.982 on configurations containing an
adjacent AB/BA pair". **Stands.** My own sector ED (`walls_sanity.py`, bond used as data only) gives dim 9450,
E0 = 0.415937, pair weight 0.98157, and no matrix element leaves the sector, which confirms that N_c and N_f are exact
charges. My ring ED (`edring.py`, full momentum-projected, no symmetry) also reproduces the numerics workstream's
`qrl_ed.log` L=6 sector energies for the quantum ladder candidate (−0.0016037, 0.0042821, 0.00034088, 0.0035699) to
all digits.

## WF. constructions_walls went FINAL before W1/W2 were posted

The walls README says "adversary had posted no objection to this folder at finishing time". That was true when it
was written. W1 (precision) and W2 (Prop. 4 tag, n=4 control, Lemma 1 second half heuristic, scope sentence) are
open and **must be carried into the team's final report** unless the walls folder is updated.

## X1. numerics/data/cand/walls_cluster.txt (walls cluster into one carrier run): WIP data, partly reproduced

Default bond, L=8, (N_c,N_f) = (4,2): my own sector ED (`walls_cluster_mine.py`) gives E0/L = −0.26778, a
non-degenerate ground state, and P(1 carrier run) = 0.988, P(2 runs) = 0.012. This is identical to theirs. The L=10
case was not finished within my time budget. Caveat for any claim built on it: 4 carriers on 8–10 sites leave only
4–6 data sites. "One run" there may be crowding, not wall attraction. Before writing "walls bind", compare with the
same N_c at L >= 2× larger (sector dimension grows quickly), or compare the two-wall energy with twice the one-wall
energy at fixed density.

## X2. numerics/README.md (WIP at time of review)

* **Calibration, failure mode 1 (multiple velocities: two XX legs with v = 2, 0.6 read C1 = 4.60)**: **stands.** An
  exact free-fermion computation (`twoxx_casimir.py`, minimising over N with parity-dependent boundary conditions)
  gives cv(6,10) = 2.717, against their 2.72 and the exact Σ c_a v_a = 2.6. Dividing by v_min = 0.6 gives 4.5.
  This is the "multiple small velocities spoil finite-size c" trap, and the README states it correctly: C1 must never
  be quoted as c.
* **walls_ab_pair_d4 walls bind**: **stands.** I reproduced L=8 exactly (X1). My crowding worry in X1 is answered by
  their classical argument: ABAB has three −V contacts against two for separated walls, so clustering is favoured at
  any size. Every additional wall gains −V, so at the classical level the many-wall state phase-separates. A wall
  repulsion is needed before any c of this control is meaningful. The finding should go back to the walls workstream
  (its W row says walls are "mobile"; they are also **mutually attracting**).
* **quantum_residue_ladder quartet at L=8**: plausible, and consistent with Q1, where the four residues give four
  degenerate single-residue sectors and so momenta 0, ±π/2, π. Note: the single-residue sector is a pair of
  ferromagnetic-threshold legs. Its low-energy physics may be quadratic (z = 2) rather than a CFT, so "c = 0 or small"
  should read "no CFT resolved".
* **§4 "c > 3 at d=4" corollary (h_A ⊗ 1 + 1 ⊗ h_B)**: **stands as stated.** It is exact, the legs decouple exactly,
  so no inter-leg locking is possible, and the README says correctly that it inherits every assumption of the d=2
  c≈2 claim (REPORT §9.224, including the open quartet-locking crossover). It must not be presented as d=4 evidence
  independent of d=2, and it is a fixed-c statement (c = 4), not a family. Microscopic d = 4 is honest (site = two
  physical qubits, no markers).
