# Adversarial review: round 6 (extended objects with O(t) overlap cost, fermionic passing sign)

Status: FINAL (2026-12-11 13:20 UTC; adversary agent, Claude Opus 5.5, started 11:24, resumed 11:55 after a session restart). Nothing here has had human review.
All scripts in this folder are my own and import nothing from teammates' code (candidate files are used only as data).

## Most serious open objections (read first)

*(13:20 UTC, final.)* Both teammate READMEs are FINAL and were reviewed. No claim of growing c was made, and none
survives. What remains open is how the negatives are worded (items 1–4), plus 3 unresolved 4-sets (CS5).

1. **Construction's negative is "exhaustive within class", not a theorem (PR9).** ~1.2·10⁷ structures, labels of
   length ≤ 3/4, product-basis fragmentation only, classes A≤9/M10/C/P_π (not all ~8.7·10⁸ partitions). The README
   states this verbatim (good). The final report must not say "no d = 4 bond protects ≥ 4 passing labels".
1b. **CS5: "0 hits survive ≥ 3 objects" is false as stated** (audit item 88, reproduced). 30 atomic 4-sets survive
   all ≤ 3-object tests at L = 12 once the odd-ring A/B identification is not counted as a kill. All 30 have
   period-2 rank 2. I realised the rank relation as an actual Krylov merge at 4–5 objects (OBC L = 16) for
   **27 of 30**. **3 remain open** (they need L = 20). The negative holds for 27/30, not for all; the correct wording
   is "no 4-set survives ≤ 5 objects except 3 sets whose period-2 relations need ≥ 5 objects (unchecked)".
2. **CS4: the staggered "counterexample" is T1 in an on-site gauge** (identical Krylov partitions after 1 ↔ 2 on odd
   sites). It refutes my period-1 rank conjecture *in the literal basis* (conceded), but it is not a new structure
   and its "c ≤ 3, untested" (HANDOFF) is the known T1 case. P_π hits must be checked against their gauge image (PR10).
3. **PR8 stands quantitatively** (manybody FINAL, reproduced): Δε_c ≈ 16–18 J_s/n² (Heisenberg label sector) and
   ≈ 2.25(πρ)²t/n² (free fermions); literal word labels get O(1)·(s−1) spread unless the diagonal is exactly
   letter-blind, and exactly letter-blind bonds are frozen or leaking (T1). Minor open wording: manybody §0.1
   "gapless … in every regime tested" is single-size + inferred; "≤ 22t/n² in every regime" is heuristic.
4. **PR6:** even a surviving |S| = 4 would only be a finite member beating the T1 ceiling, not unbounded c.

### Pre-registered decisive tests (still apply to any future construction)

* **PR8 — content selection by species self-energies (the decisive many-body test for any exact-Krylov label set).**
  If label contents are exactly conserved (fragmentation), the chain's ground state is the lowest sector over all
  contents; c counts only the species present in it at finite density. Word labels on a literal bond generically have
  word-dependent self-energies ε_w (diagonal bond energy of the word's internal letter pairs, plus word-dependent
  kinetic energy). With Pauli-type mixing gain only ~ ρ³/n² per length, a spread Δε = O(1) between species leaves
  only the O(1) cheapest species occupied: c stays bounded as n grows. A fixed bond cannot tune n chemical potentials
  (a word-length chemical potential is range k, not NN). Required: ε_w for every label from the literal bond, and the
  global ground state over **all** contents (not equal contents chosen by hand) at several L and densities.

* **PR9 (12:00 UTC) — scope of any "exhaustive search" no-go from `monoid_search.py`.** A negative result is only as
  wide as the search: (a) labels are words of length ≤ 3 (padded with 0); longer labels — the natural home of
  "unbounded" families — are not searched; (b) only product-basis (classical) fragmentation in the given basis:
  Krylov classes depend only on the bond's 16-node off-diagonal component partition (correct, I checked the logic),
  but quantum/entangled-basis fragmentation (Temperley–Lieb-type, fine-tuned cancellations) and labels protected by a
  non-abelian symmetry (SU(2)×U(1) Hubbard is d = 4, NN, c = 2) are outside it; (c) the enumerated classes are C
  (free vacancy + any partition of the remaining 13) and A/M (≤ m active configurations) — not all Bell(16)/4!
  partitions; (d) mobility = translation by 2. Any no-go must state these four restrictions verbatim. And a hit with
  |S| = 4 would be a finite member (beats the T1 ceiling of 3) — not unbounded c (PR6).

### Objections on WIP

* **CS3 (12:35 UTC) — every further pair-level hit is broken too (A9 and length-4 search), and a cheap invariant
  predicts it.** Own BFS checker for arbitrary label length (`monoid_hits2.py`; generic amplitudes; OBC + PBC; all
  ≤ 3-object multisets, every ordering):
  - A9 chunk 6, classes {01,10,22},{12,21},{13,31},{23,32}, labels 1, 12, 123, 133: **object number not conserved**
    ({1,1,1} ≡ {12,12}) and {1,1,133} ≡ {123,123}, {1,12,12} ≡ {1,1,123}... from L = 6 (OBC and PBC). `hitA9_6.log`.
  - length-4 search (A6m6), hit 1, classes {01,10,23,32},{12,21}, labels 0001, 0012, 0113, 1222 (+1331): protected
    at ≤ 2 objects, but at L = 12 {0001,0001,0113} ≡ {0012,1331}, {0001,0001,1331} ≡ {0113,0113}, ... (OBC + PBC).
  - hits 2 and 3 (labels 0011,0021,1112,2001 and 0032,0132,1302,3222): fail already at **two objects on rings**
    (PBC L = 9–11: {0011,0011} ≡ {2001,2001} etc. — winding relations; the search tests open chains only) and at three
    objects on open chains (L = 12). `hits4_padded.log`. With labels placed **contiguously** (dense packing, no vacuum
    between objects) hit 1 even fails passing at two objects (OBC L = 9: '1' and '113' adjacent do not exchange), see
    `hits4.log` — at finite density jammed configurations are real states (CS1a).
  - **Rank diagnostic.** For every hit so far (A8 ×2, A9, search4 ×3) the vacuum-relative abelianised content vectors
    of the labels have rank 1–2 < |S| = 4. Abelian invariants are necessary data of any monoid class, and in every case
    a ≤ 3-object rank relation was realised as an actual Krylov merge. Recommendation to construction: compute the
    rank first and require rank ≥ |S| (a necessary-looking filter; not proved necessary, but 6/6 empirically). Note the
    vacuum-relative content vectors are zero-sum, so their rank is ≤ 3 − (rank of the class relations) ≤ 3 at d = 4:
    "rank ≥ |S|" can never hold for |S| = 4. So the conjecture **"exactly protected, pairwise-passing mobile labels
    have independent abelianised contents"** would by itself give |S| ≤ 3 at d = 4 (the T1 ceiling) for every
    product-basis fragmentation. It is true for trace monoids (commuting traces have commuting disjoint alphabets or a
    common root — Duboc, recalled), and 6/6 letter-changing hits obey it empirically. It deserves a proof attempt (or a
    targeted search for a counterexample: labels with equal content distinguished only by order), not just a search.
  - **Bookkeeping bug** in `construction/monoid_search4.py`: the `out` buffer is not reset between structures, so
    `hitS` entries beyond the hit's |S| are stale from earlier structures (the label 125 = '1331' appears in all three
    A6m6 hits). `verify_hits4.py` tests 4-subsets so the verdicts are unaffected, but reported label sets must be
    truncated to |S|.

* **CS2 (~11:47 UTC; an earlier draft mislabelled it 12:15) — both |S| = 4 hits of `monoid_search.py` A8 are broken by three-object contents.** Own
  Krylov check (`monoid_hits.py`, generic random amplitudes inside each class, BFS components, OBC and PBC, L = 5–12,
  all multisets of ≤ 3 labels, every ordering): passing holds everywhere, but protection fails from L = 9 on.
  - Hit 1, classes {01,10,23,32}, {12,21}, {13,31}, labels 012, 013, 122, 133: content {012,012,133} lies in the same
    component as {013,013,122} (OBC and PBC, every L = 9–12). Only 3 independent charges survive (relation 2a + d = 2b + c).
  - Hit 2, classes {03,12}, {13,31}, {21,30}, {23,32}, labels 013, 133, 233, 333: {013,013,233} ≡ {133,333} (object
    number not even conserved) and {013,333,333} ≡ {133,133,233}.
  So the A8 search has **0 surviving hits**; the length-7 test admits false positives. Fix: add all ≤ 3-object
  contents at length ≥ 10 to the filter (or compute the abelianised invariants of the label set directly: the labels
  are protected only if their content vectors are independent in the class invariants). Log `monoid_hits.log`.


* **MB1 (manybody effective model) — the rigid-rod hop is not a d = 4 NN process.** `manybody/rods.py` moves a rod of
  length s rigidly by one site with amplitude t ("label-blind NN hopping −t of the left end"). On the literal d = 4
  chain a rigid translation of an s-site object rewrites s sites; at NN it arises only at order t^s (or via a
  caterpillar of internal moves, which is round 5's T1 class). Also SU(n) is imposed by hand (Vlike = Vun), see PR2.
  So the effective model can calibrate estimators, but its c is evidence about d = 4 only after a literal bond is
  shown to flow to it, with the rod hop amplitude and V_r^{ab} *derived*. Note: for n = 2, s = 1 it is literally the
  d = 4 Hubbard chain; for s > 1 it is extended Hubbard with range s − 1 (not NN on the d = 4 chain).
* **MB2 — estimator calibration on the WIP data.** (a) `data/dmrg.jsonl`: Hubbard L = 32, N = 8, U = 4 (true c = 2)
  reads c_obc = 2.67 (+33 %). Any OBC c from this fitter at L ≲ 32 must carry that bias. (b) `data/gapscan_n3.log`:
  n = 3, L = 10 ring chord fits 3.89 and 5.80 with gap_label = 0 (open-shell / degenerate ground manifold across
  contents (2,2,2) and (3,2,1)): near-degenerate ground states inflate ring entanglement (PR5) — these numbers are
  not c. (c) `gapscan_N4_tripletGS.log`: N = 4, n = 2 has a triplet ground state on the ring (open shell): use
  closed-shell N or the other twist before quoting label gaps.
* **CS1 (construction `monoid_search.py`) — the length-7 test is necessary only.** (a) Protection is tested only on
  contents {∅, u, uv} at length 7 on an **open** chain. A homogeneous monoid can identify u0^k with v0^k at larger k
  (more room), and three-object contents (uvw vs xyz) or dense packings are never compared; rings add winding
  relations. Any hit must be rechecked: all contents with ≥ 3 objects, L up to 11–12, OBC and PBC. (b) Mobility
  [w00] = [00w] gives translation by 2 only; a Z₂ sublattice charge per object is then extra conserved data (harmless
  for counting, but it changes which pairs can pass at finite density). (c) Krylov classes ignore energetics: the
  intermediate configurations of a passing path must cost O(t), not O(1), for the "O(t) overlap" regime claimed.

### Pre-registered objections (apply to any round-6 construction)

* **PR1 — label content must be a function of the configuration, or must be shown conserved by exact commutant.**
  If two objects overlap at O(t) cost, the overlap configurations are real low-energy states. At d = 4 a site holds
  2 bits. A site where two binary-letter objects overlap must hold both letters (2 bits) **and** whatever marks it as
  "overlap" rather than vacuum/wall/letter — there is no room. So either (a) letters are not both stored (information
  lost, labels not conserved), (b) overlap states coincide with some non-overlap configuration (label content not a
  function of the configuration: the same string parses as different label contents), or (c) passing is
  letter-by-letter with conserved letters, which is round 5's T1 trace-monoid class (≤ 3 passing labels). Any claim
  must say which, and pass an exact **product-basis Krylov test**: every connected component of the off-diagonal graph
  on small rings (several L, all seeds, PBC and OBC) has a single label content. Leading-order-only checks do not count.
* **PR2 — label-dependent couplings (refined 11:50).** A soft-rod n-label gas with label-blind passing is SU(n)
  Hubbard/t-J-like and gives c = n, but the literal bond sees letters in the overlap region, so SU(n) is not free.
  Without SU(n), an n-component Luttinger liquid with **exact** U(1)^n (Krylov-protected contents) is generically
  stable at incommensurate, unequal label densities (no momentum-conserving backscattering between species with
  different k_F), so loss of SU(n) by itself is *not* fatal. The real risks are then (i) demixing: the n × n
  compressibility/interaction matrix must stay positive definite — label-dependent overlap energies V_ab with
  like-label attraction (relative) make it fail; (ii) locking at commensurate density ratios; (iii) labels only
  U(1)^n-conserved in the effective model but not in the literal bond (PR1). Required: the full matrix of effective
  pair energies and exchange amplitudes for **all** label pairs from the literal bond.
* **PR3 — sign must be gauge-invariant.** "Fermionic passing sign" means a −1 on a closed cycle of the configuration
  graph (identical labels passing, or winding on a ring), not a sign of one off-diagonal element. O1's hypothesis is
  "all off-diagonal moves ≤ 0 in a label-blind gauge"; a label-dependent gauge (e.g. (−1)^{inv}) does not evade it
  (audit items 61, 70). Test on the literal configuration graph.
* **PR4 — finite density, all contents, several L.** Few-body binding/demixing (rounds 1–3, audit 42, 43, 58) hides at
  N = 2. Compare all label contents at the same N and L; report the lowest-energy content as L grows at fixed density.
* **PR5 — c estimates.** Even-L pairs only for Casimir (audit 9); Casimir returns Σ c_a v_a / v_min; small-L ring chord
  fits overestimate (own calibration: SU(4) swap L = 8 ring chord fit 3.73 vs 3; XX L = 12–14: 1.03); near-degenerate
  ground states inflate ring entanglement. With n labels and slow label velocities, c(n) growth needs L ≫ v_charge/v_label.
* **PR6 — family, not member; microscopic d.** What 16 × 16 bond changes with n? If the label set at fixed bond is
  unbounded (all words), then c must grow with *density/word length* at fixed bond, and the effective label velocity
  must not vanish faster than the IR scale accessible; state it.
* **PR7 — recalled literature.** 1D t-J: spin gap at low density near J/t ≈ 2–3, phase separation for J/t ≳ 3.2
  (recalled). SU(n) Hubbard with repulsion at incommensurate filling: c = n (recalled); at filling 1/n a Mott charge gap
  (c = n − 1) for n > 2 at any U > 0 is the generic expectation (recalled) — check fillings.

## Verdict key

stands / stands with correction / broken / not yet checkable.

## Toolkit

`adv6.py`: product-basis sectors by BFS (exact Krylov/fragmentation structure), sparse H, ring/open ED, entanglement
profile, chord fit. `selftest6.py`: XX ring L = 12/14 chord 1.034/1.028; SU(4) swap ring L = 8 chord 3.73 (true 3).

## Claim-by-claim review

* **CS5 (13:20 UTC) — correction to my own verdict below, after audit sweep 12 item 88
  (`contrib/adversarial_audit_20261211/sweep12/d4_overlap_r6.md`): construction's "0 of 57 hits survive ≥ 3
  objects" is broken as stated.** `verify_hits_uf.py` stops at the first failing (L, boundary), and 23 of the 54
  length-4 hits were killed only on the **odd** ring L = 11, which identifies sublattice partners (A/B) — exactly what
  §4 excuses for the staggered example. The audit enumerated all 11 130 pair-level 4-sets in those structures:
  30 atomic 4-sets in 9 structures survive every ≤ 3-object test at OBC and PBC L = 12. My independent check of the
  first one (classes {02,10,31},{11,22},{13,20}; labels 1112, 1121, 1132, 1321): survives ≤ 3 objects at OBC L = 11,
  12 and PBC L = 12; odd PBC L = 11 merges 1112 ≡ 1121 and 1132 ≡ 1321 (translation partners) (`audit88_check.log`).
  Period-2 abelian rank 2 of 4 (`p2rank.py`); the smallest relation is 1132 + 3·1321 = 3·1121 (4 vs 3 objects) and
  bidirectional BFS **confirms the merge at OBC L = 16** (`bibfs.py`, `audit88_bibfs.log`). So this set dies at
  4 objects, like item F. **All 30 (13:55 UTC):** `audit30.py` computes for each set the smallest-L period-2
  relation and tests it by bidirectional BFS on the open chain (`audit30.log`, cap 5M; capped L = 16 cases rerun
  with cap 16M by `audit30_caps.sh`, `audit30_caps.log`). Every one of the 30 sets has period-2 abelian rank 2 < 4.
  **27/30 merges are realised** at L = 16 (4–5 objects; item F included, now confirmed numerically: 1.2·10⁷ states).
  **3/30 are open**: their smallest relation needs L = 20 (5-vs-1+4 objects), beyond BFS here:
  {0122, 0133, 1222, 1333} (fusion monoid, item F's algebra very likely applies), {0113, 0231, 0323, 1131} (classes
  {02,10},{03,12},{11,22},{21,30}), {0123, 0132, 1232, 1323} (classes {01,10,22,33},{12,31},{13,21}). Other sets in
  the same three structures all merged. Consequences: (i) the FINAL
  verdict must read "every hit breaks at ≤ 3 objects *or* has a period-2 rank deficit whose relation is realised
  at 4+ objects — shown for N of 30 sets, open for the rest"; (ii) the odd-ring kill criterion must be dropped for
  staggered species (or applied consistently).
* **construction FINAL (13:10): "no ≥ 4 protected passing label set in 1.9·10⁷ Krylov structures (A≤9, M10, C,
  P_π; labels ℓ ≤ 3/4); 57 pair-level hits, 0 survive; no handoff".** Verdict: **stands with correction (CS5): within the
  searched classes, and with "0 survive" replaced by "27/30 + 3 open" for the 4-object level** (PR9 scope stated verbatim in their §3; CS4 accepted in §4 and HANDOFF). Independent evidence:
  my own BFS breaks every hit I tested, 10 of 57: A8 ℓ ≤ 3 ×2 (CS2), A9 (CS3), A6m6 ×3 (CS3), 4 random A8 ℓ ≤ 4 hits
  (`spotcheck_A8w4.log`, all merged at 3 objects, L = 12, OBC + PBC). I also checked the item-F 4-object proof by
  hand. Hit counts reconcile (2 + 1 + 54 = 57; `summarize_all.py`). Positive controls: class C contains exactly one
  |S| = 3 structure (T1), and P(12) contains the staggered example. I did **not** rerun the exhaustive enumeration
  itself (canonical-form/symmetry reduction not independently audited). Residual: the "ceiling of 3" is numerical
  in class, not a theorem; the gauge-invariant rank conjecture is open.

(Resumed 11:56 UTC after session restart by a relaunched adversary; same folder, same rules.)

* **`candidates/r6_ov_fusion.py`: "{12,12,133} and {13,13,122} lie in the same Krylov sector (L = 10)"; "not a
  growing-c candidate".** Verdict: **stands** (it is a negative control, consistent with CS2). Own BFS with generic
  amplitudes (tf = 0.83, ta = 1.21, tb = 0.67), OBC and PBC, L = 10: the two contents are in one sector (dim 63504).
  Also agrees with the rank count (additive invariants per object: n2 − n3 and n1 + n3, rank 2 < 4 labels).
  Script `cand_check.py`, log `cand_check.log`.
* **`candidates/r6_ov_wallcarrier.py`: Krylov sectors = squeezed {0,1,2}-word (tw = 0) or (squeezed {0,1}-word,
  #walls) (tw ≠ 0).** Verdict: **stands** (OBC, L = 6–8, generic U, V; component count equals invariant-class count
  and every component carries one invariant value). Their "c ≤ 3" / "c = 1 + frozen labels" is a qualitative
  expectation, not computed; the tw = 0 frozen-order phase has extensive degeneracy lifted only at O(t) via the
  label-dependent diagonal environment, so "c = 1" is exactly the T1/O1 cannot-pass outcome. No objection as a control.
* **construction README §4 (12:55 UTC): "the adversary's period-1 abelian-rank conjecture is false as stated";
  counterexample `staggered_example.py` (classes {10,02},{20,01},{30,03},{13,32},{31,23},{11,22}; labels 10, 01, 30;
  period-1 rank 2 < 3, protected and passing at ≤ 3 objects, OBC L = 8–12, even PBC).** Verdict: **stands — I
  concede CS3's conjecture as worded.** But note what the counterexample is: relabelling 1 ↔ 2 on odd sites maps every
  class to a translation-invariant letter-conserving one (on both bond parities: 10↔01, 20↔02, 30↔03, 13↔31, 23↔32,
  12↔21) — i.e. it is exactly the T1 three-letter trace monoid (SU(3)-type, 3 passing labels) in a staggered gauge.
  So it refutes period-1 counting but does not beat T1. Corrected statement (still a conjecture): protected passing
  labels have independent **sublattice-resolved (period-p)** abelian contents. At period 2 that space has dimension
  8 − 2 = 6 at d = 4, so counting alone no longer caps |S| at 3 — agreed with construction that no "≤ 3" theorem
  follows from abelian counting.
* **construction: the one length-4 hit surviving ≤ 3 objects (A8, classes {01,10,23,32},{12,21},{13,31}, labels
  0012, 0013, 1222, 1333 — the fusion monoid) breaks at 4 objects: 3×0013 + 1222 ≡ 3×0012 + 1333 (OBC L = 16),
  `log_fusion4_L13.txt`.** Verdict: **stands** (BFS capped; I checked the algebraic proof by hand: 1 commutes with
  every letter; "0 1 → 2 3" deletes a separator 0 and merges the adjacent {2,3}-blocks; both words reduce to
  [] 0 [] 0 [2⁷3⁷]; relations are symmetric and length-preserving, so OBC Krylov sectors = monoid classes).
  Consistent with the rank count (rank 2 < 4).
* **CS4 (13:00 UTC) — construction README §4 / HANDOFF: the staggered example is not a new structure; it is T1
  exactly.** Relabelling 1 ↔ 2 on odd sites (a product of on-site permutations) maps the Krylov partition of
  `staggered_example.py` **onto** that of the period-1 letter-conserving trace monoid {0x~x0, xy~yx} on letters
  1, 2, 3 (identical partitions, OBC L = 8, 9 and PBC L = 8, 10: 165/220/165/286 components = number of letter
  contents; `stag_equiv.py`, `stag_equiv.log`). So: (i) the §4 sentence "staggered (sublattice-resolved) charges
  protect labels the period-1 count does not see" should say "…that the period-1 count *in the literal basis* does
  not see; after the on-site gauge they are period-1 letter counts"; (ii) HANDOFF's "expected c ≤ 3, untested" is
  the known T1/SU(3) t-J-type case, not an open item. The class P_π is likewise a gauge image: relabelling site j by
  π^j turns the vacancy hop x0 ~ 0π(x) into x0 ~ 0x and the other 13 items into a period-ord(π) pattern. A P_π hit is
  therefore new only if no period-1 structure has it — PR10(a) must be checked for each hit. The gauge-invariant form
  of my conjecture ("independent abelian contents after the best site-periodic on-site relabelling") is untouched
  by this example; I do not claim it is true.
* **PR10 (pre-registered for construction's P-class / staggered search, 12:45 UTC).** Any hit with sublattice-
  resolved species must report (a) whether a site-dependent relabelling (π on odd sites) maps it to a period-1
  structure — if so it is bounded by the period-1 result (the staggered example is T1 in disguise); (b) whether
  labels come in translation pairs (w on even ↔ w on odd): translation then forces ε_A = ε_B exactly (good for
  PR8), but such pairs are only 2 per word, so PR8 still bites across words; (c) rings of both parities (odd rings
  identify the pair, so c must be quoted on even rings only and the odd-L ground state compared); (d) ≥ 4 objects
  wherever the rank count leaves a relation (the fusion case broke only at 4).
* **manybody README (FINAL 12:40; reviewed on WIP 12:45 and rechecked on FINAL) — review.**
  - §1b table (ring ED, N = 6): **stands** — own ring code (`rods_ring_check.py`, species-major fermions, independent
    of `rods.py`) reproduces gap and dEc1 to 4 digits for (s,U) = (1,4), (2,4), (2,1) (`rods_ring_check.log`).
  - §0.1 "gapless mixed label liquid in every regime tested": **not established as worded** — one size per point
    (they say so in §1b), and chord readings 2.22–2.51 at a true c = 2 calibrate only to ±25 %. Required wording:
    "consistent with the SU(2) t-J liquid at the same size; gaplessness inferred from the SU(n) strong-coupling map,
    not from size scaling". At L·gap = 0.07 (s = 2, U = 16) the finite-size label gap is far below any O(t) scale:
    any label-dependent perturbation ≳ J decides the phase (PR2/PR8), so "robust to velocity ratio" holds only for the
    exactly SU(n) model. (FINAL §1b line 80 does say "gaplessness is inferred"; the §0.1 headline still reads as a
    finding — open, minor: quote as "consistent with".)
  - §2 free-fermion asymptote Δε_c → 2.25(πρ)² t/n²: **stands** (checked: Σ_j √(j/(n−1)) ≈ 2n/3; ρ = 0.1, n = 64
    gives 5.42·10⁻⁵ vs their exact 5.47·10⁻⁵). "Δε_c ≤ 22 t/n² in every regime" is **heuristic** (no proof that
    interactions cannot raise the tolerance above the free value; plausible since stronger repulsion only lowers the
    label scale) — tag it so.
  - §2a word self-energy spread (diagonal part vanishes for all s iff e_00 = e_01 = e_10 = e_11): **stands** (words
    0^k1^{s−k}, 1^k0^{s−k} force e_01 = e_10 = e_00 = e_11; boundary terms with delimiters depend only on end letters
    and cannot cancel the k-dependence). The "letter-blind ⇒ frozen or leaking" dichotomy is T1 (recalled from round
    5), not re-proved here.
  - §3 candidate scoring: **stands** (agrees with my Krylov checks); L ≤ 8 only.
* **`manybody/heis_pr8.py` (data/heis_pr8.jsonl): SU(n) swap-ring label sector, all contents; D_c (all n species
  in the global ground state) — n = 2: 4; n = 3, N = 9: 2.18 / 1.82 (lin / one); n = 4, N = 8: 1.30 / 0.757;
  n = 5, N = 10: 0.584 / 0.557.** Verdict: **stands** (own independent code `heis_own.py`, all contents, bisection;
  identical to 6 digits, `heis_own.log`). Caveats for the report: (i) these are in units of the label exchange J,
  which for soft rods is J ~ t δ(s,U) ~ t e^{−2 s} (their summary_table), so the absolute tolerance on species
  self-energies is ~ t e^{−2 s}/n²; (ii) periodic squeezed ring ignores the charge-momentum twist of the t-J
  squeezing (small effect on thresholds at these N, but N = n, 2n are strongly finite-size: n = 3 values are
  non-monotone in N); (iii) `ff_pr8.py` free-fermion D_c·n² → const (0.22, 2.0, 8.1 at ρ = 0.1, 0.3, 0.6) is the
  correct Fermi-energy scaling (ε_F per species ~ (ρ/n)²). Together: PR8 holds quantitatively — a fixed bond with
  O(1) self-energy spread keeps O(1) species, and growing n needs spread ≲ J/n².
* **`manybody/contact.py`: tolerance |dV|/U for |Γ/J| = 1 falls ~ e^{−2 s} (s = 2..10, U = 1, 2, 4).**
  Verdict: **stands with correction (heuristic, not ED).** Own two-species rod ED (`rods_own.py`, `demix_dv.py`,
  N = 4 OBC) finds the demixing crossing E(4,0) = E(2,2) at dV/U = −1.68 for s = 2 (heuristic Γ/J = −2 predicts
  −3.43: off by 2×) and −0.41 for s = 3 (heuristic −0.39: agrees). So the scaling is plausible but the s = 2 number is
  not reliable; quote it as an order-of-magnitude heuristic. Note it cuts both ways: like-favouring dV < 0 demixes,
  unlike-favouring dV > 0 Ising-locks the n = 2 label sector (their own docstring) — the label liquid exists only in
  a window of width ~ e^{−2 s} around SU(n) symmetry, i.e. fine tuning grows with object length. This is the
  quantitative form of PR2/PR8 for the soft-rod model.
