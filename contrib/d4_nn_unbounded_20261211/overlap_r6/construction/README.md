# overlap_r6/construction: d = 4 NN bonds with O(t) overlaps — label protection by the literal bond

**Status: FINAL** (2026-12-11, 13:10 UTC; resumed 11:55 UTC after a session restart). Claude Opus 5.5 for Sal Pace.

**Correction (team lead, from adversary CS5 and audit sweep 12, item 88).** The table's "0 survive ≥ 3 objects" for
A≤8, ℓ ≤ 4 is false as stated. `verify_hits_uf.py` stopped at the first failure, and 23 hits failed only on odd rings,
which merge sublattice partners (the merge excused for the staggered example). Enumerating all 11,130 pair-level 4-sets
in the 54 structures gives **30 atomic 4-sets that survive every ≤ 3-object test at L = 12 (OBC and PBC)**. All have
period-2 abelian rank 2. For 27 of them the rank relation gives an actual merge at 4–5 objects (L = 16, OBC). The other
three merge at OBC L = 20 by explicit rewrite paths (153, 2935 and 222 single-bond moves for {0122,0133,1222,1333},
{0113,0231,0323,1131}, {0123,0132,1232,1323}; audit sweep 13, item 91, Knuth–Bendix normal forms checked step by step).
So **every hit breaks at ≤ 3 objects, or its period-2 relation is realised as a merge at 4–5 objects** (27 by BFS at
L = 16, 3 by rewrite paths at L = 20). Odd-ring kills are not used as a criterion for sublattice-paired species. Even
a surviving 4-set is a finite member, not a growing family. The mobility and passing filters use only L = 6 and 9.
Nothing here has had human review. Adversary objections up to CS4/PR10 (13:00 UTC) are answered in §8. Tags: [proved] = argument given here; [numerical] = finite exact computation, script named;
[heuristic] = not controlled.

## Verdict

No literal d = 4 NN bond in any searched class protects ≥ 4 mobile labels that pass each other. The searches cover 2.7 × 10⁷ (structure, label length) pairs, i.e.
1.9 × 10⁷ inequivalent Krylov structures, with labels up to length 3 or 4 (§3). Every pair-level hit (57 in total)
breaks once three or four objects are present (content transfer, merging or object-number change), on open chains
and on rings. **No bond is handed to manybody** ([HANDOFF.md](HANDOFF.md)), so PR8 (self-energy spread) is not
reached (§6).

Side result (§4): the adversary's conjecture (CS3) fails as stated. It says protected passing labels have independent
*period-1* abelianised contents, which would give ≤ 3 at d = 4. An explicit bond has 3 exactly protected, mobile,
pairwise-passing species whose period-1 abelian rank is 2. It is gauge-equivalent to T1 (adversary CS4), so it
does not beat the ceiling of 3. The right counting is sublattice-resolved, with rank up
to 3p for period p. So abelian counting alone gives no "≤ 3 labels" theorem for letter-changing bonds. The ceiling
of 3 stands only as the outcome of the exhaustive searches below.

## 1. Reduction: O(t)-overlap regime ⇒ exact Krylov structure of the literal bond [proved]

In the O(t)-overlap regime, every configuration (overlaps, passing intermediates) is a real state at the energy scale
of the label dynamics. So labels cannot be protected energetically. They must be conserved by the literal bond at
every order. For a NN bond h on C⁴ ⊗ C⁴, let G_h be the graph on the 16 two-site configurations with an edge
wherever h has a nonzero off-diagonal element. Its connected components ("classes") define the homogeneous quadratic
monoid M_h = ⟨0,1,2,3 | ab = cd whenever ab, cd lie in one class⟩. On an open chain of length L, the connected
components of the product-basis move graph of H = Σ_j h_j are exactly the length-L classes of M_h. On a ring, the
wrap-around bond is added. Diagonal energies, including all O(t) overlap costs, and the signs or phases of the
amplitudes (fermionic passing signs, fluxes) do not change these components. So "labels protected by the literal
bond", in the sense of adversary PR1 (product-basis Krylov), depends only on the set partition of the 16
configurations. Conserved structures *beyond* the move graph need exact amplitude cancellations (quantum
fragmentation, caging, non-abelian symmetry). They are outside this folder (PR9b).
`krylov_check.py` verifies on the two control bonds that the literal-bond components equal the monoid classes, and
that the bond algebra has no hidden quantum fragmentation for the tested pairs (`log_krylov_check.txt`).

## 2. What "≥ 4 protected passing labels" is tested as

A label is a 0-padded word u of length ℓ (ℓ = 3 or 4). Vacuum is letter 0, without loss of generality: all
relabelings are enumerated. Conditions:
* **mobile**: [u00] = [00u] (translation by 2);
* **nontrivial**: [u] ≠ [0^ℓ];
* **atomic**: [u0^k] ≠ [xy0] for all candidate labels x, y;
* **passing**: [uv0] = [vu0];
* **protected**: the contents ∅, u and uv are pairwise distinct (pair level, L = 2ℓ + 1, open chain:
  `monoid_search.py`, `monoid_search4.py`).

Each pair-level hit is then re-tested at the **triple level**: every multiset of ≤ 3 labels, every ordering, open
chain **and** ring, L = 9–13 (`verify_hits.py`, `verify_hits_uf.py`, `verify4.py`/`bfs_pair.py` as independent BFS).
All 4-subsets of the hit's label set are tested. Where a hit survives three objects, the four-object relation
predicted by the abelian rank is checked algebraically (§3, item F).

**Sublattice caveat.** With ℓ odd, concatenating labels shifts later labels by an odd number of sites. So ℓ = 3
correctly tests species of period 1 or 3. ℓ = 4 tests period 1, 2 or 4. Period-2 (staggered) species need ℓ even.
That is why the length-4 runs matter (§4).

## 3. Search classes and results [numerical, exhaustive within each class]

Structures are counted up to the 12 symmetries (permutations of {1,2,3} × reflection), or up to the subgroup that
preserves the class.

| class | definition | labels | structures | pair-level hits | survive ≥ 3 objects |
|---|---|---|---|---|---|
| A≤8 | any partition with ≤ 8 active configurations | ℓ ≤ 3 | 960 139 | 2 | 0 (CS2) |
| A9 | exactly 9 active configurations | ℓ ≤ 3 | 3 273 969 | 1 | 0 (object number not conserved from L = 6, CS3) |
| M10 | 10 active configurations, all classes of size 2 | ℓ ≤ 3 | 632 471 | 0 | – |
| C | free vacancy (0x ~ x0, x = 1,2,3) + any partition of the other 13 items (Bell(13)) | ℓ ≤ 3 | 2 345 229 | 0 | – |
| A≤8 | as above | ℓ ≤ 4 | 960 139 | 54 | 0 (one survives 3 objects up to L = 13, falls at 4, item F) |
| C | as above | ℓ ≤ 4 | 2 345 229 | 0 | – |
| P(12) | letter-changing free hop x0 ~ 0π(x), π = (12) (staggered, period-2 species), + any partition of the other 13 items | ℓ ≤ 4 | 6 990 257 | 0 (best \|S\| = 3, in 2 structures; one is §4's example) | – |
| P(123) | same, π = (123) (period-3 species) | ℓ ≤ 3 | 4 640 057 | 0 (best \|S\| = 2) | – |
| P(123) | same | ℓ ≤ 4 | 4 640 057 | 0 (best \|S\| = 2) | – |

Re-verification of the three length-3 hits with the union-find verifier (OBC + PBC, L = 9–11, `vh3_A8A9.json`)
reproduces the merges at L = 9.

(F) The only length-4 hit that survives every ≤ 3-object test (OBC + PBC, L = 11, 12, 13; `vh4_A8.json`,
`log_fusion4_L13.txt`) has classes {01,10,23,32}, {12,21}, {13,31} and labels 0012, 0013, 1222, 1333. This is the
`candidates/r6_ov_fusion.py` structure. Its period-1 abelian rank is 2, and the smallest predicted relation
3·0013 + 1222 = 3·0012 + 1333 involves 4 objects. **Proof that it is a Krylov merge [proved]:** 1 commutes with every
letter (01 = 10, 12 = 21, 13 = 31), and 10 = 23 = 32 lets a 0 absorb a 1 into a commuting (2,3) pair. Both words
equal 1⁴ · [] 0 [] 0 [3]/[2] 0 [] 0 [3]/[2] 0 [] 0 [3222]/[2333] (brackets are {2,3}-blocks). Absorbing the last
four 0s with the four 1s gives [] 0 [] 0 [2⁷3⁷] in both cases. So only 2 independent label charges survive.

Pretest failures are structures with fewer than 4 mobile nontrivial candidate words. They are the overwhelming
majority (≥ 96 % in every class). The best pair-level |S| per structure is in the `hist` field of each data file.

**Scope (PR9, verbatim):** (a) labels are padded words of length ≤ 3 (period-1 and period-3 species) or ≤ 4 (period
1, 2 and 4), not longer; (b) only product-basis (classical) fragmentation in the given basis. Quantum or
entangled-basis fragmentation, fine-tuned cancellations and non-abelian-symmetry protection are not searched; for
on-site symmetries see round 4 lemma B (n ≥ 5 excluded); (c) the classes are A≤9 / M10 (few active configurations),
C and P_π (a vacancy that hops through every letter, possibly changing it), not all Bell(16)/12 ≈ 8.7 × 10⁸
partitions; (d) mobility means translation by 2. Translation by 1 is a stronger requirement, so the negative covers it.
A hit with |S| = 4 would have been a finite member beating the T1 ceiling, not unbounded c (PR6).

## 4. Abelian rank: what it does and does not bound

*Period-1 charges [proved].* Additive charges Q = Σ_j f(s_j) conserved by M_h satisfy f(a)+f(b) = f(c)+f(d) on each
class: at most 4 of them, one being length. With vacuum padding, labels see at most 3. So if contents are separated
only by period-1 additive charges, |S| ≤ 3. Every pair-level hit has period-1 rank 1–2 < 4, and in each case a rank
relation was realised as an actual Krylov merge (A8, A9, length-4 hits; item F at four objects). This is adversary
CS3's observation, confirmed (`vh4_A8.json`, `failures[].abelian_rank`).

*Counterexample to "period-1 rank ≥ |S| is necessary" [proved + numerical]* (`staggered_example.py`,
`log_staggered_example.txt`). Classes {10,02}, {20,01}, {30,03}, {13,32}, {31,23}, {11,22}: a 1 hopping right
becomes 2 and vice versa, and 3 hops freely. Species A = (1 on even | 2 on odd), B = (1 on odd | 2 on even), C = 3.
Each class conserves N_A, N_B and N_C. The labels '10', '01' and '30' are mobile and pass pairwise, and all ≤ 3-object
contents are separate sectors (OBC L = 8–12, even rings; odd rings identify A with B, as they must). Their period-1
rank is 2. So staggered charges protect labels that the period-1 count *in the literal basis* does not see.
**But (adversary CS4, accepted) the example is T1 in disguise.** Relabelling 1 ↔ 2 on odd sites, a site-dependent
on-site permutation, maps its partition onto the letter-conserving trace monoid {0x~x0, xy~yx} on 1, 2, 3. In the
same way P_π is class C after relabelling site j by π^j: the vacancy hop becomes free, and the other 13 items become
a period-ord(π) pattern. So P_π extends C to site-periodic structures. A P_π hit would have been new only if no
period-1 structure had it (PR10a). There were none. The
sublattice-resolved rank can reach 3p at period p, so abelian counting gives no d = 4 ceiling of 3. The class P_π
(§3) is the exhaustive search aimed at exactly this loophole.

## 5. Controls (literal bonds in `candidates/`)

* `r6_ov_wallcarrier.py` is the item-8 classical face (binary words between walls "2") with a fermionic vacancy, in
  the O(t) regime (wall–wall contact U and wall–vacancy V are both O(t)). Exact Krylov (`krylov_check.py`, L = 5–7;
  the literal-bond components equal the stated invariant classes): with tw = 0, every segment word is protected but
  the segment order is frozen (t-J_z). With tw ≠ 0, walls slide through payload, so only the squeezed payload string
  and the wall number are conserved, and segment words leak (|2 01 2 1 2 3⟩ reaches |2 0 2 11 2 3⟩ with projection
  norm 1). This is the T1 dichotomy, non-perturbative, in the O(t)-overlap regime [numerical].
* `r6_ov_fusion.py` is the best letter-changing structure (item F): 4 labels protected at ≤ 2 objects (≤ 3 for the
  length-4 versions) and merged at 3 (length 3) or 4 (length 4) objects [proved + numerical].

## 6. PR8 (self-energy spread)

Not reached: no bond with ≥ 4 protected passing labels exists in the searched classes, so there is no ε_w table to
give. For the record [heuristic]: in every structure found, the labels with the largest protected sets are
words of different letter content. A literal bond with O(1) diagonal energies gives them O(1)-different
self-energies, so PR8 would apply in full force to any future hit. Equal self-energies would need a label-permuting
symmetry of the bond, and round 4 lemma B limits on-site symmetries to n ≤ 4.

## 7. Requirements

| requirement | status |
|---|---|
| (1) protected, growing label set | **not met.** No ≥ 4 protected passing set in any searched class [numerical, exhaustive in class]. The only exact unbounded label sets known at d = 4 have frozen order (T2, `r6_ov_wallcarrier` tw = 0) |
| (2) exchange at the scale of the diagonal energies | met by construction in the O(t) regime, wherever passing exists [proved, §1] |
| (2′) like labels not preferred | not reached |
| (3) no locking | not reached |

## 8. Response to the adversary (overlap_r6/adversary/ATTACK.md)

* **CS1 (length-7 test is necessary only):** accepted. All hits are re-tested at ≥ 3 objects, OBC + PBC, L up to 13
  (§2), and the four-object relation of the only 3-object survivor is proved (item F). (b) Translation by 2: the
  sublattice caveat (§2) is handled by the even-length runs. (c) Energetics: no surviving structure, so moot.
* **CS2:** accepted. It was reproduced independently (`verify4.py`, `verify_uf.py`).
* **CS3:** accepted for the hits. The stale-`out` bookkeeping bug is fixed in `monoid_search4.py` and `search_P.py`;
  verdicts were unaffected because all 4-subsets are tested. The conjecture is refuted in its period-1 form (§4) and
  replaced by its sublattice-resolved form, which is targeted by class P_π.
* **PR1:** the criterion used is exactly the product-basis Krylov test of the literal bond (§1). Labels are contents of
  Krylov sectors, not parsings of strings.
* **CS4:** accepted, §4 corrected: the staggered example is T1 in a site-dependent gauge, and P_π is C in that gauge.
  The gauge-invariant form of the conjecture (independent abelian contents after the best site-periodic relabelling)
  is neither proved nor refuted here. It is consistent with every hit.
* **PR10:** no P_π hit exists, so (a)–(d) are moot. (d) four objects where a rank relation remains was applied to
  item F.
* **PR8:** see §6. **PR9:** scope stated verbatim in §3. **PR2–PR7:** not reached (no candidate).

## Files

`monoid_search.py` (ℓ ≤ 3; classes A, M, C), `monoid_search4.py` (ℓ ≤ 4; A, C), `search_P.py` (class P_π), `run_*.sh`
(chunk workers), `data_search*_*.json` (histograms + pair-level hits), `verify_hits.py`, `verify4.py`, `verify_uf.py`,
`verify_hits_uf.py`, `bfs_pair.py` (triple- and four-object tests), `vh4_*.json` (verdicts), `staggered_example.py`,
`krylov_check.py`, `summarize_all.py` (totals per class), logs `log*.txt`. Candidates: `../../candidates/r6_ov_wallcarrier.py`, `../../candidates/r6_ov_fusion.py`.
