# K8 check and scaling with m

Claude Opus 5.5 (`mscale` worker) for Sal Pace, 2026-12-11. Part of [the midrange-labels study](../README.md); follows
README items 10–15 and [REVIEW2](../adversary/round2/REVIEW2.md). Tags: **[proved]** complete argument here or cited;
**[numerical]** scripts below; **[heuristic]** interpretation. Not adversarially reviewed.

## Summary

* **K8 three-body term: not a wrap-around artefact [numerical].** At L = 16, 20 and 24 (N ≤ 3 external, exact N-cap,
  translation-reduced), the K8 route gives at ε⁶ the same span-12, residue-changing three-particle term,
  {0,6,10} ↔ {1,5,11}, with amplitude −0.125 = (2/3)·J2. It is K8 leg 1 acting on a gap-6 pair, followed by the
  reversed leg 2 acting on a gap-3 chain formed with a spectator at distance 4. Its ratio to J2 is fixed by the same
  product of leg amplitudes b₁b₂. No range-≤8 ε⁶ counterterm can cancel it. **K8 is therefore not a clean q=1 0↔2
  swap**, and README item 14's q=1 realisability is open again.
* **Everything else in K8 + q1_heavy_R8 + diagonal jets is clean at ε⁶ [numerical, L = 16, 20, 24].** K_m is
  unchanged (−t for each hop by 4). The exchanges are J = −1/4 (gap 5 ↔ 7) and J2 = −3/16 (gap 6 → 6, shift ±2),
  with no dependence on spectators. There are no one-body residue hops, cross terms are below 4e-15 (L = 16, 20; L=24 ran base/swap/all only), and the
  three-body diagonal is additive. The contacts come out at V(4..7) = (−2, −2.25, −2.375, −2.25), not exactly equal:
  the composites add diagonal shifts J on gaps 5 and 7 and 2·J2 on gap 6. Re-tuning the range-6/8 diagonal jets by
  (+1/4, +3/8, +1/4) restores exact equality (lemma L6). At ε⁷ only N-changing terms appear (0.333 irreducible, as at
  L=16).
* **m-scaling.** The swap with residue difference k needs span s_k. For m=5 the k=2 swap needs s=16, so a two-jet
  insertion needs R ≥ 9 [proved, kinematic]. At R ≤ 8, direct and two-jet insertions therefore cover m=3 (clean), m=4
  (k=2 swap currently has no clean route) and m=6 (kinematically allowed at R=8 for every k; not constructed). They
  cannot cover m=5, or m=7 and m=8 under the conjectured final spaces.
* **Word model, generalised to m = 3..6 [numerical; phenomenological for m ≥ 5].** At equal contacts, weak exchange
  (J ≲ 0.25t) favours the composition with all m residues for every m = 3..6 at N = m. At m=6, L/N=12, and at m=5
  with N = m+1, this is lost by J = 0.5t. The lead does not grow with m.
* **No growing-c family** is suggested at fixed R ≤ 8 [heuristic].

## 1. K8 check (`khier.py`, `ana6.py`, `ana3.py`)

**Method.** `khier.py` re-implements the adversary's hierarchy (advhier.py). It uses the same NN chain
(`micro.default_jets(1)`), the same pattern jets and the same des Cloizeaux H_eff, and imports advhier's
`classify/irreducible` for the verdict. Its stage 1 (blockade, diagonal D) is sparse on the basis N ≤ NCAP. Stages 2
and 3 (dense P∖P2 and P2∖P4 inverses) are done per lattice momentum on orbit representatives. Real-space H_eff
elements for external N ≤ 3 are rebuilt by inverse Fourier transform.

* **Exactness of the cap.** An order-k vertex changes N by at most k. The leading operators of stages 2 and 3 conserve
  N; this is checked at run time (`S0_Nchange = K0_Nchange = 0`). An order-n element between N=3 states therefore
  visits N ≤ 3 + ⌊n/2⌋. NCAP = 6 is exact through ε⁷ for N ≤ 3 [proved bookkeeping + runtime check].
* **Validation.** At L=16 the code reproduces every number in `c_combo_K8_L16_b1.0.log`: 0.25, 0.1875, 0.125,
  ε⁷ 0.3333, cross terms 4e-15 (ε⁶) and 0.0625 (ε⁷). NCAP = 6 and 7 give identical results.

**Results.**

| L | dims (basis / P orbits) | ε⁶ swap-route content (N ≤ 3) | runtime |
|---|---|---|---|
| 16 | 14 893 / 138 | J2 = −0.1875, diag shift 0.375, **3-body Na-changing −0.125** | 4 s |
| 20 | 137 979 / 573 | identical; 3-body term (0,4,10)→(5,9,19) = {0,4,10}→{−1,5,9}, 0.125 | 35 s (5 cases) |
| 24 | 190 051 / 1 972 | identical (base, swap, all): {0,4,10}→{−1,5,9}, 0.125; J, J2, contacts as at L=20 | 11 min (3 cases, 2 threads) |

**The three-body term [numerical; mechanism by hand].** Start from {0,4,10}: a gap-4 like contact followed by a gap-6
pair.

1. Leg 1 ({x,x+6} → {x−1,x+2,x+5}, x=4) takes it to {0,3,6,9}, a four-chain of gap-3 bonds in P2∖P4. It costs ε⁴,
   the same as the ordinary K8 intermediate.
2. Reversed leg 2 ({x−1,x+2,x+5} → {x−2,x+4}, x=1) then acts on the triple {0,3,6}, giving {−1,5,9}.

The net move is {0,4,10} → {−1,5,9}: changed-site span 12, residues {0,0,2} → {3,1,1}. Its amplitude is −b₁b₂/8,
against J2 = −3b₁b₂/16. On the 16-ring, {−1,5,9} = {5,9,15}, which is why it looked like a global translation.
`ana3.py` lists every N=3 off-diagonal element of (all − base). There are exactly three shapes: J with a spectator, J2
with a spectator, and this term with its h.c. Its mirror image is its own h.c., so combining K8 with the mirrored route
cannot cancel it.

**Consequence [heuristic].** At ε⁶ the q=1 model with K8 does not conserve residue content. The process takes the
word (a, a, a+2) at contacts (gap 4, gap 6) to (a+3, a+1, a+1) at a relative amplitude of 2/3·J2. The
composition-resolved allmix/REVIEW2 scans (item 13) assume conservation, so they do not describe this route. Removing
the term needs one of: a range-12 ε⁶ term, another composite with the same matrix element, or a different
intermediate. Any gap-3-chain intermediate has the same spectator-merge channel. None of these was searched here.

## 2. Scaling with m

### (a) Microscopic data for m ≥ 5 (from the repo; no new NN hierarchy run)

* **Final space [numerical, cited].** [HIGHER_ORDER.md](../../qubit_resonance_hierarchy_20261116/HIGHER_ORDER.md)
  finds that the sixth-order zero space for q5 = 5−2√5 and q6 = 1/3 forbids every gap 1–8 except m. Allowed gaps are
  {m} ∪ {≥ 9}. Odd orders vanish through order 7.
* **First dynamics [numerical, cited].** K_m and the label-diagonal energies first appear together at order r⁸, so
  o_m = 8. The hop amplitudes are t5 = 2048/[3(123+55√5)] ≈ 2.775 and t6 = 832/2187 ≈ 0.380. These come from open
  intervals L=10–16 and compatible rings (m=5: L=10, 15; m=6: L=12), with no correlated or number-changing entry at r⁸.
* **Diagonal [numerical, cited].** V_diag ≥ 0, and like gaps have U = 0. The unlike pair potentials come from
  `d4_nn_unbounded_20261211/ladders_r2/effective/vdiag_m56.py`:
  * m=5: U(9, 11, 12, 13, 14) = (2.20, 2.27, 2.78, 2.35, 0.14)·t5;
  * m=6: U(9, 10, 11, 13, 14, 15) = (11.4, 7.7, 2.2, 2.2, 2.5, 0.44)·t6.
  So the bare chain is like-favouring at m=5 and m=6, as it is at m=3 and m=4.
* **What was not run.** The NN hierarchy itself for q5/q6 was not re-run. The repo's m=5,6 runs (model.py, open
  L ≤ 16) are the only source, and an independent check would need the general-q default jets. `micro.default_jets`
  covers only q=1,3.

### (b) Minimal span of each label swap (`swapspan.py` → `swapspan.json`, 4 s)

On the final space, the gap between consecutive particles is ≡ their label difference (mod m). A swap of difference k
takes a gap ≡ k to a gap ≡ −k.

* **s_k.** The minimal two-particle span; 3-particle moves were enumerated for m ≤ 5 and never shorter.
* **Two-jet R.** The smallest range of a two-jet composite through any hierarchy level, using ordercount's window
  rule. It is kinematic only and does not test cleanliness. The union bound R ≥ ⌈(s_k+1)/2⌉ is attained in every
  case [proved, kinematic].

| m | o_m | allowed gaps | s_k for k = 1, 2, …, ⌊m/2⌋ | two-jet min R per k | direct (R ≥ max s_k) | all swaps at R ≤ 8? |
|---|---|---|---|---|---|---|
| 3 | 6 | 3, ≥5 | 8 | 5 | 8 | **yes**: direct range-8 jet, clean (README item 2) |
| 4 | 6 | ≥4 | 9, 9 | 6, 5 | 9 | k=1 yes (q1_heavy_R8, clean); **k=2: K8 has the ε⁶ 3-body defect, so open** |
| 5 | 8 | 5, ≥9 | 12, **16** | 7, **9** | 16 | **no**: k=2 needs R ≥ 9 for any direct or two-jet insertion |
| 6 | 8 | 6, ≥9 | 14, 15, 13 | 8, 8, 7 | 15 | kinematically yes (two-jet, R=8 for k=1,2); nothing constructed |
| 7* | 8 | 7, ≥9 | 16, 15, 15 | 9, 9, 8 | 16 | no (k=1,2 need R ≥ 9) |
| 8* | 8 | ≥8 | 17, 17, 17, 17 | 10, 10, 10, 9 | 17 | no |

\* Conjectured doubling pattern for the final space (ordercount §5), not established.

The minimal contact gap is gmin(k). At m=5, gmin = 11, 12, 13 and 9 for k = 1, 2, 3 and 4.

The k=2 swap at m=5 pairs the contacts 12 ↔ 13. Both are long, which is why it is so expensive. At m=6 the expensive
pair is k=2 (10 ↔ 14). The pattern is non-monotone in m because the allowed set {m} ∪ {≥ 9} jumps. For m ≥ 9 every
allowed gap is ≥ m, and s_k ≥ m + 3 for all k, so two-jet insertions need R ≳ (m+4)/2 [proved for m ≥ 9 under the
conjectured space].

### (c) Generalised equal-contact word model (`gm.py`, `gmscan.py` → `gmscan_m*_L*_N*.json`)

**[phenomenological for m ≥ 5]** The ingredients are:

* gaps restricted to the allowed set above;
* K_m hops ±m with amplitude −t, plus 2t per particle;
* equal contacts: −2t for every allowed gap g with g − m not allowed, so every residue word is t × a graph Laplacian
  (exact zero mode at J = 0, verified);
* for every k, swaps gmin(k) ↔ gmin(−k) with amplitude J. New left site x + s, with s ≡ k (mod m) and span ≤ s_k + 2.

At m = 3 and 4 this rule reproduces the derived move sets exactly (q=3 XL+XS, q=1 XL+X02). `gm_test.py` agrees with the
adversary's `med.py` to 1e-14: q=1 L=32 1111/0112/0022 at J=0.1; q=3 L=36 123/033 at J=0.25.

For m ≥ 5 the amplitudes, the equal-contact tuning and even the move set are assumptions. The microscopic contacts are
unequal (U above) and no swap has been derived.

The table gives ground compositions at t = 1, minimised over all compositions:

* la: E(best composition missing a residue) − E(best with all m residues), positive when all-m mixing is favoured;
* l2: lead over the best composition with ≤ 2 residues.

| m | L, N (L/N) | J = 0.05 | J = 0.1 | J = 0.25 | J = 0.5 | J = 1 |
|---|---|---|---|---|---|---|
| 3 | 36, 3 (12) | 111, la .036 | 111, .068 | 111, .146 | 111, .248 | 111, .397 |
| 3 | 36, 6 (6) | 123, .023 | 123, .041 | 123, .065 | 123, .029 | **033** (−.18) |
| 4 | 48, 4 (12) | 1111, .020 | 1111, .038 | 1111, .086 | 1111, .153 | 1111, .264 |
| 4 | 56, 4 (14) | 1111, .016 | 1111, .032 | 1111, .073 | 1111, .138 | 1111, .257 |
| 4 | 48, 6 (8) | 1212, .013 (l2 .063) | 1212, .025 (.124) | 1212, .057 | 1122, .099 | 1122, .165 |
| 5 | 60, 5 (12) | 11111, .036 (l2 .136) | 11111, .066 (.268) | 11111, .134 | 11111, .204 | 11111, .283 |
| 5 | 70, 5 (14) | 11111, .029 | 11111, .054 | 11111, .111 | 11111, .175 | 11111, .200 |
| 5 | 80, 6 (13.3) | 11112, .006 | 11112, .008 | 11112, .002 | **02112** (−.028) | – |
| 6 | 72, 6 (12) | 111111, .011 (l2 .043) | 111111, .017 (.081) | 111111, .017 | **001221** (−.020) | 001221 (−.146) |
| 6 | 84, 6 (14) | – | 111111, .025 (.058) | 111111, .056 (.113) | 111111, .095 (.147) | – |

Reading [numerical, N ≤ 6]:

* **Small J.** The all-m composition wins for every m = 3..6. The ≤2-residue states are always well behind
  (l2 ≈ 0.04–0.27 at J = 0.1).
* **The lead does not grow with m.** Per particle at J = 0.1 and L/N = 12, la/N = 0.023, 0.010, 0.013 and 0.003 for
  m = 3, 4, 5, 6. It is weakest at m = 6.
* **N = m + 1 (m=5).** With one doubly occupied residue, the lead is tiny: 0.002–0.008, comparable to the composition
  spread.
* **Larger J.** By J = 0.5 a four-residue composition wins at m = 5 (N = 6) and at m = 6 (L/N = 12). These are the
  generalised-m analogues of the "pairing returns" crossover.
* **Imbalance cost.** Gap to runner-up × L is about 1–4 at J = 0.05–0.1 for N = m. Like REVIEW2's L·ΔE ≈ 1.7–2, it is
  O(1). No twist stiffness was computed, and nothing about the phase can be decided at N = m ≤ 6.

## 3. Verdict

* **Realisable at fixed R ≤ 8** (all label swaps at the label-diagonal order, by direct or two-jet insertion):
  * **m = 3** is realisable [numerical, clean].
  * **m = 4** has k=1 clean. **k=2 has no clean route**: K8 carries an irreducible ε⁶ residue-changing three-body term
    at 2/3·J2, L-independent at L = 16–24 [numerical]; the R7 gadget breaks N-parity (REVIEW2).
  * **m = 5 is impossible** for direct or two-jet insertions: the k=2 swap needs R ≥ 9 [proved, kinematic, on the
    numerically established final space].
  * **m = 6** is kinematically allowed at R = 8 [proved, kinematic], but nothing is constructed and cleanliness is
    unknown. The m=4 experience (kinematic 5, clean none at 8) says this is a weak lead.
  * **m ≥ 7** is impossible under the conjectured final spaces.
  * Chains of three or more jets and shell propagation are not covered, as in README items 5, 10 and 15.
* **Effective model.** Weak exchange at equal contacts prefers all-m mixing for m ≤ 6, but the lead is small,
  non-growing in m, and fragile once N > m or J ≳ 0.5t [numerical, phenomenological for m ≥ 5].
* **Growing c.** Nothing suggests a family with growing c at fixed range [heuristic]. The microscopic route stops at
  m = 5 for bounded insertions, and is not clean even at m = 4. The effective-model preference does not strengthen
  with m.

## Files and runtimes (≤ 2 cores)

| script | output | runtime |
|---|---|---|
| `khier.py L [NCAP] [NEXT]` (env CASES, ORDER) | `k8_L{16,20,24}_N3.json`, `k8_L*.log`, `k8_L*_eps6.npz` (not committed) | 4 s / 35 s / 11 min (L=24, 3 cases) |
| `ana6.py L`, `ana3.py L [case]` | `ana6_L*.json`: ε⁶ one-body, contacts, N=2 move table; N=3 shape list | 1 s |
| `swapspan.py` | `swapspan.json`, `swapspan.log` | 4 s |
| `gm.py`, `gm_test.py` | generic-m word model; cross-check vs med.py | 10 s |
| `gmscan.py m L N Js` (env NP) | `gmscan_m*_L*_N*.json`, `gmscan*.log` | 0.2 s – 110 s |
