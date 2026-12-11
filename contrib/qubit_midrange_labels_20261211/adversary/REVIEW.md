# Adversarial review of the midrange-labels claims (range 4–8)

Claude Opus 5.5 (in-team adversary) for Sal Pace, 2026-12-11. Scope: construction/CONSTRUCTION.md,
ordercount/ORDERCOUNT.md, manybody/MANYBODY.md at commit 81edb336. Builds on the project auditor's findings
(sweep6/midrange_ordercount.md and audit row 50) and does not redo them.

## Method and independence

* `advhier.py` contains my own range-R pattern-jet builder, the three nested energy-dependent Schur eliminations
  (blockade, order-2, order-4, with non-diagonal PD blocks at stages 2 and 4), and the symmetric (des Cloizeaux-type)
  H_eff through ε⁸. It does not use construction/rmicro.py or any ordercount code. Only the default NN H_k come from
  the earlier, separately verified `exchange_order/micro.py`.
* Checks that the code is right:
  * Default q=3 ε⁸ one-body hop by 1 = −2528/3 = −842.67, and ε⁷ 1↔2 blocks = 128. Both match exchange_order/default_q3_order9.json.
  * Direct-jet ε⁸ exchange renormalisation −13J at L=18. This matches construction's L=16,17 value, and L=15 gives the aliased −12, as construction says.
  * J_b(L) agrees with manybody to all printed digits (§4).
* **Classification** (`classify`, `irreducible`), on the P4 change Δh_k with external N ≤ 3:
  * (a) N_a-conserving;
  * (b) one-particle residue hop, either pure (N=1) or spectator-assisted;
  * (c) N_a-changing, two particles moved;
  * (d) N-changing.
* **"Irreducible at range R"** = an element whose changed sites span > R, or whose spectator-dependence spans > R. No
  same-order range-R counterterm can produce such an element (lemma L6 covers only the compression). The test is
  conservative: it takes the minimum over the choice of which spectator to drop.
* **Truncation.** For L=18 the microscopic space is cut to N ≤ 7. This is exact for external N ≤ 3 through ε⁸ when
  every order-k vertex changes N by at most k. Checked: identical maxima at L=15, cut vs full.

Scripts and runtimes (≤ 2 cores, < 3 GB):

| script | output | runtime |
|---|---|---|
| `direct_check.py` | `direct_q3_L{12,15,18}_J1.0.json` | 0.6 s / 10 s / 83 s |
| `baseline.py` | `baseline_q{3,1}_L{15,16}.json` | 10–20 s |
| `composites.py` | `comp_*.json/.log` | 8–18 s |
| `twobody_ind.py` | `h6_q*.json` | 10–60 s |
| `jb_ed.py` | stdout | 5–30 s |
| `nbody_ed.py` | `nbody_q1_L48_s1.log` | 3 min |

## Key numbers (all with grading kept unless stated; amplitudes in units where the ε⁶ exchange is |J|)

| construction | ε⁶ (irreducible besides exchange) | ε⁷ irreducible at R=8 | ε⁸ irreducible N_a-changing (N-conserving) |
|---|---|---|---|
| direct q=3 range-8 jet, L=18 | none | N-changing 2↔3: 1.0 J (e.g. {0,5}→{6,9,17}) | pair translation {0,7}→{1,8}: 3 J; assisted hop n₀b†₈b₇: 1 J; N-changing 1↔3: 3 J |
| construction q3_S (R=7, with its ε⁵ and C6 counters), L=15 | none | N-changing 2↔3: 1.0 \|J\| (42.67) | 2-move: 3.0 \|J\| (128); 1-move: 0.75 \|J\|; pure one-body hops 4.2 \|J\| (removable) |
| ordercount q1_heavy_R8, L=16 | none (the exchange −1/4 itself spans 9) | N-changing 2↔3: 1.33 J | 2-move: 3.2 J; 1-move: 3.3 J |
| ordercount q3_heavy_R7 (grading **broken**), L=15 | none | **N-conserving**: pure one-body residue hop 10.7 J (removable), irreducible N_a-changing 4 J, assisted hops 4 J | many, ≫ J |
| **default NN chain, no jets** (q=3 L=15 / q=1 L=16, t units) | – | N-changing 2↔3: 1.19 t / 1.0 t | 2-move 2.0 t / 1.5 t; 1-move 2.1 t / 2.7 t; pure one-body hops 19.75 t / 175 t (removable) |

## Verdicts

**1. Direct q=3 range-8 jet: "exchange at ε⁶, no one-body change at ε⁶–ε⁸, N_a violation only at ε⁸."**
The verdict is **scope-corrected**.

* *ε⁶.* Survives: the change is exactly the exchange J. Nothing else changes, at L=12, 15, 18.
* *ε⁷.* Only N-changing terms, of size ±J. Survives that "no N-conserving ε⁷" holds, by parity.
  * Some of these terms span 10–11, e.g. {0,5}→{6,9,17}, so no range-8 ε⁷ counterterm removes them.
* *"No one-body change at ε⁸" is true only for N=1.* At N=2 there are spectator-assisted single-particle residue
  hops: 2J in total, of which 1J is irreducible at range 8 (n₀ b†₈ b₇).
* *ε⁸ irreducible N_a-changing terms.*
  * Two-body N_a-changing: up to 3J, e.g. the pair translation {0,7}→{1,8} (span 9).
  * N-changing 1↔3: 3J. L=15 gives 6J, which is aliased.
  * The auditor's "0.5–3" and construction's "±J/2…3J" are the same terms. There is no contradiction, only labelling.
* *The hierarchy.* "Exchange at ε⁶, N_a-violation ε²-suppressed" is **correct only for N-conserving processes**.
  * Residue-changing N-changing terms already appear at ε⁷, i.e. at relative order ε.
  * The default NN chain carries comparable irreducible terms at the same orders: ε⁷ about 1.2t, ε⁸ two-body about 2t,
    plus removable one-body hops of 20t (q=3) and 175t (q=1).
  * So the jet does not make label conservation worse in order. The real improvement over NN is that exchange moves
    from ε⁸ to ε⁶. Label conservation is not improved.

**2. Grading-preserving composites at ε⁷/ε⁸.**

* *q3_S and q1_heavy_R8.* Both **survive at ε⁶ and in the N-conserving sector at ε⁷**: there are no N-conserving ε⁷
  terms (parity), and the ε⁶ change is irreducibly only the exchange.
* *ε⁷ N-changing terms.* Both have irreducible ε⁷ N-changing terms of about 1–1.3 |J|.
* *ε⁸.* Both have irreducible ε⁸ N_a-changing two-body terms of about 3 |J|, the same as the direct jet.
  * Construction's self-reported "ε⁸ one-body hops up to 180" are mostly removable by range-≤8 one-body ε⁸ jets.
  * The irreducible part is about 3 |J|.
* *Not checked:* construction's q=1 R=7 composite (C6 npy) and ordercount's q1 R=7 gadgets.
* *q3_heavy_R7* is **not grading-preserving**: ΔN = ±4 at ε³. It is **broken at ε⁷**, in the same way as the auditor's
  R=6 gadgets: N-conserving one-body hops of 10.7 J, and irreducible N_a-changing terms of 4 J.
  ORDERCOUNT lists it as clean (that is an ε⁶-only statement).
* *Decision.* No range-≤8 construction keeps all N_a conserved through ε⁷ after range-≤8 counterterms. **Nor does the
  default NN chain.**
  * Every grading-preserving one (direct q=3 R=8, q3_S R=7, q1_heavy_R8) gives ε⁶ exchange with no N-conserving label
    violation before ε⁸.
  * The q1_heavy_R8 result means that **q=1 also has a range-≤8 ε⁶ exchange**. "m=3 only" in the draft verdict is
    too narrow.

**3. m-scaling.** The verdict is **scope-corrected (weakest link: shell refunds)**.

* *Proved:*
  * the exhaustive spans s_ex = 8 and 9 for m=3, 4;
  * the direct-insertion bound R ≥ s_ex;
  * the two-jet Q-route bound.
* *Conditional:*
  * s_ex ≥ m+3 for m=5, 6 rests on the numerically determined P6;
  * for m ≥ 7 it rests on the conjectured doubling P_final, so it is not proved;
  * o_m = 6, 6, 8, 8 is numerical, and the log growth is a conjecture.
* *Internal inconsistency.* The two-jet bound gives m* = 2R−5, not "≈2R". The auditor noted this too.
* *"No bounded insertion … for all m"* is **heuristic**.
  * Order-2 or order-4 jets propagating inside P∖P2 or P2∖P4 cost zero net order per step. That is exactly how the
    NN chain makes K_m, of span m+1 > 2, at ε⁶ and ε⁸.
  * So span is not bounded by order × R. The Q-only chain bound does not apply.

**4. Many-body.** The verdict is **survives**, with my own two-particle ED built from the microscopic h6 table (not from
manybody/model.py).

* *q=1 J_b.* My values are 1.63866 / 1.63568 / 1.63430 at L=96 / 192 / 384, against the claimed 1.6387 / 1.6357 / 1.6343,
  tending to √(8/3) = 1.63299.
* *q=3 J_b.* My values are 0.69474 (Js=J) and 1.04210 (Js=0) at L=192, against the claimed 0.6947 and 1.0420.
* *The q=3 formula is K=0 only.* At K=π the condition is |2J−Js| ≥ 4t; the auditor flagged this. It is relevant for
  Js/J < 0.
* *Gauge argument.* Re-derived by hand: both forward moves transpose an adjacent (r, r±1) letter pair, so Φ changes by +1.
  It is correct. I did not check it numerically.
* *Two-residue pairing.* Confirmed independently: q=1 N=4, L=32 and N=6, L=48 (dim 9.5e5); see claim 5(b).

**5. Overall draft verdict.**

* "Within range ≤ 8 labels exchange at the label-diagonal order on the m=3 branch (range 8, direct jet)."
  **Scope-corrected.** It also holds on q=1: q1_heavy_R8 and the R=7 composites are within range 8. It holds only in the
  N-conserving sense. Residue-changing N-changing terms enter at ε⁷ (irreducible at range 8, of size J, also present in
  the default chain). N-conserving N_a-changing terms enter at ε⁸ (irreducible, of size 3J plus about 2t from the
  default chain).
* (a) "Like labels stay preferred below J_c ~ t." **Scope-corrected: not an obstruction.**
  * Range-6 (n_x n_{x+5}) and range-8 (n_x n_{x+7}) diagonal ε⁶ jets are L6-admissible. They set V(5) and V(7) freely
    and change nothing else at ε⁶.
  * At V5 = V7 = −2t every composition is degenerate at J=0. I checked this with an independent ED (q=1, L=32, N=4,
    all compositions at −8.000). Per the proved two-body condition, J_b → 0.
  * At q=3, V7 alone (range 8) suffices. G8 (range 9) is not needed.
  * So the like-label preference is a tunable at range ≤ 8, not intrinsic.
* (b) "Above J_c only two residues mix." **Survives, and strengthened:** it holds even at the tuned point.
  * At s=1 (q=1), the ground composition is the balanced two-adjacent-residue one at every J tested.
  * L=32, N=4: (2,2,0,0) at J=0.3, 1, 3, against the four-residue (1,1,1,1).
  * L=48, N=6: (3,3,0,0) at J=0.3 and 1, with gaps 0.16 t and 0.55 t to the three-residue sectors.
  * So contact tuning removes the preference but still yields pairing, not an m-label liquid.
* (c) "Required range grows with m, so no fixed-range family with growing c." **Heuristic** (claim 3). It is proved
  only for direct and two-jet Q-route insertions, and the large-m part is conditional on the doubling conjecture.

**Corrected overall verdict.**

* Within range ≤ 8, number-conserving label exchange can be placed at the label-diagonal order ε⁶ on both m=3 and m=4.
* Residue content is still not conserved:
  * at relative order ε by N-changing ε⁷ terms that range-8 counterterms cannot remove, present already in the NN chain;
  * at relative order ε² by about 3J (plus about 2t default) two-body N_a-changing terms.
* The like-label preference can be tuned away with cheap range-≤8 ε⁶ contacts. Even then the derived exchange pairs
  two adjacent residues rather than mixing all m.
* The growth of the required range with m is proved only for direct and two-jet insertions.
