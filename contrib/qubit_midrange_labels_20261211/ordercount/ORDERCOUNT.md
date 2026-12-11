# Order counting for range-R jets near the period-m branches

Claude Opus 5.5 (`ordercount` worker) for Sal Pace, 2026-12-11. Part of [the midrange-labels study](../README.md).
Tags: **[proved]** = complete argument here (exhaustive enumeration counts as proof of a finite statement);
**[numerical]** = exact-coefficient hierarchy arithmetic on periodic rings (independent of ε), several L;
**[heuristic]** = not proved. No central charge is assigned to anything here.

## Answer

* **The NN freezing argument fails at range R = 6 on both branches, and it fails cleanly.** Two range-6 jets at order ε³
  give an ε⁶ label exchange of span 8 (q=3) or 9 (q=1). Every other ε⁶ change they cause, including one-body residue
  hops and number-changing terms, is itself a range-6 operator, so one direct order-6 range-6 counterterm removes it.
  Orders ε⁰–ε⁵ are untouched, or are restored by range-6 counterterms. After that, labels exchange at the order of the
  label-diagonal energies with no ε⁶ residue motion [numerical, L=15, 16, 17].
* Direct insertion (a single jet acting at ε⁶) needs R = s_ex = **9 (q=1)** or **8 (q=3)** [proved].
* Within two-jet composites, R=6 is the minimum. q=1, R=5 has no kinematically possible gadget [proved]. q=3, R=5 has
  4 kinematic gadgets, and all of them leave non-local one-body or N_a-changing ε⁶ terms [numerical, L=15, 16]. R ≤ 5 with
  three or more jets is **not excluded** by order counting and was not constructed.
* **m-scaling:** at fixed R, these constructions work only while s_ex(m) ≲ 2R. Here s_ex(m) ≥ m+3 is the span of the
  shortest exchange, and the label-diagonal order o_m = 6, 6, 8, 8 for m = 3–6 grows at most logarithmically
  (conjecture). So exchange cannot stay at the label-diagonal order for all m with a bounded number of range-R
  insertions. The gap must open at some m*(R) ≈ 2R [proved for direct and two-jet insertions, kinematically;
  heuristic beyond]. How fast it grows depends on whether shell-internal propagation is used. Order counting alone does
  not bound that (§5).

## 1. What "keeps the branch" means for range-R jets [definition; consequences proved]

H(ε) = Σ_k ε^k H_k with H_0 = D1 fixed (no order-0 jets, per the brief). Jets are any one-site translation-invariant
Hermitian range-R terms at orders k ≥ 1. Let P be the blockade space (no 11), P2 ⊂ P the kernel of the order-2 operator
S2 (all gaps ≥ 3), and P4 ⊂ P2 the kernel of the order-4 operator K4 on P2 (q=1: gaps ≥ 4; q=3: gaps 3 and ≥ 5). The
branch is kept iff

* (B1) P H_1 P = 0;
* (B2) S2 ≥ 0 with kernel exactly P2. Range-R order-2 jets may add PSD terms **inside** P∖P2, including off-diagonal
  ones (propagation of gap-2 defects). They may not penalise any gap ≥ 3, which would shrink P2, and they may not couple
  P2 to anything at order 2;
* (B3) K3|P2 = 0;
* (B4) K4|P2 ≥ 0 with kernel exactly P4, so K4 has zero rows on P4. Range-R order-4 jets may add PSD terms inside
  P2∖P4 or couple P4 to P∖P2. They may not penalise an allowed gap such as 5, 6 or 7, which would shrink P4, and they
  may not give P4 any order-4 matrix element;
* (B5) F5 = K5|P4 = 0.

ε⁶ on P4 is then the leading dynamics (K_m and the label-diagonal energies). Admissibility lemmas, each by counting
orders through the Schur series:

* **(L6)** Any order-6 jet is admissible, and it changes F6 by exactly its P4-compression [proved]. So **every range-≤R
  part of F6 can be cancelled**, including one-body residue hops, sources and N_a-changing moves.
* **(L5)** An order-5 jet with zero P4-block is admissible. It feeds F6 through −K5 K4⁻¹ K5 (the P2∖P4 route) [proved].
* **(L4Q)** An order-4 jet acting only Q→Q (input and output both contain 11) first enters at order 1+4+1 = 6 [proved].
  Its ε⁶ effect has span ≤ R, so it gives nothing beyond (L6).
* **(Heavy)** An order-3 jet whose outputs lie in Q at default distance ≥ 3 from P is admissible without tuning. Default
  distance counts F as 1 and A, A†, T as 2. Every cross term with the default chain then sits at order ≥ 6 [proved]. A
  block of five or more adjacent particles has distance 3 (`heavy.py`).
* Composite routes at ε⁶, with order = Σ k_i − Σ (cost of intermediates), where Q costs 0, P∖P2 costs 2 and P2∖P4
  costs 4: two ε³ jets through Q; two ε⁴ jets through P∖P2; two ε⁵ jets through P2∖P4; or chains with free propagation
  inside P∖P2 (order-2 jets) or P2∖P4 (order-4 jets) [proved bookkeeping]. With range-R jets, the N-parity grading
  (order-k jets have N-parity (−1)^k) is **an extra choice, not part of the branch**. The gadgets below that break it
  allow N-conserving terms at ε⁷.

## 2. Kinematics (`kin.py` → `kin.json`, 2 s) [proved, exhaustive enumeration]

| branch | allowed gaps | s_ex (2 or 3 particles) | minimal exchanges | residue-preserving passing |
|---|---|---|---|---|
| q=3, m=3 | 3, ≥5 | **8** | {0,5}↔{−1,6}; {0,7}↔{1,6} | span 13 ({0,5}: 0→12) |
| q=1, m=4 | ≥4 | **9** | {0,5}↔{−3,4}, {0,5}↔{1,8}; also the 0↔2 swap {0,6}↔{−2,4} | span 13 |

Three-particle (spectator-assisted) word changes never shorten the span. For m=4, {0,6}↔{−2,4} swaps residues 0 and 2,
which have r ≡ −r. It is a label exchange for words with three or more species, but not in EXCHANGE.md's two-particle
sense; "strict" below means r ≢ −r.

**Two-jet composite bound [proved].** Two jets with windows W1 and W2 linked through a virtual state r: both windows
must contain a defect of r (otherwise one of them has P4→P4 matrix elements below ε⁶). So span ≤ |W1| + |W2| − overlap.
Enumerating r (up to 7 particles, `kin.py`, `gscan.py`) gives the smallest R by intermediate level (strict exchanges):

| branch | via Q (two ε³ jets) | via P∖P2 (two ε⁴ jets) | via P2∖P4 (two ε⁵ jets) | direct ε⁶ |
|---|---|---|---|---|
| q=3 | 5 | 6 | 8 | 8 |
| q=1 | 6 | 6 | 8 (7 for the 0↔2 swap) | 9 |

## 3. Explicit ε⁶ exchange processes (`verify.py`, `cancel.py`, `gscan.py`) [numerical]

Notation: |out⟩⟨in| on the window, with every other window site empty in both, plus h.c.; all amplitudes 1. "Clean"
means:

1. orders ≤ 5 are unchanged, or are restored by range-R counterterms at orders 3–5 (least-squares fit residual ≤ 1e-14);
2. the order-6 change on P4 (all N) equals (range-R operator) + (diagonal of any range) + (the bare exchange of span > R),
   with residual ≤ 1e-13.

The diagonal of any range is allowed because those terms are label-diagonal energies.

| name | q | R | jets (order 3) | virtual r | exchange at ε⁶ | orders ≤5 | clean (L) |
|---|---|---|---|---|---|---|---|
| q3_block_clean_R6 | 3 | **6** | [−1,4]: {0}→{−1,1,2,3,4}; [1,6]: {1,…,5}→{6} | {−1,1,…,5} | {0,5}→{−1,6}: −1/4 | untouched | yes (15, 16, 17) |
| q1_light_clean_R6 | 1 | **6** | [−3,2]: {0}→{−3,1,2}; [1,5]: {1,2,5}→{4} | {−3,1,2,5} | {0,5}→{−3,4}: −1 | violated, fully cancelled by range-6 ct | yes (15, 16, 17) |
| q3_heavy_R7 | 3 | 7 | [−1,5]: {0,5}→{−1,1,…,5}; [1,6]: {1,…,5}→{6} | {−1,1,…,5} | −1/4 | untouched (heavy) | yes (16) |
| q1_heavy_R8 | 1 | 8 | [−2,5]: {0,5}→{−2,…,2}; [−3,4]: {−2,…,2}→{−3,4} | five-block | −1/4 | untouched, grading kept | yes (16), no ct needed at ε⁶ |
| q1 R=7, grading kept (6 found) | 1 | 7 | e.g. [0,5]: {0,5}→{2,3,4}; [−3,3]: {2,3}→{−3} | {2,3,4} | −1/2 | cancelled by range-7 ct | yes (15) |
| q1_Rprime_swap02_R7 | 1 | 7 | two ε⁵ jets, {0,6}→{0,3}←{−2,4} | gap-3 pair (cost ε⁴) | 0↔2 swap: −3/8 = −1/c3 | untouched (L5) | yes (16) |

Within each two-jet gadget, the exchange amplitude is −ab/E(r): E(r) is the number of adjacent pairs in r for Q
intermediates, and c3 = 8/3 for the P2∖P4 route.

**Not clean (non-local residue motion survives at ε⁶):**

* q=3, R=5: all 4 kinematic gadgets (light 11 defect) leave non-local one-body hops by ±2, N_a-changing pair moves and
  creation terms (`cancel_q3_light_R5_*`).
* q=3, R=6: 40 of 44 gadgets (P∖P2 route: one-body residue hops ±1 of amplitude 1/2 to 3/2).
* q=1, R=6: 32 of 40 (N_a-changing pair translation (5, ±3, ±3) = 1/9, or N-changing terms).

So **(b)** one-body residue motion is generically present at ε⁶ in composite exchange, but in the clean gadgets it is
local (range ≤ R) and removable by an order-6 counterterm (L6). For direct insertion it is absent from the start.

**(c) Label-diagonal energies** stay at ε⁶. They cannot come earlier: K4 and K5 vanish on P4 by (B4) and (B5). Every
gadget adds mixed-pair energies −|a|²/E, −|b|²/E at ε⁶. Their range-≤R parts can be re-tuned by order-6 diagonal jets.

**Orders by route, both branches:**

* direct: ε⁶ for R ≥ s_ex [proved];
* Q route: ε⁶ for R ≥ 6 [numerical];
* N-parity: when the grading holds, N-conserving terms appear only at even orders [proved, EXCHANGE §2]. Grading-breaking
  gadgets (the R=6 ones: ΔN = ±2, ±4 at odd order) allow ε⁷ N-conserving terms, not computed;
* R = 2 (NN): ε⁸ [numerical, earlier studies].

## 4. Smallest failing R

* **R = 6 for both q=1 and q=3** (constructive and clean; above).
* R = 5:
  * two-jet composites cannot do it: none exist kinematically at q=1 [proved]; all are non-clean at q=3 [numerical].
  * ≥3-jet chains (e.g. three ε² legs through Q, or shell propagation by order-2/order-4 jets) are allowed by order
    counting already at R = 3–4. Their branch-violating cross terms would need cancelling; not attempted.

  So R ∈ {3, 4, 5} is **open**, R=6 is an upper bound, and R=2 is excluded (NN result).
* The Q-chain span bound ≤ p(R−1)+1 with p ≤ 6 legs reproduces the NN exclusion: at R=2 it gives 7 < 8, 9 [proved for
  Q-only chains; shell refunds not bounded].

## 5. Scaling with m

Data:

* Parents: q_m = tan²(π/m).
* Final spaces: m=3,4 as above. m=5,6: P6 forbids gaps 1–8 except m, and K_m and the label-diagonal terms appear at
  ε⁸ ([HIGHER_ORDER.md](../../qubit_resonance_hierarchy_20261116/HIGHER_ORDER.md), numerical).
* For m ≥ 7 we assume the doubling pattern (gaps in (2^(j−1), 2^j] penalised at ε^(2j), allowed {m} ∪ {> 2^J},
  J = ⌈log2 m⌉, o_m = 2J+2). The repo explicitly does not claim this.

| m | o_m | s_ex (strict) | passing span | min R two-jet via Q (kinematic) | min R direct |
|---|---|---|---|---|---|
| 3 | 6 | 8 | 13 | 5 (clean: 6) | 8 |
| 4 | 6 | 9 | 13 | 6 (clean: 6) | 9 |
| 5 | 8 | 12 | 21 | 7 | 12 |
| 6 | 8 | 14 (13 with the 0↔3 swap) | 19 | 8 | 14 |
| 7* | 8 | 15 | 22 | – | 15 |
| 8* | 8 | 17 | 25 | – | 17 |

\* assumes the conjectured P_final.

* **[proved, kinematic]** Mixed pairs need gap > 2^J ≥ m (or gap ≥ 9 for m=5,6), so s_ex(m) ≥ m+3. That exceeds the K_m
  hop span m+1 by at least 2. With insertions of range R, exchange at the label-diagonal order o_m needs R ≥ s_ex(m)
  (direct) or R ≳ (s_ex(m)+2)/2 (two jets). At fixed R this fails for m ≳ 2R − 5. Example: R=6 covers m=3,4 only.
* **[heuristic]** With chains of p ≤ o_m legs through Q (no shell refunds), an exchange at order n needs
  n(R−1)+1 ≥ s_ex(m). That gives n ≳ m/(R−1), against o_m ≈ 2 log2 m, so the delay grows roughly linearly in m.
  Caveat: the same bound would put K_m (span m+1) at order ≳ m for NN chains. Since the parents' K_m arises through
  shell intermediates with refunds, that bound is not established for the parents' own dynamics at large m. NN data
  exist only for m ≤ 6: delay 2 for m=3,4, and ≥ 2 for m=5,6 (no correlated eighth-order hop).
* **Verdict.** At fixed R, exchange **cannot** be kept at the label-diagonal order for all m by any bounded insertion of
  range-R jets. The gap opens at m* ≈ 2R [proved for direct and two-jet insertions]. Beyond m*, exchange must come from
  multi-leg or shell-propagating processes. Order counting does not bound those, and their side effects were found to
  be non-local whenever the shell route was used (q=3, P∖P2 route) [numerical, m=3 only]. A family with growing c at
  fixed R would need a mechanism with an unbounded number of virtual legs whose one-body residue motion cancels. No such
  mechanism is known.

## Scripts (run with OMP_NUM_THREADS=1; all ≤ 1 core, < 2 GB)

| script | output | runtime |
|---|---|---|
| `kin.py` | `kin.json` (spans, passing, two-jet kinematic gadgets, m=3–8) | 2 s |
| `heavy.py` | `heavy.json` (heavy-defect gadgets) | 2 s |
| `verify.py GADGET L` | `verify_*.json` (orders ≤5 unchanged, ε⁶ classes) | 0.3 s (L=13) – 3 s (L=16) |
| `inspect_side.py GADGET L` | side-effect list with spans | 3 s |
| `fitlocal.py GADGET L R` | `fitlocal_*.json` (locality of ε⁶ side effects) | 10 s (L=14) |
| `cancel.py GADGET L R` (`run_cancel.sh`) | `cancel_*.json/.out` (range-R counterterms at orders 3–5, decomposition of ε⁶) | 25–60 s (L=16–17) |
| `gscan.py q R L [max]` (env NMAX, TAG) | `gscan_q*_R*_L15*.json/.out` (all two-jet gadgets, clean test) | 2 s – 5 min |

Gadget definitions are in `verify.GADGETS`. The construction workstream ([../construction](../construction)) has the
direct range-8/9 jets.
