# Short-range (R = 3–5) multi-jet routes to ε⁶ label exchange

Claude Opus 5.5 (`shortrange` worker) for Sal Pace, 2026-12-11. Part of [the midrange-labels study](../README.md); this
attacks item 5 (R ≤ 5 beyond two jets). Tags: **[proved]** = complete argument or exhaustive finite enumeration under the
stated hypotheses; **[numerical]** = nested Schur hierarchy at L=15 (ring), one amplitude point per route;
**[heuristic]** otherwise. Nothing here has had adversarial or human review. Total budget used ≈ 75 min.

## Answer

* **No clean ε⁶ exchange found at R = 3, 4, 5.** Smallest clean R stays 6 (ordercount), with the ε⁷ caveat from the audit.
* **[proved, under hypotheses A+S below]** Order ledger: with anchored jets obeying the loop rule, every route
  P4 → … → P4 has order ≥ 6, with equality iff every leg saturates. So the order-6 routes are exactly the paths in a
  finite "saturated leg graph", of **any length** (shell propagation is the zero-cost part of it).
* **[proved, exhaustive within region]** q=3, R=3: no saturated anchored route of any length links {0,5} to {−1,6} or
  {0,7} to {1,6}. q=1, R=3: routes exist only through long chains (≥ 7 legs) that pass the particles through Q and L1
  clusters.
* **[numerical]** R=5 (and R=4 at q=3): many route types exist, including 3- and 4-leg routes with L1/L2 propagation.
  Most fail branch restoration (order-4 violation not removable by range-R counterterms). Those that pass give ε⁶
  exchange but leave **non-local one-body residue hops** (0.08–0.68 × leg amplitudes) at ε⁶. At q=1 R=5, the
  6 grading-kept routes that pass give exchange up to 0.15 and residue made **only of one-body residue hops**
  (0.12–0.46). That is not clean, but it is the most promising lead (§4).

## 1. Order ledger [proved under the stated hypotheses]

Levels: P4 (final), L2 = P2∖P4 (energy ε⁴, j=2), L1 = P∖P2 (ε², j=1), Q (blockade violated, O(1), j=0). A route is a
chain c → r1 → … → c' of jets ("legs"), with leg i of order k_i. The order of the route is Σk_i − 2Σj(r_i).

Hypotheses:
* **(A) anchored legs.** A leg a→b is the pattern jet |b⟩⟨a| on a window W containing a△b, one lowest-level defect of a
  (if a ∉ P4) and one of b (if b ∉ P4). So it never acts on states above its endpoints' levels.
* **(S) loop rule.** A leg's own return loop a→b→a (order 2k − 2j_b) may not act on a below a's lowest permitted order
  o(a) = 2j_a (shell), 6 (P4) or 0 (Q). The same holds with a and b swapped. Equivalently, no counterterm is used to
  cancel a lower-order diagonal shift produced by a single leg.

Consequences:
* k ≥ j_a + j_b between intermediates, and k ≥ 3 + j for a leg touching P4. This reproduces B1–B4: L1–L1 ≥ 2,
  L1–L2 ≥ 3, L2–L2 ≥ 4, Q–L1 ≥ 1, Q–L2 ≥ 2, P4–Q ≥ 3, P4–L1 ≥ 4, P4–L2 ≥ 5.
* The net cost of a leg into b is k − 2j_b ≥ j_a − j_b. This telescopes, so **every route has order ≥ 6, with equality
  iff all legs saturate**, and Q→Q legs never occur. So ε²·ε²·ε² through Q, or any route with an ε¹ or ε² leg out of P4,
  violates (S): its own loop shifts P4 energies at ε² or ε⁴. Such routes need diagonal and off-diagonal counterterms to
  cancel those shifts. That is outside this scope and was not searched.
* Saturated route types (levels → orders) include: (Q)→(3,3) [the two-jet gadgets]; (L1,Q)→(4,1,3); (L1,L1)→(4,2,4)
  [L1 propagation]; (Q,L2)→(3,2,5); (L1,L2)→(4,3,5); (L2,L2)→(5,4,5) [L2 propagation]; (Q,L1,Q)→(3,1,1,3);
  (L1,L1,L1)→(4,2,2,4); and so on, without bound in length.
* Grading: a leg keeps N-parity iff ΔN ≡ k (mod 2). Grading-kept routes are listed separately (the R=6 failure at ε⁷ came
  from breaking it).

Not covered: unanchored legs (jets acting on P4 configurations whose low-order effects cancel against other jets; this is
how K_m arises in the default NN chain, so (A) is a real restriction), counterterm-assisted sub-saturated legs, and
amplitude-tuned cancellations between routes.

## 2. Route enumeration (`routes.py`, `closure.py`) [proved: exhaustive within region]

For each exchange pair (c, c') (the first six strict ones from `kin.exchanges`), the script enumerates all saturated
anchored routes with ≤ 3 intermediates (`routes.py q R`, ≤ 5 particles, region = pair hull ± 3). `closure.py` drops the
length bound: it computes the reachable set of the leg graph, and since every path has order exactly 6, reachability
means a route exists.

| q | R | routes ≤3 intermediates (first pair; grading-kept) | any length (closure) |
|---|---|---|---|
| 3 | 3 | 0 | **none** (pad 4, N ≤ 6: 159 states reachable; pad 7, N ≤ 8: 231) |
| 1 | 3 | 0 | yes (pad 4, N ≤ 6): long chains through Q/L1 clusters |
| 3 | 4 | 24, all (Q,L1,Q) (3,1,1,3); 4 kept | yes |
| 1 | 4 | 21 in 6 types; 0 kept | – |
| 3 | 5 | 2136 in 17 types; 280 kept | – |
| 1 | 5 | 1310 in 24 types; 154 kept | – |

Runtimes: `routes.py` ≤ 1 min per (q,R); `closure.py` < 1 s (R=3), about 30 s (R=4).

## 3. Numerical test (`rscan.py q R L per`, L=15, amplitude 0.5 per leg) [numerical]

Each route becomes pattern jets. The branch is then restored order by order with range-R counterterms
(blockade-free R-site patterns):
* order 2: S2 on P2 rows;
* order 3: K3 on P2;
* order 4: K4 on P4 rows only (L2 block free, which allows L2 propagation);
* order 5: F5.

Then P2, P4 and positive-definite shells are checked, and the ε⁶ change on P4 is decomposed as range-R operator +
diagonal + bare exchange (span > R) + residual, as in `gscan.py`. "Clean" means residual < 1e-8. Up to `per` routes per
type are tested, grading-kept first. Each analysis takes 6–20 s; both scans were stopped at the time budget, so coverage is
partial.

| q | R | tested | fail branch (order-4 violation not range-R) | pass branch, exchange present | clean |
|---|---|---|---|---|---|
| 3 | 5 | 38 | 30 | 8: (Q) 3,3 [exch −1/4, residual 1.0, N-changing]; (Q,L2) 3,2,5 and (L2,Q) 5,2,3 [exch 0.24–0.31, residual 3.1–3.7] | 0 |
| 1 | 5 | 34 | 20 | 14: (L1,L1) 4,2,4; (Q,L2) 3,2,5; (L1,L2) 4,3,5; (L2,L1,L1) 5,3,2,4; (L1,L1,L1) 4,2,2,4; (L1,L1,L2) 4,2,3,5; (L2,Q,L2) 5,2,2,5; (L2,L1,L2) 5,3,3,5 | 0 |
| 3 | 4 | 2 ((Q,L1,Q) 3,1,1,3) | 2 | 0 | 0 |
| 1 | 4 | not reached (budget) | – | – | – |

* q=1 R=5, grading-kept routes that pass: exchange {0,5}→{−3,4}/{1,8} up to 0.154 ((L1,L1,L1) shell propagation).
  The residual contains no N-changing piece; it is **purely one-body residue hops** of span > 5, max 0.12–0.46.
* Grading-breaking passes carry N-changing (N1↔N0, N2→N0) non-local residue as well.
* q=3: every pass is grading-breaking, with residual ≥ 1.0.
* Caveats: one amplitude point (all legs 0.5; 0.125 if the shell is not positive definite), one L, and the counterterm
  basis is P→P patterns only. The "order-4 violation not range-R" verdict could change if different monomials cancel at
  tuned amplitudes, or with Q-touching counterterms.

## 4. Verdict and next step

* **Smallest R with a clean ε⁶ exchange: none found in 3–5.**
  * [proved] q=3, R=3 has no anchored saturated route at all.
  * [numerical] Every tested R=4–5 route either breaks the branch at ε⁴ beyond range-R repair, or leaves non-local ε⁶
    one-body residue hops.
  * [heuristic] Shell propagation moves single particles as easily as pairs: the closure reaches states with only one
    particle displaced. So one-body residue hops of span > R come generically with shell-propagated exchange. This is the
    same obstruction as the q=3 R=5 two-jet gadgets, now seen on multi-leg routes.
* **Open, and the best lead:** q=1, R=5, grading-kept shell-propagation routes. The non-local residue is only one-body
  hops, with no N-changing part. A linear combination of several such routes, with amplitudes tuned so the one-body hops
  cancel and the exchange does not, is not excluded. It was not attempted: exchange and hops are cubic/quartic
  monomials, so this needs a small polynomial solve. Unanchored and counterterm-assisted routes are also open.

## Files

`routes.py` → `routes_q*_R*.json`; `closure.py` → `closure_q*_R*_pad*_n*.json`; `rscan.py` → `rscan_q*_R*_L15.json`
(+ `.out` logs); `summarize.py`. Run with `OMP_NUM_THREADS=1`, ≤ 1 GB each.
