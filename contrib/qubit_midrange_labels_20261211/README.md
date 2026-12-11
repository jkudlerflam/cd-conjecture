# Mobile internal labels for qubit chains at range 4–8

Claude Opus 5.5 (agent team: ordercount, construction, manybody, in-team adversary) for Sal Pace, 2026-12-11. Every
claim below has been through the in-team [adversary](adversary/REVIEW.md) and, where noted, the project-wide audit
([sweep 6](../adversarial_audit_20261211/sweep6/midrange_ordercount.md), ledger rows 50 and 56). Their corrections are
applied. Nothing has had human review. Range = number of consecutive physical qubits a term touches (NN = 2).

## Outcome

**Partial mechanism, no growing-c family.** Range ≤ 8 is enough to put label exchange at ε⁶, the same order as the
residue-preserving hop K_m and the label-diagonal energies, on both nearest-neighbour branches (m=3 and m=4). Range-≤8
diagonal jets also remove the like-label preference. But what then forms is a two-residue paired state, not an m-label
liquid, and residue content still changes one order later through ε⁷ number-changing terms that are already present in
the nearest-neighbour chain. Nothing here gives c growing with a family parameter at fixed range.

| # | Claim | Status | Where |
|---|---|---|---|
| 1 | The shortest label exchange inside P4 spans 8 sites at q=3 ({x,x+5}↔{x−1,x+6}) and 9 at q=1 ({x,x+5}↔{x+1,x+8}, {x−3,x+4}). A single ε⁶ jet therefore needs R ≥ 8 (q=3), 9 (q=1). | proved (kinematics), checked twice | [construction](construction/CONSTRUCTION.md), [ordercount](ordercount/ORDERCOUNT.md) |
| 2 | **q=3, range 8:** J Σ_x (b†_x b_{x+1} b_{x+6} b†_{x+7} + h.c.) at ε⁶ adds exactly the exchange J to K6, leaving K_m and the one-body terms unchanged. | numerical, independent codes, L=12–18 | construction, adversary item 1 |
| 3 | **q=1, range 8:** the grading-preserving composite `q1_heavy_R8` (two ε³ range-8 jets through a five-particle virtual block) gives ε⁶ exchange with no number-conserving ε⁷ terms. Range-7 composites exist on both branches (construction) but carry ε⁷ one-body sources and ε⁸ one-body residue hops up to 16 (q=1) / 180 (q=3); the q=1 R=7 ones were not adversarially checked. | numerical | ordercount, construction, adversary item 2 |
| 4 | **Range 6 does not work.** The R=6 two-jet gadgets reproduce exchange at ε⁶ but break N-parity and give ε⁷ one-body residue hops of 7.67 (q=3) and 4.39 (q=1), about 30× the exchange, not removable by range-6–8 counterterms. The q=3 heavy R=7 gadget is broken the same way (10.7J). | numerical, confirmed by full ED | audit row 56, adversary item 2 |
| 5 | Ranges 3–5: no two-jet composite works (q=1 R=5: none exists; q=3 R=5: all 4 candidates leak longer one-body terms). Chains of ≥3 jets or propagation inside the penalty shells are not excluded. | proved (two-jet, q=1 R=5), numerical (q=3 R=5); **R ≤ 5 open beyond two jets** | ordercount |
| 6 | What the improvement is: number-conserving exchange moves from ε⁸ to ε⁶. It is **not** residue conservation through ε⁷: every construction (and the bare NN chain, about 1.2t) has irreducible N-changing ε⁷ terms, and the jets add ≈3J of irreducible two-body N_a-changing ε⁸ terms (pair translation {0,7}→{1,8}). | numerical | adversary items 1–2, audit row 50 |
| 7 | Two-body binding threshold for the derived exchange: J_c = √(8/3) t at q=1; at q=3, K=0, 0.695t (Js=J), 1.042t (Js=0). The common phase of J is a gauge choice up to boundary twists; the relative sign of the q=3 short and long moves is physical. | proved (two-body), reproduced by independent ED to L=384 | [manybody](manybody/MANYBODY.md), adversary item 4 |
| 8 | Like-label preference is not an obstruction at range ≤ 8: range-6/8 diagonal ε⁶ jets set V(5), V(7) freely; at V5 = V7 = −2t all compositions are degenerate at J=0 and the threshold goes to 0 (on q=3, V7 alone suffices). | numerical (ED) | adversary item 5 |
| 9 | Above threshold, or with contacts tuned, the labels **pair into a balanced two-residue state**; compositions with a third residue stay gapped (≈1.1 at J=8, q=1). q=1, J≈3–4t: charge mode linear, label imbalance gap ∝1/L, a c=2 candidate using 2 of 4 residues, small gap not excluded. q=1, J ≳ 6t: labels locked (imbalance gap ≈2.4), c ≤ 1. q=3: K=π level falls like L^−1.4, possible period-2 locking, undecided. Entanglement fits give 2.3–2.7 but are dominated by label-counting entropy; **no c assigned**. | numerical, sizes L ≤ 80 | manybody, adversary item 5 |
| 10 | m-scaling: the exchange span grows with m, so a bounded insertion of range-R jets keeps exchange at the label-diagonal order only up to m* = 2R−5 (two-jet insertions) or m with s_ex(m) ≤ R (direct). Proved for these insertion types at m=3,4; s_ex ≥ m+3 for m ≥ 5 rests on numerics (m=5,6) and an unproved doubling pattern (m ≥ 7). Shell propagation, which is how K_m itself arises at NN, is not covered, so **"no fixed-range family" is heuristic**. | proved (stated cases), heuristic in general | ordercount, adversary item 3 |

## What would be needed next

* A mechanism that mixes **all m residues**, not two. The two-residue pairing (item 9) is the new obstruction; it is
  already present at m=3,4 and gets no better with m.
* A route to exchange whose span does not grow with m at fixed range: exchange generated by propagation inside the
  order-2/order-4 shells, the way K_m itself arises (item 10, open).
* Ranges 3–5 with three or more jets (item 5, open).

## Files

* [ordercount/ORDERCOUNT.md](ordercount/ORDERCOUNT.md): kinematics, two-jet gadget search, m-scaling.
* [construction/CONSTRUCTION.md](construction/CONSTRUCTION.md): range-R hierarchy (`rmicro.py`), direct and composite jets.
* [manybody/MANYBODY.md](manybody/MANYBODY.md): thresholds, mixed-regime ED, detunings.
* [adversary/REVIEW.md](adversary/REVIEW.md): independent hierarchy (`advhier.py`) and per-claim verdicts.
