# Mobile internal labels for qubit chains at range 4–8

Claude Opus 5.5 (agent team: ordercount, construction, manybody, in-team adversary) for Sal Pace, 2026-12-11. Every
claim below has been through the in-team [adversary](adversary/REVIEW.md) and, where noted, the project-wide audit
([sweep 6](../adversarial_audit_20261211/sweep6/midrange_ordercount.md), ledger rows 50 and 56). Their corrections are
applied. Nothing has had human review. Range = number of consecutive physical qubits a term touches (NN = 2).

## Outcome

**Partial mechanism, no growing-c family.** (Rounds 2–3 below: in the word model, weak exchange at equal contacts favours mixing all m residues at m=3, 4; no c assigned. **Correction (audit row 82): neither case is realised at range ≤ 8.** The q=3 range-8 jet gives only the short move, and with the short move alone two-residue pairing wins; see the correction block after Round 3.) Range ≤ 8 is enough to put label exchange at ε⁶, the same order as the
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

## Round 2: mixing all m residues, and ranges 3–5

Workers [allmix](allmix/ALLMIX.md) and [shortrange](shortrange/SHORTRANGE.md), audited in
[adversary/round2/REVIEW2.md](adversary/round2/REVIEW2.md).

| # | Claim | Status |
|---|---|---|
| 11 | On P4 the gap between neighbours ≡ their label difference mod m. So swapping labels a, a+k turns a gap ≡k into ≡−k. At q=3 the derived 5↔7 moves already swap every unlike pair, so the pairing is not caused by a missing exchange. At q=1 labels differing by 2 have no exchange; the 0↔2 swap spans ≥ 9 sites (three-particle moves included). | proved, adversary confirmed |
| 12 | Every label swap with k ≠ m/2 changes the minimal word length (4(N+W) at q=1, W = winding), so label motion always costs the charge free space. Exact SU(m) label symmetry is impossible while residues are conserved; an emergent one is not excluded. | proved (formula), heuristic (effect) |
| 13 | **Weak exchange at the equal-contact point mixes all residues.** With all contact energies equalised by range-≤8 diagonal jets (every residue word has zero energy at J=0) and J ≲ 0.25–0.5t: q=1 with the 0↔2 swap at J2 = J has all 4 residues in the ground state for N=4–8 (L=32–64), and its lead over the best two-residue state grows with N (0.113 → 0.180 at J=0.1t). Without the 0↔2 swap the lead is < 0.01 and does not grow. q=3: the winner always has all 3 residues but is usually unbalanced; at J=0.1t the lead is flat (possibly finite size), at J=0.25t it grows. Above J ≈ 1t two-residue pairing returns. The q=1 label twist stiffness is O(1) and falls only 10–15% per doubling of L. **Liquid vs near-degenerate multiplet vs slow flow to pairing: undecidable at these sizes. No c assigned.** | numerical, two independent solvers |
| 14 | Realisability: q=3 needs only the range-8 direct exchange plus V5, V7 (range 6, 8); keeping the range-9 G8 term does not change the winner (L=36, 48). q=1: the ordercount gadget `q1_Rprime_swap02_R7` **fails** (breaks N-parity; ε⁷ number-conserving residue-changing terms up to 3.7·J2, not removable at range 8; audit row 68). The parity-preserving range-8 route K8 ({0,6}→{−1,2,5}←{−2,4}) gives the 0↔2 swap at ε⁶ (0.1875) but **also fails**: it carries a number-conserving, residue-changing three-particle ε⁶ term {0,4,10}→{−1,5,9} = (2/3)·J2, span 12 (found at L=16, 20, 24 by mscale, independently confirmed at L=16, 18 by the project audit, row 75). *Corrected 2026-12-11: an earlier version called it a likely wrap-around artefact.* **No clean q=1 0↔2 swap at range ≤ 8 is known**; none-exists is not shown. | numerical |
| 15 | **Ranges 3–5: no clean ε⁶ exchange found.** Under two stated restrictions (anchored jets; a loop rule on low-order returns) every route has order ≥ 6 [proved], and at q=3, R=3 no route reaches an exchange [proved, exhaustive]. Hierarchy tests at L=15: q=3 R=5 (38 routes) and R=4 (2) all fail; q=1 R=5 (34 routes): the 6 parity-preserving ones give exchange ≤ 0.15 (often ~1e-4) with leftover long residue hops 2.4–1000× larger. q=1 R=4 not reached. The restrictions exclude unanchored cancellations, which is how K_m itself arises at NN, so **R = 3–5 stays open outside the searched class**. | numerical within the stated class |

## Round 3: large sizes and scaling with m

Workers [largesize](largesize/LARGESIZE.md) (own TeNPy DMRG `wmps.py`, all residue counts conserved) and
[mscale](mscale/MSCALE.md), audited in [adversary/round3/REVIEW3.md](adversary/round3/REVIEW3.md) and by the project
audit (rows 68, 75).

| # | Claim | Status |
|---|---|---|
| 16 | At J=0.25t, all-residue compositions beat two-residue pairing by a margin growing with N at q=1 (ED N≤8; DMRG N=12: 0.47, N=16: 0.66, about 0.04t per particle; a lower bound since the all-residue DMRG energies are not converged in χ). At q=3: 0.12 at N=12, ≥0.14 at N=18; extensivity not shown. These compare sector energies; they do not identify a phase. q=1 with the 0↔2 swap is phenomenological (item 14). | numerical |
| 17 | **No c can be assigned.** At equal contacts and J=0 each residue-word block is t × a graph Laplacian on rings (open chains add a non-negative boundary term): a z=2, infinitely compressible point, where an entanglement fit of the exact one-species state already reads 2.53. E0(N) at fixed L is concave at low density (q=1, L=32, 48), so dilute uniform states may cluster; ν=1/8 is at the edge. A c=4 calibration failed (DMRG convergence failure, not a χ limit), and the q=1 L=128 all-residue state is unconverged by more than the composition gaps. | proved (Laplacian), numerical |
| 18 | Imbalance gap 3333→4233 at q=1, L=96: ΔE·L ≈ 2.6±0.6 (one open size; ring ED gave 2.0, 1.7). No trend claimed. | numerical |
| 19 | m-scaling. Label-diagonal order o_m = 6, 6, 8, 8 for m=3–6 (m=5,6 final spaces from HIGHER_ORDER.md, numerical). Minimal swap spans s_k: m=3: 8; m=4: 9, 9; **m=5: 12, 16**; m=6: 14, 15, 13. So for m=5 no direct or two-jet insertion of range ≤ 8 gives the k=2 swap (needs R ≥ 9) [proved for these insertion types, given the final space]. m=6 is kinematically possible at R=7–8 but nothing was constructed. Longer jet chains and shell propagation are not excluded. | proved (stated scope), numerical inputs |
| 20 | Phenomenological generalised word model, m=3–6, equal contacts, all swaps at J: at J≲0.25t all-m compositions win at N=m, but the lead per particle does not grow with m (0.023, 0.010, 0.013, 0.003 at J=0.1t) and is fragile (m=5, N=6: 0.002–0.008; by J=0.5t four-residue compositions win at m=5, 6). | numerical, phenomenological for m≥5 |

**Round-3 verdict.** All-residue mixing at weak exchange is a real energetic preference at m=3 (realised at range 8)
and, phenomenologically, at m=4, but no c is assigned and its phase is undecided. Only m=3 is cleanly realised at range
≤ 8; m=4 lacks a clean 0↔2 swap, and m=5 needs range ≥ 9 for direct or two-jet insertions. No family with growing c at
fixed range ≤ 8 has been built, and none has been ruled out. Larger-J runs (J=0.5, 1), a compressibility test and the
twist stiffness are with the mobile-label scoring thread.

**Scoring-thread DMRG** ([midrange_scoring/dmrg](../d4_starting_points_search_20261211/midrange_scoring/dmrg/NOTES.md),
own occupation-basis code, numerical): J=0 confirmed as an RK/z=2 point. q=1 (J2=J, phenomenological, K8 term
omitted): the balanced 4-residue content wins at L ≤ 96 for J=0.1–1, its lead grows ∝ L, content energy convex;
imbalance gap × L stays flat (≈1.0 at J=0.1, ≈2.6 at J=0.25, ≈4.9 at J=0.5), so labels look gapless with stiffness ∝ J;
a gap below ~0.03t is not excluded. **q=3 (the realisable branch, Js=J): the balanced content never wins**; at J=0.25 the
winners are unbalanced all-3 contents (a label-polarised multiplet, not a balanced c=3 liquid). No c assigned.
Follow-up at q=3 ([midrange_scoring/q3](../d4_starting_points_search_20261211/midrange_scoring/q3/NOTES.md), exact ring
ED, every partition at L=36–60, ν=1/6, Js=J): at J=0.25 and 0.5 the winners always hold all three residues but are
unbalanced (321, 421, 422, 522, 532); the balanced content sits ≈0.06t above and the offset stays flat to L=72. At J=1
two-residue pairing wins with a shrinking lead. Imbalance gap × L ≈ 1–2.6 and label twist stiffness O(1), **but the J=1
pairing control shows the same signatures at these sizes, so N ≤ 12 cannot decide gapped vs gapless.** Correction to
allmix: at L=54 the q=3 winner is 522, not 135 (225 was missing from that scan). **A balanced c=3 label liquid on the
realisable branch is not supported.** No c assigned.

## Correction (2026-12-11, project audit row 82, [sweep11](../adversarial_audit_20261211/sweep11/public_r5_q3.md))

The q=3 range-8 direct jet b†_x b_{x+1} b_{x+6} b†_{x+7} produces only the **short** move {x,x+5}↔{x−1,x+6} (Js) at
ε⁶ ([direct_summary.json](construction/direct_summary.json) lists only (5,−1,1) and its reverse). The long move
{x,x+5}↔{x+2,x+9} / {x−4,x+3} spans 10 sites and appears only at ε⁸. Items 13, 14, 16, the Round-3 verdict and the
q=3 scoring runs all used **both** moves at J and so describe a model that is not realised at range ≤ 8. The auditor's
ring ED of K6 + Js·XS with no long move finds **two-residue pairing winning at every Js tested** (L=36: Js=0.1–1.0;
L=48, Js=0.25: 440 at −0.3771 vs 431 at −0.3546). The same jet also gives ε⁸ residue-changing two-body terms of 0.5–3J.
"≈0.06t" for the balanced-content offset holds at J=0.5 only (0.022–0.030 at J=0.25).

**Corrected bottom line:** at range ≤ 8 there is no realised construction in which all m residues mix, on either
branch. The all-residue preference exists only in word models whose swaps are not all realisable at range ≤ 8.

## Later range-eight constructions

The [period-four channels](../qubit_range8_exchange_20261218/README.md)
now implement both difference-one moves and the difference-two
swap together. The [period-three channels](../qubit_range8_exchange_20261218/THREE.md)
include both long moves and permit canceling the gap-eight
cost, using two additional zeroth-order diagonal terms in the
eliminated sector. Thus the leading equal-contact models are
available under those hypotheses. These constructions leave
the phase and higher-order issues open.

## What would be needed next

* Decide item 13: is weak exchange at the equal-contact point an m-component label liquid? Needs larger sizes
  (DMRG on the word model) and the L=20 check of the K8 route (item 14).
* A route to exchange whose span does not grow with m at fixed range: exchange generated by propagation inside the
  order-2/order-4 shells, the way K_m itself arises (item 10, open).
* Ranges 3–5 with three or more jets (item 5, open).

## Files

* [ordercount/ORDERCOUNT.md](ordercount/ORDERCOUNT.md): kinematics, two-jet gadget search, m-scaling.
* [construction/CONSTRUCTION.md](construction/CONSTRUCTION.md): range-R hierarchy (`rmicro.py`), direct and composite jets.
* [manybody/MANYBODY.md](manybody/MANYBODY.md): thresholds, mixed-regime ED, detunings.
* [adversary/REVIEW.md](adversary/REVIEW.md): independent hierarchy (`advhier.py`) and per-claim verdicts.
* [overlap/README.md](overlap/README.md): qubit side of the overlapping-objects (Hubbard-type) lead: protected SU(n) words with n ≈ 2^(R/2), bounded at fixed R.
