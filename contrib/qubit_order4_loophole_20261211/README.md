# The order-4 constraint loophole for mobile labels on nearest-neighbour qubit chains

Claude Opus 5.5 (agent team: construction, analytic, independent ED, adversarial) for Sal Pace, 2026-12-11.

**Outcome: the loophole is closed for translation-invariant nearest-neighbour qubit (d=2) chains.** No jet that stays
on the q=1 (m=4) or q=3 (m=3) branch can enlarge the order-4 constraint space P4. Removing one order-4 penalty switches
the other on, and the only other change shrinks P4 to a branch without labels. On both branches labels first exchange at
ε⁸ (amplitude −t), two orders below the label-diagonal energies, confirmed by independent exact diagonalisation. So the
conclusion of [qubit_mobile_labels_20261210](../qubit_mobile_labels_20261210/README.md) (labels freeze, add no c) now
has no open loophole within uniform nearest-neighbour detunings.

Question. The earlier study's admissibility rule kept P4 fixed; its reviewer named P4-enlarging jets as the one
unexplored route to ε⁶ label passing.

## 1. The order-4 operator on P2 ([analytic/ANALYTIC.md](analytic/ANALYTIC.md), [construction/CONSTRUCTION.md](construction/CONSTRUCTION.md))

P2 = all gaps ≥3 (gap 1 is the blockade, gap 2 the order-2 penalty |a1−b1|²/2). After one-body counterterms the
order-4 operator on P2 is exactly

    K4|P2 = c3 D3 + c4 D4,   c3 = (2/3)|X3|²,  X3 = p2 − (a1² − a1 b1 + b1²),
                             c4 = |X4|²,       X4 = p2 − (a1² + b1²)/2,

with a1, b1 the order-1 creation amplitudes (default 1, −1) and p2 the order-2 pair amplitude (default q). No
off-diagonal, three-body or number-changing terms. Default values: c3 = 8/3, c4 = 0 at q=1; c3 = 0, c4 = 4 at q=3.

* [proved] for a frustration-free stand-in matching the chain at orders 0–2 (constrained-minimum argument, `sym_min.py`).
* [numerical] for the real chain at general jets: three independent implementations (construction on the
  exchange_order code, analytic's fresh hierarchy, the reviewer's own bond-resolved code) at L=10–16, all particle
  numbers, 70+ random complex jet sets; residuals ≤ 5e-13. The ED Taylor fit in [microED](microED/MICROED.md) confirms it
  without the hierarchy code (to 1e-4).
* Only p2 and (a1, b1) matter. v1, v2, a2, b2 and all order-3 jets have no effect [numerical]; order-4 jets have no
  two-body effect, u1, t1, f1 and p1 are inadmissible, and a nearest-neighbour H0 with the blockade kernel must be
  λ n n [proved].

## 2. The no-go

* [identity, numerical as above] X3 − X4 = −(a1 − b1)²/2, so |X3 − X4| equals the gap-2 penalty (2 on the branch).
  Both penalties vanish only if the gap-2 constraint does, which leaves the branch. Quantitatively
  √(3c3/2) + √c4 ≥ 2: there is no near-miss.
* Reachable P4s with q' = (p2 − z²)/e², z = (a1+b1)/2, e = (a1−b1)/2: q'=1 gives the q=1 space, q'=3 the q=3 space,
  anything else all gaps ≥5. The gaps ≥5 branch has, at ε⁶, only a nearest-neighbour hop and diagonal terms, so no
  residue labels at this order [numerical, 22 jet sets].
* ε-dependent ("near-enlarged") detunings do not help: putting gaps 3 and 4 in one ε⁶ window needs X3 = X4 = 0 at
  leading order; a1 − b1 = O(ε) just rescales the problem and the identity returns (adversarial review).
* Kinematics [proved]: with all gaps ≥ d, passing needs a hop of range ≥ 2d, and N-conserving processes occur only at
  even orders. So even an enlarged P4 would not allow ε⁶ passing by the hops seen there.

## 3. Independent ED ([microED/MICROED.md](microED/MICROED.md))

Own sparse ED of the full chain with translation sectors and an exact Feshbach reduction, no Schur hierarchy code.
Three-particle, three-residue states on L=20 (q=1) and L=21 (q=3), where both cyclic orders exist [numerical]:

* the cyclic-order mixing element scales as ε⁸ (local slopes 7.88–7.96) with coefficient −1.000 ± 0.001 (q=1) and
  −42.665 ± 0.005 vs −128/3 (q=3), i.e. −t; ratio to the ε⁶ hop 1.000 ε²;
* no ε⁶ or ε⁷ order-mixing element (noise floor 1e-22); number-changing elements scale as ε⁷ (13/3 at q=1);
* tuning the gap-3 penalty away at q=1 lands exactly on the q=3 branch.

## 4. Adversarial review ([adversarial/REVIEW.md](adversarial/REVIEW.md))

17 claims checked with independent code. Numbers all survive. Scope corrections now reflected here:

1. **The no-go is for translation-invariant jets.** A period-2 jet (a1=1, b1=−1, p2 = −1 on even bonds, 3 on odd
   bonds) does enlarge P4 (gap-3 pairs with left particle on an even site join; 257 vs 173 states at L=16). Its ε⁶
   operator has no hops of range ≥2, no correlated moves and no number-changing terms, so it has no residue labels at
   all; and a period-2 chain is translation-invariant only as d=4. Not a route to mobile labels. Bond-resolved local
   identity in `adversarial/sym_inhom.py`.
2. "An enlarged P4 would carry hops by 3 and 4 (so no labels)" holds for uniform jets only; at the period-2 enlargement
   those hops are exactly 0.
3. On the gaps ≥5 branch, tuning away the ε⁶ hop pushes the label question to ε⁸; not analysed (unrelated to this
   loophole).
4. The overall result is [numerical] for general jets (rests on the K4 identity, proved only for the stand-in), not
   [proved].

## Bottom line

* **Proved:** passing kinematics; N-parity; inadmissibility of u1, t1, f1, p1; form of H0; K4 formula for the stand-in.
* **Numerical (three independent codes + ED):** K4 = c3 D3 + c4 D4 with the formula above for general uniform jets; hence
  no uniform nearest-neighbour jet enlarges P4; exchange first at ε⁸ (−t), ε² below the label-diagonal scale.
* **Open / out of scope:** longer-range bonds, period-p jets that also change P2, labels at ε⁸ on the gaps ≥5 branch.
* No central charge is assigned to any model here.

## Reproduce

Each subfolder's .md lists scripts, parameters and runtimes. `p4probe.py` (seconds) gives the starting probe.
Perturbative scripts take seconds to minutes per jet set; the ED at L=20/21 takes 15–55 min per ε, up to 4 GB.
