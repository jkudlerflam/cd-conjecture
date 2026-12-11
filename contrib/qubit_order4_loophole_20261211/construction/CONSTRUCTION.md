# Order-4 loophole: can a nearest-neighbour jet enlarge P4?

> **Scope note after adversarial review ([../adversarial/REVIEW.md](../adversarial/REVIEW.md)):** the no-go below holds for translation-invariant (uniform-bond) jets. A period-2 nearest-neighbour jet (p2 = −1 on even bonds, 3 on odd bonds) does enlarge P4, but its ε⁶ operator has no hops of range ≥2 and so no residue labels; and a period-2 chain is in the c–d class only as d=4. Statements that an enlarged P4 would carry hops by 3 and 4 hold for uniform jets only.

Claude Opus 5.5 ("construction" member), 2026-12-11. Part of
[the order-4 loophole study](../README.md). It builds on
[qubit_mobile_labels_20261210](../../qubit_mobile_labels_20261210/README.md) (exchange_order, adversarial REVIEW C.4/D.1/E)
and reuses its code read-only (`micro.py`, `jets.py`, `classify.py`).

Tags: **[proved]** means a complete argument is given here. **[numerical]** means exact-coefficient series arithmetic in
double precision on periodic rings, at random points in jet space, with residuals ≤ 1e-12. Because the effective
coefficients are polynomials in the jets, agreement at random points is strong evidence for a polynomial identity, but it
is not a proof. **[heuristic]** means not proved.

## Answer

**The loophole is closed. No nearest-neighbour jet that keeps the branch enlarges P4.**

1. **[numerical, identity checked at L=12–16, all particle numbers, 70 random jet sets plus the default point]** Take any admissible
   nearest-neighbour jet at orders 1–4. After one-body counterterms at orders 2, 3 and 4, the order-4 operator on P2 is
   exactly

   ```
   K4|P2 = c3 D3 + c4 D4,
   c3 = (2/3) |p2 − (a1² − a1 b1 + b1²)|²,     c4 = |p2 − (a1² + b1²)/2|².
   ```

   Here a1 and b1 are the order-1 bond amplitudes (n_j b†_{j+1} and b†_j n_{j+1}; default a1 = 1, b1 = −1), p2 is the
   order-2 pair creation (default p2 = q), and D_r = Σ n_j n_{j+r}. On P2 every pair at distance 3 or 4 is a pair of
   neighbours, so D3 and D4 count consecutive gaps. The operator has no off-diagonal elements and no N-changing
   elements, and it has no three-body or longer terms.
   * At the default jets this gives c3 = (2/3)(q−3)², c4 = (q−1)²: 8/3 and 0 at q=1, 0 and 4 at q=3, as in `p4probe.txt`.
   * **No other jet at orders 1–4 enters.** v1, v2, a2, b2, every order-3 jet and every order-4 jet leave c3 and c4
     unchanged. For order-4 jets this is [proved] (below); for the others it is [numerical].
2. **[proved, given 1] P4 cannot be enlarged.** Write a1 = z + e, b1 = z − e. Then a1² − a1b1 + b1² = z² + 3e² and
   (a1² + b1²)/2 = z² + e². Both penalties vanish only if 3e² = e², that is e = 0, which means a1 = b1. But the
   order-2 gap-2 penalty is |a1 − b1|²/2 = 2|e|², so e = 0 removes the order-2 constraint itself, and that is not the
   branch. Quantitatively, √(3c3/2) + √c4 ≥ 2|e|² = (gap-2 penalty) by the triangle inequality. The two gap penalties
   cannot both be small compared with the order-2 penalty.
3. **The complete list of P4s reachable on the branch** (with q' := (p2 − z²)/e², the normalised pair amplitude):

   | q' | penalised at ε⁴ | P4 | branch |
   |---|---|---|---|
   | 1 | gap 3 (c3 = (8/3)\|e\|⁴) | all gaps ≥ 4 | q=1 (m=4) up to basis change and gauge |
   | 3 | gap 4 (c4 = 4\|e\|⁴) | gaps ≥ 3, gap 4 excluded | q=3 (m=3) up to basis change and gauge |
   | anything else | gaps 3 and 4 | all gaps ≥ 5 (smaller) | "generic branch", item 5 |

   P2 (all gaps ≥ 3) is never reached. **[numerical]** The order-4 operator is always diagonal, so there is no
   non-diagonal or partial kernel either (largest off-diagonal over all trials: 2e-13).
4. **Tasks 2–4 on an enlarged P4 therefore have no subject.** The question "do labels pass at ε⁶ on an enlarged P4?" is
   answered by **coefficient obstruction** (item 2), not by kinematics or symmetry. The obstruction is not a fine-tuned
   zero: it is a strict inequality, and it holds at every random jet point tested (amplitude 0.3, larger than the 0.1
   requested).
5. **[numerical] The only P4-changing branch (generic q') has no labels at all.** This branch was also excluded by the
   old admissibility rule, which required P4 to be unchanged. Here P4 = {all gaps ≥ 5}. The order-5 operator is
   cancelled by one-body counterterms (residual ≤ 9e-14). K6 on P4 consists of the following and nothing else:
   * a **nearest-neighbour hop only**: range ±1, for example 24 at q'=2 and 40 at q'=4 with the default higher jets;
   * diagonal multi-particle potentials, for example V(5) = 121/3 and V(6) = 425/12 at q'=2 (V(5) stable over L=14–16, V(6) over L=15–16; L=13 is aliased);
   * one-body terms.

   K6 has no hop of range ≥ 2, no N-changing element and no N≥2 off-diagonal element. After the order-6 one-body
   counterterm the whole of K6 on P4 is diagonal, with no off-diagonal element above 5e-13 in 22 jet sets (q=1 and q=3, L=13–16). So the
   generic branch is either a single-species hard-core gas (m=1, no residue labels) or classical at ε⁶. It is not a
   route to mobile labels.

## 1. Admissible jets at orders 1–4

The microscopic chain and the hierarchy are those of exchange_order: `micro.bond4`, `micro.staged`, H0 = D1. "Keeping the
branch" means the following:
* the order-1 operator on P vanishes;
* the order-2 operator on P equals the default one, up to one-body counterterms (u2, t2, f2, scalar);
* the order-3 operator on P2 is cancelled by one-body counterterms (u3, t3, f3, scalar);
* the order-4 operator is positive semidefinite on P2 once its one-body part has been cancelled by (u4, t4, f4, scalar).
  That one-body part is fitted on the N ≤ 1 sector only, so that no genuine many-body penalty is absorbed.

* **Order 1 [proved].** On P the operators N, T1 and the source are linearly independent (one is diagonal, one
  conserves N off the diagonal, one changes N). So u1 = t1 = f1 = 0, and v1, p1, a1, b1 vanish on P.
  * The order-2 operator on P from a1, b1 is −Σ_j|a1 n_{j−1} + b1 n_{j+1}|²(…) plus the induced hop −a1 b1*. Its
    two-body part is the gap-2 penalty |a1 − b1|²/2, so (a1, b1) are free subject to |a1 − b1| = 2. In the `general`
    runs |a1 − b1| is also allowed to vary, which rescales the order-2 operator.
  * **p1 is inadmissible.** Through F it produces the order-2 N-lowering element {0,2} → {0}. Its amplitude differs
    from the isolated-particle value by −p1*(a1 − b1)/2 ≠ 0, so it is not one-body and it makes the order-2 operator
    indefinite. Numerically the order-2 block is not positive definite (`probe2_q*_L12.log`).
  * **The symmetric part z = (a1 + b1)/2 is an on-site basis change [proved].** Since [D1, Σ b†_j] =
    Σ_j (n_{j−1} + n_{j+1}) b†_j, the z-part of H1 equals [H0, zX − z*X†] with X = Σ_j b†_j. A product unitary
    exp(ε(zX − z*X†)) therefore removes it and moves its effect to higher orders; it appears in item 1 only through
    p2 − z².
  * **The phase of e is a U(1) gauge [proved]:** b → e^{iφ}b rotates (a, b, p) by (e^{−iφ}, e^{−iφ}, e^{−2iφ}). So the
    physical order-1 freedom is v1 (a rescaling of H0 at order ε) and the basis-change parameter z.
* **Order 2.** u2, t2 and f2 are fixed by the order-2 operator on P. v2, a2, b2 and p2 vanish on P and are free.
* **Order 3.** All 12 real parameters are allowed. u3, t3 and f3 are set by the order-3 counterterm.
* **Order 4 [proved: no two-body effect].** In the Schur recursion, H4 enters the order-4 operator on P only through
  A4 = H4|P (B4 first appears at order 5). On P, v4, p4, a4 and b4 vanish, because they need or create an adjacent
  pair, and u4, t4 and f4 are one-body. So no order-4 jet changes a two-body entry on P2.

**Single-direction scan [numerical, `probe1.py`, L=12, amplitude 0.1].** The only directions at orders 1–3 that change
any two-particle order-4 entry are p2 (gap-3 entry −0.26 at q=1 for Δp2 = 0.1) and the order-1 pair (`probe2.py`). v1,
v2, a2, b2 and every order-3 direction change it by less than 1e-15.

## 2. The identity K4|P2 = c3 D3 + c4 D4 [numerical]

`task1_penalty.py q L ntrials [general]`:
* Random jets at orders 1–4 with amplitude 0.3: v1, the order-1 phase θ and shift z, v2, a2, b2, Δp2, all of order 3
  and all of order 4.
* With `general`, a1 and b1 are fully random complex numbers.
* The script applies the counterterms of §1, fits the diagonal of K4 on the whole of P2 (all N) to D3 and D4, and
  reports the residual of the whole matrix.

Results (`summary.json`):

| runs | max \|c3 − formula\| | max \|c4 − formula\| | max matrix residual | max off-diagonal |
|---|---|---|---|---|
| q=1, L=12–16, 6 sets each | 2e-14 | 2e-14 | 4e-14 | 3e-14 |
| q=3, L=12–16, 6 sets each | 4e-14 | 4e-14 | 1.1e-13 | 4e-14 |
| `general` (a1, b1 free), L=12–16, 4–6 sets each | 5e-13 | 4e-13 | 7e-13 | 2e-13 |

In every run the order-3 residual after counterterms is ≤ 7e-15 and the order-2 one-body fit residual is ≤ 2e-13. P2
dimension grows from 98 at L=12 to 453 at L=16, which covers up to N=5 particles and the three-, four- and five-body
diagonal entries. Example: trial 2 at q=3, L=12, q' = 2.5276+0.6351i, gives c3 = 0.41765222850 and c4 = 2.73686395130,
equal to the formula to 1e-13.

Possible origin [heuristic]: c3 and c4 are norms of the effective amplitude for creating a blocked adjacent pair inside
a gap of 3 or 4, made of the direct p2 term and the two-step F² path. That is why they depend only on p2 and the
order-1 amplitudes. I did not derive the coefficients 2/3 and 1 by hand.

## 3. Consequences for tasks 2–4

* **Task 2 (order 5 on enlarged P4).** Not applicable, because no enlarged P4 exists. On the reachable P4s the order-5
  operator is one-body cancellable:
  * on the generic branch: residual ≤ 9e-14 (`task23_generic.py`);
  * on the q=1 and q=3 branches: as established in exchange_order.
* **Task 3 (K6 and residue words).** On the q=1 and q=3 branches the P4 is the old one. The exchange_order result
  stands: K6 = K_m + one-body + α-structure, the residue word is conserved, and exchange first appears at ε⁸. On the
  generic branch see Answer item 5: K6 has no residue structure at all. Its only hop has range 1, which corresponds to
  m=1.
* **Task 4.** Labels cannot pass at ε⁶ through this loophole. The reason is a **coefficient obstruction**: the two
  order-4 penalties are squared moduli of two affine functions of the same complex amplitude, and their zeros are
  separated by e² ∝ the order-2 penalty. It is generic in the jets, as a strict inequality rather than a tuned zero.

  Kinematic remark [proved, elementary]: even if gap 3 had been admitted at q=1, a hop by m=4 still could not pass a
  particle. Passing by a single hop of range r needs r ≥ 2 × (minimum gap) = 6. Passing would have had to come from a
  two-body move such as {0,3} → {−1,4} (gap 3 ↔ 5; residues (0,3) → (3,0)).

## 4. Not covered

* Translation-non-invariant jets, longer-range (non-NN) bonds, and changes of H0 = D1. H0 is fixed up to scale by
  requiring its kernel to be the blockade space and its bond terms to be nearest-neighbour.
* Leaving the branch through the order-2 constraint. With a1 = b1 there is no gap-2 penalty and p1 becomes one-body
  admissible. This is a different hierarchy (P2 = P) and was not explored.
* The identity in §2 is numerical, not symbolic.
* The generic-branch potentials at range ≥ 7 still change between L=15 and 16, so V(7) is not quoted. No result
  depends on them.

## Files and reproduction

Run from the repo root, for example `OMP_NUM_THREADS=1 python contrib/qubit_order4_loophole_20261211/construction/task1_penalty.py 1 14 6`.
Outputs are written next to the scripts.

* `core.py`: shared helpers.
  * `prepare` adds jets, applies the order-2/3/4 counterterms and stages the hierarchy to P2.
  * `full` continues to P4 and applies the order-5/6 counterterms.
  * `ct2` is the order-2 one-body counterterm.
* `probe1.py q L`: single directions at orders 1–3 with exchange_order's admissibility (order 2 exactly unchanged).
  Writes `probe1_q*_L12.json`; about 1 s.
* `probe2.py q L`: order-1 directions (p1, a1, b1, t1, f1, u1) with order-2 counterterms. Writes `probe2_q*_L12.json`
  and `.log`; about 1 s.
* `task1_penalty.py q L ntrials [general]`: the identity of §2. Writes `task1_penalty_q*_L*{,_general}.json` and
  `.log`. Per jet set: 0.4 s at L=12, 7 s at L=15, 20–40 s at L=16.
* `task23_generic.py q L ntrials`: P4, order 5 and K6 classification on the generic branch. Writes
  `task23_generic_q*_L*.json` and `.log`. Per jet set: 3–40 s at L=13, about 1 min at L=16.
* `summarize.py` collects the numbers into `summary.json`.
