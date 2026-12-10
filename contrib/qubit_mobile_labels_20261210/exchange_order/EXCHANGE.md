# Exchange order: when do two residue labels swap?

> **Scope note after adversarial review:** "ε²-suppressed" applies to number-conserving exchange. At finite density the number-changing ε⁷ terms change residue content at relative order ε. See [../README.md](../README.md) §2.


Claude Opus 5.5 for Sal Pace, 2026-12-10. Part of [the mobile-label study](../README.md). Tags: **[proved]** means a
complete argument is given here. **[numerical]** means exact-coefficient series arithmetic in double precision,
rationalised, on periodic rings, checked by comparing several L. No small-ε floating-point fits are used.
**[heuristic]** means not proved. No central charge is assigned to anything in this file.

## Answer

The question was whether a nearest-neighbour detuning can make two particles swap residue labels (gap residue
r → −r mod m, every N_a conserved, r ≢ −r) at the same order as the label-diagonal energies (ε⁶), near the q=1 (m=4)
and q=3 (m=3) branches.

**No, not without one-body residue motion.** Label exchange first appears at ε⁸, two orders above the label-diagonal
potentials, and no nearest-neighbour jet changes that.

1. **[numerical] The ε⁶ label sector is rigid.** Write K6 for the order-6 coefficient on the final constrained space P4.
   Take any admissible nearest-neighbour jet at orders 1–7, meaning any of the 12 real bond parameters at each order
   except the few that change the order-2 constraint (§3). Then

   `K6 = K_m + (one-body terms) + (|g|²/t) D_m + Σ_j [g (n_(j−m) − n_(j+m)) b†_j + h.c.]`

   with a **single complex number g**. This is the α-structure of
   [DERIVATION eq. (4)](../../qubit_resonant_liquids_20261116/DERIVATION.md). The one-body terms are chemical
   potential, the hop τT1 and the source f.

   *Evidence (`alphacheck.py`):* a joint least-squares fit of the full P4 matrix (all particle numbers) for 8 random
   jet sets per branch, at L=13, 15 and 16. Residuals are at most 4e-13, and the fitted D_m coefficient equals |g|²/t to
   1e-13.

   K_m(α) conserves the reduced residue word, so **no ε⁶ term exchanges labels, for any particle number**. The only jets
   that move labels at ε⁶ are one-body ones: τ, f6, or a τ induced by lower-order jets (a3, b3, v4, Re p4, a5, b5).
   After a t6 counterterm these give exactly the default K6 again (difference about 1e-13, `fit6test.py`). By the
   analytic lemma (`../analytic/ANALYTIC.md` §1), any such one-body motion splits the valleys.
2. **[proved] Nothing at ε⁷ or ε⁹ with the default jets.** The default jets are α=β=τ=0, using the counterterms of
   `higher_jets.series`. Every order-k microscopic term then has particle-number parity (−1)^k: F, at order 1, is the
   only odd-order term and it is N-odd. Conjugating by (−1)^N maps H(ε) to H(−ε) and commutes with every
   occupation-diagonal projector and resolvent in the hierarchy. So the order-k effective coefficient also has N-parity
   (−1)^k, and **ε⁷ and ε⁹ contain no N-conserving terms at all**. (`default_orders.py` confirms this numerically.)

   [numerical] Jets that break this grading (Re α, v3, p5, …) produce N-conserving ε⁷ terms. These are one-body hops
   only: hops by ±1 and ±m for real α. **No two-body exchange appears at ε⁷** in any scanned direction or random
   combination.
3. **[numerical] Label exchange first appears at ε⁸, with amplitude exactly −t on both branches.**

   | branch | process (sites) | gaps | amplitude (× ε⁸) |
   |---|---|---|---|
   | q=1, m=4, t=1 | {x, x+5} ↔ {x+1, x+8} and ↔ {x−3, x+4} | 5 (r=1) ↔ 7 (r=3) | −1 = −t |
   | q=3, m=3, t=128/3 | {x, x+5} ↔ {x+2, x+9} and ↔ {x−4, x+3} | 5 (r=2) ↔ 7 (r=1) | −128/3 = −t |

   Supporting checks:
   * The coefficient is the same for L=13–18. L=12 is aliased: it gives −19/8 at q=1.
   * It comes entirely from the static part; the metric correction to this element is 0 (`decomp.py`).
   * The scan finds no other gap pair with an exchange element at this order.
   * **It does not depend on any jet:** the scan covers 51 directions, 6 random combinations at orders 3–7 and 6 at
     orders 1–7, at L=13, and 6 random combinations at L=16 (`scan1.py`).
   * At q=3 one more family, {x, x+5} ↔ {x−4, x+6}, appears at ε⁸ linear in the *effective τ*. It disappears once the
     order-6 one-body hop is compensated (`fit6test.py`), so it is τ-assisted and comes with valley splitting at ε⁶.
4. **[numerical; the ratio R is basis-independent] Size of the ratio.**
   * *The exchange is on-shell.* On the infinite line at total coarse momentum P, the two label orders (r and −r) are
     the two ends of one relative-coordinate chain, with hop τ_P = 2t cos(P/2). They are joined by a weak link
     `λ = 2J cos(P(δ1+δ2)/(2m)) ε²`. Its on-shell transmission does not change under any order-ε² change of
     effective basis, so such a basis change cannot remove it.
   * *Ratio at P=0, k→0.* Divide the label-exchange amplitude |s| by the label-diagonal reflection-phase difference
     |φ_r − φ_−r|. Both are O(k). Their ratio (`onshell.py`) is

     ```
     R(q=1) = (3/5) ε²   (analytically R = |λ|/V(5) = 2|J|/(10/3)),     R(q=3) = (8/3) ε²
     ```

     R decreases with |P|: 0.32 ε² and 1.11 ε² at P=2.
   * *Operator-level ratios.* J/V(5) = (3/10) ε² at q=1. J/V(8) = (16/3) ε² at q=3, where the only r/−r asymmetry is
     the G8 barrier 8 = (3/16) t.
   * So **J_exchange / label-diagonal splitting ∝ ε², with order-one coefficients that no jet can change** (items 1
     and 3). Making the two comparable needs ε of order one, outside the controlled hierarchy.
5. **[numerical] Second order in the number-changing ε⁷ terms gives the same ε² scaling.** This is the term
   M2 = K7 (E−K6)⁻¹ K7 through the N=1 and N=3 sectors.
   * *Where it is defined.* With a single-particle cost Δ at the two-particle threshold, the N±1 channels are both
     closed only for Δ > 6t [proved, kinematics: N=3 is open for Δ ≤ 2t, N=1 for 2t ≤ Δ ≤ 6t]. There M2 → c t²/Δ on
     the same element.
   * *Coefficient.* c = 19/3 at q=1 (L=17, 18 agree; L=16 aliases to 16/3) and c = 2 at q=3 (L=16–18 agree; L=15
     gives 19/16).
   * *Sign.* M2 has the opposite sign to the direct −t, so at q=1 the total changes sign between Δ = 10t and 20t.
   * *Physical regime.* At finite density (Δ ≲ 6t) number-changing processes are real, not virtual, and there is no
     static two-body reduction. K7 then changes the N_a directly at relative order ε, for example {0} → {1, −4} with
     amplitude 1 at q=1, or creation at distance ±5 with amplitude ±13/3. This residue-content change is one order
     *cheaper* than the N_a-conserving exchange.

The coordinator's hypothesis is therefore confirmed in the following form:

* [numerical] Within the nearest-neighbour bond space, two-body N_a-conserving label exchange is ε²-suppressed relative
  to the label-diagonal energies on both branches.
* [numerical] Neither the exchange nor the r/−r label-diagonal asymmetry can be tuned at ε⁶ or ε⁸: zero couplings act
  on the ratio.
* [proved, given the analytic lemma] The only way to get label motion at ε⁶ is one-body τ/f6, which is valley
  splitting.

## 1. What was computed

The microscopic chain is the `resonant_liquids` series. Its counterterms are q-dependent; they are defined in
`micro.default_jets`, which follows `higher_jets.series`:

`H(ε) = D1 + εF + ε²(2N − T + qA + h.c.) + ε³(αA) + ε⁴(u4 N + t4 T + βA) + … + ε⁶(u6 N + t6 T)`

plus arbitrary extra jets. Each extra jet is any of the 12 real nearest-neighbour bond parameters
`v, u, t, p, f, a, b` (`micro.bond4`) at any order. The code is written independently of the sibling `algebra.py`.
`check_sibling.py` reproduces the sibling orders 6 and 7, and the independent `leading.py` K_m, to 1e-13.

* **Energy-dependent elimination [exact formal series].** Three nested static Schur eliminations are applied to
  `H − ε⁶e` with e kept as a formal parameter. They remove, in turn, the blockade (gap ε⁰), the order-2 penalty (ε²)
  and the order-4 penalty (ε⁴). They give F(e) on P4. The whole P4 space is kept (dimension 47–400). There is no
  elimination inside the non-diagonal ε⁶ manifold, so degenerate perturbation theory is not needed.
  * F is linear in e through order 9 (checked); e² first appears at order 10.
  * Write F = ε⁶[A(ε) − eB(ε)]. We return `H_eff = Y A Y` with Y B Y = 1, as a formal series through order 9.
  * The metric B starts at relative order ε² (the ε⁷ part is 0). It is not diagonal (off-diagonal entries up to 1).
  * The vacuum and N=1 energies at ε⁸ shift linearly in L with the same slope, so their difference is L-independent.
    The hop and exchange elements do not depend on L.
* **End-to-end validation [numerical].** We diagonalised the full 2¹² microscopic H(ε) on L=12 and compared its P4 band
  with the eigenvalues of H_eff at each truncation (`exact_check.py`).
  * Truncating after ε⁶ leaves errors scaling as ε⁸. Truncating after ε⁸, with the metric, leaves errors scaling as
    about ε¹⁰.
  * q=1: errors after ε⁸ are 4.4e-6, 8.4e-8 and 9.0e-10 at ε = 0.12, 0.08, 0.05, against 3.1e-5, 1.3e-6 and 3.9e-8
    after ε⁶.
  * q=3 behaves the same way at ε = 0.08 and 0.05. At ε=0.12 its band reaches the next level.
* **Admissibility of jets (`jets.py`).** After adding a jet we require:
  * the order-1 and order-2 operators on the blockade space are unchanged;
  * the order-3 operator on P2 can be cancelled by one-body counterterms (u3, t3, f3, scalar), and is cancelled;
  * the order-4 operator vanishes on the P4 rows after (u4, t4, f4) counterterms, and is positive definite on P2∖P4,
    with P4 unchanged. Non-diagonal positive blocks are allowed (`micro.schur_block`);
  * the order-5 operator on P4 is cancelled by (u5, t5, f5).

  With `fit6`, the one-body part of the order-6 change is also cancelled by (u6, t6, f6). That implements "no one-body
  residue change at ε⁶".

  Jet amplitude 0.1 keeps the jets inside the admissible region. The effective coefficients are polynomials in the
  jets, so absence at generic random points is strong evidence of absence everywhere. It is not a proof.
* **Classification (`classify.py`).** A two-particle element `{x, x+g} → {x+δ1, x+g+δ2}` is classed as follows: residue
  conserving if δ1 ≡ δ2 ≡ 0; **exchange** if the residue multiset is preserved but not particle by particle (δ1 ≡ g,
  δ2 ≡ −g); otherwise one-body or two-body residue-changing.

  On a ring with m | L, two particles have the same cyclic word in both orders. The exchange is therefore meaningful as
  a *local* process, and its physical content is the on-shell link in item 4 above. `wordcheck.py` checks all N:
  * no N-conserving, N_a-changing element exists at ε⁶ in any case tested, and none at ε⁷ for the default jets;
  * with α or random jets, the ε⁷ N_a-changing elements are the one-body hops of item 2.

## 2. The ε⁸ two-particle operator besides the exchange (default jets) [numerical]

**One-body hops c_r (N=1, from `default_orders.py` and `hops8.py`), with their residue sums `e_a(0)=Σ_(r≡a) c_r`:**

| branch | hops c_r | residue sums |
|---|---|---|
| q=1 (L≥15) | c_±1 = −175, c_±3 = 1, c_±4 = 8, c_±5 = −13/3, c_±7 = −1; none at ±2, ±6 or beyond 7 (checked to L=18) | e_1 = e_3 = −538/3, e_2 = 0 |
| q=3 (L=18) | c_±1 = −2528/3, c_±2 = c_±4 = 128/3, c_±3 = 7168/9, c_±5 = c_±7 = −128/3, c_±6 = −256/3, c_±8 = −8 (L=17, 18 agree; L=16 aliases c_8) | e_1 = e_2 = −2552/3 |

These are ε⁸ valley splittings, of size 4|e_1| ≈ 717 ε⁸ at q=1 and 3|e_1| = 2552 ε⁸ (≈ 60 t ε⁸) at q=3. They are
**much larger than the exchange (t ε⁸)**. Inversion and reality make every e_a(0) real, so **one real tuning** restores
the degeneracy of the m commensurate valley energies at ε⁸: t8 = 538/3 at q=1, t8 = 2552/3 at q=3. Keeping the
valleys stationary would be a separate condition, not counted here.

**Two-body N_a-changing hops** also appear at ε⁸, with amplitudes from ±1/2 to ±3/2 at q=1. Examples are a pair
translation by one site, (g, δ1, δ2) = (5, 1, 1) with amplitude 1, and assisted single hops, such as −1055/6 instead of
−175 next to a particle at gap 4.

## 3. Coupling count and tuning

| order | what can move labels | free nearest-neighbour knobs | tuning needed to keep m valleys and the N_a |
|---|---|---|---|
| ε⁶ | one-body only: τT1, the f6 source, or τ induced by a3, b3, v4, Re p4, a5, b5; α_eff gives same-residue creation only | t6 (complex), f6 (complex), α_eff (one complex number, reached by p3, v1, a2, b2, …) | τ_eff = 0 (2 real), f6 = 0 (2 real) |
| ε⁷ | default: N-odd terms only (K7 creates particles at ±m, ±5, ±7 or moves the parent while creating); with Re α: one-body hops ±1, ±m | t7, f7 | t7 cancels the hop by 1 (1 real; e.g. c_±1 = 20 at α=1, q=1, and 36 at q=3) |
| ε⁸ | exchange −t (fixed), one-body hops (§2), two-body N_a-changing hops | t8, u8, f8 | t8 real (1 condition) |

Some jets change the order-2 constraint, which means leaving the branch: a1, b1 and p1 at order 1, and p2 at order 2.
They are inadmissible (`scan_q*_L13_lam0.1_fit6_low.json`).

The label-diagonal r/−r asymmetry at ε⁶ is V(5) = 10/3 against no potential at q=1, and the G8 barrier at q=3. It is
**not adjustable by any admissible jet**, because α only adds the same-residue D_m term. No jet therefore lowers the
denominator of the ratio either.

## 4. Caveats (for the adversarial reviewer)

* Coefficients come from rings with L ≤ 18. We quote only elements that are identical across several L, and we list
  the aliasing cases: the L=12 exchange, c_8 at L=16, K7² at L=15 (q=3) and L=16 (q=1). Several longer-range K7²
  exchange classes, such as (5,1,7) and (8,2,4), still change between L=17 and 18 and are not quoted. Longer-range ε⁸
  or K7² elements beyond about 8 sites cannot be excluded.
* The "no exchange at ε⁶/ε⁷ for any jet" statement is numerical. It uses 51 single directions plus 12 random points per
  branch at L=13 (6 more at L=16), with amplitude 0.1. The K6-rigidity fit also covers L=15 and 16. A symbolic proof
  is not given.
* Each statement is basis-dependent or not, as follows:
  * The effective Hamiltonian is defined only up to a unitary of order ε². Individual matrix elements depend on that
    choice. The ε⁸ exchange is nevertheless physical: it enters the on-shell two-channel transmission, which is
    basis-independent. That transmission is computed only for the dilute two-body problem, not at finite density.
  * The K7² estimate assumes closed N±1 channels (Δ > 6t). In the physical compressible regime it is not a static
    two-body coupling, and number non-conservation at ε⁷ is the more important label-changing effect.
* Orders ≥ 10 were not computed: e² terms appear there and would need a nonlinear eigenvalue treatment.

## Files

* *Code.* `micro.py` (chain and hierarchy), `effective.py` (energy-dependent H_eff), `classify.py`, `jets.py`
  (admissibility and counterterms).
* *Default jets.* `default_orders.py` produces `default_q{1,3}_order9.json`: orders 6–9, L=12–18 at q=1 and 12–17 at
  q=3.
* *Jet scans.* `scan1.py` produces `scan_q*_L*.json` (single directions and random combinations, with and without the
  order-6 one-body compensation `fit6`; `_low` adds orders 1 and 2). `fit6test.py` checks the τ-equivalent jets.
  `alphacheck.py` produces `alphacheck_*.json` (K6 rigidity). `k6change.py` lists what low-order jets change in K6.
* *Exchange size.* `onshell.py` produces `onshell_q*.json` (basis-independent ratio R). `k7second.py` produces
  `k7second_q*_L*.json` (second order in K7).
* *Other ε⁷/ε⁸ data.* `hops8.py` produces `hops8_q3_L18.json`, `alpha_hops7.py` produces `alpha_hops7_q*.json`, and
  `wordcheck.py` produces `wordcheck_*.json`. `decomp.py` shows the static and metric parts of the exchange element.
* *Validation.* `check_sibling.py` produces `check_sibling.json`; `exact_check.py` produces `exact_check_q*_L12.json`.
* *Summary.* `summarize.py` produces `summary.json`, which collects the numbers quoted here.

Run with `OMP_NUM_THREADS=1` on a shared machine. Each script takes from seconds to about 15 minutes.
