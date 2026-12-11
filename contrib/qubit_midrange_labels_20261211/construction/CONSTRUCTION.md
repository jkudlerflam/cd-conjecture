# Range-R jets that make residue labels exchange at ε⁶ (construction worker)

Setting: the NN qubit chain `micro.default_jets(q)`, H(ε)=Σ_k ε^k H_k, with one-site-translation-invariant extra
range-R jets added at chosen orders. Effective operator on the order-4 kernel P4 through the nested static Schur
hierarchy with energy-dependent H_eff and metric, as in `micro.py`/`effective.py`. Branches: q=1 (m=4, P4 = gaps ≥ 4) and
q=3 (m=3, P4 = gaps 3,5,6,…). "Exchange" means an N_a-preserving move that changes the residue word. Notation: b†, b, n
on qubits (b† = |1⟩⟨0|, n = (1−Z)/2, E = 1−n); a term "W + h.c." is always summed over all translations x.

## Answer

| branch | smallest R found | mechanism | ε⁶ exchange | on-shell ratio at \|J\| = t |
|---|---|---|---|---|
| q=1 (m=4) | **7** | two-step composite, ε³·ε³ | J = −λ_aλ_b/3 | 1.78 (P=0), linear 1.714·\|J\|/t |
| q=3 (m=3) | **7** | two-step composite, ε³·ε³ (+ ε⁵ counter) | J = −λ_aλ_b/3 | 1.73 (P=0), linear 1.333·\|J\|/t |
| direct, q=3 | 8 | one ε⁶ term | J | same as row 2 at equal J |
| direct, q=1 | 9 (outside 3..8) | ε⁶ terms | J | same as row 1 at equal J |

R ≤ 6 is **open**. No working jet was found, and I have no proof that none exists (see §4).

## 1. Kinematics and the direct jets

* **[proved, enumeration, `kinematics.py`]** The shortest two-particle exchange that stays inside P4 spans 8 sites at
  q=3, via {x,x+5}↔{x−1,x+6}, and 9 sites at q=1, via {x,x+5}↔{x+1,x+8} and {x,x+7}↔{x−1,x+4}. The total displacement is ≡ 0 mod m,
  so these moves preserve N_a and Σx mod m.
* Direct q=3, R=8: J Σ_x (b†_x b_{x+1} b_{x+6} b†_{x+7} + h.c.) at ε⁶.
  Direct q=1, R=9: J Σ_x (b_x b†_{x+1} b_{x+5} b†_{x+8} + b†_x b_{x+3} b†_{x+7} b_{x+8} + h.c.) at ε⁶ (`direct.py`).
* **[proved]** The order-6 change in H_eff equals P4 W P4 exactly at every L (diff 0). This follows because the jet
  enters at ε⁶ alone and acts linearly.
* **[numerical, q=3 L=13–17, q=1 L=14–17, J=1 and 0.5]** The direct jets give:
  * **ε⁶:** the only two-body element is the exchange J. There is no one-body change at ε⁶, ε⁷ or ε⁸. L=13 at q=3 aliases (the extra (6,−1,1) element is a wrap-around), so use L ≥ 14.
  * **ε⁷:** new N2↔N3 terms of amplitude ±J. There are 6 L-stable classes at q=3, e.g. ((0,7)→(1,6,9)) = +J, and 10 at q=1. No N-conserving ε⁷ terms appear; this is **[proved]** by the N-parity grading.
  * **ε⁸:** exchange renormalisation of −13J at q=3 (L=16,17; L=15 gives −12, which is aliased) and −6J at q=1 (L=15–17). There are also N_a-changing two-body terms of ±J/2…3J. No J² terms appear.

## 2. Composite jets at R=7 (the result)

The principle is that a jet of range R removes any effective term of span ≤ R at the same order. This holds because its P4
projection is exact, so only connected content of span > R is irreducible. Linear (single-insertion) composites
never produced span>R exchange. **[numerical, random scans `scan_random.py`]** This was tested at q=3 R=6,7 and q=1 R=7,8, for seed classes a=2..5 and λ=1e-3…5e-2.
Exchange appears only at second order in the seeds. **[numerical, `scaling.py`]** exch/λ² is constant over λ=1e-3…3e-2 while
the N_a-changing part is ∝λ.

The working mechanism is the two-step process {x,x+5} →(W_a, ε³)→ five-particle cluster at O(1) energy →(W_b, ε³)→ exchanged
pair. It gives ε⁶ exchange −λ_aλ_b/E_I with E_I = 3.

**q=1 (`seeds.py: q1_C2x`, `final_q1.py`).** All terms have range 7, and E marks each empty site of the window.
* At ε³, λ_a: W_a = b_x b†_{x+1} b†_{x+2} E_{x+3} b†_{x+4} n_{x+5} b†_{x+6} + h.c.
* At ε³, λ_b: W_b = K(2,4,5,6) − 3·K(2,3,4,5). Here K(S) annihilates x+s for s∈S, creates x+8, and puts E on the other sites of x+2…x+8:
  * K(2,4,5,6) = b_{x+2} E_{x+3} b_{x+4} b_{x+5} b_{x+6} E_{x+7} b†_{x+8} + h.c.
  * K(2,3,4,5) = b_{x+2} b_{x+3} b_{x+4} b_{x+5} E_{x+6} E_{x+7} b†_{x+8} + h.c.
  The −3 combination is needed. Each 4-cluster alone leaks a linear one-body-equivalent hop (0,5)↔(0,8) of size −1 or −1/3 (`wbfamily.py`).
* At ε⁶: a fitted range-7 counter-jet C6 (`final_q1_C6_L17.npy`, 128×128 local matrix). It removes every span ≤ 7 ε⁶ change.

**q=3 (`seeds.py: q3_S`, `final.py q3_S`).**
* At ε³, λ_a, range 7: W_a = b_x b†_{x−1} E_{x+1} b†_{x+2} b†_{x+3} b†_{x+4} n_{x+5} + h.c.
* At ε³, λ_b, range 5: W_b = b_{x+2} b_{x+3} b_{x+4} b_{x+5} b†_{x+6} + h.c.
* At ε⁵: a range-7 counter that restores the ε⁵ operator. Without it the ε⁵ operator changes by λ.
  * It consists of 8 exact-pattern 1↔2 (and 2↔3) particle terms.
  * In units of λ, written as patterns on sites 0..6 (occupied sites listed): {1}↔{0,3}: −3/7; {2}↔{1,4}: 1/7; {3}↔{2,5}: 1/7; {4}↔{0,3}: 1/3; {4}↔{3,6}: 1/7; {5}↔{1,4}: 1/3; {6}↔{2,5}: 1/3; {1,6}↔{0,3,6}: 4/7. Each term is |pattern⟩⟨pattern′| + h.c.
* At ε⁶: a fitted range-7 counter C6 with 15 diagonal and 43 off-diagonal pattern pairs. It is stored in `final_q3_S_L17_jets.npz`.
* **[numerical]** All counter-jets are L-independent: the L=16 and L=17 fits agree to 2e-13, with fit residual ≤ 1e-12.

**What is preserved [numerical, L=16,17].**
* The P2 and P4 structure holds: the order-1 and order-3 terms on P vanish, min gap2 = 2, min gap4 = 4, and P2/P4 dimensions are unchanged.
* The ε⁴ operator is unchanged exactly (F4 = 0), so the leading model K_m is untouched. The ε⁵ change is 0 at q=1 and 3e-14 after the counter at q=3.

**ε⁶ effective operator on P4 [numerical].**
* q=1 (λ=√3, L=16,17): exchange −1 on (5,1,3) and (7,−1,−3), plus a new residue-diagonal V(7) = +11/12·λ² = 2.75. Nothing else changes. There is no one-body change.
  * All N=3 off-diagonal elements are exchange with a spectator: 32 at L=16 and 68 at L=17, with 0 other elements (`check_n3.py`).
* q=3 (λ=√128, so J = −t = −128/3; L=16,17): the only change is the exchange −42.667 on (5,−1,1) and (7,1,−1). There is no one-body or diagonal change, and at L=17 all 34 N=3 off-diagonal elements are exchange with a spectator.
  * At L=15 (λ=√3) the change is again exchange only, −1.
  * Word-based class counts in the logs (e.g. "N2_Na_changing") are meaningless when m does not divide L. The two-body and local classification is the reliable one.

**ε⁷, ε⁸ side effects [numerical, L=17].**
* **ε⁷:** many N-changing terms appear (N2↔N3, N3↔N4, …). They include a one-body source: −2λ at q=1 and +6λ at q=3.
  * These span ≤ 7, so an ε⁷ range-7 counter should remove them. **[heuristic, not run]**
  * There are no N-conserving ε⁷ terms. **[proved, parity]**
* **ε⁸:** one-body hops by 1…7 appear, many of them residue-changing.
  * Sizes are up to 16 at q=1 (λ=√3) and up to 180 at q=3 (λ²=128).
  * There are many N_a-changing two-body terms.
  * The direct jets have none of these one-body ε⁸ hops. The composites need an extra ε⁸ counter, which is not constructed.

## 3. Energetics (`onshell6.py`, two-particle sector, dense ED, k→0 on-shell)

* **Two-body data.**
  * q=1: t=1, V(4)=−2, V(5)=10/3, V(6)=14/3, V(7)=2.75 for the composite (0 for the direct jet).
  * q=3: t=128/3, V(3)=−2t, V(5..7)=0, V(8)=8.
* **Ratio R = |s|/|φ_r − φ_−r| [numerical].**
  * q=1 composite (J=−t, L=17): R = 1.78, 1.79, 1.82 at P = 0, 1, 2; R_linear = 1.714|J|/t = 1/(V5−V7).
  * q=1 direct: R/|J| = 0.600, 0.527, 0.324.
  * q=3 (composite and direct): R/|J| = 0.03125 = (4/3)/t, which is 1.73 at |J|=t. This rises to 1.89 at P=1 and 5.2 at P=2.
  * Compare the default model, which has exchange only at ε⁸ with ratio (3/5)ε² and (8/3)ε². Here the ratio is O(1) at the same order as the splitting.
* **Like vs mixed residues [numerical].** At |J|=t the lowest two-particle energies all sit at the threshold −4t, within 1e-5 (q=1) and 2e-3 (q=3, finite L). There is no bound state in either sector.
  * The same-residue V(m) = −2t is marginal: a threshold resonance.
  * The mixed sector binds only for |J| ≳ 5.0t (q=1 composite) or 2.1t (q=3).

## 4. R ≤ 6 (open)

* **q=1, R=6 candidate.** W_a = b_x b†_{x+1} E_{x+2,x+3} b†_{x+4} n_{x+5}, and W_b = b_{x+4} b_{x+5} E_{x+6,x+7} b†_{x+8}, which has range 5.
  * It gives exchange −λ² with only a linear diagonal (0,6).
  * However, W_b's self-term produces an N_a-changing pair shift (0,5)↔(3,8) = +λ²/9. That has span 9 > 6, so it cannot be countered. **[numerical]**
* **q=3, R=6.** The natural pair has several linear contaminations, e.g. (0,5)↔(0,8) of size 1.0. The linear-cancellation search (`lincancel.py`) did not finish because an auxiliary jet broke the P2/P4 hierarchy.
* For R ≤ 5, the two-step design at q=1 fails: W_a's output lies in P2∖P4, which creates an ε² term. **[heuristic]**

## Bug note

An earlier `counter.span_report` skipped elements whose default value was 0. It therefore missed the connected one-body
contamination of the first q=1 pair (WaC/WbC). After the fix, every result above was rerun.

## Scripts and runtimes (1 core each)

* **Library:** `rmicro.py` (range-R builder, checked against micro/effective, diff ≤ 7e-16, `test_rmicro.py`); `analyze.py`; `counter.py`; `composite.py`; `onshell6.py`.
* **Kinematics and direct jets:** `kinematics.py` (seconds); `direct.py`/`run_direct.sh` (2–47 s per L) → `direct_*.json`, `direct_summary.json`.
* **Scans and families:** `scan_random.py`/`run_scans*.sh` (minutes each, logs in `logs/`); `scaling.py`; `family.py`; `wbfamily.py`.
* **Final runs:** `final_q1.py` (L=17: 280 s) and `final.py q3_S` (L=17: 402 s) → `final_*.json` and the jets npz/npy files; `check_n3.py`.
