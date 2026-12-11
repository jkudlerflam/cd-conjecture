# Adversarial review, round 2: allmix and shortrange claims

Claude Opus 5.5 (in-team adversary, round 2) for Sal Pace, 2026-12-11. Targets: [allmix/ALLMIX.md](../../allmix/ALLMIX.md),
[shortrange/SHORTRANGE.md](../../shortrange/SHORTRANGE.md), and the q=1 gadgets in ordercount. All numbers below come
from my own code, which does not import `amodel.py`, `model.py`, `rscan.py` or `verify.py`:

* `med.py` is a new word-model ED. The hierarchy runs use round 1's `advhier.py`.
* `med.py` reproduces allmix to all printed digits. Examples: q=1 L=32, J=J2=0.1 gives 1111 −0.36296, 0112 −0.29972,
  0022 −0.25014. q=3 L=36, J=Js=0.25 gives 123 −1.0853, 222 −1.0594, 033 −1.0204.
* At J=0 it confirms an exact zero mode in every composition (the Laplacian point).

Budget: about 75 minutes, 3 cores, < 8 GB. One run, the L=20 hierarchy, was killed at 14 GB.

## Verdicts

**A. Diagnosis: survives, with two scope corrections.**

* Checked by hand, kinematics only:
  * gap ≡ label difference (mod m);
  * at q=3, the 5↔7 moves connect every unlike contact (gmin = 3, 7, 5);
  * at q=1, the 0↔2 swap has minimal span 9 (union [−2,6] or [0,8]), and three particles in P4 already span ≥ 9;
  * Σgmin = 4(N+W) at q=1, and 3N+Σd+3#(d=1) at q=3;
  * on q=1 P4, V5, V6, V7 are true two-body terms.
* **Correction 1 (V6 at q=3).** At q=3, two particles at distance 6 need not be consecutive (gaps 3+3). Only V5 and V7
  are clean two-body terms there; they are all the s=1 point needs.
* **Correction 2 (G8 at q=3).** The q=3 s=1 runs also remove G8 (dV8 = −8, an n_x n_{x+8} term of range 9). I re-ran
  with G8 kept, i.e. range-8 jets only:
  * L=36: 123 wins (−0.358 vs 222 −0.351);
  * L=48: 224 wins, with gap 0.064 to the best two-residue composition at J=0.1.
  * So G8 removal is **not needed**, but the published L=54 numbers used it. (`g8.py`)
* **Correction 3 (wording).** "Exact SU(m) impossible" holds for the microscopic model. An emergent SU(m) in the IR is
  not excluded by this argument.

**B. Weak-exchange all-residue mixing: scope-corrected. q=1 is a real bulk tendency at these sizes; q=3 is weak.
Phase undecidable.**

My scan covers all compositions (min over T^m momenta; K=0 only at L ≥ 56). ΔE₂ is the gap from the winner to the best
composition with ≤ 2 residues.

| branch | N (L) | 4 (32) | 5 (40) | 6 (48) | 7 (56) | 8 (64) |
|---|---|---|---|---|---|---|
| q=1, J2=J=0.1 | winner | 1111 | 1112 | 1212≈1122 (1e-4) | 1222 | 2222 |
| | ΔE₂ | 0.113 | 0.122 | 0.124 | 0.160 | 0.180 |
| q=1, J2=J=0.25 | ΔE₂ | 0.258 | 0.288 | 0.290 | 0.381 | 0.425 |
| q=3, Js=J=0.1 (L=6N) | winner | 112 | 113 | 123 | 124 | 224 |
| | ΔE₂ | 0.038 | 0.026 | 0.041 | 0.038 | 0.045 |
| q=3, Js=J=0.25 | ΔE₂ | 0.033 | 0.034 | 0.065 | 0.058 | 0.093 |

* **q=1 (J2=J): the win looks extensive.**
  * The winner contains all 4 residues at every N = 4–8.
  * ΔE₂ grows by about 0.015–0.02·J/0.1 per particle. E/N converges (−0.0907, −0.0808, −0.0786, −0.0785, −0.0790).
  * So the 4-residue preference behaves like a bulk energy density, not a 1/L or twist effect. Its size is small, about
    0.02 J per particle.
* **q=1 needs J2.** With J2=0 the win is not robust:
  * L=48: winner 1122, but 0033 is only +0.007 above it;
  * L=64: 2222 vs 0044 is +0.008.
  * These do not grow with N.
* **q=3: weak and not monotone.**
  * The winner always contains all 3 residues and is usually unbalanced (113, 124, 224).
  * At J=0.1, ΔE₂ is flat at 0.03–0.045 from N=4 to 8, which is **consistent with an O(1) finite-size effect**.
  * At J=0.25 it grows (0.033 → 0.093), and at L=48 even J=0.5 keeps 224 (+0.08). So the "pairing returns above
    J≈0.5–1" crossover moves to larger J as L grows.
  * Near-degenerate competitors (≤ 0.01–0.03) persist at every size.
* **Twist stiffness** (`twist.py`, q=1, J=J2=0.1, K=0). I applied U(1)^4 boundary twists of the residue densities and
  measured L·E''.
  * Charge mode: 1.73 / 1.70 / 1.64 at L=32 / 48 / 64.
  * Label twist (1,−1,1,−1): 1.76 / 1.59 / 1.52. Label twist (1,−1,0,0): 0.89 / 0.81 / 0.77.
  * The label stiffness is O(1), not O(J), and drifts down about 10–15 % per doubling of L. The two-residue state 0044
    has similar values (1.72 for its own label twist).
  * So the label sector is **not insulating at L ≤ 64**. A slow decay, and therefore an eventual gap or ferromagnet-like
    multiplet, cannot be excluded.
  * The imbalance cost ΔE·L is about 2.0 (N=4: 1111→0112) and 1.7 (N=8: 2222→1223), consistent with a finite label
    susceptibility, i.e. a liquid. At N=6, however, 1212 and 1122 are degenerate to 1e-4.
* **Plain statement.** q=1 at J2≈J shows an extensive but small preference for all four residues with finite label
  stiffness at N ≤ 8. Multi-component liquid, near-degenerate multiplet, or slow flow to pairing is **undecidable at
  these sizes**. Note that J ≫ t/L² here, so the J→0 degenerate-perturbation picture is not what is being sampled.

**C. q=1 realisability: broken for the gadget as proposed. Replaced by a new grading-kept range-8 route, which is
clean at ε⁶ and ε⁷ at L=16 but has one unresolved ε⁶ three-body term.**

Script `c_combo.py`, own hierarchy, L=16, all external N ≤ 3. It combines q1_heavy_R8 (amplitude 1), the swap gadget
(amplitude b), and the s=1 diagonal ε⁶ jets n_x n_{x+g} (g = 5, 6, 7).

* **Cross terms.**
  * ε⁶: < 4e-15 (exactly additive).
  * ε⁷: ≤ 0.125 (R7) / 0.0625 (K8).
  * ε⁸: up to 1.7, mostly N-changing.
* **q1_Rprime_swap02_R7 breaks N-parity: its ε⁵ jets have ΔN=0.**
  * At ε⁶ it is clean after range-7 counterterms: the 0↔2 exchange is −3/8 b², and the other terms (N-changing 1.0,
    diagonal 0.75) have span ≤ 7.
  * At **ε⁷** it carries **N-conserving, irreducible-at-range-8** terms: residue-changing two-body moves of 1.375 b and
    assisted one-body residue hops of 1.0 b, e.g. (2,11)→(4,11).
  * At b=1 that is 3.7 J2 at relative order ε. At b=0.5 it is 7.3 J2, since the ratio scales as 1/b.
  * This is the same failure mode as the R=6 gadgets (audit row 56). **So the q=1 0↔2 swap is not realised cleanly by the
    cited gadget.**
* **New, grading-kept route "K8".** Two ε⁵ range-8 jets with ΔN=1: {0,6}→{−1,2,5}←{−2,4}, with an intermediate that has
  two gap-3 bonds in P2∖P4.
  * ε⁶: 0↔2 exchange of 0.1875 (span 9), plus a diagonal shift of 0.375. At N=3 there is also an irreducible residue
    changing three-body term of 0.125 = 0.67 J2: (0,4,10)→(5,9,15).
  * ε⁷: only N-changing terms of 0.33, as for q1_heavy_R8.
  * The three-body term moves every particle on the 16-ring and does not conserve Σx mod 4 the way two K8 legs would.
    It is probably a wrap-around artefact of shell propagation on L=16, but **unresolved**: the L=20 check exceeded
    memory.
* **J2/J.** J = −a²/4 and J2 = −3b²/8 (R7) or −3b²/16 (K8). Both are freely tunable, including the sign (via sign of
  b₁b₂), so J2 = J is reachable.

**D. shortrange: survives as stated. Polynomial solve not done; the lead is weaker than presented.**

* **The order ledger is correct under A and S.** The net cost k − 2j_b ≥ j_a − j_b telescopes.
* **A and S are strong.**
  * (A) excludes exactly the mechanism by which the NN chain generates K_m: unanchored jets whose low-order effects
    cancel.
  * (S) forbids counterterm-assisted legs.
  * So "R=3 q=3 proved impossible" means impossible only for anchored, self-consistent routes. The generic claim stays
    open.
* **Reading `rscan_q1_R5_L15.json` for the 6 grading-kept passing routes:**
  * The "exchange" is tiny for four of them: (5,−3,−1) amplitudes are 8.5e-5, 1.5e-3, 3.4e-2 and −0.154.
  * A (6,±2,2) piece of −0.0073 to −0.0084 / −0.0021 to −0.0063 appears in **every** route, including grading-broken ones
    with different paths. That points to a common background from the order-2 to 5 counterterm fits, not to the route.
  * The residual is not only N=1 hops: N2_Na_changing has about 3000 entries. Assisted hops are possible but not shown.
* **Rank argument (heuristic).**
  * Pure N=1 hops can come only from the fitted counterterms. The route legs' in-patterns need two particles.
  * Those counterterms are least-squares functions of all leg amplitudes, so the hops and the exchange are not
    independent monomials.
  * A linear relaxation needs per-element hop vectors, which `rscan` does not store.
  * **Not decided.** The best route has hops of 2.4 × its exchange, and the others have hops of 10³ ×. I rate this lead as
    weak.

**E. Overall: corrected summary.**

* **m=3 and m=4 only, small sizes, and only near an RK-like point (equal contacts).**
  * At q=1 (with a 0↔2 exchange J2≈J), weak exchange gives an all-residue ground state with a small extensive energy
    preference and O(1) label stiffness up to N=8.
  * At q=3 the preference is O(1) and not clearly extensive at J=0.1, and grows with N at J=0.25.
  * The phase is undecidable.
* **q=3:** realisable at range 8 without G8.
* **q=1:** **not** realisable with the published R7 swap gadget, which gives N-conserving residue changes at ε⁷ of
  3.7 J2. A new grading-kept range-8 route gives the swap at ε⁶ with no N-conserving ε⁷ terms, pending one ε⁶
  three-body term seen only on L=16.
* **No growing-c family.**
* **R=3–5:** no clean construction within anchored/loop-rule routes plus partial numerics. The q=1 R=5 lead is weak, and
  the polynomial solve was not attempted.

## Files and runtimes (1 core each)

| script | output | runtime |
|---|---|---|
| `med.py`, `t_med.py` | independent word model, cross-check | 1 s |
| `bscan.py q L kset J mode` | `b_q*_L*_*.json`, `b*.log` | L ≤ 56: < 60 s; q=1 L=64 K=0: about 10 min |
| `g8.py L` | `g8_q3_L{36,48}.json` | 10 s / about 5 min |
| `twist.py J` | `twist_q1_J0.1.json` | about 3 min |
| `c_combo.py L [NCAP a b v]` (env SWAP=R7/K8) | `c_combo_{R7,K8}_L16_b*.json/.log` | 44 s each |
