# microED: exact diagonalisation check of label exchange and of the order-4 loophole

> **Scope note after adversarial review ([../adversarial/REVIEW.md](../adversarial/REVIEW.md)):** the no-go below holds for translation-invariant (uniform-bond) jets. A period-2 nearest-neighbour jet (p2 = −1 on even bonds, 3 on odd bonds) does enlarge P4, but its ε⁶ operator has no hops of range ≥2 and so no residue labels; and a period-2 chain is in the c–d class only as d=4. Statements that an enlarged P4 would carry hops by 3 and 4 hold for uniform jets only.

Claude Opus 5.5 ("microED" member) for the order-4 loophole study, 2026-12-11. Part of [../README.md](../README.md).

This is an independent check. It does not use the perturbative Schur hierarchy code (`micro.staged`, `effective.py`).
It uses its own sparse ED of the full microscopic qubit ring, with translation symmetry and an exact (non-perturbative)
Feshbach reduction. Tags: **[numerical]** means double-precision ED with stated residuals; **[proved]** means a complete
argument is given here; **[heuristic]** means not proved.

## Answer

1. **[numerical] Default jets: cyclic-order mixing is ε⁸ label exchange with amplitude −t, on both branches.**
   On rings with three particles of three distinct residues, the two cyclic orders are distinct sectors. The exact
   effective Hamiltonian on P4 connects them first at order ε⁸. Every leading element is the exchange
   {x, x+5} ↔ {x+1, x+8} or {x−3, x+4} (q=1), or {x, x+5} ↔ {x+2, x+9} or {x−4, x+3} (q=3). The third particle is a
   spectator.

   | branch | ring | element / ε⁸ at the ε values used | extrapolated (c8 + c10 ε²) | local log-slope |
   |---|---|---|---|---|
   | q=1 (m=4) | L=20 | 0.9874, 0.9772, 0.9637 at ε=0.03, 0.04, 0.05 | **−0.9999 ± 0.001** (= −t) | 7.96, 7.94 |
   | q=3 (m=3) | L=21 | 41.80, 40.96, 39.17 at ε=0.025, 0.035, 0.05 | **−42.665 ± 0.005** (t = 128/3 = 42.667) | 7.94, 7.88 |

   This matches exchange_order's perturbative ε⁸ result (−t on both branches, L=13–18) without using that code.
   There is no ε⁶ or ε⁷ element between the two cyclic orders: at ε=0.03 the largest one is 6.5e-13, which is exactly
   the ε⁸ exchange, and the numerical noise floor is about 1e-22 (Hermiticity defect of H_eff).
2. **[numerical] Number-changing elements appear at ε⁷.** Elements from a distinct-residue N=3 state to N=2 or N=4
   scale as ε⁷: local slopes 6.97, 6.94, 6.90 at q=1 and 6.93 at q=3. At q=1 the coefficient extrapolates to
   4.33 ≈ 13/3: creation or annihilation at distance 5, as in EXCHANGE.md §5. At q=3 it extrapolates to 178.67.
   These terms change the residue content of the state. They are the "ε⁷ via number-changing" channel and are not an
   order-preserving exchange.
3. **[numerical] The gap-3 penalty at q=1 depends only on p2 and the order-1 amplitudes. Killing it moves you onto the
   q=3 branch; it does not enlarge P4.** By my own ED Taylor extraction (L=12):
   * c3 = (2/3)|q' − 3|² and c4 = |q' − 1|² at five values of q' = p2 (real and complex). Agreement is within 3e-4,
     which is the fit precision.
   * With order-3 one-body counterterms, c3 = 8/3 and c4 = 0 to within 5e-6 for p3 alone and for four random jet sets
     (v1; v2, a2, b2; all order-3 parameters; all order-4 parameters; amplitude 0.3).
   * The general (a1, b1, p2) formula of [../construction/CONSTRUCTION.md](../construction/CONSTRUCTION.md) holds at
     three points, with ratio to the formula 1 ± 2e-5 (c4 = 6.25e-4 at one point, ratio 0.9996).

   The only direction that kills the gap-3 penalty is therefore p2 → a1² − a1b1 + b1² (= 3 at default a1 = −b1 = 1).
   It switches on c4 = |a1 − b1|⁴/4 = 4. Both vanish only at a1 = b1, where the gap-2 (order-2) constraint also
   vanishes; that is construction's argument, which I reproduced numerically. **So the tuned point is the q=3 branch:**
   P4 = {gaps ≥ 3, gap 4 excluded}, m=3.
4. **[numerical] At the tuned point (the q=3 branch) the mixing is still ε⁸, not ε⁶.** See item 1. The ratio of the
   exchange to the leading ε⁶ hop is 1.000 ± 0.002 in units of t on both branches. Labels do not pass at the order of the
   label-diagonal energies through this loophole.

## 1. Method

### 1.1 Hamiltonian (`ed.py`) [numerical validation]
My own builder writes each bond as Kronecker products of n, b, b† and applies the bonds to integer bit-strings,
vectorised over states. Translation orbits are given by bit rotation, and momentum blocks are formed as
⟨r′,K|H|r,K⟩ = Σ h(s,r) e^{iKd} √(p_r/p_r′), where s = T^d r′.

`validate.py` → `validate.txt`:
* full H(ε=0.37), with default plus random complex jets at orders 3–5, agrees with `micro.microscopic` at L=8 to 1.8e-15 on both branches;
* the momentum blocks agree with dense projection V_K† H V_K to 3.6e-15 (L=8, 10);
* the union of momentum spectra agrees with the full spectrum to 3e-14.

### 1.2 Exact low band
H(ε) conserves neither N nor parity, only translation (plus R·(−1)^N at default jets, not used).
* **L=12 (`step1_L12.py`):** dense ED in every momentum sector. The low band is the lowest dim(P4)=47 states.
  * ε=0.05: band/ε⁶ ∈ [−3.51, 10.65], next level 2.54 ε⁴ (→ 8/3 ε⁴ as ε→0), minimum P4 weight 0.980 (1 − w ≈ 8.0 ε²).
  * ε=0.08: band/ε⁶ ∈ [−2.80, 13.41], next level 2.38 ε⁴, P4 weight 0.949 (1 − w ≈ 7.9 ε²).
  * So the low band is the ε⁶ band on P4, separated from the gap-3 states by about (8/3)ε⁴.
* **L=20, 21 (`heff.py`, `run_heff.py`):** dense ED is too costly here (52k / 100k states per sector). I use an exact
  Feshbach partition onto the blockade space P (Q = states with an adjacent pair, H_QQ ≥ 1 − O(ε), 760 / 1170 P states
  per sector):
  * A(σ) = H_PP − H_PQ (H_QQ − σ)⁻¹ H_QP, with the resolvent applied by Jacobi-preconditioned block CG (residual ≤ 1e-14);
  * energy dependence linearised: (A + σB) x = E (1 + B) x with B = X†X;
  * the linearisation error is O((E − σ)² ε²) ≤ 1e-16 for ε ≤ 0.05;
  * checked against dense ED (`test_feshbach.txt`): band energies and H_eff agree to 6e-15 (L=12, ε=0.05) and 3e-14
    (L=16, ε=0.05); 1e-11 at ε=0.1 from the linearisation;
  * all band states satisfy dim(band) = dim(P4); the smallest singular value of the P4 overlap matrix is ≥ 0.97.

### 1.3 Diagnostic: the exact effective Hamiltonian on P4
In each momentum sector, take the band eigenvectors ψ_i (normalised in the full space), their P4 components A, and form
the des Cloizeaux operator H_dC = W E W†, with W = A (A†A)^{−1/2}. This is the canonical (Schrieffer–Wolff) effective
Hamiltonian on P4. It is fixed by the exact band and by P4, with no choice of perturbative scheme. It is reassembled in
real space by Fourier sum over sectors.

Diagnostic: take N=3 configurations in P4 with three distinct residues mod m. Their cyclic order (orientation of the
residue triple read along the ring) is +1 (A) or −1 (B). Translation and every label-frozen process preserve it.
* One-body hops by ±1 (q=1) also preserve it, because they do not carry a residue past another occupied residue.
* Exchange and residue shifts by 2 (q=1) flip it.
* For default jets, sector B exists in P4 only from L=20 (gaps (6,7,7)) at q=1, and from L=21 at q=3 (A: (7,7,7);
  B: (5,5,11), (5,8,8)). These are the smallest rings used.

We measure:
* max |H_dC| between A and B and its ε-scaling (`analyze.py`, `track.py`);
* the largest number-changing element out of distinct-residue N=3 states.

Sanity check of the ε⁶ structure (L=20, ε=0.03; `analysis_q1_L20_default.txt`):
* hop by 4 = −0.993 ε⁶ (→ −t);
* two-body diagonal relative to gap 10: −1.98, 3.28, 4.60, −0.03 for gaps 4, 5, 6, 7, against K4's −2, 10/3, 14/3, 0;
* hop by 1 = −0.156 ε⁶ = −173 ε⁸ (EXCHANGE: c_1 = −175).

At q=3, L=21, ε=0.035: hop by 3 = −41.7 ε⁶ (t = 42.67), gap-3 diagonal −83.3 (−2t = −85.3), gap-8 diagonal 7.6
(G8 = 8).

## 2. Results in detail

### 2.1 q=1, L=20, default jets (`analysis_q1_L20_default.txt`, `track_q1_L20_default.json`)
| ε | max A↔B | /ε⁸ | leading A↔B process | max N-changing (distinct N=3) | /ε⁷ |
|---|---|---|---|---|---|
| 0.03 | 6.478e-13 | 0.9874 | (5,5,10) → (6,7,7): {x,x+5}→{x+1,x+8} | 9.355e-11 | 4.278 |
| 0.04 | 6.404e-12 | 0.9772 | same | 6.939e-10 | 4.235 |
| 0.05 | 3.764e-11 | 0.9637 | same | 3.267e-09 | 4.181 |
| 0.07 | 5.327e-10 (exchange) | 0.9241; overall max A↔B is 1.647 ε⁸, the ε¹⁰ term below | — | 3.330e-08 | 4.044 |
| 0.10 | 8.185e-09 (exchange) | 0.8185; overall max 3.21 ε⁸ (ε¹⁰ term) | — | 3.774e-07 | 3.774 |

* Exchange element: c8 = −1.000 (fit c8 + c10 ε² over ε=0.03–0.05 gives c8 = 1.0008 in magnitude; quadratic in ε² gives 0.99993; c10 ≈ −14), sign −.
* Exchange with spectator configurations (5,6,9) → (6,7,7) has the same leading value (0.9871 ε⁸ at ε=0.03).
* A second A↔B family, a residue shift by 2 next to a particle ({0,6,11} → {0,6,13}, (6,5,9) → (6,7,7)), scales as ε¹⁰
  (slopes 9.98, 9.97, 9.94) with coefficient 348. It overtakes the exchange for ε ≳ 0.054. It is a one-body residue
  change, not an exchange.

### 2.2 q=3, L=21, default jets = the gap-3-tuned point (`analysis_q3_L21_default.txt`, `track_q3_L21_default.json`)
| ε | max A↔B | /ε⁸ | leading process | max N-changing | /ε⁷ |
|---|---|---|---|---|---|
| 0.025 | 6.378e-12 | 41.796 | (7,7,7) → (5,5,11): {x+2,x+9} → {x,x+5} with spectator | 1.077e-09 | 176.44 |
| 0.035 | 9.223e-11 | 40.959 | same | 1.122e-08 | 174.33 |
| 0.05 | 1.530e-09 | 39.174 | same | 1.328e-07 | 169.95 |

* Quadratic fit in ε² over the three points: c8 = 42.665 (t = 128/3 = 42.667), so the exchange is **−t ε⁸**.
  Local slopes are 7.94 and 7.88. The ε⁶ hop by 3 is −42.17 ε⁶ at ε=0.025 (→ −t).
* Number-changing elements (for example (5,8,8) → N=4 with a particle inserted at distance 3, i.e. gaps (3,5,8,5)):
  local slopes 6.96 and 6.93, so **ε⁷**. The coefficient extrapolates to 178.67 (≈ 536/3; the rational form is a guess).
* As at q=1, no A↔B element appears at ε⁶ or ε⁷.

## 3. The gap-3 penalty and its tuning (`penalty_check.py`, `penalty_jets.py`, `penalty_general.py`)
Method:
* `coef.py` builds H_dC on the P2 band (lowest dim P2 = 98 states at L=12) at 24 Chebyshev nodes ε ∈ [−e_max, e_max]
  and fits a degree-13 polynomial (fit residual ≤ 5e-13).
* The ε⁴ coefficient of the diagonal element of the two-particle gap-g state, minus that of gap 6, gives c_g.
* For order-3 jets, the order-3 coefficient on P2 is first fitted to one-body operators (u, t, f, scalar), and the fit
  is subtracted as microscopic order-3 counterterms (non-one-body residual ≤ 3.5e-8). Order-2 counterterms for general
  (a1, b1) are handled the same way on P.

| check | result |
|---|---|
| q' = 1, 3, 2, 1+i, 3−0.5i (p2 at q=1 jets) | c3 = 2.66663, −0.00025, 0.66662, 3.33329, 0.16637 against (2/3)\|q'−3\|²; c4 = 0.0000, 3.9998, 0.99998, 0.99999, 4.2498 against \|q'−1\|² |
| p3 = 0.5; four random sets (v1; v2, a2, b2; all order 3; all order 4; amplitude 0.3) with order-3 counterterms | c3 = 2.666662–2.666667, \|c4\| ≤ 4.4e-7 |
| general (a1, b1, p2), three points | c3/formula = 0.999999, 0.99998, 0.999998; c4/formula = 0.9996, 0.999998, 0.999998; order-2 scale = \|a1−b1\|²/4 exactly |

Without the order-3 counterterms, c3 does move (2.55–2.83), but in that case the order-3 operator on P2 is non-zero and
the order-4 coefficient is not the leading penalty. The comparison is meaningful only after the counterterms.

## 4. Caveats
* The A↔B elements are elements of the canonical effective Hamiltonian, which is fixed by P4 and the exact band. Other
  effective bases (e.g. the Schur Y A Y of exchange_order) differ by unitaries of order ε². The leading ε⁸ exchange
  agrees with exchange_order's −t, and its on-shell meaning is in EXCHANGE.md item 4.
* Rings are L=20 (q=1) and L=21 (q=3), the minimal rings where both cyclic orders exist. The exchange coefficient is
  L-independent in exchange_order for L=13–18 (L=12 is aliased), and here it matches it to 0.1%. Longer-range
  ε⁸ processes beyond about 10 sites are not resolved.
* "No ε⁶/ε⁷ A↔B element" is numerical at the stated precision. The ε⁸ exchange appears at the first order allowed by
  the data, with slope 7.96 ± 0.03.
* The penalty checks are at L=12 only, with fit precision about 1e-4 relative. Construction's L=12–16 series
  computation is more precise; mine is an independent method that agrees.
* Only the two branches reachable by killing a penalty were tested (q=1 default, and q'=3, which is q=3). The generic
  q' branch (gaps ≥ 5, no labels per construction) was not run in ED.

## Files and runtimes (single thread, shared 4-core machine)
| file | purpose | runtime |
|---|---|---|
| `ed.py` | Hamiltonian, momentum blocks | — |
| `validate.py` → `validate.txt` | builder vs micro.py, momentum vs dense | 5 s |
| `step1_L12.py` → `step1_L12.{json,txt}` | L=12 band scaling | 1 s |
| `heff.py`, `test_feshbach.py` → `test_feshbach.txt` | Feshbach band + des Cloizeaux; check vs dense | 2 min (L=16 dense sector) |
| `run_heff.py q L ε tag` → `heff_*.{npz,json}` | H_dC on P4 in all sectors | q=1 L=20: 14–17 min per ε; q=3 L=21: 37–55 min per ε, run one at a time (an L=21 run was once killed by the shared memory limit; run_heff.py writes a per-sector cache/ (deleted after the runs, redundant with the npz) so that runs can resume) |
| `analyze.py`, `track.py` → `analysis_*.{txt,json}`, `track_*.json` | cyclic-order diagnostic, element tracking | 1 min |
| `coef.py`, `penalty_check.py`, `penalty_jets.py`, `penalty_general.py` → `penalty_*_L12.{json,txt}` | order-4 penalties | 10–30 s per jet point |
| `common.py` | P4 membership, cyclic order | — |
