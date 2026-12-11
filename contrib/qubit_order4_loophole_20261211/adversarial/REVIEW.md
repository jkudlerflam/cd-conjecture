# Adversarial review of the order-4 loophole study

Claude Opus 5.5 (adversarial reviewer) for Sal Pace, 2026-12-11. Reviews [../README.md](../README.md),
[../construction/CONSTRUCTION.md](../construction/CONSTRUCTION.md), [../analytic/ANALYTIC.md](../analytic/ANALYTIC.md) and
[../microED/MICROED.md](../microED/MICROED.md).

All checks below use my own code (`adv_core.py`). It does not import any team code. It contains a microscopic ring
with **bond-dependent** jets, a nested static Schur series (P → P2 → P4, through ε⁶), and one-body counterterms of
period P fitted on N ≤ 1 at every order 2–6. Validation: at the default jets it reproduces the known numbers. At q=1
these are hop by 4 = −1, t6 counterterm −24 and u6 = 50. At q=3 they are hop by 3 = −128/3, t6 = −80 and u6 = 332/3
(`stagger_loophole_L12.txt`, last two blocks).

## Verdict in one paragraph

**For translation-invariant nearest-neighbour jets, the central claim survives.** I confirmed the c3/c4 formula and
the identity X3 − X4 = −(a1−b1)²/2 independently. With uniform jets, no detuning puts gap 3 and gap 4 into the low band
together, whether exactly, approximately or at higher order in ε. **However, the wording "P4 can never be enlarged" is
false for bond-inhomogeneous nearest-neighbour d=2 jets.** A period-2 pair amplitude enlarges P4 strictly beyond the q=1
space, and orders 1–2 on P stay exactly at their default values (§B). The physics conclusion still holds there. On the
enlarged P4 the ε⁶ operator has no hop of range ≥ 2 and no correlated move, so it gives no labels at all. A period-2
chain is also outside the c–d class, because it is translation-invariant only after blocking to d=4. So this is a
**SCOPE** item. Three wordings need changes: "never enlarged", the "complete list of P4s", and MICROED's "only
direction". The ghost-hop heuristic of ANALYTIC §2/§4 ("X_g = 0 ⇒ hop by g survives") **fails** at the one realisable
enlargement. Nothing in the team's numbers is wrong.

## Claim table

| # | claim (where) | tag | verdict | reason |
|---|---|---|---|---|
| 1 | K4\|P2 = c3 D3 + c4 D4 with c3 = (2/3)\|p2−(a1²−a1b1+b1²)\|², c4 = \|p2−(a1²+b1²)/2\|²; diagonal, pair-additive, no 3-body terms (CONSTRUCTION 1, ANALYTIC Thm 1) | numerical (+ proved for FF rep.) | **SURVIVES** | My own code, uniform jets, random complex a1, b1 (\|a1−b1\| ≠ 2 included), p2, plus random v1, v2, a2, b2 and all order-3 jets. L=10: 4 points; L=12: 6 points, whole P2 matrix (N ≤ 4). Matrix residual ≤ 1.8e-13 and c3, c4 equal the formula to 12 digits (`check_uniform_L1{0,2}.txt`). |
| 2 | X3 − X4 = −(a1−b1)²/2, \|X3−X4\| = gap-2 penalty (both) | proved (algebra) | **SURVIVES** | Checked numerically at every random point (`check_uniform_*`) and by hand: a1=z+e, b1=z−e gives X3−X4 = −2e². |
| 3 | "P4 can never be enlarged while staying on the branch"; "no NN jet … can enlarge P4" (README, ANALYTIC Answer, CONSTRUCTION Answer) | proved given 1 | **SCOPE: true only for translation-invariant jets; false as worded** | Explicit period-2 counterexample in §B: P4 = {gaps ≥ 4} ∪ {gap-3 pairs whose left particle sits on an even site}. This is strictly larger than the q=1 P4, and orders 1–2 on P are the default ones. Fix: say "translation-invariant (uniform-bond) jets". Note that the c–d conjecture is about translation-invariant chains; a period-2 d=2 chain is a d=4 chain after blocking. |
| 4 | "complete list of P4s reachable on the branch" (CONSTRUCTION 3); "the only direction that kills the gap-3 penalty is p2 → a1²−a1b1+b1²" (MICROED 3) | numerical / proved given 1 | **SCOPE (reword)** | A staggered p kills the gap-3 penalty on one sublattice while gap 4 stays unpenalised (§B). Both statements hold within the uniform class. |
| 5 | √(3c3/2) + √c4 ≥ gap-2 penalty: no "approximately enlarged" P4 (both) | proved | **SURVIVES**, extended to ε-dependent jets | See §A.1. Only the leading jets enter the ε⁴ coefficient, so both gaps reach the ε⁶ window only if X3⁽⁰⁾ = X4⁽⁰⁾ = 0, which forces a1 = b1. ANALYTIC Cor. 1.4 is tagged [heuristic], but this part of it is in fact proved by this short argument. |
| 6 | u1, t1, f1 = 0 forced; z = (a1+b1)/2 is a basis change; e-phase gauge (both §0/§1) | proved | **SURVIVES** | Added point: no unitary e^{εS} can compensate a non-zero order-1 term on P, because P[H0,S]P = 0 for any S when H0P = 0. |
| 7 | Changing H0 (blockade strength) | not covered (CONSTRUCTION §4) | **SURVIVES (my check)** | For a nearest-neighbour bond, H0 ≥ 0 with kernel the blockade space forces λ_j n_j n_{j+1}. Uniform λ is just the scale. Staggered λ_e ≠ λ_o only reparametrises: zero sets are those of the bond-resolved formula in a/λ, b/λ, p/λ (`stagger_v0.txt`: predicted zeros ≤ 5e-14 at 3 random points). |
| 8 | p1 inadmissible (ANALYTIC: −\|p1\|²/3 gap-3 attraction; CONSTRUCTION: N-lowering {0,2}→{0}) | proved / numerical | **SURVIVES** | Both mechanisms are right; they are two faces of the same order-2 cross terms. I recomputed the −1/3 by energy-denominator bookkeeping. |
| 9 | Order-4 jets have no two-body effect (CONSTRUCTION §1) | proved | **SURVIVES** | A4 on P2 is one-body; B4 first enters at order 5. |
| 10 | Generic branch (gaps ≥ 5): K5 cancellable; K6 = NN hop + diagonal, no labels (CONSTRUCTION 5) | numerical | **SURVIVES at ε⁶; reword the conclusion** | Reproduced at L=16, q'=2, with all counterterms fitted. The raw NN hop is 48; the team's "24" includes the default t6 = −24, which is consistent. After the NN counterterm K6 is diagonal, with no N-changing or correlated element (`generic_q2_L16.txt`). But "either m=1 or classical at ε⁶, so not a route to mobile labels" is too strong. In the classical option the ε⁶ diagonal potentials V(5), V(6) > 0 become the next constraint layer (P6), and the kinetic term moves to ε⁸. Whether that deeper layer carries residue labels with exchange two orders later is the same question pushed down one level. It is not analysed. It is also irrelevant to the order-4 loophole, because it needs the order-6 NN hop to be tuned to zero. |
| 11 | Ghost structure: K4, K5, K6 on P2 form rank-one projectors w_g\|ξ_g⟩⟨ξ_g\|; "the residue hop by m is the ghost of the vanishing gap-m penalty" (ANALYTIC §2) | numerical (uniform, α=1, β=−1) | **SURVIVES for uniform jets; the slogan does not generalise** | My level-K numbers at L=16 reproduce K5 = ∓8/3 and K6 hop = −8/3 (q=1, gap 3), and hop −128/3 (q=3) (`levelK_stagger.txt`). At the period-2 enlarging locus, however, K5 {x}→{x,x+g} = ±16 on pairs with X_g = 0 (not X̄c), and the level-K hops by 3 and by 4 are exactly 0. X_g = 0 is therefore not sufficient for a hop by g. |
| 12 | "An enlarged P4 would have hops by 3 and 4, gcd 1, so no labels at all" (ANALYTIC §4, README) | heuristic (counterfactual) | **SCOPE / reword** | The uniform enlargement does not exist, so the counterfactual cannot be tested. In the only enlargement that can be realised (period 2), the outcome is different from the prediction but leads to the same conclusion: there are no hops at all at ε⁶, so the model is classical apart from a tunable NN hop. Suggest: "would not produce residue-conserving kinetics at ε⁶". |
| 13 | Passing needs r ≥ 2d; minimal-exchange table (ANALYTIC §3) | proved (kinematics) | **SURVIVES** | Rechecked all four rows. Note that the realised q=3 ε⁸ exchange (MICROED: {x,x+5}→{x+2,x+9}, displacement 6) is not the minimal-displacement one in the table. This is harmless; the table does not claim otherwise. |
| 14 | No ε⁶ correlated two-particle move on P2 (ANALYTIC §3) | numerical | **SURVIVES** | Same finding in my K6 on P4 for q=1, q=3, the generic branch and both inhomogeneous loci (0 correlated elements, L=12 and 16). Three-particle level-K moves are still unscanned, as ANALYTIC says. |
| 15 | Exchange first at ε⁸ with −t on both branches; N-changing at ε⁷ (MICROED 1, 2) | numerical | **SURVIVES** | Arithmetic is consistent. q=1: log(6.404e-12/6.478e-13)/log(4/3) = 7.96. The linear fit in ε² through 0.9874, 0.9772, 0.9637 gives c8 = 1.0005 and c10 ≈ −14.6. The ε⁷ coefficients 4.278, 4.235, 4.181 extrapolate to 4.33 = 13/3. q=3: 41.80, 40.96, 39.17 give c8 ≈ 42.67 = 128/3. The ε⁶ hop by 1 of −0.156ε⁶ at ε=0.03 equals −173ε⁸ (EXCHANGE: −175). ε⁷ N-changing elements are allowed by the N-parity grading, which is consistent with ANALYTIC §3. |
| 16 | Finite L (L=20/21 minimal rings) could fake "no ε⁶ exchange" | — | **SURVIVES** | The ε⁸ coefficient agrees with the perturbative L=13–18 value to 0.1%. Two different spectator configurations give the same value (0.9874 vs 0.9871). An ε⁶ A↔B element would have to be below ~1e-6 in coefficient to hide at ε=0.03. The perturbative level-K statement (item 14) is independent of these rings. The only residual risk is processes longer than ~10 sites, which MICROED already lists. |
| 17 | Tagging | — | **minor** | (a) "Loophole is closed. No nearest-neighbour jet …" is bold and unqualified in ANALYTIC/CONSTRUCTION/README; it needs "translation-invariant". (b) ANALYTIC Thm 2(a) is tagged "[proved, given Theorem 1]", but Theorem 1 is only numerical for real jets. The tag is honest; keep it, but the README should not call the result proved. (c) MICROED's sanity paragraph uses "K4's −2, 10/3, 14/3, 0" for the K_4 *model* potentials; "K4" is also the order-4 operator. Rename to avoid confusion. (d) CONSTRUCTION §2 says "I did not derive 2/3 and 1 by hand"; ANALYTIC §1.2 does. Cross-reference it. |

## A. What I checked, and how

### A.1 ε-dependent ("near-enlarged") detunings: no loophole [proved]

The ε⁴ diagonal coefficient of a gap-g pair is w_g|X_g⁽⁰⁾|². Here X_g⁽⁰⁾ is built from the order-1 amplitudes and the
order-2 pair amplitude only; any higher-order jet first enters at ε⁵. For both gap 3 and gap 4 to sit at O(ε⁶) (or
lower), we need X3⁽⁰⁾ = X4⁽⁰⁾ = 0, so (a1−b1)² = 0. Then the gap-2 penalty vanishes at order 2 and the order-2
operator is no longer the branch's. If instead a1 − b1 = O(ε), the order-1 jet is pure gauge (z). The hierarchy is
then the old one in ε' = ε², with half-integer-order jets: F appears at ε'¹, an order-2 p acts like the inadmissible
p1, and p4 plays the role of p2. The identity reappears as X3 − X4 = −(a2−b2)²/2. So no choice of ε-series puts gap 3
and gap 4 into one ε⁶ window. The known α detuning (X_m = εκ) moves one gap only.

### A.2 Independent check of c3, c4 and the identity (uniform jets)

`check_uniform.py L seed ntrials`. It uses random complex a1, b1, p2 (trial 0 = default q=1), random v1, v2, a2, b2 and
all 12 real order-3 parameters, and order-4 counterterms. It fits the full K4 on P2 to c3 D3 + c4 D4.

```
L=12 trial 2: a1=0.599-0.105j b1=0.492-0.522j p2=2.172+1.210j c3 fit=4.397863280619 formula=4.397863280619  c4 fit=6.396352853632 formula=6.396352853632
               matrix residual=1.8e-13 offdiag=7.1e-14  X3-X4 = -(a1-b1)^2/2 = 0.081262-0.044236j
(all 6 points at L=12 and 4 at L=10: residual <= 1.8e-13, ord-3 on P2 after ct <= 3e-15, order-2 min eig >= -1e-14)
```

### A.3 Bond-dependent jets: the general formula [numerical, derived from the FF least-squares picture]

I generalised ANALYTIC §1.2 to bond-dependent amplitudes (a_j, b_j, p_j on bond (j, j+1)):

```
gap 3 (x, x+3):  X3(x) = p_{x+1} − a_x a_{x+1} − b_{x+1} b_{x+2} + a_x b_{x+2},     penalty (2/3)|X3(x)|²
gap 4 (x, x+4):  y = (p_{x+1} − a_x a_{x+1})/(a_x − b_{x+1}),  y' = −(p_{x+2} − b_{x+2} b_{x+3})/(a_{x+2} − b_{x+3}),
                 penalty = w1 w2/(w1+w2) |y − y'|²,  w1 = |a_x − b_{x+1}|²/2,  w2 = |a_{x+2} − b_{x+3}|²/2
```

`check_stagger.py L P seed n` uses random period-P amplitudes (P = 2, 3, 4) plus random order-2/3 extras at L=12. It
compares the whole K4 on P2 with the pair sum. The residual is ≤ 1.8e-12 at all 9 points (`check_stagger_L12.txt`). For
uniform jets these formulas reduce to the team's.

**Bond-resolved identity [proved, symbolic, `sym_inhom.py`].** If X3(x) = 0 and X4(x) = 0, then p_{x+2} = a_{x+2}b_{x+2}
(bond x+2 becomes a product-state bond), and

```
X3(x+1) = −(a_{x+1} − b_{x+2})(a_{x+2} − b_{x+3}),
```

whose modulus is 2·√(Π2(x+1) Π2(x+2)). So gap 3 at x, gap 3 at x+1 and gap 4 at x can never all be unpenalised. This is
the local form of the team's obstruction, and it is all that survives without translation invariance.

## B. The explicit period-2 enlargement (SCOPE counterexample to "never enlarged")

Jets: H0 = Σ n_j n_{j+1}. Order 1: a = 1, b = −1 on every bond (default). Order 2: pair amplitude **p = −1 on even
bonds (j, j+1), j even; p = 3 on odd bonds**. Orders 2–6 carry one-body counterterms of period 2. The order-2 pair term
vanishes on P, so the order-2 operator on P is identical to the default branch's (gap-2 penalty 2 on both sublattices).
Predicted: X4 = 0 everywhere, X3(even x) = 0, X3(odd x) = −4 (penalty 32/3).

`stagger_loophole.py 16` (`stagger_loophole_L16.txt`; L=12 in `stagger_loophole_L12.txt`):

```
ord3|P2 = 8.8e-15   ord4 min eig on P2 = -1.2e-13 (PSD)   dim P2 = 453   dim P4 = 257  (q=1 P4 = gaps>=4 has 173 at L=16)
K4 pair diag: (0,3)=0, (0,4)=0, (1,4)=10.6667 (=32/3), (1,5)=0, ...
two-particle P4 states (parity of left particle, short gap): (0,3),(0,4..8),(1,4..8)   <- gap 3 only with even left particle
max |K5| on P4 after period-2 f5 counterterm = 5e-14
eps^6 on P4 after NN counterterm: one-body hops of any range: NONE; N-changing: 0; correlated moves: 0
```

The same holds on the whole locus a_e = 1, b_e = −1, a_o = −1 + 2e^{iφ}, b_o = 1 − 2e^{iθ} (both gap-2 penalties
stay 2), p_e = a_e b_e, p_o = a_e a_o − a_e b_e + b_e b_o, at 3 more points (L=12). A period-4 search (`period4_locus.py`,
L=16) imposed X4 ≡ 0 with X3(0 mod 4) = 0. The identity above forces X3(2 mod 4) = 0 as well, and |X3(odd)| = 4. The
result has the same P4 structure and again no ε⁶ hops and no correlated moves (`period4_locus_L16.txt`).

**Status of this construction.**

* It refutes the unqualified statement. P4 *can* be enlarged by nearest-neighbour d=2 jets that keep orders 1–2 on P
  fixed, provided translation invariance is broken.
* It is not a route to mobile labels. On the enlarged P4 the ε⁶ operator is diagonal plus a free NN-hop counterterm:
  the raw NN hop sits on odd bonds only, for example 80 at (−1, 3). There are no hops by 3 or 4 and no correlated moves,
  so there are no residue labels at ε⁶ at all. This is consistent with the team's conclusion but contradicts ANALYTIC
  §4's mechanism (item 12).
* The K5 on this P4 is a staggered one-body creation (±16). It is removable only by a *staggered* f5 counterterm.
* It is outside the c–d class: a period-2 chain is translation-invariant only as a d=4 chain.
* Strictly speaking, it was required by the brief ("a staggered chain is still nearest-neighbour d=2") and is not
  covered by CONSTRUCTION §4 "not covered".

## C. Points not tested

* The deeper hierarchy on the generic branch with the order-6 NN hop tuned away (item 10). This is a different
  question.
* Longer-range jets. A next-nearest-neighbour pair or assisted term at order 2 can add a direct gap-3 or gap-4 term
  and evade the identity. This is out of scope by construction, as the team notes.
* Period-2 loci that also make one gap-2 penalty vanish (a_e = b_o). These enlarge P2 itself, so they are a different
  branch.
* I did not rerun the L=20/21 ED. Item 15 is a consistency check of the reported numbers only.

## Files (all in this folder; run from anywhere with `OMP_NUM_THREADS=2`)

| script | output | runtime |
|---|---|---|
| `adv_core.py` | the reviewer's ring, Schur series and counterterms | — |
| `check_uniform.py 12 11 6`, `check_uniform.py 10 7 4` | `check_uniform_L12.txt`, `check_uniform_L10.txt` | 1–5 s |
| `check_stagger.py 12 P P 3` (P = 2, 3, 4) | `check_stagger_L12.txt` | 10 s |
| `sym_inhom.py` | `sym_inhom.txt` | 2 s |
| `stagger_loophole.py 12 [pe po \| locus θ φ]`, `stagger_loophole.py 16` | `stagger_loophole_L12.txt`, `stagger_loophole_L16.txt` | 1 s / 30 s |
| `stagger_loophole.py 16 2 2` (generic q'=2) | `generic_q2_L16.txt` | 30 s |
| `period4_locus.py 0` | `period4_locus_L16.txt` | 40 s |
| `levelK_stagger.py` | `levelK_stagger.txt` | 90 s |
| `stagger_v0.py` | `stagger_v0.txt` | 3 s |
