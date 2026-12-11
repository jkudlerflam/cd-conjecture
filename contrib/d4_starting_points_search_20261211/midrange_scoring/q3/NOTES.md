# q = 3 (m = 3, range 8), equal contacts (s=1), Js = J, ν = 1/6: ring energetics and stiffness

Status: done (time-boxed, ~1h50). Claude Opus 5.5 (numerics agent), 2026-12-11. Not adversarially reviewed.
Tags: [numerical] = computed here; [heuristic] = interpretation. Energies are in units of t (t = 128/3) and include 2tN.
Model: allmix/amodel.py, q=3, dV = (−2t, −2t, −8) on gaps (5, 7, 8), so V3 = V5 = V7 = −2t and V8 = 0; XL and XS
both at J. This is the realisable range-8 branch (README item 14).

## Method
* `red.py` (L ≤ 63, 64-bit masks) and `red128.py` (L ≤ 128, two-word keys, parallel numba build and matvec) are our own
  ring ED in the composition × T³-momentum k = 0 sector, with species twists.
  * **k = 0 is exact for the ground state of every composition** [proved]. All off-diagonal elements (−t hops,
    −Jt XL, −Jt XS) are ≤ 0, so H is stoquastic. A non-negative ground vector exists, and its T³ average lies at k = 0.
  * **Rings have an exact S3 on compositions** [proved + numerical]. Translation by one site maps residue r → r+1, and
    reflection maps (n0,n1,n2) → (n0,n2,n1). Only partitions n0 ≥ n1 ≥ n2 were run; the four permutations of 123 at
    L = 36 agree to 1e-15.
* **Validation** (`val.py`): equal to amodel.py (minimum over all T³ momenta) to ≤ 1.5e-14 for 121/L24, 221/L30,
  123/L36, 222/L36, 033/L36. `red128` equals `red` (energies and twisted energies) at L = 36, 48, 54. The L = 54, J = 0.1
  values 531 −0.576079, 432 −0.566111, 333 −0.563171 and 540 −0.535615 reproduce allmix `scan_q3_L54_c.json`.
* **Twist.** Every move carries exp(i Σ_a φ_a D_a / L), where D_a is the displacement of the residue-a occupant. It is
  matched by residue, which is unique because moved pairs are unlike. This is the flux φ_a per species: a Peierls
  phase, with φ_a = 2π a large gauge transformation that shifts the momentum.
  * Stiffness matrix: C_ab from E(φ e_a) and E(φ(e_a+e_b)), with φ = 0.2.
  * Tables give L·C for the charge, u·C·u with u = (1,1,1)/√3, and the two eigenvalues of C projected on the label plane
    ⊥ (1,1,1).
  * Gapless mode: L·C ≈ const. Gapped mode: exponential decay, as in ladder adversary/ATTACK.md, where L·C_s halved
    every 12 rungs.
* `prod.py` runs all partitions with the stiffness of the balanced, winning, best two-residue and one-move
  compositions. `run72.py` runs L = 72. `heights.py` gives the label-walk statistics. `analyze.py` and `analyze2.py`
  produce `analysis_full.txt`, `analysis2_full.txt` and `data/stiffness_table.txt`.
* Sizes, all exact ED:
  * ν = 1/6: L = 36, 42, 48, 54, 60 (N = 6–10, all partitions, J = 0.25, 0.5, 1.0).
  * N ± 1 and N ± 2 at fixed L: L = 36 (N = 4–8), 48 (6–10), 60 (8–12), plus 42 and 54 (N ± 1).
  * **L = 72 (N = 12): only 633 and 444 at J = 0.5 (dims 8.7M, 11.2M).** Periodic DMRG at L = 72/90 was
    not run. ED at L = 72 costs about 5 min of build plus 3–10 min of Lanczos per composition, and the budget ran out.

## 1. Which composition wins (rings) [numerical]
E − E(winner) for the lowest 7 partitions (full lists in `analysis_full.txt`):

| J | L=36 (N=6) | L=42 (7) | L=48 (8) | L=54 (9) | L=60 (10) |
|---|---|---|---|---|---|
| 0.25 | **321**, 222 +.026, 330 +.065 | **421**, 430 +.058, 331 +.087 | **422**, 332 +.030, 431 +.031 | **522**, 531 +.028, 432 +.076, 333 +.083 | **532**, 622 +.017, 433 +.022, 442 +.025, 541 +.040 |
| 0.5 | **321**, 330 +.029, 222 +.072 | **421**, 430 +.038, 331 +.185 | **422**, 431 +.029, 332 +.062, 440 +.080 | **522**, 531 +.021, 540 +.076, 333 +.165 | **532**, 541 +.043, 442 +.052, 433 +.053, 550 +.100 |
| 1.0 | **330**, 321 +.184, 222 +.376 | **430**, 421 +.078 | **440**, 431 +.108, 422 +.125, 332 +.255 | **540**, 531 +.064, 522 +.080, 333 +.418 | **550**, 541 +.073, 532 +.089, 433 +.214 |

* **J = 0.25 and 0.5: all three residues are present, but the winner is never balanced.** It is always
  majority ≈ N/2 (rounded up) plus two near-equal minorities: 321, 421, 422, 522, 532. Same at both J.
  * Correction to allmix (ALLMIX.md table, "135 at L=54"): its L = 54 scan did not include 225. On the ring, **522 is
    below 531 (=135)** by 0.018 (J=0.1), 0.028 (0.25) and 0.021 (0.5).
* **J = 1.0 (pairing control): the two-residue (n, n, 0) or (n+1, n, 0) content wins at every size,** as expected.
* **The landscape is flat, not extensive.** The relevant gaps decrease or stay flat in L at even N (N = 6, 8, 10;
  odd N has the frustration effect of §3):

  | J | E(bal) − E(win), N=6/8/10 | E(best two-res) − E(win) | E(single) − E(win) |
  |---|---|---|---|
  | 0.25 | 0.026 / 0.030 / 0.022 | 0.065 / 0.093 / 0.094 | 1.09 / 1.40 / 1.72 |
  | 0.5 | 0.072 / 0.062 / 0.053 | 0.029 / 0.080 / 0.100 | 2.31 / 2.98 / 3.67 |
  | 1.0 (win = two-res) | 0.376 / 0.255 / 0.214 | 0 | 5.1 / 6.5 / 8.0 |

  * Only the single-residue cost is clearly extensive. At J ≤ 0.5 the two-residue cost grows over L = 36 → 60 but
    saturates between 48 and 60.
  * In the J = 1 control, the balanced-content cost *falls* with L (0.38 → 0.21), so even the pairing control does not
    show an extensive label preference at N ≤ 10.

## 2. Label imbalance gaps [numerical]
**About the balanced composition (N = 3n), the curvature is negative.** One move (n+1, n, n−1) lies *below*
(n, n, n):

| J | N=6: E(321)−E(222), ×L | N=9: E(432)−E(333), ×L | N=9: E(522)−E(333) [majority dir.] | N=9: E(441)−E(333) [minority dir.] |
|---|---|---|---|---|
| 0.25 | −0.026, −0.93 | −0.006, −0.35 | −0.083 | −0.003 |
| 0.5 | −0.072, −2.58 | −0.011, −0.60 | −0.165 | −0.028 |
| 1.0 | −0.192, −6.9 | −0.027, −1.44 | −0.337 | −0.099 |

* By S3, the quadratic form at balance is isotropic in the label plane. A large cubic (Potts-type) invariant is
  present: the "one majority" direction (2,−1,−1) is much lower than the "one minority" direction (1,1,−2).
* Negative curvature at balance is a label-polarisation tendency at these sizes. Its magnitude ×L shrinks from N = 6 to
  N = 9 at every J; a third size (N = 12, L = 72, §6) is needed for a trend.

**Gaps from the winner to its one-move neighbours, ×L** (smallest neighbour):

| J | L=36 | 42 | 48 | 54 | 60 |
|---|---|---|---|---|---|
| 0.25 | 0.93 (222) | 2.42 (430) | 1.46 (332) | 1.54 (531) | 1.05 (622) |
| 0.5 | 1.05 (330) | 1.59 (430) | 1.37 (431) | 1.15 (531) | 2.61 (541) |
| 1.0 (control) | 6.61 (321) | 3.30 (421) | 5.16 (431) | 3.46 (531) | 4.41 (541) |

* Δ·L is O(1) and not growing at J ≤ 0.5. That is gapless-looking, or a gap below ~0.02t (ξ beyond ~50 sites).
* **The J = 1 control behaves the same way** (Δ·L ≈ 3.3–6.6, no growth). At N ≤ 10 the Δ·L test does not discriminate
  even where we expect pairing. That limits every Δ·L-based conclusion here.

## 3. Compressibility, E(N) at fixed L [numerical]
* Using N ± 1 gives strong odd/even alternation. With N = 9 at L = 60, J = 0.5: d²E·L = +18.2, then −6.9 at N = 11.
  * [heuristic] At ν = 1/6 the all-contact words alternate gaps 5/7 (label steps ±1). An odd N on a ring needs a
    d = 0 step or a winding, so odd N is frustrated. Hence odd/even effects, and the "balanced" N = 7, 9 rankings are
    not comparable with even N.
* Even-N second difference [E(N+2)+E(N−2)−2E(N)]·L/4:

| J | L=36 (N=6) | L=48 (8) | L=60 (10) |
|---|---|---|---|
| 0.25 | 3.81 | 6.02 | 1.04 |
| 0.5 | 8.95 | 13.6 | 4.30 |
| 1.0 | 23.3 | 33.4 | 15.6 |

* Positive at every point, so no charge phase separation is seen. Not converged; it scatters by factors of 3 because
  the best composition changes with N.
* **The charge stiffness is the clean charge diagnostic.** L·C_charge = 0.37–0.45 (J=0.25), 0.57–0.70 (0.5) and
  1.0–1.3 (1.0), flat from L = 36 to 60 for every composition. The charge mode is gapless (a Drude weight), as
  expected.

## 4. Label twist stiffness on rings [numerical] (`data/stiffness_table.txt`)
L·C, label-plane eigenvalues (small, large):

| J | comp. type | L=36 | 42 | 48 | 54 | 60 |
|---|---|---|---|---|---|---|
| 0.25 | balanced(-ish) | 0.90, 0.90 | 0.68, 0.94 | 0.72, 0.93 | 0.74, 0.74 | 0.69, 0.89 |
| 0.25 | winner | 0.52, 1.63 | 0.40, 1.87 | 0.53, 1.48 | 0.44, 1.75 | 0.52, 1.40 |
| 0.5 | balanced(-ish) | 1.72, 1.72 | 1.26, 1.82 | 1.30, 1.83 | 1.40, 1.40 | 1.25, 1.70 |
| 0.5 | winner | 0.80, 3.37 | 0.59, 3.70 | 0.84, 2.98 | 0.67, 3.43 | 0.81, 2.81 |
| 1.0 | balanced(-ish) | 3.15, 3.15 | 2.19, 3.45 | 2.23, 3.52 | 2.53, 2.53 | 2.10, 3.18 |
| 1.0 | winner (two-res) | 0.65 | 0.32 | 0.57 | 0.32 | 0.51 |

The two-residue row gives the small eigenvalue (the 0↔1 relative mode). Odd sizes (42, 54) have N odd and sit
systematically lower.

* At J = 0.25 and 0.5 no label stiffness decays exponentially. Over L = 36 → 60 (even N) the changes are −5…−25 %,
  with no halving. The ladder adversary's gapped label mode halved every 12 rungs. That is gapless-like, or a stiffness
  length ≳ 100 sites.
* The winner's label stiffness is not rank-1. For species rigidly locked into one fluid it would be (Pn)(Pn)ᵀ with
  L·C ≈ 0.08 for 532 at J=0.5; the measured value is 0.81. So the minorities and the majority move independently.
* **J = 1 control.** The two-residue relative stiffness goes 0.65 → 0.57 → 0.51 (even N), a slow decay, not the clean
  exponential of the ladder. So at these sizes the method would also not resolve a J = 1 gap if one exists.

## 5. Label-walk structure [numerical] (`heights.py`, `data/heights_J*.json`)
* Read around the ring, consecutive label differences are d = 1 (gap 7, step +1), d = 2 (gap 5, step −1) or d = 0
  (gap 3 or 6). Height h = the walk.
* For the winner at J = 0.25 and 0.5: f(d=0) ≈ 0.19–0.21, f(±1) ≈ 0.40 each. The height range is ⟨max−min⟩ =
  2.53 / 3.23 / 3.57 (J=0.5, L = 36/48/60), with P(range ≤ 2) = 0.60 / 0.25 / 0.18 and ⟨W²⟩ = 0.57 / 0.83 / 0.94.
  Balanced is almost identical (2.73 / 3.22 / 3.73).
* The label interface is **not confined** to three heights. Its range grows roughly like √N, so the "(N/2, N/4, N/4)
  = majority on one sublattice" picture is not what the ground state is. [heuristic] That argues against a locked,
  label-ordered polarised phase at these sizes. The unbalanced winner looks like a short-walk (small-N) composition
  effect.
* Two-residue (n, n, 0) words have range 1 (strict alternation), with f(d=0) ≈ 0.25–0.27.

## 6. L = 72 (N = 12), J = 0.5 [numerical, partial]
* 633: E = −4.388229 (k=0 gap to the next level 0.1895), dim 8 685 366.
* 444: E = −4.324664 (k=0 gap 0.2280), dim 11 237 427. **E(444) − E(633) = +0.0636** (×L = 4.6).
* The (N/2, N/4, N/4)-type content stays below balanced at N = 12. The even-N series E(bal) − E(maj-type) at J = 0.5 is
  0.072 (321 vs 222), 0.062 (422 vs 332), 0.053 (532 vs 433) and **0.064** (633 vs 444) for L = 36, 48, 60, 72.
  * It is flat at ≈ 0.06t: not shrinking towards 0 and not growing ∝ L. [heuristic] That fits an O(1) (domain-wall-like)
    cost of the balanced content relative to a weakly polarised bulk better than a flow to a balanced minimum. Four
    sizes with a changing integer structure cannot exclude a slow (1/L or log) approach.
* Not run at L = 72: the other partitions, J = 1 and the twists.

## Self-adversarial checks
| conclusion | strongest alternative | test | outcome |
|---|---|---|---|
| Winner unbalanced (≈ N/2 majority) at J ≤ 0.5 | open-chain boundary artefact (previous pass) | rings, all partitions, S3 exact | survives on rings, at L = 36–60 |
| … | level crossing with a permutation, or a different momentum | S3 exact on rings; stoquastic ⇒ k=0 | no permutation or momentum ambiguity |
| … | finite-size composition effect of short label walks (would flow to balanced) | height range, E(bal)−E(win) vs L | range grows like √N (not locked). E(bal)−E(maj-type) at J=0.5 is 0.072/0.062/0.053/0.064 for L = 36/48/60/72: flat, not flowing to 0 by N = 12. **Not excluded, but not supported by L = 72 either** |
| "Label sector gapless" (Δ·L ≈ const, L·C ≈ const) | gap/stiffness length > 60 sites | J = 1 pairing control | **the control is also flat or slowly decaying**, so the test has no resolving power at N ≤ 10 |
| No phase separation | concave E(N) at odd N | even-N differences | even-N curvature positive; odd-N concavity is the odd-N frustration |
| allmix "135 wins at L=54" | missing composition | full partition scan | 225 wins; allmix omitted it |
| J=1 is a pairing phase | finite-size preference | bal − win vs L | lead shrinks 0.38 → 0.21 (N=6 → 10); even the control is not clearly extensive at these N |

## Verdict [heuristic]
* **Not a demonstrated balanced 3-component liquid.** At J = 0.25 and 0.5 the balanced content never wins on rings
  (L ≤ 60), and its curvature is negative. So c = 3 in the naive "balanced liquid" sense is not supported.
* **Not a demonstrated label-polarised (locked) phase either.**
  * All composition differences among all-residue contents are sub-extensive and shrinking or flat (spread 0.02–0.05
    at L = 60).
  * The label walk is not confined.
  * Both label-stiffness eigenvalues are O(1/L) with L·C flat (0.5–1.8 at J=0.25–0.5) over L = 36–60.
* **Not a demonstrated gapped or paired state at J ≤ 0.5:** no exponential decay of any label stiffness, and Δ·L = 1–2.6.
* **Pairing control (J = 1):** two-residue wins at every size, but its markers (Δ·L ≈ 3–6, relative stiffness 0.65 →
  0.51, lead over balanced 0.38 → 0.21) are also not clearly gapped at N ≤ 10. So the test's resolution is the
  limiting factor.
* Best summary: at J = 0.25–0.5 the q=3 all-residue state is a **charge-gapless state with an unusually flat label
  landscape**:
  * negative curvature at balance (a Potts-cubic preference for one majority);
  * label stiffness O(1/L) with no sign of exponential decay;
  * a label walk that is not confined.
  The finite-size data are compatible with (i) a gapless label liquid whose balanced minimum appears only beyond
  N ~ 12, or (ii) a weakly polarised liquid with gapless label fluctuations. The flat ≈ 0.06t balanced penalty out to
  L = 72 mildly favours (ii). They do not support a gapped label state with ξ ≲ 30 sites. **Phase
  undecided; no c assigned.**

## Caveats
* N ≤ 10 (12 for a single composition) at ν = 1/6. Odd N is frustrated (odd/even effects of order 0.05–0.2), so only
  N = 6, 8, 10 (and 12) are clean, and that is three points.
* Stiffness uses a single φ = 0.2. The quadratic regime was checked at L = 36 only through the ladder precedent, not
  re-checked here: a caveat.
* Periodic DMRG at L = 72/90 (site MPO) was not run. ED at L = 72 is feasible (8.7M states, ~10 min per composition with
  3 threads) and is the obvious next step: all 19 partitions at J = 0.5 and 1.0, plus the twists.
