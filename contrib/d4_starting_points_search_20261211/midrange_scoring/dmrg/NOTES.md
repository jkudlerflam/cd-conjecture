# DMRG of the s=1 word model (qubit_midrange_labels Round 2 item 13)

Status: done (time-boxed, ~1h45); audit corrections below. Sizes reached: q=1 L ≤ 96 (N ≤ 12), q=3 L ≤ 72 (N ≤ 12).


**Corrections from the project audit (ledger item 78, contrib/adversarial_audit_20261211/sweep10/midrange_scoring_chiral_toy.md), applied 2026-12-11:**
1. The q=1 model here conserves all four residue counts and omits the K8 route's three-body ε⁶ term (±(2/3)J, ledger 75).
   With it, the open L=48, N=6, J=J2=0.1 ground state is no longer a single composition (weights split between
   (2,1,2,1) and (1,2,1,2)). **The q=1 per-composition rankings and imbalance gaps below describe the phenomenological
   J2 = J model only, not a realised range-8 chain.** q=1 with J2 = 0 is the realisable case and was not run here.
   q=3 is realisable at range 8.
2. On open chains, permutations of a composition differ by more than the gaps quoted (1221 is 0.0041 below the 1212
   reference at L=48, N=6, J=0.1). Imbalance gaps quoted between single permutations carry that uncertainty.
3. c_mid values above m (11–12) come from unconverged entanglement (E moves 1e−2 to 3e−2 between the two χ values).
   **No c_mid in this folder is to be read as a central charge.** At equal contacts and J = 0 every residue word is
   a graph Laplacian (z = 2, RK-type), so entanglement estimators fail here in any case.

Claude Opus 5.5 (numerics agent), 2026-12-11. Tags: [numerical] = computed here; [heuristic] = interpretation.

## Model and method
* `occmodel.py`: site-level terms. Hard-core bosons on L sites, H = 2t n + V(g) pair terms (s=1 contacts) + U·n_x n_{x+g}
  (g forbidden) − t·hops by m − J·XL − Js·XS (q=3) − J2·X02 (q=1), each move b†b†bb times projectors (1−n_s) on the
  spectator sites at forbidden distance from exactly one of {initial, final} occupied sets. Then T and T† both map
  allowed → allowed, H is block diagonal in allowed/forbidden, and the allowed ground state is exact once U lifts
  the forbidden block (checked by U = 5t vs 10t; large U, e.g. 100t, only hurts Lanczos conditioning).
* `occblock.py`: same terms, blocked into MPS sites of bs = 8 (q=1) / 9 (q=3) physical sites (basis = internally
  allowed block configurations, d = 19 / 31). Every move (span ≤ 10) then changes at most two adjacent MPS sites.
  m U(1) charges (one per residue). Unblocked two-site DMRG got stuck (moves span 3+ sites); the blocked one does not.
* `ed_open.py`: independent ED (configuration lists, amodel-style moves on consecutive pairs, full gap check).
* `dmrgrun.py`, `prod.py`: TeNPy 1.1.1 two-site DMRG, chi schedule, residue-count correlations.
* `ed_open.py` + `validate.py` / `validate_ring.py`: validation (table below). `calib.py`: c calibration.
  `analyze.py` → `results_table.md`, `ccfit.py` → `ccfit_results.txt`. Run scripts: `run*.sh`. Data: `data/*.json` (per composition: chi history with max truncation error,
  full entanglement profile at block bonds, residue-count profile and same-residue block correlations).

## Validation [numerical]
| check | q | L | composition | J | U/t | ED dim | chi | E_ref/t | E_DMRG − E_ref (units t) |
|---|---|---|---|---|---|---|---|---|---|
| ring: site MPO (periodic DMRG) vs allmix/amodel.py (min over T^m momenta) | 1 | 24 | 1101 | 0.25 | 100 | – | 20 | -0.70710678 | -7.8e-16 |
| ring: site MPO (periodic DMRG) vs allmix/amodel.py (min over T^m momenta) | 1 | 32 | 1111 | 0.1 | 100 | – | 112 | -0.36295762 | 5.1e-12 |
| ring: site MPO (periodic DMRG) vs allmix/amodel.py (min over T^m momenta) | 1 | 32 | 0202 | 1.0 | 100 | – | 39 | -2.95245146 | 2.7e-15 |
| ring: site MPO (periodic DMRG) vs allmix/amodel.py (min over T^m momenta) | 3 | 24 | 121 | 0.25 | 100 | – | 35 | -0.85360199 | -1.9e-15 |
| ring: site MPO (periodic DMRG) vs allmix/amodel.py (min over T^m momenta) | 3 | 30 | 221 | 0.1 | 100 | – | 167 | -0.28258828 | 1.3e-14 |
| open: block MPO DMRG vs ed_open.py | 1 | 32 | 1111 | 0.1 | 5 | 625 | 87 | 0.43211303 | 1.3e-14 |
| open: block MPO DMRG vs ed_open.py | 1 | 32 | 1111 | 0.1 | 10 | 625 | 87 | 0.43211303 | 1.3e-14 |
| open: block MPO DMRG vs ed_open.py | 1 | 48 | 2111 | 0.25 | 5 | 18432 | 380 | -0.41843448 | 8.9e-16 |
| open: block MPO DMRG vs ed_open.py | 1 | 48 | 2111 | 0.25 | 10 | 18432 | 380 | -0.41843448 | 8.3e-16 |
| open: block MPO DMRG vs ed_open.py | 1 | 48 | 0303 | 1.0 | 5 | 7056 | 255 | -3.42787306 | 1.0e-14 |
| open: block MPO DMRG vs ed_open.py | 1 | 48 | 0303 | 1.0 | 10 | 7056 | 255 | -3.42787306 | 4.4e-15 |
| open: block MPO DMRG vs ed_open.py | 1 | 56 | 2211 | 0.1 | 5 | 164025 | 384 | 0.02225239 | 5.7e-09 |
| open: block MPO DMRG vs ed_open.py | 1 | 56 | 2211 | 0.1 | 10 | 164025 | 384 | 0.02225239 | 6.0e-09 |
| open: block MPO DMRG vs ed_open.py | 3 | 36 | 222 | 0.1 | 5 | 5342 | 384 | 0.47408578 | 2.9e-11 |
| open: block MPO DMRG vs ed_open.py | 3 | 36 | 222 | 0.1 | 10 | 5342 | 256 | 0.47408578 | 3.5e-08 |
| open: block MPO DMRG vs ed_open.py | 3 | 36 | 033 | 1.0 | 5 | 2562 | 168 | -3.31119689 | -2.7e-15 |
| open: block MPO DMRG vs ed_open.py | 3 | 36 | 033 | 1.0 | 10 | 2562 | 168 | -3.31119689 | -4.0e-15 |
| open: block MPO DMRG vs ed_open.py | 3 | 45 | 322 | 0.25 | 5 | 77877 | 256 | -0.38684755 | 1.1e-06 |

The q=3 differences of 1e-6 and 3e-8 come from chi (256) truncation, not from the model. Also: TeNPy `ExactDiag` of the block MPO equals `ed_open.py` spectra (lowest 2 levels, to 1e-8) for q=1 L=24
(1,1,0,1), (1,1,1,0). Couplings: J2 = J (q=1), Js = J (q=3), s=1 contacts as in ALLMIX §2; amodel conventions
(−J·forward − J·reverse, unit amplitudes) reproduced to ≤5e-12. U = 5t vs 10t: identical to 1e-13 (block
diagonality), so there is no O(t²/U) bias. Large U (100t at q=3, i.e. 4300 in absolute units) spoils DMRG
convergence (Lanczos conditioning), hence U = 5t in production.

## Key structural fact: the s=1, J=0 point is a Rokhsar–Kivelson (exclusion-process) point [proved / numerical]
At s=1 and J=0, H restricted to each residue word is t × (graph Laplacian of the hops by m) (ALLMIX §1). Its ground
state is the equal-weight superposition of configurations, and the dynamics is the symmetric exclusion process
(z = 2, gap ∝ 1/L²). This is not a Luttinger liquid. Its half-chain entropy grows like ½·ln(number variance) ∝ ½ ln L,
i.e. a "c_mid" that drifts towards 3, not 1. Calibration [numerical, `calib.py`, single-residue sector, open chains]:

| sector | c_mid 32→64 | 64→96 | 96→128 | CC-profile fit at L = 64 / 96 / 128 |
|---|---|---|---|---|
| q=1 single residue, s=1 (RK) | 2.03 | 2.36 | 2.52 | 1.74 / 3.10 / 3.86 |
| q=1 single residue, like contact removed (hard-core gas, c=1) | 1.25 | 1.16 | 1.12 | 1.15 / 1.13 / 1.12 |
| q=3 single residue, like contact removed (L = 36→72→108) | 1.19 | 1.12 | – | – |

So the estimator itself works (c → 1.1 for a genuine c=1 liquid), but **the s=1 sectors are not conformal at J=0**:
the single-residue sector the brief proposed as the c=1 calibrator gives c_mid ≈ 2–2.5, drifting up. At small J the
charge sector of the mixed states starts from this z=2 point, so entanglement-based c has an extra non-CFT charge
contribution as well as the label-counting entropy. This matters more than the label-velocity crossover.

## Results [numerical, open chains, J2=J (q=1), Js=J (q=3), s=1]
Full table: `results_table.md` (energies truncation-extrapolated linearly in the max discarded weight between the
last two chi; raw values also listed). Convergence: two-residue and single-residue states converge to ≤1e-5 at chi
192. All-residue states do not: chi 96→192 moves E by 3e-3 (J=0.1, L=64) to 3e-2 (J=1, L=64); chi 256→384 at
L=64, J=0.25 moves E by 4e-4. **Differences** between all-residue contents converge much better: the q=1 L=64 J=0.25
imbalance gap is 0.0397 (chi 192, extrapolated), 0.0392 (chi 384 raw), 0.0393 (chi 384 extrapolated).

### (a) Which content wins, q=1 (ν=1/8)
E − E(balanced), units t (open chains; L=48 has N=6, so its "balanced" is (1,2,1,2)):

| J | L=32 (N=4): 2011 / 0022 / 0004 | L=64 (N=8): 3122 / 0044 / 0008 | L=96 (N=12): 4233 |
|---|---|---|---|
| 0.1 | +0.035 / +0.065 / +0.138 | +0.014 / +0.098 / +0.384 | – |
| 0.25 | +0.082 / +0.143 / +0.543 | +0.039 / +0.291 / +1.296 | +0.031 (±0.01) |
| 0.5 | +0.147 / +0.261 / – | +0.079 / +0.588 / – | – |
| 1.0 | +0.258 / +0.447 / +2.93 | – / +1.06 / – | – |

* The balanced all-residue content is lowest at every J ≤ 1 and size. Its lead over the two-residue (0044-type) and
  single-residue contents grows ∝ L: an energy-density difference, not a finite-size effect. The same holds on
  rings (amodel, L=64: 0044 is +0.42 at J=0.25). **With J2 = J, J = 1 is not a pairing control at q=1.** Two-residue
  pairing at q=1 needs J2 ≈ 0 and J ≳ 2.5–3 (MANYBODY). That control was not run here.
* **Content energy is quadratic in the imbalance (no phase-separation signal).** With Δ1 = E(one-step imbalance) −
  E(balanced), the prediction E(c) − E(bal) = (Δ1/2)·Σ_a (N_a − N/4)² gives 0044: 0.069/0.164/0.294 (L=32, J=0.1/0.25/0.5),
  vs measured 0.065/0.143/0.261, and 0.112/0.309/0.613 at L=64 vs 0.098/0.289/0.584. That is within 5–15%, slightly
  softer than quadratic. The single-residue content is stiffer: it is the RK sector, with no J gain. No negative
  curvature was seen.
* **Label-imbalance gap Δ1·L** [chi-extrapolated]:

  | J | L=32 | L=64 | L=96 |
  |---|---|---|---|
  | 0.1 | 1.10 | 0.91 | – |
  | 0.25 | 2.63 | 2.54 (chi 384: 2.51) | 3.0 (raw 2.6; ±1, chi 256 not converged) |
  | 0.5 | 4.70 | 5.06 | – |
  | 1.0 | 8.24 | – | – |

  Δ1·L stays roughly constant over L=32→64 (and 96 at J=0.25, within its large error). It scales ≈ linearly with J
  (label stiffness ∝ J). This is what a finite label compressibility gives, i.e. a **gapless-looking label sector**
  with stiffness ∝ J. Rings (amodel) agree: L·Δ = 4.7 (L=32) and 4.0 (L=64) at J=0.25. Not excluded: a label gap
  smaller than ≈ 0.03 t (J=0.25) or ≈ 0.01 t (J=0.1), i.e. a correlation length beyond ~100 sites.

### (a') q=3 (ν=1/6): balanced is not the minimum
* At J=0.25, L=36 (all 28 compositions, exact chi): 114 −0.028 < 204 ≈ 402 +0.006 < 213 +0.008 < 123 +0.010 <
  **222 +0.015** < … < best two-residue (024) +0.028 < single +0.43. At L=54 (chi 96–192): **522 −0.590 < 423 −0.585 <
  513 −0.574 < 135 −0.572 < 432 −0.554 ≈ 333 −0.552** < two-residue 045 −0.462 < single +0.316. Rings (amodel): 123
  (L=36), 135 (L=54).
* So at q=3 all three residues are present but the content is **unbalanced (majority ≈ 1/2–2/3 plus two
  minorities)**. Different unbalanced contents lie within 0.02–0.04 t of each other, and their order depends on the
  boundary conditions. The lead over two-residue and single contents grows with L (0.06 → 0.13 t over the best
  two-residue from L=36 to 54 at J=0.25). At J=0.1 (L=54): 423 −0.039 below 333 and 0.16 below single.
* At J=0.1, L=36 open (all 28 compositions), the lowest are two-residue majority contents 105 ≈ 501 (0.379),
  then 204, 303, 114 (0.394), with 222 at +0.08. The ring (amodel) has 123 < 222 < 114 < 033. At L=36 the open-chain
  boundary energy (≈ +0.8t relative to the ring) dominates the content ranking at J=0.1. **q=3 open-chain content
  rankings at L ≤ 54 are boundary-sensitive.** The statements that hold on both boundary conditions are that
  balanced is not the minimum and that the q=3 content landscape is flat.
* At J=1 (L=36): two-residue 033 wins (−0.053 vs 222), as in ALLMIX.
* A balanced 3-component liquid is therefore not what the q=3 data show. The landscape is a flat multiplet of
  unbalanced all-3 contents. Whether it flows to a definite unbalanced composition (a label-polarised liquid), or to
  something else, is not resolved at N ≤ 12.

### (b) Entanglement / c
c_mid at identical settings (same chi, same block bonds) [numerical]:

| state | c_mid (L pairs) |
|---|---|
| q=1 balanced, J=0.1 | 11.1 (32→64) |
| q=1 balanced, J=0.25 | 4.0 (32→64), 5.1 (64→96, chi-limited) |
| q=1 balanced, J=0.5 | 1.5 (32→64) |
| q=1 balanced, J=1.0 | 0.6 (32→64) |
| q=1 two-residue (0044-type), J=0.1 / 0.25 / 1.0 | 1.7, 3.5 / 3.1, 2.0 / 5.8, −0.04 (32→48, 48→64) |
| q=1 single residue (RK, all J) | 1.9, 2.2 (32→48→64), 2.4, 2.5 (→96→128) |
| q=3 balanced J=0.25 | 12.1 (36→54), 5.2 (54→72) |
| genuine c=1 calibrator (single residue, like contact removed) | 1.25 → 1.16 → 1.12 |

Calabrese–Cardy fits of the whole profile (`ccfit.py`) scatter from 0 to 20: the profiles oscillate strongly
between block bonds, and there are only 3–10 points per profile. **No c can be assigned.** The balanced-state c_mid falls monotonically with J at fixed L (11 → 4 →
1.5 → 0.6) and changes by factors of 2–3 between neighbouring size pairs. This is the signature of near-degenerate
label-counting entropy (J=0.1: S_mid jumps from 1.74 to 3.03 when N goes 4 → 8) plus the z=2 charge sector. It is
not a conformal log. The crossover length t/J (10–40 sites for J = 0.25–0.1) is comparable to or larger than the
block spacing, and L ≤ 96 does not reach the asymptotic regime. [heuristic] For J=0.5–1 the small c_mid (0.6–1.5)
says that over L=32–64 the balanced state's entanglement is nearly saturated. That points to a short label
correlation length at those J, and the L=32→64 Δ1·L (4.7 → 5.1 at J=0.5) is still flat. The two cannot be reconciled
without larger L.

### (c) Residue-count correlations
Same-residue connected block correlations ⟨R_a(b) R_a(b′)⟩_c (blocks of 8 sites) at q=1 L=64 balanced: −0.049,
−0.031, −0.018, −0.007 at distance 1–4 blocks (J=0.25); −0.064, −0.043, −0.021, −0.005 (J=0.1). This is
anticorrelation decaying over 3–4 blocks, but the last point is at the boundary. With 4 distances, power law and
exponential cannot be told apart. No twist stiffness was computed (open chains).

## Verdict [heuristic]
* **q=1 (J2=J, J=0.1–1):** the all-residue balanced content wins with an extensive margin, the content energy is
  convex and ≈ quadratic in the residue imbalance, and Δ1·L ≈ const ∝ J over L=32–64 (96). That is the
  phenomenology of a **multi-component label liquid with finite label compressibility** (stiffness ∝ J). It is not
  phase separation and not two-residue pairing in this range. **c is not determined**: entanglement at these sizes
  is dominated by label-counting entropy and a non-conformal (RK, z=2) charge sector, and the estimator fails even
  on the single-residue s=1 calibrator. A small label gap (≲0.03t at J=0.25) or a slow flow on lengths > 100 sites is
  not excluded.
* **q=3 (Js=J, J=0.1–0.25):** all three residues are present but the **balanced content is not the ground state**.
  The winner is an unbalanced majority-plus-minorities content, and the unbalanced contents form a near-degenerate
  multiplet whose order depends on boundary conditions. Not evidence for a balanced c=3 liquid. Undecided between a
  label-polarised liquid and a slow flow.

## Caveats
* Open chains only for the large sizes. Boundary energies depend on the composition at O(1) (the single-residue
  open-chain energy is +0.57 at L=32, against exactly 0 on a ring), so content rankings with spreads < 0.05 t are
  boundary-sensitive (q=3).
* All-residue states at L ≥ 64 are chi-limited (S_mid ≈ 2.8–3.1 with flat Schmidt spectra). Energies are
  extrapolated in the discarded weight, and gaps are stabler than energies (checked at chi 384 for L=64). L=96
  numbers carry ±0.01 t.
* The brief's target sizes (L = 192–256) were not reached. A q=1 L=128 (N=16) balanced run at chi 128→256 did not
  finish in 25 min (single thread), and q=3 L=72 finished only 444. At J ≤ 0.25 the cost grows quickly with N because of the
  near-degenerate label sector (chi 256 does not converge L=96 to 1e-2).
* The q=1 J=1 point is not a pairing control when J2=J. Its two-residue state was used as an entanglement
  comparison only.
