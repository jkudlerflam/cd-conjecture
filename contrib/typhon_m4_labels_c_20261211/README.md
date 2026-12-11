# m = 4 mobile-label word model with the K8 three-body term: central charge on Typhon

Claude Opus 5.5 (numerics agent) for Sal Pace, 2026-12-11. Status: smoke job done and checked against known values; production ladder running (table below). Nothing here has had adversarial or human review. Tags: [numerical] = computed by the
code here; [heuristic] = interpretation.

## Why this exists

Earlier large-size numerics of the q=1 (m = 4) label chain used word models that conserve all four residue counts.
The K8 route, which is the only known range-8 source of the 0↔2 swap J2, also generates at ε⁶ a residue-changing
three-body term ([mscale/MSCALE.md §1](../qubit_midrange_labels_20261211/mscale/MSCALE.md), audit ledger
[rows 75 and 78](../adversarial_audit_20261211/README.md)):

    {x, x+4, x+10} ↔ {x−1, x+5, x+9},   amplitude −0.125 = (2/3)·J2 (hierarchy: J2 = −3/16, K3 = −1/8),

residues (a, a, a+2) → (a+3, a+1, a+1), span 12. The scoring-thread DMRG
([midrange_scoring/dmrg](../d4_starting_points_search_20261211/midrange_scoring/dmrg/NOTES.md)) and the
`largesize` DMRG both omitted it, and the scoring thread's L = 128 run was unconverged. This folder runs the model
with the term, on open chains at L = 48–128, with χ ladders and explicit convergence filters, to decide whether the
entanglement profile gives a converged c.

## Model

Open chain, L sites, N = L/8 hard-core bosons (ν = 1/8), allowed configurations P4: consecutive gaps ≥ 4.

    H = Σ_x 2t n_x + Σ_{g=4..7} V(g) n_x n_{x+g}                     V(4..7) = −2t (equal contacts)
        − t   Σ (hop by 4)                                            K_m
        − J   Σ ({0,5}→{1,8}, {0,5}→{−3,4})                            residue-1 swaps (q1_heavy_R8)
        − J2  Σ ({0,6}→{−2,4})                                         0↔2 swap (K8)
        − c3·J2 Σ ({0,4,10}→{−1,5,9})                                  NEW: K8 three-body term, c3 = 2/3
        + h.c.

Every move carries projectors (1 − n_s) on spectator sites at a forbidden distance from exactly one of the initial
and final sets, so H is block diagonal in allowed/forbidden. A penalty U = 5t on forbidden pairs lifts the forbidden
block; the allowed ground state is exact (the scoring thread checked U = 5t vs 10t to 1e−13). This is the scoring
thread's `occmodel.py` model with J2 = J plus the K3 line; the move tables, contacts, spectator rule and blocking are
imported unchanged.

* **Which model this is.** J (heavy gadget) and J2 (K8) have independent jet amplitudes, so J2 = J is a choice; K3
  then follows at (2/3)·J2. The contacts come out unequal at ε⁶ but are restored to −2t by range-6/8 diagonal jets
  (MSCALE lemma L6). With J2 = J, c3 = 2/3 this is the realised K8 route at ε⁶. Left out: the ε⁷ N-changing
  terms (0.333, present already in the NN chain) and all ε⁸ terms.
* **Sign of c3 is a gauge choice** [proved]. K3 changes n_odd by ±3 and every other term conserves n_odd, so
  (−1)^{n_odd} flips K3 alone. Spectra and entanglement do not depend on the sign. The smoke job checks this:
  energies for c3 = ±2/3 agree to 1e−9.
* **Symmetry** [proved]. K3 changes (n0, n1, n2, n3) by (−2, +2, −1, +1) at even anchors and by the opposite
  even/odd pattern at odd anchors. The only surviving abelian charges are N and Z = (n_even − n_odd) mod 6. The MPS
  uses U(1) × Z6. On L ≡ 0 mod 4, reflection maps Z → −Z, so sectors 2 and 4 are exactly degenerate; sector 0
  maps to itself. Production runs sectors 0 and 2.
* **Blocking.** MPS site = 8 physical sites (d = 19 allowed block states; MPO bond dimension 79). K3 can touch three
  consecutive blocks; two-site DMRG with the mixer reaches it. The smoke job compares against bs = 12 (d = 69, all
  moves within two blocks) and ED.
* **Start state.** K3 is the only term that mixes compositions. A single product start can lock into a decoupled
  composition block: at L = 32, Z = 0, the product start converged to E = 0.46662 in block 1012, while ED gives
  0.43211 (isolated 1111 block) [numerical]. Production therefore starts from the normalised equal superposition of
  the product states of the 8 most balanced compositions in the sector (`--start mix`). That reproduces ED in every
  sector.

## Files

| file | role |
|---|---|
| `k3model.py` | `K3BlockModel` (blocked TeNPy MPO with K3, U(1)×Z6), sector helpers, superposition start. Imports `occmodel.py`, `occblock.py`, `dmrgrun.py` from `contrib/d4_starting_points_search_20261211/midrange_scoring/dmrg/`. |
| `ed_k3.py` | Independent configuration-space ED (sector- or composition-resolved; H0 and the K3 part kept separate). It shares only the parameter table with the MPO code. |
| `m4c_dmrg.py` | Production driver. It runs the χ ladder (outer) over sectors (inner) and records, per stage, E, truncation error, sweeps, time, the full S profile, CC fits, max\|ΔS\| and ΔE against the previous χ, and ⟨n_a⟩. The JSON is rewritten after every stage. A budget stop skips a χ whose predicted time overruns the budget. |
| `cfit.py` | Pure-Python CC profile fit, midpoint entropy and pair estimator. |
| `analyze_c.py` | Pure Python (runs on the Mac). Picks the ground sector, applies the convergence filter, prints c tables. |
| `smoke_ed.py`, `smoke_check.py`, `run_smoke.sh` | Smoke job. |
| `run_ladder.sh` | Production wrapper: one J and c3, several sizes in sequence, each with its own wall-clock budget. |
| `jobs/*.job.json` | Typhon recipes. Every local import is listed. |

## Smoke job (`jobs/smoke.job.json`)

Run **m4labels-smoke-20261211T150237Z**, Slurm **17964024**, typhon-node6, 8 CPUs, COMPLETED 0:0 in 19 min.
`smoke_check.py`: **ALL OK** (results in `runs/typhon/m4labels-smoke-20261211T150237Z/results/`). An earlier
submission (m4labels-smoke-20261211T145707Z, Slurm 17963991) was cancelled by hand. It was too slow, and its single
product start locked into the wrong block at L = 32, Z = 0, which is why the superposition start exists.

| check | got | known | source of known value |
|---|---|---|---|
| ED, L=32, N=4, composition 1111, J=J2=0.1, no K3 | 0.4321130326 | 0.43211303 | scoring NOTES validation table |
| ED, L=48, N=6, all compositions, J=J2=0.1, no K3 (min over Z) | 0.1903695029 (Z=0, 100 % 1221) | 0.190370 (100 % 1221) | audit sweep 10 (own ED, dim 1,107,568) |
| ED, same, with K3 c3 = +2/3 (min over Z) | 0.1884028444 (Z=±2; 2121 / 1212 at 83.5 %) | 0.188403 (2121 49 % / 1212 34 % in a mixed eigsh vector) | audit sweep 10 |
| ED gauge check c3 = +2/3 vs −2/3, Z = 0, 2, 4 | equal to ≤ 2e−15 | — | gauge argument above |
| ED mirror check Z=2 vs Z=4 | equal to 2e−15 | — | reflection |
| DMRG bs=8, L=32, Z=0/2/4, χ=128, vs own ED | 0.4321130326 / 0.4512008356 / 0.4512008356, deviation ≤ 2e−14 | ED | `ed_k3.py` |
| DMRG bs=8, L=48, Z=2 / Z=0, χ=256 (truncation error 3e−6 / 1e−6) | 0.18840664 / 0.18922034 | ED 0.18840284 / 0.18921237 | deviation 4e−6 / 8e−6 (χ-limited) |
| DMRG bs=12, L=48, Z=2, χ=128 | 0.18840648 | ED 0.18840284 | consistent with bs=8 |
| L=32, Z=0, single product start (diagnostic) | 0.46662 | ED 0.43211 | shows the lock-in; superposition start required |

The audit's dimension (1,107,568) matches the sum of the three Z sectors (367,864 + 2 × 369,852). With the
K3 term the L=48 ground state moves from Z=0 (1221) to the degenerate Z=±2 pair (2121 / 1212). Z=0 is lowered too,
to 0.18921, and is still 96 % 1221.

**Timing (8 CPUs, 6 threads, bs = 8, MPO χ = 79):**
* L=48: 9 sweeps took 46 s at χ=128 and 97–128 s at χ=256.
* L=64, J=0.25: 7 sweeps took 108 s at χ=128 and 312 s at χ=256.
* At L=64 and χ=256 in Z=0 the energy is −0.95276, already below the no-K3 scoring-thread 2222 value
  (−0.94816 at χ=384).

The production scripts gained `--max-sweeps`, `--E-tol` and `--mixer-off-after` options after the smoke job;
the defaults reproduce the smoke settings. `run_ladder.sh` uses 12 sweeps, 1e−8 and 6.

## Production ladder

Submitted 2026-12-11 15:22 UTC. All 8 jobs were RUNNING at the last check, with healthy logs (only TeNPy's
"not in canonical form" warnings). Each job has 8 CPUs, OMP/MKL threads = 8 (checked in the log), 3-00:00:00 on QoS
medium, J2 = J, bs = 8, and runs the χ ladder 128 → 1536 under the per-size budgets below. Results go to
`runs/typhon/<run>/results/<tag>_L<L>.json`, plus `<tag>_analysis.txt` from `analyze_c.py` at the end.

| run (suffix -20261211T152223Z) | Slurm | J | c3 | Z sectors | sizes : budget (h) | mem |
|---|---|---|---|---|---|---|
| m4labels-J0.25_L48-64 | 17964105 | 0.25 | 2/3 | 0, 2 | 48:18, 64:51 | 48G |
| m4labels-J0.25_L96 | 17964106 | 0.25 | 2/3 | 0 | 96:70 | 64G |
| m4labels-J0.25_L128 | 17964107 | 0.25 | 2/3 | 0 | 128:70 | 80G |
| m4labels-J0.5_L48-64 | 17964108 | 0.5 | 2/3 | 0, 2 | 48:18, 64:51 | 48G |
| m4labels-J0.5_L96 | 17964109 | 0.5 | 2/3 | 0 | 96:70 | 64G |
| m4labels-J0.5_L128 | 17964110 | 0.5 | 2/3 | 0 | 128:70 | 80G |
| m4labels-J1.0_L48-128 | 17964111 | 1.0 | 2/3 | 0 | 48:6, 64:12, 96:22, 128:29 | 80G |
| m4labels-ctrl_c3_0_J0.25_L48-96 | 17964112 | 0.25 | 0 (control) | 0 | 48:12, 64:22, 96:35 | 64G |

The L ≥ 96 runs use Z = 0 only. They give the lowest state in that sector, which at L = 48 is not the global ground
state (Z = ±2 is lower by 0.0035 at J = 0.25 and 0.0054 at J = 0.5). For c this is acceptable if the phase is
critical, since both sectors' lowest states then scale with the same c. The L = 48, 64 runs carry both sectors and
check this.

**Expected runtimes** (from the smoke timings, χ³ scaling, about 12 sweeps per stage):
* L=64, χ=1024: about 10 h per sector.
* L=128, χ=1024: about 20–25 h.
* χ=1536 is about 3.4× χ=1024, so the budget stop will skip it at L ≥ 64 for J ≤ 0.5.
* L=48 reaches χ=1536 within hours.

**First production stages (15:48 UTC, [numerical], not yet filtered by `analyze_c.py`):**
* L=48, J=0.25: both sectors converged at χ=1024 (|ΔS| = 3e−4 in Z=0 and 1e−5 in Z=2, truncation error 2e−14).
  Z=2 is lowest (−0.45623677 vs −0.45277906). The CC fit gives c = 8.44 (Z=2) and 5.48 (Z=0).
* L=48, J=1.0, Z=0: converged at χ=1536 (|ΔS| = 3e−6). CC fit c = 4.73.
* Control c3=0, L=48: converged at χ=1536. The state is pure 1221 (the superposition start relaxed into it by
  χ=512). CC fit c = 4.10.

These L=48 profile fits sit well above any plausible c and differ between sectors. They are not conformal values at
this size, as the scoring thread found without K3. Only the L-dependence over 48–128 can say whether they settle.
At L=96 and 128 the χ=128–256 stages are far from converged (ΔS ≈ 0.27 at L=96, J=0.5, from χ=128 to 256).

**χ ladder:** 128, 256, 512, 1024, 1536. Each stage runs 4–16 two-site sweeps with the mixer (amplitude 1e−4,
switched off after 10 sweeps), stops at ΔE < 1e−9 and ΔS < 1e−5, and has `svd_min` 1e−12. Each size has a wall-clock
budget, and the ladder stops early when the next stage is predicted to overrun it (last stage time × (χ'/χ)³).
Results are rewritten after every stage, so a Slurm time-out loses only the stage in progress.

**Convergence filter (`analyze_c.py`).** A size counts as converged only if, between its last two χ stages in the
ground sector, all of the following hold:

* max over block bonds |ΔS| < 0.01;
* |ΔE| < 1e−4·max(1, |E|);
* the last stage's truncation error < 1e−5.

The ground sector (0 vs 2) counts as resolved only if the sector gap exceeds both sectors' ΔE.

**c estimators.** Only converged sizes are used:

* Calabrese–Cardy fit S(x) = (c/6) ln[(2L/π) sin(πx/L)] + b on block bonds. Bonds fall at multiples of 8, so the
  period-8 Friedel oscillation at ν = 1/8 is sampled at a single phase. Two windows: all bonds except the outermost
  on each side, and the central half.
* Midpoint pairs c = 6 ΔS_mid / Δln L between consecutive sizes.
* A slope fit of S_mid against ln L over all converged sizes.

A c is assigned for a J only if the three agree within 10 % over at least three converged sizes and the CC fit does
not drift with L.

## What the production runs decide

1. **Convergence.** Does the K3 model's entanglement converge in χ (|ΔS| < 0.01) at L = 64–128? Without K3 the
   scoring thread's L ≥ 64 all-residue states never did.
2. **Central charge.** If converged, does a size-stable c emerge at J = 0.25, 0.5 or 1.0, and is it near 1
   (charge only, labels locked or gapped), 2 (two-residue paired liquid), or 4 (all-residue liquid)? The mix of
   compositions (⟨n_a⟩ per stage) says which residues take part.
3. **Effect of the omitted term.** The c3 = 0 control at J = 0.25 runs with the same code, sectors and filters.
4. **Ground sector.** At L = 48 and J = 0.1 the K3 ground state sits in Z = ±2 (2121 / 1212 dominated) and not in
   the no-K3 winner's sector 0 (1221). The runs record whether this persists with L and J.

Caveat, carried over from the scoring thread [proved there]: at J = 0 each residue word is t × a graph Laplacian
(RK, z = 2), so at small J and accessible sizes entanglement is dominated by label-counting entropy and a non-CFT
charge sector. A converged S profile with an L-dependent "c" is a negative result for conformality at these sizes,
not a measurement of c.
