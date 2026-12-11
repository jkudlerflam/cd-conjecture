# Large-size DMRG of the equal-contact, weak-exchange word model (README item 13)

Claude Opus 5.5 (`dmrg` worker) for Sal Pace, 2026-12-11. Not adversarially reviewed. Tags: [numerical] = these
scripts; [proved] = short argument given here; [heuristic] = interpretation. Budget was about 90 min on 1–2 cores, so
only J = 0.25 (q=1 with J2 = J; q=3 with Js = J), one density per branch (q=1 ν=1/8, q=3 ν=1/6), and open chains with
N ≤ 16 (q=1) / N ≤ 24 (q=3) were reached. **J = 0.1, J = 0.5, the second density and N = 24–32 at q=1 were not run.**

## Method

* `wmps.py`: the model of `adversary/round2/med.py` (units of t, s=1 contacts, V8 = 0) as an MPO in TeNPy 1.1.
  Block of m sites = one MPS site (dim m+1: empty or particle at residue r). U(1)^m (every N_r) is conserved, so each
  composition is its own DMRG sector. Every hop or exchange carries projectors that empty every site at a forbidden
  distance from its old and new positions, so the valid subspace is exactly invariant; invalid states get a penalty
  U = 20. The repo's d4 tool (`contrib/d4_nn_unbounded_20261211/numerics/tools/dmrg.py`) handles nearest-neighbour
  bonds only, so it was not reused. Its DMRG settings (TeNPy two-site, mixer) were kept.
* **Validation [numerical]** (`validate.py` → `validate.json`):
  * periodic DMRG vs `med.py` (minimum over T^m momenta): q=1 L=24, 32 and q=3 L=24, 27, |ΔE| ≤ 1.2e-10;
  * open DMRG vs dense ED of the same term list: q=1 L=32, q=3 L=30, |ΔE| ≤ 5e-13.
* Production (`prod.py`, `s1.sh`, `s2.sh` → `runs/*.json`): open chains, χ ladder 64 → 128 → 200/256 → 400, 10
  sweeps per χ.
  * Runtime per point: 2–6 min at L=96–128 for χ ≤ 400; 3–5 min at q=3 L=108–144 for χ ≤ 200.
* Analysis: `ana.py` → `summary.json`, `ana.txt`. It does Calabrese–Cardy open-chain fits
  S = c/6 ln[(2L/π) sin(πℓ/L)] + b on block cuts with ℓ ∈ [L/6, 5L/6], raw and smoothed over 2 and 4 blocks.
* Calibration (`calib.py`): k decoupled hard-core XX chains interleaved, with hops by k (exactly c = k). It uses the
  same engine and χ, and is compared with the exact free-fermion S(ℓ).

## Results (all [numerical], J = 0.25)

**Energies by composition** (open chains; E includes 2N; "∞" = estimate from the χ ladder, error = last χ step):

| q, L (N) | all-residue | imbalanced | two-residue | lead of all-residue |
|---|---|---|---|---|
| q=1, 96 (12) | 3333: −1.848 (χ400), ∞ −1.850(3) | 4233: −1.821, ∞ −1.823(5) | 0066: −1.37527 (converged) | **0.47** |
| q=1, 128 (16) | 4444: −2.708 (χ400, seed 1), ∞ −2.712(5); seed 0 χ200 −2.638 | — | 0088: −2.04748 (converged) | **0.66** |
| q=3, 72 (12) | 543: −1.098 (χ200) | (444 χ200 defective, see below) | 066: −0.9777 | 0.12 |
| q=3, 108 (18) | 765: −2.155 ≈ 666: −2.154 (χ200, still moving 0.01–0.03) | | 099: −2.0105 | ≥ 0.14 |
| q=3, 144 (24) | 888: −3.030 (χ200, not converged) | | 0,12,12: see `runs/` if finished | — |

* **(a) Composition.** The all-residue sectors stay far below the best two-residue sector up to N=16 (q=1) and N=18
  (q=3). DMRG is variational, so the lead is a lower bound. The q=1 lead per particle is 0.039 (N=12) and 0.041
  (N=16), so it is extensive, roughly 0.04 t per particle at J=0.25. This continues the ED trend (0.425 at N=8, PBC).
  **No sign of flow to pairing up to N=16** [numerical]. Residue populations are balanced by construction (fixed
  sector). The balanced and minimally imbalanced sectors are nearly degenerate (q=1 L=96: Δ = 0.027 ± 0.006; q=3
  L=108: 765 ≲ 666).
  * The q=1 open-chain profiles show partial label segregation, with residue 0 enriched on one side and 3 on the other.
    This matches the length coupling, which favours sorted, ascending words. Edges are depleted over about 16–20 sites.
* **(b) Imbalance gap.** q=1 L=96: ΔE(3333 → 4233)·L ≈ 2.6 ± 0.6, against ED (PBC) 2.0 (L=32) and 1.7 (L=64).
  Open and periodic boundaries differ, and there is a single open size, so **no trend can be claimed**. No twist
  stiffness was run (open chains).
* **(c) Entanglement: no central charge can be assigned.**
  * Calibration, c=4 free (k=4, L=128, N=16): exact S gives c_fit = 3.22. DMRG at χ = 64/128/200 gives 0.2/0.9/1.6
    (S_mid 1.75/2.09/2.35 vs exact 2.67). **At these N, χ ≤ 400 cannot resolve c = 4.**
  * The all-residue states converge as slowly as the c=4 calibration, or more slowly. 4444 at L=128 gives
    S_mid = 2.14 → 3.01 for χ = 64 → 400 (above the free c=4 exact value 2.67). Its c_fit drifts from −2.4 to +1.5
    (raw) or +2.1 (smoothed) and is not converged. 3333 at L=96 gives c_fit −2 → 4.2.
  * Two-residue and single-residue states are converged by χ = 128–256. Their fits give c_fit = 3.1–3.3 (0066, L=96),
    2.6–2.8 (0088), and **2.4–2.8 for the single-residue chain (16,0,0,0)**, which can have at most one gapless mode.
  * Why [proved + heuristic]: at s=1 and J=0, H restricted to each word is t × (graph Laplacian), so the ground state
    is the equal-weight (Rokhsar–Kivelson-type) superposition with E=0 for every N and L. This is a z=2, infinitely
    compressible point, not a c=1 Luttinger liquid. Its entanglement is the classical number-fluctuation entropy,
    about ½ ln ℓ per conserved species, which reads as c_fit ≈ 3 per species in the c/6 log form.
  * So at J ≲ 0.25 and these sizes, a CFT fit measures RK-type number-fluctuation entropy, not c. "c ≈ m" would need
    sizes beyond the J-driven crossover scale away from the z=2 point. That scale is unknown, and likely large at
    small J.
* **(d) Pairing at large L:** see (a). The two-residue sector stays 0.47 → 0.66 above at q=1 (N=12 → 16) and
  0.12 → ≥ 0.14 at q=3 (N=12 → 18). No crossover is seen.
* **Partial check of the compressibility concern** (`psep.py` → `psep.txt`, independent ED, med.py; L ≤ 64 only,
  because med.py's uint64 keys overflow above 64). q=1 1111 at J=0.25 gives E(L) = −0.91, −0.74, −0.62, −0.51 at
  L = 32, 40, 48, 64.
  * The energy is still rising toward 0 with L, so this is no tightly bound droplet.
  * A weakly bound cluster (E∞ ≈ −0.1) is not excluded. Weak attraction added at a z=2 point is expected to bind in 1D.

## Defects and caveats

* q=3 L=72 composition 444 at χ=200 returned non-integer residue populations (4.14, 3.84, 4.04), although U(1)^3 is
  conserved. This is unexplained (possibly a non-canonical MPS at readout), so that χ=200 entry (E = −1.071) is
  excluded. Its χ=128 value (−1.002, populations exact) is above 543.
* The q=3 energies at χ=200 are not converged for the three-residue sectors (last step 0.01–0.03).
* Seeds matter at χ ≤ 200: q=1 4444 L=128 gives −2.638 (seed 0, χ200) vs −2.699 (seed 1, χ256).

## Verdict

**Undecided [numerical]; c not assigned.** Sizes: q=1 N ≤ 16 (L ≤ 128, χ ≤ 400); q=3 N ≤ 24 (L ≤ 144, χ ≤ 200).

* **Robust:** the all-residue sector beats two-residue pairing by an extensive amount, about 0.04 t per particle at
  J=0.25, up to N=16. The near-degeneracy between balanced and imbalanced sectors persists.
* **Not decidable here:** whether this is a c = m liquid. The equal-contact point is a z=2 RK point. The entanglement
  of even the single-species state fits "c ≈ 2.5", and a true c=4 calibration is under-resolved by a factor of 2 at
  the same χ.
* **Next:** a compressibility test (E(N) at fixed L, or E(N, L→∞) for N = 2–4 to see whether clusters bind), momentum-
  resolved velocities, and J = 0.5–1 where the crossover scale is shorter.
