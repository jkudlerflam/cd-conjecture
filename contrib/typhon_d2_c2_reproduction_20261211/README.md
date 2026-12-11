# Independent reproduction of the d = 2, c ≈ 2 candidate on Typhon

2026-12-11. Claude Opus 5.5 subagent. **Numerical; in progress.** This is a second-code check of the open chains
behind STATUS "d = 2: a candidate counterexample with c = 2", open item 1 and "Where help is most useful" item 1.

## Models as implemented

Pauli matrices, Z = diag(1, −1), |1⟩ = (Z = −1) counted as a particle. Open chains with the field on every site.

- **p153c (phase-1.53 bond, the collaborator's field).** With w = e^{1.53i}/80,
  H = Σ_j [J_x X_jX_{j+1} + J_y Y_jY_{j+1} + D (X_jY_{j+1} − Y_jX_{j+1}) + 10 Z_jZ_{j+1}] − 19.97589125 Σ_j Z_j,
  J_x = (1 + Re w)/2, J_y = (−1 + Re w)/2, D = Im w / 2. Equivalently the base bond plus (Re w/2)(XX + YY) and
  D = sin(1.53)/160 instead of 1/160. This is key `p153c` of `codex/work_C190/models.py` (REPORT §9.167, §9.178, §9.192,
  §9.199, §9.203).
- **sym40_n316 (base bond).** H = Σ_j [(X_jX_{j+1} − Y_jY_{j+1})/2 + (X_jY_{j+1} − Y_jX_{j+1})/160 + 10 Z_jZ_{j+1}]
  + h_z Σ_j Z_j with h_z = −19.976047250613814 (STATUS rounds it to −19.976047), key `sym40_n316`.
- **four-term chain.** H = Σ_j [((1+δ)/2) X_jY_{j+1} + ((1−δ)/2) Y_jX_{j+1} + Z_jZ_{j+1}] − h Σ_j Z_j, δ = 3/16,
  h = 1.783, in the unrotated frame (the TeNPy runs used a frame rotated by jπ/2 about z, which is unitarily
  equivalent and leaves energies and entropies unchanged).
- Sectors: P = 0 is an even number of particles (∏Z = +1), P = 1 odd. The repository's "even/odd" and "P0/P1" use
  the same convention (checked: our sector energies match theirs sector by sector, see the smoke test).
- A constant −(J_z + h_z) per site is added inside the solver for conditioning; all energies quoted are physical.

## Why the code is independent

The existing numbers come from two codes: the C190 Z2 DMRG (`codex/work_C190/z2dmrg.py`, its GPU port
`gpu/z2dmrg_xp.py` and the C195 offloaded copy), which produced every large-blockade number and the four-term
cross-check, and TeNPy 1.1.1 (four-term chain; Codex §9.155; Pace's earlier runs). `z2mps.py` here is new code
written from scratch: own finite-automaton MPO (X/Y/Z channels, not the Sp/Sm/Z decomposition of z2dmrg), own
Z2 block bookkeeping, own Davidson solver with a Kronecker block preconditioner, own two-site sweeps, own exact
Schmidt canonicalization and measurement code, numpy/scipy only. Nothing from z2dmrg.py or TeNPy is imported or
copied. Its correctness is anchored on exact diagonalization written separately in `smoke.py` (bit basis, not
the MPO).

## Files

- `z2mps.py` solver library; `run.py` driver (plans, χ ladder, stop rule, checkpoints, measurements);
  `smoke.py` smoke test; `analyze.py` read-out; `make_plans.py` writes `plans/*.json` and `jobs/*.job.json`.
- Checkpoints (MPS after every sweep, several GB at L = 256) live on IAS under
  `~/cd-conjecture/ckpt/d2c2_20261211/<tag>/`, so a resubmitted job resumes.

## Protocol

- **Solver.** Two-site DMRG, complex128, Z2 parity exactly conserved, no projection and no other symmetry. Local
  problems by Davidson to a residual of 1e-9 (1e-7, 1e-8 in the first stages), preconditioned by the exact
  inverse of the part of the two-site problem that is diagonal in the two physical indices (left-block plus
  right-block Hamiltonians, solved in their eigenbases). Basis-selection noise 1e-4, 1e-5, 1e-6 at χ = 32, 64, 128
  (the state itself is projected from the noiseless θ), none from χ = 256 on.
- **χ ladder.** 32, 64, 128 (2 sweeps each), then 256, 384, 512, 768 (2 to 4 sweeps), then 1024 (2 to 4 at L = 128,
  2 to 3 at L ≥ 256) and 1536 (2 to 3) at L = 256 and 512. A stage ends after its minimum sweeps once
  |ΔE| < max(1e-9, 1e-11 L) and |ΔS̄₆| < 2e-4 between consecutive sweeps, or at its maximum. A sweep is right then left.
- **After every stage.** The state is brought to exact Schmidt form (QR, then SVD with no truncation) and the full
  profile S(l) (natural log), S̄_W for W = 1, 6, 12 (C190 convention: mean over |l − L/2| ≤ W) and over the
  central quarter, the Calabrese–Cardy slope over l ∈ [L/4, 3L/4] (raw and 4-cut smoothed), ⟨n_j⟩, N, and a
  full-contraction energy are recorded; from χ = 256 (χ = 768 at L = 512) also ⟨(H − E)²⟩ by an exact MPO² contraction.
- **Final state.** From reference sites i₀ = L/4 and L/8 to all j: ⟨b†_{i₀} b_j⟩, connected ⟨n n⟩, the anomalous
  ⟨b_{i₀} b_j⟩, the normal pair correlator ⟨P†_{i₀} P_j⟩ and the anomalous charge-four correlator ⟨P_{i₀} P_j⟩
  with P_i = b_i b_{i+d}, d = 2, 3; and the one-point pair fields ⟨b_i b_{i+d}⟩ (d = 1, 2, 3) along the chain.
  `analyze.py` fits block-maximum envelopes over r ∈ [8, L/2] to a power law and to an exponential.
- **Ground state.** p153c and sym40_n316 at L = 128: random start and product start (N = 30/29, 26/27, the
  repository's numbers) per sector, to χ = 1024. L = 256: random start per sector to χ = 1536, plus product starts
  (N = 58/57, 52/51) in both sectors to χ = 768 for the spread. L = 512: the repository's ground sector only
  (p153c even, sym40_n316 odd), random start, to χ = 1536. Four-term chain: L = 128 two random seeds per sector to
  χ = 1024; L = 256 one per sector to χ = 1536. The lowest energy per (L, sector) is kept.
- **Criteria (reported, not used to discard).** Entropy step |S̄₆(χ_max) − S̄₆(previous χ)| < 0.01; discarded weight,
  last energy step, variance per site; agreement with the recorded repository energies sector by sector.
  c_two(L₁ → L₂) = 6 [S̄(L₂) − S̄(L₁)] / ln(L₂/L₁) on each sector and on the ground branch.

## Smoke and resume tests

- **ED** (`smoke.py`, run d2c2-indep-smoke-20261211b, Slurm 17964226): L = 10 and 12, all three models, both
  sectors. DMRG energies agree with exact diagonalization to ≤ 6e-14 and the full entanglement profile to ≤ 8e-12.
  The MPO² variance agrees with a dense ⟨H²⟩ − ⟨H⟩² (3.239408e-5 both), correlator strings agree with dense
  vectors to 8e-18.
- **Recorded repository values**, p153c L = 64, χ = 384 (C190g outG, z2dmrg GPU):

| sector | E here | E repo | difference | S̄₆ here / repo | variance here / repo | n_mid here / repo |
|---|---|---|---|---|---|---|
| even | −650.0414853399 | −650.0414853399 | +1.7e-11 | 1.6090 / 1.6090 | 9.19e-7 / 9.22e-7 | 0.2183 / 0.2183 |
| odd | −650.0414362973 | −650.0414362973 | −3.8e-11 | 1.5885 / 1.5885 | 6.40e-7 / 6.45e-7 | 0.2018 / 0.2018 |

  The product start and the four-term L = 32, 64 checks were still running when this was written; see
  `runs/typhon/d2c2-indep-smoke-20261211b/results/smoke.json` once fetched.
- **Timing** (bench.py, 16 threads): one effective-Hamiltonian application 0.05, 0.18, 0.43 s at χ = 512, 1024,
  1536; preconditioner apply 0.02, 0.08, 0.21 s; split 0.1, 0.4, 1.3 s. About 40–60 Davidson steps per bond.
- **Interrupt and resume** (`resume_test.py`, run d2c2-indep-resume-test-20261211a, Slurm 17964381, 4 CPUs,
  COMPLETED 0:0 in 4.5 min). p153c, L = 40, odd, ladder χ = 16, 32, 48, 64. A: one go. B: SIGKILL as soon as the
  checkpoint reads stage 2 (χ = 48) sweep 1, then the identical command; it logs "resuming at stage 2 sweep 1".
  C: plan stopped after the first stage, then the full plan; "resuming at stage 1 sweep 0". Final energy,
  entropy profile, density and variance of B and C equal A's bit for bit (differences 0.0). PASS.
- **Production checkpoint inspected** (`~/cd-conjecture/ckpt/d2c2_20261211/p153c_L256_P0_rand1560/`, 62 MB at
  χ ≤ 128): record.json holds status, pos = [stage 3, sweep 0] (the χ = 256 stage), the full sweep history and
  the three finished stages; mps.npz holds L, P, all bond dimensions and 1020 tensor blocks. Loading it gives
  norm 1 − 7e-15 and energy −2570.2569690989, equal to the last recorded sweep energy.
- **Live resume.** All 15 production jobs were cancelled after 35–40 min and resubmitted (run names ending -r2)
  with resized requests; every one logged "resuming at stage 3 sweep 0/1" from its checkpoint.

## Runs

16 CPUs each (MKL threads 16). Memory is about twice the projected peak (environments + MPS + Davidson basis +
checkpoint copy, ≈ L·14·(χ/2)²·16 B + …: 13 GB at L = 128, χ = 1024; 13 GB at L = 256, χ = 768; 49 GB at L = 256,
χ = 1536; 93 GB at L = 512, χ = 1536). Measured MaxRSS during the early stages was 1.4–2.4 GB, consistent with the
formula at χ ≤ 128. Time limits are 3 days; runs that need longer (L = 256 to χ = 1536 is projected at 1.5–2 days,
L = 512 at 3–5 days) are resubmitted with the same job file under a new run name and resume from the checkpoint.
Seven jobs were moved from QoS medium to long (same 3-day limit) after hitting the medium per-user job cap.

| job file | run name | Slurm | tags | mem |
|---|---|---|---|---|
| p153c_L128_P0 | d2c2-indep-p153c-l128-p0-20261211-r2 | 17964390 | rand1540, prod30 → χ 1024 | 28G |
| p153c_L128_P1 | d2c2-indep-p153c-l128-p1-20261211-r2 | 17964391 | rand1541, prod29 | 28G |
| p153c_L256_P0 | d2c2-indep-p153c-l256-p0-20261211-r2 | 17964384 | rand1560 → χ 1536 | 100G |
| p153c_L256_P1 | d2c2-indep-p153c-l256-p1-20261211-r2 | 17964385 | rand1561 → χ 1536 | 100G |
| p153c_L256_seeds | d2c2-indep-p153c-l256-seeds-20261211-r2 | 17964394 | prod58 (even), prod57 (odd) → χ 768 | 28G |
| p153c_L512_P0 | d2c2-indep-p153c-l512-p0-20261211-r2 | 17964388 | rand1650 → χ 1536 | 190G |
| sym40_L128_P0 | d2c2-indep-sym40-l128-p0-20261211-r2 | 17964392 | rand4010, prod26 | 28G |
| sym40_L128_P1 | d2c2-indep-sym40-l128-p1-20261211-r2 | 17964393 | rand4011, prod27 | 28G |
| sym40_L256_P0 | d2c2-indep-sym40-l256-p0-20261211-r2 | 17964386 | rand4030 | 100G |
| sym40_L256_P1 | d2c2-indep-sym40-l256-p1-20261211-r2 | 17964387 | rand4031 | 100G |
| sym40_L256_seeds | d2c2-indep-sym40-l256-seeds-20261211-r2 | 17964395 | prod52, prod51 → χ 768 | 28G |
| sym40_L512_P1 | d2c2-indep-sym40-l512-p1-20261211-r2 | 17964389 | rand4151 → χ 1536 | 190G |
| four_L128 | d2c2-indep-four-l128-20261211-r2 | 17964396 | rand7000, rand7010 (even), rand7001, rand7011 (odd) → χ 1024 | 28G |
| four_L256_P0 | d2c2-indep-four-l256-p0-20261211-r2 | 17964397 | rand7100 → χ 1536 | 100G |
| four_L256_P1 | d2c2-indep-four-l256-p1-20261211-r2 | 17964398 | rand7101 → χ 1536 | 100G |

Superseded submissions (same tags, same checkpoints): the first production round
d2c2-indep-<job>-20261211, Slurm 17964321–17964324, 17964327–17964328, 17964330–17964336 (cancelled for the
resize after 35–40 min), and 17964325, 17964326 (L = 512, failed at start on an overflow in normalizing the random
start, fixed by a per-site rescale; resubmitted as …-20261211b, 17964337–17964338, then cancelled for the resize).
The first smoke, d2c2-indep-smoke-20261211a (17964089), used a slower Davidson and was cancelled after p153c
L = 64 even reached χ = 256 (E = −650.0414852446 against the repository's χ = 256 value −650.0414852592).

To continue a run that hits its time limit:
`python3 tools/typhon/typhon.py submit d2c2-indep-<job>-20261211-r3 contrib/typhon_d2_c2_reproduction_20261211/jobs/<job>.job.json`
(finished runs are skipped, the rest resume). Then `fetch` the newest run name of each job and run
`python analyze.py runs/typhon/<run>/results ...` in the cluster environment.
