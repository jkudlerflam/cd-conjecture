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
- Checkpoints (several GB at L = 256; 4.6 GB at L = 512, χ = 768; ≈ 8.6 GB at χ = 1024 and 19 GB at χ = 1536)
  live on IAS under `~/cd-conjecture/ckpt/d2c2_20261211/<tag>/`, so a resubmitted job resumes. Since 2026-12-14
  they are also written inside a sweep; see "Mid-sweep checkpoints" below.
- `resume_test.py` interrupt-and-resume test; `jobs/membench.job.json` memory comparison of the old and new code.

## Protocol

- **Solver.** Two-site DMRG, complex128, Z2 parity exactly conserved, no projection and no other symmetry. Local
  problems by Davidson to a residual of 1e-9 (1e-7, 1e-8 in the first stages), preconditioned by the exact
  inverse of the part of the two-site problem that is diagonal in the two physical indices (left-block plus
  right-block Hamiltonians, solved in their eigenbases). Basis-selection noise 1e-4, 1e-5, 1e-6 at χ = 32, 64, 128
  (the state itself is projected from the noiseless θ), none from χ = 256 on.
- **χ ladder.** 32, 64, 128 (2 sweeps each), then 256, 384, 512, 768 (2 to 4 sweeps), then 1024 (2 to 4 at L = 128,
  2 to 3 at L ≥ 256) and 1536 (2 to 3) at L = 256 and 512. The L = 512 ladder above χ = 512 was shortened on
  2026-12-14 (one sweep at 768, two at 1024, one at 1536; see "L = 512 plan"). A stage ends after its minimum sweeps once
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

## Mid-sweep checkpoints and resume (2026-12-14)

Claude Opus 5.5 subagent. Until 2026-12-14 checkpoints were written only after each full sweep. At L = 512 one sweep
takes 17 h at χ = 768 and is projected at about 26 h at χ = 1024 and 55 h at χ = 1536, so a time limit could cost a
day or more (the sym40 L = 512 run lost 20 h this way). `run.py` and `z2mps.py` now checkpoint inside a sweep.
The numerics are unchanged: a run that is interrupted and resumed gives the same numbers as one that is not.

- **What is saved.** `mps.npz` (one file, written to a temporary name and moved into place with `os.replace`) holds
  the tensors and, in its `extra` field, a JSON block with format 2, the full record (history, stages, position),
  the generator state of the noise RNG, and, inside a sweep, the sweep progress. Progress means the direction, the
  next bond, the running maximum truncation and residual, the matvec count, the last energy, the entropies of the
  bonds already passed in the left half-sweep, and the elapsed sweep time. `record.json` and `results/<tag>.json`
  are mirrors written after each sweep. `mid.json` is a small progress note. `lock.json` names the job holding the tag.
- **What is rebuilt.** Environments are not saved, because at χ = 1536 they would take about 38 GB. On resume they
  are recomputed from the saved tensors with the same `update_left` / `update_right` calls the sweep made. This costs
  about one bond update per site, under 1 % of a sweep.
- **When.** A checkpoint is written:
  - after every sweep;
  - before each stage measurement (`pending_stage_end`), so a stage's last sweep is not lost if the measurement
    is interrupted;
  - after each stage measurement;
  - inside a sweep after a bond once `--ckpt-interval` seconds have passed (default 3600). The interval is raised
    to at least 30 times the last write time, so writing uses under 3.5 % of the run.
- **Time limit.** Under Slurm the job reads its end time once (`squeue -o %e`). At the first bond after
  end − `--stop-margin` (default 30 min, at most 10 % of the time left) it writes a checkpoint and exits with
  status 75. Slurm therefore records FAILED with exit code 75:0. That means "checkpointed, resubmit", not a crash.
  `typhon.py` passes no `--signal`, and Slurm's KillWait is 30 s, too short to write a 19 GB file. So the run stops
  itself before the limit rather than relying on SIGTERM.
- **Memory.** A sweep now frees the environments it has passed (right environments during the right half-sweep,
  left ones during the left half), keeping one per bond instead of two. The numbers are unchanged; see the memory
  comparison below.
- **Compatibility.** Format-1 checkpoints from the 2026-12-11 code (mps.npz without `extra` plus record.json; the
  L = 256 `-r3` runs) load and resume at the start of sweep `pos`, with a freshly seeded RNG, as before.
- **Plan changes on resume.** A plan may change only ahead of the run's position. Finished stages must be
  identical, and a begun stage keeps its χ, tolerance and noise; otherwise the run is refused. Its sweep limits and
  later stages may change. A stage that has already done as many sweeps as the new maximum ends at once (it is
  measured, not swept again). A finished run whose plan gains stages continues. Changes are logged in
  `rec['plan_history']`.
- **No duplicates.** If `lock.json` names a Slurm job that is still pending or running, or a live process on the
  same host, a second job on the same tag refuses to start.

### Typhon test (2026-12-14)

**Interrupt and resume, mid-sweep.** `resume_test.py`, run d2c2-indep-resume-test-20261214d, Slurm 18058040: 4 CPUs,
4 GB, COMPLETED 0:0 in 18 min, **PASS**. Same model, chain length, sector and ladder as the 2026-12-11 test (p153c,
L = 40, odd, χ = 16 with noise, then 32, 48, 64). Run A is the uninterrupted reference. Every comparison below matched
A's final energy, full-contraction energy, entropy profile, density, variance and G₁, and its whole sweep and stage
history, with difference **exactly 0.0**. The tolerance was 1e-10.

| run | what happened before it finished |
|---|---|
| B | SIGKILLed right after a mid-sweep checkpoint: in the noisy χ = 16 stage at the right-moving bond 17, then in χ = 48 sweep 1 at the left-moving bond 11. Each rerun logged "resuming … mid-sweep: next bond 17 (right)" and "… 11 (left)". |
| F | 8 external SIGKILLs at random times 2–5 s after each start, with checkpoints as often as the write-time rule allows, so some kills landed during writes. It resumed mid-sweep 3 times and at sweep boundaries otherwise. |
| C | Stopped twice by the deadline (`--stop-after`): it wrote a checkpoint inside a sweep, exited 75, and was rerun. |
| E | A finished one-stage plan, then extended to the full plan. |
| D | The 2026-12-11 code was SIGKILLed at its stage 2 sweep 1 format-1 checkpoint. The new code resumed it ("format 1"). |
| L | The 2026-12-11 code, run uninterrupted. It equals A, so the numerics are unchanged. |
| G | Killed after χ = 48 sweep 0, then resumed with that stage cut to one sweep. The stage ended without a new sweep, and the result equals an uninterrupted run of the cut plan. |

Further checks:
- A plan that changes a finished stage was refused (H).
- A second process on a live tag was refused, and a stale lock was taken over (I).

**Bug found by the earlier attempts (18057828, 18057983).** Mid-sweep resumes first differed from A by up to
1.4e-9 in S and 1e-12 in E. The left-canonical tensors made in the right half-sweep are row blocks of
column-major SVD factors. `np.savez` stored them row-major, so after a reload BLAS ran in a different memory order
and rounded differently. `MPS.save` now stores such blocks column-major, which makes the resume exact. In 18057983 two test plans shared a file
name, which caused a spurious G failure. The test was fixed; the solver was not involved.

**Production checkpoints, read-only, all format 1.**

| checkpoint | size | position | result |
|---|---|---|---|
| p153c_L128_P0_rand1540 | 1.7 GB | done | Full load: 508 blocks; norm 1 − 5e-14; energy −1290.113415929836, 6.8e-13 from the recorded E_check. |
| sym40_L512_P1_rand4151 | 2.1 GB | stage 6 sweep 0 | Full load in run 18057828: norm 1 − 1.8e-13; energy 4.5e-12 from E_check. |
| p153c_L512_P0_rand1650 | 4.6 GB | stage 6 sweep 1 | Every one of the 2044 blocks was read and checked against the bond dimensions: no bad blocks. |

MaxRSS 4.19 GB is at the 4 GB request. Most of this is probably page cache from reading the 4.6 GB file; the job did not run out of memory.

**Memory comparison.** `jobs/membench.job.json`, run d2c2-indep-membench-20261214a, Slurm 18057829, COMPLETED 0:0.
It ran the old and new code side by side on 2 threads each (p153c L = 64, up to χ = 256). The final energy and
entropy profile were identical (differences 0.0), as was the wall time (1086 s each). MaxRSS was 649 MB for the old
code and 549 MB for the new.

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
`python3 contrib/typhon_d2_c2_reproduction_20261211/analyze.py runs/typhon/<run>/results ...` (pure Python, runs locally).

## Interim results (2026-12-14)

Claude Opus 5.5 subagent. **Interim; L = 256 and 512 not finished.** Read-out: `analyze.py` (now pure Python, standard
library only) on the fetched `runs/typhon/d2c2-indep-*-20261211-r2/results/`; full output in
[interim_analysis_20261214.txt](interim_analysis_20261214.txt). Every result file is byte-identical (md5) to the IAS
checkpoint `record.json` of the same tag, so nothing newer exists on the cluster. All L = 128 jobs completed to
χ = 1024. Every L = 256 and L = 512 job hit the 3-day limit (Slurm TIMEOUT) partway through its χ ladder. They were
resubmitted as `-r3` and resume from their checkpoints. On 2026-12-14 the two seeds jobs were running and the other
eight were pending.

### Ladder tops per run

For each run the table lists energy, discarded weight, variance per site, S̄₆ and the step in S̄₆ from the previous χ.
"Partial" is the last finished sweep of a stage that had not finished. Variance is not measured below χ = 768 at L = 512.

| tag | status | previous stage | last stage | partial | c_prof raw/smoothed |
|---|---|---|---|---|---|
| p153c_L128_P0_rand1540 | done | 768: −1290.1134159056, 4.0e-11, 2.0e-08, 1.8611 (+0.0020) | 1024: −1290.1134159298, 8.8e-12, 4.6e-09, 1.8614 (+0.0003) | – | 2.16/2.22 |
| p153c_L128_P0_prod30 | done | 768: −1290.1134159056, 3.9e-11, 2.0e-08, 1.8611 (+0.0020) | 1024: −1290.1134159298, 8.8e-12, 4.6e-09, 1.8614 (+0.0003) | – | 2.16/2.22 |
| p153c_L128_P1_rand1541 | done | 768: −1290.1134109250, 3.6e-11, 1.8e-08, 1.8528 (+0.0018) | 1024: −1290.1134109469, 8.1e-12, 4.1e-09, 1.8531 (+0.0003) | – | 2.17/2.22 |
| p153c_L128_P1_prod29 | done | 768: −1290.1134109250, 3.5e-11, 1.8e-08, 1.8528 (+0.0018) | 1024: −1290.1134109469, 8.1e-12, 4.1e-09, 1.8531 (+0.0003) | – | 2.17/2.22 |
| p153c_L256_P0_rand1560 | timed out | 512: −2570.2570970370, 1.3e-09, 8.8e-07, 2.0486 (+0.1113) | 768: −2570.2571001936, 3.7e-10, 2.3e-07, 2.0831 (+0.0345) | χ 1024 sw 0: −2570.2571008192, 9.3e-11, S̄₆ 2.0913 | 1.99/1.96 |
| p153c_L256_P0_prod58 | done (ladder ends at 768) | 512: −2570.2570970676, 1.2e-09, 8.6e-07, 2.0350 (+0.1101) | 768: −2570.2571001928, 3.7e-10, 2.3e-07, 2.0829 (+0.0479) | – | 1.99/1.96 |
| p153c_L256_P1_rand1561 | timed out | 768: −2570.2571184398, 3.5e-10, 2.2e-07, 2.0827 (+0.0278) | 1024: −2570.2571190098, 1.3e-10, 8.2e-08, 2.0899 (+0.0072) | – (χ 1536 not begun) | 2.08/2.05 |
| p153c_L256_P1_prod57 | timed out | 384: −2570.2571098333, 2.6e-09, 2.0e-06, 2.0192 (+0.0739) | 512: −2570.2571154845, 1.2e-09, 8.6e-07, 2.0550 (+0.0358) | χ 768 sw 0: −2570.2571186100, 1.9e-10, S̄₆ 2.0828 | 1.77/1.74 |
| p153c_L512_P0_rand1650 | timed out | 384: −5130.5443887882, 2.9e-09, –, 1.9774 (+0.1728) | 512: −5130.5444080940, 2.0e-09, –, 2.1359 (+0.1585) | χ 768 sw 0: −5130.5444234768, 4.5e-10, S̄₆ 2.2267 | 0.72/0.70 |
| sym40_L128_P0_rand4010 | done | 768: −1290.1231027470, 2.6e-11, 1.1e-08, 1.8197 (+0.0014) | 1024: −1290.1231027616, 5.5e-12, 2.6e-09, 1.8199 (+0.0002) | – | 2.17/2.22 |
| sym40_L128_P0_prod26 | done | 768: −1290.1231027469, 2.6e-11, 1.1e-08, 1.8197 (+0.0014) | 1024: −1290.1231027616, 5.5e-12, 2.6e-09, 1.8199 (+0.0002) | – | 2.17/2.22 |
| sym40_L128_P1_rand4011 | done | 768: −1290.1231207186, 2.9e-11, 1.3e-08, 1.8326 (+0.0016) | 1024: −1290.1231207357, 6.3e-12, 3.1e-09, 1.8328 (+0.0002) | – | 2.17/2.22 |
| sym40_L128_P1_prod27 | done | 768: −1290.1231207186, 2.8e-11, 1.3e-08, 1.8326 (+0.0016) | 1024: −1290.1231207357, 6.3e-12, 3.1e-09, 1.8328 (+0.0002) | – | 2.17/2.22 |
| sym40_L256_P0_rand4030 | timed out | 512: −2570.2769978510, 1.1e-09, 7.1e-07, 2.0324 (+0.0337) | 768: −2570.2770003195, 3.0e-10, 1.7e-07, 2.0579 (+0.0255) | χ 1024 sw 1: −2570.2770007838, 1.0e-10, S̄₆ 2.0642 | 2.01/1.99 |
| sym40_L256_P0_prod52 | done (ladder ends at 768) | 512: −2570.2769978500, 1.1e-09, 7.1e-07, 2.0324 (+0.0337) | 768: −2570.2770003192, 3.0e-10, 1.7e-07, 2.0579 (+0.0255) | – | 2.01/1.99 |
| sym40_L256_P1_rand4031 | timed out | 768: −2570.2770066301, 2.9e-10, 1.7e-07, 2.0558 (+0.0244) | 1024: −2570.2770070766, 1.0e-10, 5.9e-08, 2.0619 (+0.0060) | – (χ 1536 not begun) | 2.08/2.06 |
| sym40_L256_P1_prod51 | timed out | 384: −2570.2769997504, 2.2e-09, 1.6e-06, 2.0001 (+0.0759) | 512: −2570.2770042509, 1.0e-09, 6.8e-07, 2.0314 (+0.0314) | χ 768 sw 1: −2570.2770066353, 2.8e-10, S̄₆ 2.0561 | 1.81/1.78 |
| sym40_L512_P1_rand4151 | timed out | 384: −5130.5846677462, 2.5e-09, –, 1.9366 (+0.1568) | 512: −5130.5846832990, 1.7e-09, –, 2.0994 (+0.1627) | – (χ 768 sweep 0 unfinished after 20 h) | 0.66/0.65 |
| four_L128_P0_rand7000 | done | 768: −133.5645016542, 5.5e-10, 6.3e-09, 1.8551 (+0.0021) | 1024: −133.5645017604, 1.4e-10, 1.5e-09, 1.8556 (+0.0005) | – | 2.44/2.61 |
| four_L128_P0_rand7010 | done | 768: −133.5645016542, 5.5e-10, 6.3e-09, 1.8551 (+0.0024) | 1024: −133.5645017604, 1.4e-10, 1.5e-09, 1.8556 (+0.0005) | – | 2.44/2.61 |
| four_L128_P1_rand7001 | done | 768: −133.5642916819, 5.8e-10, 6.7e-09, 1.8276 (+0.0012) | 1024: −133.5642917939, 1.4e-10, 1.6e-09, 1.8278 (+0.0002) | – | 2.23/2.32 |
| four_L128_P1_rand7011 | done | 768: −133.5642916819, 5.8e-10, 6.7e-09, 1.8276 (+0.0012) | 1024: −133.5642917939, 1.4e-10, 1.6e-09, 1.8278 (+0.0002) | – | 2.23/2.32 |
| four_L256_P0_rand7100 | timed out | 768: −266.4177122319, 4.4e-09, 6.4e-08, 2.0485 (+0.0175) | 1024: −266.4177145664, 1.6e-09, 2.2e-08, 2.0534 (+0.0049) | χ 1536 sw 0: −266.4177154952, 2.1e-10, S̄₆ 2.0555 | 2.13/2.11 |
| four_L256_P1_rand7101 | timed out | 768: −266.4177914018, 4.5e-09, 6.6e-08, 2.0575 (+0.0176) | 1024: −266.4177937991, 1.6e-09, 2.3e-08, 2.0625 (+0.0049) | χ 1536 sw 0: −266.4177947541, 2.1e-10, S̄₆ 2.0646 | 2.12/2.10 |

Stop rule (|ΔE| < max(1e-9, 1e-11 L) and |ΔS̄₆| < 2e-4 between the last two sweeps):
- At L = 128 every χ = 1024 stage ended within 2 sweeps.
- At L = 256, p153c P1 and sym40 P1 met it at χ = 768 and 1024.
- p153c P0 at χ = 768 ended at its sweep maximum with ΔS̄₆ = −2.1e-4 (rand) and +2.6e-4 (prod).
- The four-term L = 256 stages ended at their sweep maximum with |ΔE| ≈ 6.5e-9.

### What is converged

- [numerical] **L = 128, all three models, both sectors: converged.**
  - The S̄₆ step from χ = 768 to 1024 is 0.0002 to 0.0005, and the discarded weight is 5e-12 to 1.4e-10.
  - The variance per site is 1.5e-9 to 4.6e-9.
  - Random and product starts (two random seeds for the four-term chain) agree at χ = 1024 to |ΔE| ≤ 1.8e-11 and
    |ΔS̄₆| ≤ 2.4e-7.
- [numerical] **L = 256, P1 sector of p153c and sym40_n316 at χ = 1024: inside the registered entropy tolerance, not
  converged in variance.**
  - The S̄₆ step from χ = 768 to 1024 is +0.0072 and +0.0060.
  - The variance per site is 8.2e-8 and 5.9e-8, about 20 times the L = 128 value.
  - χ = 1536 has not started.
- [numerical] **Not yet converged:**
  - L = 256 P0 for both large-blockade models has only finished χ = 768. Its S̄₆ step there is 0.035 and 0.026. The partial χ = 1024 sweeps have already moved S̄₆ by +0.008 and +0.006.
  - The four-term L = 256 runs finished χ = 1024 with a step of 0.0049, inside the tolerance. Sweep 0 of χ = 1536 has moved S̄₆ by another +0.002.
  - **L = 512 is far from converged.** It has only finished χ = 512, with S̄₆ still rising by 0.16 per stage. Its c_prof is 0.7. The repository's χ = 2048 values are S̄₆ = 2.3195 and 2.2940, against our 2.136 and 2.099.

### Ground states and agreement with the repository

- [numerical] At matched χ the energies agree with the repository's codes to the 1e-10 level:
  - p153c L = 128 at χ = 512: −1290.1134157016 (rand) and −1290.1134157020 (prod) here, against C190g's −1290.1134157022.
  - sym40_n316 L = 128 at χ = 512: −1290.1231026155 here and in the repository.
  - L = 256 at χ = 1024: the partial sweeps already lie at or below C190g's χ = 1024 energies. p153c P0 is 4e-8 below. sym40 P0 is 1.5e-9 below.
  - The L = 256 χ = 1536 references (C190x1536) are 1.9e-7 to 2.5e-7 below our χ = 1024. That is consistent with their larger χ.
- [numerical] Four-term chain:
  - At L = 128 we get E = −133.5645017604 (P0), against the repository's −133.5645017600 (TeNPy, C190). Its central-quarter S̄ is 1.84252, against 1.84253.
  - At L = 256 we get −266.4177145664 (P0) and −266.4177937991 (P1). §9.216 gives −266.4177145646 (P0) and −266.4177937971 (P1). Our S̄₆ is 2.0534 and 2.0625, against 2.0534 and 2.0625.
  - So the ground-state parity flips from even at L = 128 to odd at L = 256, as §9.216 found.
- [numerical] The ground sector is the repository's at every size:
  - p153c: P0 at L = 128, by 5.0e-6; P1 at L = 256, by 1.8e-5 at χ = 1024 against the P0 partial.
  - sym40_n316: P1 at L = 128, by 1.8e-5; P1 at L = 256, by 6.3e-6.
- [numerical] Start dependence. No run fell into a higher metastable state.
  - At L = 128 all starts coincide, as above.
  - At L = 256 in P1 the random and product starts agree to |ΔE| ≤ 2.0e-9 and |ΔS̄₆| ≤ 3e-5 at χ = 512.
  - In P0 at χ = 768 the agreement is 3.6e-10 and 3.5e-6 for sym40. For p153c it is 7.8e-10 and 1.9e-4, because that stage ended unconverged.
  - The p153c P0 starts still differed by 3e-8 in energy and 0.014 in S̄₆ at χ = 512.

### c from the L = 128 profile

[numerical] The Calabrese–Cardy fit over l ∈ [L/4, 3L/4] at χ = 1024 reads as follows.
- p153c and sym40_n316: 2.16 to 2.17 raw and 2.22 four-cut smoothed, in both sectors.
- Four-term chain: 2.44/2.61 (P0) and 2.23/2.32 (P1).
- At L = 256 and χ = 1024 the P1 runs read 2.08 (p153c) and 2.08 (sym40). §9.192 gives 2.08 and 2.09.

The profile estimate falls from L = 128 to 256 toward 2. At L = 128 it is above 2 by the same amount in both models and both sectors.

### Preliminary c_two(128 → 256)

L = 128 is taken at χ = 1024, converged. L = 256 is taken at the χ shown. All values use W = 6 unless stated.

| model | branch | L = 256 state | c_two at W = 1 / 6 / 12 / central quarter | status |
|---|---|---|---|---|
| p153c | ground (128 P0 → 256 P1) | χ 1024 | 1.944 / **1.978** / 2.013 / 1.984 | L = 256 step 0.0072, inside the tolerance; variance not converged; χ 1536 pending |
| p153c | P1 → P1 | χ 1024 | 2.019 / 2.050 / 2.083 / 2.054 | same |
| p153c | P0 → P0 | χ 768 (χ 1024 sweep 0) | 1.894 / 1.920 / 1.954 / 1.929 (W = 6 partial: 1.991) | not converged |
| sym40_n316 | ground (128 P1 → 256 P1) | χ 1024 | 1.952 / **1.983** / 2.017 / 1.987 | L = 256 step 0.0060, inside the tolerance; variance not converged; χ 1536 pending |
| sym40_n316 | P0 → P0 | χ 768 (χ 1024 sweep 1) | 2.035 / 2.061 / 2.094 / 2.065 (W = 6 partial: 2.115) | not converged |
| four-term | P1 → P1 | χ 1024 (χ 1536 sweep 0) | 2.006 / 2.031 / 2.032 / 2.026 (W = 6 partial: 2.049) | step 0.0049 |
| four-term | P0 → P0 | χ 1024 (χ 1536 sweep 0) | 1.548 / 1.712 / 1.776 / 1.762 (W = 6 partial: 1.730) | step 0.0049 |
| four-term | ground (128 P0 → 256 P1) | χ 1024 | 1.617 / 1.790 / 1.851 / 1.838 | mixes parities |

Readings:

- [numerical] On the ground branch at the largest χ reached at both sizes, the large-blockade bonds read 1.978
  (p153c) and 1.983 (sym40_n316). §9.192 reported 1.998 and 1.999 at the same χ = 1024 for L = 256. Our S̄₆(256) equals the value those numbers imply: 2.0899 and 2.0619 here, against 2.0899 and 2.0619 there. The difference comes entirely from L = 128:
  - The repository used χ = 512 at L = 128 (S̄₆ = 1.8591 and 1.8310).
  - Our converged χ = 1024 values are higher by 0.0023 and 0.0018, which lowers c_two by 0.020 and 0.016.
  - The L = 256 entropy still rises with χ. The repository's χ = 1536 values (2.0938 and 2.0650) combined with our converged L = 128 would give 2.012 and 2.010. That is a projection; our own χ = 1536 runs will test it.
  - So the reproduction at present supports c_two(128 → 256) between 1.98 (a lower bound, L = 256 at χ = 1024) and about 2.01.
- [numerical] Sector-resolved readings spread more than the ground branch does:
  - p153c P1 reads 2.05.
  - sym40 P0 reads 2.06, rising to 2.12 in the partial χ = 1024 sweep.
  - The P0 sectors at L = 256 are not converged, so the sector spread is not yet a result.
- [numerical, correction to §9.216] At the four-term chain's even parity, §9.216 quotes c(128 → 256) = 1.83 from S̄ = 2.0534 at L = 256 and attributes most of the gap to TeNPy's 1.76 to χ convergence. The data here say that gap is a mismatch of estimators, not of convergence:
  - 2.0534 is S̄₆ at L = 256. Our central-quarter value there is 2.0461, which is exactly TeNPy's number.
  - 1.83 pairs that S̄₆ with the L = 128 central-quarter value 1.8425 (S̄₆ at L = 128 is 1.8556).
  - With one estimator at both sizes the even sector reads 1.71 (W = 6) or 1.76 (central quarter), the latter equal to TeNPy's.
  - The odd sector reads 2.03 at either estimator, as §9.216 says.
  - The four-term two-size readings depend strongly on parity, and the ground parity flips between the sizes. A two-size c_two there needs more sizes or a parity-aware fit.
- L = 512: no c_two(256 → 512) can be read yet. At matched χ = 512 it is 0.4 to 0.7, a pure truncation artefact.

### Correlators at L = 128 (χ = 1024)

These are envelope fits of block maxima over r ∈ [8, L/2], from i₀ = L/4 and i₀ = L/8; see the full output. With r ≤ 64 the power-law and exponential fits differ in rms by at most a factor of about 2. This is an indication only, not a test.

- [numerical] p153c and sym40_n316, both sectors:
  - Single-particle G₁: power-law exponent 0.18 (i₀ = L/4) and 0.23 (L/8), rms 0.03 and 0.016. The exponential fit is slightly worse, and its correlation length of 128 to 190 sites is at least L.
  - Normal pair ⟨P†P⟩ at d = 2, 3: exponents 0.62 to 0.72, rms 0.03 against 0.06 to 0.08 for the exponential.
  - Connected ⟨nn⟩: exponents 1.05 to 1.18, power preferred.
  - None of these decays shows a correlation length shorter than the chain.
  - The pair exponent is consistent with the C193b values 0.63 to 0.68 quoted in §9.224, from a different estimator.
- [numerical] Anomalous correlators, large-blockade bonds:
  - ⟨b b⟩ has a mean envelope of about 4e-3 (p153c) and 5e-3 to 1e-2 (sym40) that is nearly flat over r ≤ 64, with exponents −0.04 to 0.24 and rms up to 0.2.
  - The charge-four ⟨P P⟩ is about 1e-4, 2% of the normal pair correlator. Its envelope is flat within noise, with rms 0.1 to 0.4 in log, so neither form fits and no decay law can be assigned at this size.
  - The mean ratio |⟨PP⟩| / |⟨P†P⟩| over r ∈ [L/8, L/2] from i₀ = L/4 is 0.0214 (p153c) and 0.0240 (sym40), a ratio of 0.89. That is in the direction of §9.224's "5 to 15% below".
  - From i₀ = L/8 the same ratio is 1.07 to 1.41. So this crude amplitude is reference-dependent and is not a coupling measurement; §9.224's calibrated estimator is the relevant one.
- [numerical] Four-term chain: G₁ exponent 0.28 to 0.41, connected ⟨nn⟩ 1.0 to 1.26 (from i₀ = L/4 the exponential fits better, with correlation length 24 to 28), and pair 0.34 to 0.90. The fits here are noisy, with rms 0.1 to 0.25.
- [numerical] Unlike the large-blockade bonds, the four-term chain's charge-four ⟨P P⟩ is as large as the normal pair correlator: the ratio is 0.7 to 1.0. It decays at least as slowly, with exponents mostly 0.18 to 0.33 (one fit gives 1.08). Strong anomalous pair-pair correlations at V/Δ = 4 bear on open item 6, the quartet's relevance at the four-term point. Calibrating this needs larger L.

### What the `-r3` runs must deliver

- **L = 256, all six large-blockade jobs and both four-term jobs.**
  - Finish χ = 1024 in P0 and χ = 1536 in every sector, with the S̄₆ step from 1024 to 1536 below 0.01 and, ideally, the stop rule met.
  - Bring the variance per site down from about 6e-8 toward the L = 128 level.
  - Then re-read c_two(128 → 256) on the ground branch. The test is whether it lands near the projected 2.01 or stays at 1.98.
  - The seeds jobs must finish χ = 768 in P1 (prod57, prod51) for the start-spread check at that χ.
  - Measured per-sweep cost at L = 256 is 7 to 12 h at χ = 1024 and 14 h at χ = 1536 (four-term, sweep 0). The large-blockade χ = 1536 sweeps are likely 20 to 30 h. Two to three such sweeps fit in one or two further 3-day allocations.
- **L = 512, both jobs.** They must reach χ = 1536 with the S̄₆ step below 0.01 before any c_two(256 → 512) is read.
  - **Feasibility flag.** One χ = 768 sweep took 17.1 h (p153c). The sym40 χ = 768 sweep 0 did not finish in the last 20 h of its allocation, and that work was lost, because checkpoints are written only after each sweep.
  - Scaling by the measured L = 256 ratios (χ 768 → 1024 about 1.5×, 1024 → 1536 about 2.2×) gives about 26 h per sweep at χ = 1024 and 55 to 65 h at χ = 1536.
  - A single χ = 1536 sweep at L = 512 would then nearly fill a 3-day allocation, and the ladder to χ = 1536 would take roughly 10 to 15 days of 16-CPU wall time.
  - Unless checkpointing within a sweep, or a shorter ladder (for example χ = 768 → 1536 directly), is adopted, L = 512 at χ = 1536 is at risk of never completing a sweep.
  - The repository's own L = 512 readings came from GPU/χ = 2048 runs (§9.199, §9.203). Matching them independently at L = 512 on CPU is the expensive part of this reproduction.
  - (2026-12-14) Mid-sweep checkpointing is now in place, and the ladder has been shortened. See "L = 512 plan" below.

## L = 512 plan (2026-12-14, not yet submitted)

Claude Opus 5.5 subagent.

### Measured sweep costs

Wall time per sweep at L = 512 on 16 CPUs, from the checkpoint records:

| χ | 256 | 384 | 512 | 768 |
|---|---|---|---|---|
| hours per sweep | 1.0–1.5 | 3.2–4.1 | 6.7–8.7 | 17.1 (p153c, sweep 0) |

Projections from the L = 256 ratios:
- χ = 1024: 1.47 to 1.52 times χ = 768, about 26 h (22–30 h) per sweep.
- χ = 1536: 2.0 to 2.2 times χ = 1024, about 52–60 h per sweep.

Stage measurements take minutes (variance 3 min at L = 256, χ = 1024).

### Why fewer sweeps per stage

At L = 512 the stop rule never fired, and every stage ran its four sweeps. Extra sweeps at fixed χ moved S̄₆ less than the next χ step did:
- At χ = 512, sweeps 1 to 3 added +0.024, +0.010 and +0.007 to S̄₆ (p153c). For sym40 they added +0.028, +0.014 and +0.010.
- The χ = 512 → 768 step added +0.09 in its first sweep.

### Ladder

Stages 32 to 512 are finished and unchanged. The rest of the ladder is:
- **χ = 768: one sweep.** p153c has done it already, so on resume that stage ends at once and is measured, without another sweep. For sym40 it is a new 17–18 h sweep.
- **χ = 1024: two sweeps.**
- **χ = 1536: one sweep.**

The work runs in two phases:
- **Phase 1** (`jobs/<name>.job.json`, plan to χ = 1024, 100G): correlators are measured at χ = 1024.
- **Phase 2** (`jobs/<name>_x1536.job.json`, the same plan plus χ = 1536, 230G): it continues the same checkpoint. Any unfinished phase-1 sweep is completed first.

The plan change is recorded in `plan_history`. `make_plans.py` regenerates these files.

### Wall time

| job | phase 1 (3-day limit) | phase 2 (3-day limit) |
|---|---|---|
| p153c_L512_P0 | χ 768 stage end + 2 × χ 1024 ≈ 53 h | 1 × χ 1536 ≈ 55–62 h |
| sym40_L512_P1 | 1 × χ 768 + 2 × χ 1024 ≈ 72 h | rest of phase 1, if any, + 1 × χ 1536 ≈ 57–66 h |

If sym40's phase 1 overruns, its last χ = 1024 sweep is checkpointed at the deadline (exit 75), and phase 2 completes it. A third, short job is needed only if the sweeps run more than about 10 % slower than projected.

### Memory

Measured MaxRSS of the old code:
- 40 GB (p153c) and 36 GB (sym40) at L = 512, χ = 768.
- 55 GB at L = 256, χ = 1024.
- 74.5 GB at L = 256, χ = 1536.

The new code frees passed environments. On the membench job (L = 64, χ ≤ 256) the old code's MaxRSS was 649 MB and the new code's 549 MB. The final energy and entropy profile were identical (differences 0.0), and so was the wall time.

Taking 0.7 of the old code's χ² scaling gives projected peaks of about 50 GB at χ = 1024 and about 112 GB at χ = 1536. Requests are about twice that:
- 100G for phase 1.
- 230G for phase 2.

**Re-size phase 2 from measurement before submitting it:** mem ≈ 2 × 2.25 × MaxRSS(phase 1).

Disk: a χ = 1536 checkpoint is about 19 GB, with a second copy while it is written. The quota is 1 TB, with 76 GB used.

### What it delivers

The plan gives S̄₆ at L = 512 for χ = 512, 768, 1024 and 1536 (the last after one sweep). From these it gives:
- c_two(256 → 512) at matched χ = 768 and 1024;
- an extrapolation of S̄₆ in χ, compared with the repository's χ = 2048 values (2.3195 for p153c, 2.2940 for sym40).

The L = 512 χ = 1024 entropy will probably still lie 0.03–0.05 below χ = 2048. A matched-χ c_two at χ = 1024 is therefore a lower bound, not a converged value.

### Submit commands

Do not submit these while the same tag runs. The lock file refuses a duplicate, but do not rely on it.

```
python3 tools/typhon/typhon.py submit d2c2-indep-p153c-l512-p0-20261211-r4 contrib/typhon_d2_c2_reproduction_20261211/jobs/p153c_L512_P0.job.json
python3 tools/typhon/typhon.py submit d2c2-indep-sym40-l512-p1-20261211-r4 contrib/typhon_d2_c2_reproduction_20261211/jobs/sym40_L512_P1.job.json
# after phase 1 of a tag has ended (COMPLETED, or FAILED 75:0 at the deadline), re-size mem, then:
python3 tools/typhon/typhon.py submit d2c2-indep-p153c-l512-p0-20261211-r5 contrib/typhon_d2_c2_reproduction_20261211/jobs/p153c_L512_P0_x1536.job.json
python3 tools/typhon/typhon.py submit d2c2-indep-sym40-l512-p1-20261211-r5 contrib/typhon_d2_c2_reproduction_20261211/jobs/sym40_L512_P1_x1536.job.json
```

QoS `long` on partition `typhon` allows 7 days, which would let one job run each phase-2 ladder, or both phases, in a single allocation. The 3-day limit was kept as requested.
- After the runs finish: fetch the newest run name of each job, rerun `python3 analyze.py runs/typhon/<run>/results ...`, and update this section.
