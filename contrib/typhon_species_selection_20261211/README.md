# Typhon: PR8 species-selection tolerance at larger sizes (SU(n) label sector)

Claude Opus 5.5 for Sal Pace, 2026-12-11. Status: **smoke verified; production submitted, results pending.**
Nothing has had human review.

## Question

PR8 ([overlap_r6 README](../d4_nn_unbounded_20261211/overlap_r6/README.md) item 5,
[manybody §2](../d4_nn_unbounded_20261211/overlap_r6/manybody/README.md)): with exactly conserved labels, the
ground state is the minimum over all species contents of E(content) + Σ_a ε_a N_a. All n species stay occupied only
while the spread of the species self-energies ε_a stays below a tolerance Δε_c. The round-6 claim is
Δε_c ≈ (16–18) J_s / n² in the label (squeezed) sector, from SU(n) Heisenberg ring ED at N ≤ 20 (n = 2), 15 (n = 3),
12 (n = 4), 10 (n = 5), 6 (n = 6). manybody §4 itself flags that this is "an approximate fit at small N, not an
asymptotic result": n = 3 is non-monotone in N and n = 5 halves from N = 5 to N = 10. Any family with n growing
labels (the d = 7/8 payload families included) must hold its species self-energies equal to this tolerance. That
holds only if the tolerance law is right in the first place. These runs test that law at larger N and up to n = 8.

## What is computed

`pr8_big.py` uses the same model and the same threshold definitions as
[heis_pr8.py](../d4_nn_unbounded_20261211/overlap_r6/manybody/heis_pr8.py): H = Σ_i P_{i,i+1} on an N-site ring
(J_s = 1), with the ground energy of every content (sorted partition of N into n parts).

* `Dc_lin`: linear spread ε_a = a·Δε/(n−1).
* `Dc_one`: one species raised, ε = (0,…,0,Δε).

Each is the largest Δε at which the global ground content still contains all n species. Bisection runs on [0, 40]
in 50 steps. The new code is matrix-free (one int32 neighbour table per bond), shardable and resumable. Its
threshold step is pure Python and also reports `n²·Dc` and the content that takes over at the threshold.

## Smoke run (verified)

`chiral-species-smoke-20261211T145420Z`, Slurm 17963983, COMPLETED 0:0 in 2 min 29 s on typhon-node1.
It reproduces every (n, N) in the reference
[data/heis_pr8.jsonl](../d4_nn_unbounded_20261211/overlap_r6/manybody/data/heis_pr8.jsonl). The energies of all
contents agree to ≤ 2.5e-14, and Dc_lin and Dc_one agree to ≤ 2e-13. Examples: n = 3, N = 15 gives Dc_lin = 2.240648,
Dc_one = 1.717258; n = 4, N = 12 gives 1.126384, 0.495486; n = 5, N = 10 gives 0.583584, 0.557383.
New tiny points: n = 7, N = 7 gives Dc_lin = 0.6348 (n²Dc = 31.1); n = 8, N = 8 gives Dc_lin = 0.4721 (n²Dc = 30.2).
At N = n these values are dominated by finite size. Threads do not help: a 5.7M-state matvec took 1.07 s, 0.94 s
and 0.76 s at 1, 2 and 4 threads, so production uses 1 CPU.
Results: `runs/typhon/chiral-species-smoke-20261211T145420Z/results/pr8_summary.jsonl`.

## Production jobs (`jobs/`)

| job | (n, N) | states (all contents) | mem | limit |
|---|---|---|---|---|
| n3_N16-18 | 3: 16, 17, 18 | 1.3e8 (max sector 1.7e7) | 8G | 8 h |
| n4_N13-16 | 4: 13–16 | 5.2e8 (max 6.3e7) | 32G | 24 h |
| n5_N11-14 | 5: 11–14 | 2.6e8 (max 3.4e7) | 16G | 16 h |
| n5_N15_s0of2, s1of2 | 5: 15, contents split by dimension | 1.03e9 (max 1.7e8), 5.1e8 each | 56G | 24 h |
| n6-8_N7-12 | 6: 7–12, 7: 8–12, 8: 9–12 | ≈ 3e8 (max 3e7) | 16G | 24 h |

Expected runtime: about (states × N × 11 ns × 100–150 matvecs) plus a build of about 2 µs per state. That is
≲ 1 h for n = 3, 2–4 h for n = 4, and 3–8 h per n = 5 shard if large arrays slow the gathers. The n = 5, N = 15 jobs
use ncv = 12 for memory. Sizes left out because they are too large without symmetry reduction: n = 3, N = 21 (max
sector 4e8); n = 4, N = 20; n = 6, N = 18; n = 7, N = 14 (6.8e8).

Unsharded jobs write `results/pr8_summary.jsonl` themselves. For N = 15, fetch both shards and combine locally.
That step needs Python only, no numpy:

```bash
python3 contrib/typhon_species_selection_20261211/pr8_big.py combine \
  runs/typhon/chiral-species-n5_N15_s*/results/energies_n5_N15_s*.jsonl --out /tmp/n5_N15.jsonl
```

## What the production runs decide

* Whether n²·Dc_lin tends to a constant for n = 3, 4, 5 as N grows (the 16–18 claim) or keeps falling with N. If it
  falls, the tolerance shrinks faster than 1/n² at fixed n.
* The n-dependence at fixed N/n (n = 3–6 at N = 2n–3n; n = 7, 8 only at N ≤ 12, which is incommensurate).
* Which content takes over at the threshold, and therefore which species is depleted first.

Caveats are inherited from manybody §4. The squeezed ring omits the charge-twist coupling, and these are
finite-N numbers. A thermodynamic value would come from the nested Bethe ansatz of the SU(n) Sutherland model, which
is not done here.

## Files

`pr8_big.py` (solver, combine, bench) · `run.sh` (Typhon wrapper: `smoke`, or `n:N[,…] [i/k] [ncv]`) · `jobs/*.job.json`.
