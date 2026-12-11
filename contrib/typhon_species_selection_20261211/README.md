# Typhon: PR8 species-selection tolerance at larger sizes (SU(n) label sector)

Claude Opus 5.5 for Sal Pace, 2026-12-11. Status: **all production runs COMPLETED 0:0; results analysed below (§ Results).**
Nothing has had human review.

## Question

PR8 ([overlap_r6 README](../d4_nn_unbounded_20261211/overlap_r6/README.md) item 5,
[manybody §2](../d4_nn_unbounded_20261211/overlap_r6/manybody/README.md)): with exactly conserved labels, the
ground state is the minimum over all species contents of E(content) + Σ_a ε_a N_a. All n species stay occupied only
while the spread of the species self-energies ε_a stays below a tolerance Δε_c. The round-6 claim is
Δε_c ≈ (16–18) J_s / n² in the label (squeezed) sector, from SU(n) Heisenberg ring ED at N ≤ 20 (n = 2), 15 (n = 3),
12 (n = 4), 10 (n = 5), 6 (n = 6). manybody §4 itself flags that this is "an approximate fit at small N, not an
asymptotic result": n = 3 is non-monotone in N and n = 5 halves from N = 5 to N = 10. Any family whose growing c
relies on n separately conserved label species with SU(n)-like exchange must hold its species self-energies equal to
this tolerance. Whether the d = 7/8 payload families are of this type is not established here: their c comes from
Fermi points of a conserved payload band (corrected after adversary, see adversary/ATTACK.md A2(e)). The requirement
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

## Results (production, 2026-12-11)

### Runs

| run (`runs/typhon/…`) | Slurm | (n, N) | elapsed | node |
|---|---|---|---|---|
| `chiral-species-smoke-20261211T145420Z` | 17963983 | reference points + n = 7, 8 at N = n | 0:02:29 | typhon-node1 |
| `chiral-species-n3_N16-18-20261211T145753Z` | 17963997 | 3: 16–18 | 1:37:27 | typhon-node1 |
| `chiral-species-n4_N13-16-20261211T145753Z` | 17963998 | 4: 13–16 | 5:26:28 | typhon-node1 |
| `chiral-species-n5_N11-14-20261211T145753Z` | 17964000 | 5: 11–14 | 2:29:27 | typhon-node6 |
| `chiral-species-n5_N15_s0of2-20261211T145753Z` | 17964001 | 5: 15, shard 0/2 | 5:05:33 | typhon-node6 |
| `chiral-species-n5_N15_s1of2-20261211T145753Z` | 17964002 | 5: 15, shard 1/2 | 5:40:41 | typhon-node6 |
| `chiral-species-n6-8_N7-12-20261211T145753Z` | 17964003 | 6: 7–12, 7: 8–12, 8: 9–12 | 2:41:05 | typhon-node6 |

All are COMPLETED with exit 0:0 (`accounting.psv` in each run directory). The two n = 5, N = 15 shards were merged
with `pr8_big.py combine` into `runs/typhon/pr8_n5_N15_combined.jsonl` (1.03e9 states, 10.8 CPU-hours). The
`resumetest-*` runs only test checkpointing and are not used here. `runs/` is not in Git; the numbers below are
the record.

### Checks (`analyze_results.py`, pure Python, ≈ 3 min on the Mac)

* **Residuals.** Every energy line was checked. The largest ‖Hv − Ev‖ over all contents of all (n, N) is
  1.16e-9 (n = 4, N = 16). Dense sectors are ≤ 1e-14. The old `heis_pr8.jsonl` file stores no residuals, but its
  energies agree with the smoke rerun to ≤ 4e-14.
* **Label-permutation symmetry.** The solver stores only sorted contents, so this was tested directly. An
  independent pure-Python Lanczos on unsorted contents reproduces the stored sorted energy to ≤ 1.1e-14. The
  contents tested were (1,2,3), (2,1,3) at N = 6; (2,4,3); (1,3,2,2), (2,1,2,3); (2,2,1,3,2); (1,2,1,1,2,1),
  (2,0,2,1,2,1) at n = 6, N = 8; and (1,1,2,1,1,1,1) at n = 7, N = 8. The first five use smoke or reference data,
  the last three production data.
* **SU(n) consistency.** If content q dominates content p, the sector of p contains every SU(n) irrep of the
  sector of q, so E(p) ≤ E(q). The largest violation of this, over all pairs at all 42 (n, N), is 5.7e-14. That
  is a nontrivial test that no sector's Lanczos run converged to an excited state.
* **Reproduction.** Every old point agrees with the reference to ≤ 4e-14 in energy and ≤ 2e-13 in Dc.

### Table (old and new points)

Contents are listed as counts, largest first. "Ground content(s) at ε = 0" lists every content within 1e-8 of the
global minimum. "Highest weight" is the dominance-maximal content among them, which is the highest weight of the
ground SU(n) multiplet. src = heis_pr8 means the old reference file. smoke and prod mean the Typhon runs above.

| n | N | N/n | n∣N | Dc_lin | Dc_one | n²Dc_lin | n²Dc_one | takeover lin | takeover one | ground content(s) at ε=0 | highest weight | max resid | src | Δ vs other src |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 8 | 4.00 | yes | 4.0000 | 4.0000 | 16.00 | 16.00 | 80 | 80 | 44 | 44 | 8.9e-15 | smoke | heis_pr8 6e-15 |
| 2 | 12 | 6.00 | yes | 4.0000 | 4.0000 | 16.00 | 16.00 | 12,0 | 12,0 | 66 | 66 | — | heis_pr8 | — |
| 2 | 16 | 8.00 | yes | 4.0000 | 4.0000 | 16.00 | 16.00 | 16,0 | 16,0 | 88 | 88 | — | heis_pr8 | — |
| 2 | 20 | 10.00 | yes | 4.0000 | 4.0000 | 16.00 | 16.00 | 20,0 | 20,0 | 10,10 | 10,10 | — | heis_pr8 | — |
| 3 | 6 | 2.00 | yes | 1.3333 | 1.0000 | 12.00 | 9.00 | 330 | 330 | 222 | 222 | — | heis_pr8 | — |
| 3 | 9 | 3.00 | yes | 2.1796 | 1.8217 | 19.62 | 16.40 | 540 | 540 | 333 | 333 | 1.3e-14 | smoke | heis_pr8 2e-14 |
| 3 | 12 | 4.00 | yes | 1.8039 | 1.2397 | 16.24 | 11.16 | 750 | 660 | 444 | 444 | 6.0e-10 | smoke | heis_pr8 4e-14 |
| 3 | 15 | 5.00 | yes | 2.2406 | 1.7173 | 20.17 | 15.46 | 960 | 870 | 555 | 555 | 4.6e-10 | smoke | heis_pr8 2e-14 |
| 3 | 16 | 5.33 | no | 1.8265 | 1.3046 | 16.44 | 11.74 | 970 | 880 | 655 | 655 | 8.1e-10 | prod | — |
| 3 | 17 | 5.67 | no | 2.1803 | 1.6464 | 19.62 | 14.82 | 10,7,0 | 980 | 665 | 665 | 8.2e-10 | prod | — |
| 3 | 18 | 6.00 | yes | 1.7953 | 1.3500 | 16.16 | 12.15 | 10,8,0 | 990 | 666 | 666 | 1.1e-09 | prod | — |
| 4 | 8 | 2.00 | yes | 1.2958 | 0.7573 | 20.73 | 12.12 | 3320 | 3320 | 2222 | 2222 | 8.4e-11 | smoke | heis_pr8 1e-14 |
| 4 | 12 | 3.00 | yes | 1.1264 | 0.4955 | 18.02 | 7.93 | 5430 | 4440 | 3333 | 3333 | 5.5e-10 | smoke | heis_pr8 4e-14 |
| 4 | 13 | 3.25 | no | 0.9846 | 1.0185 | 15.75 | 16.30 | 5530 | 5440 | 4333 | 4333 | 9.2e-10 | prod | — |
| 4 | 14 | 3.50 | no | 1.2179 | 0.8017 | 19.49 | 12.83 | 6440 | 5540 | 4433 | 4433 | 7.8e-10 | prod | — |
| 4 | 15 | 3.75 | no | 1.0546 | 0.5414 | 16.87 | 8.66 | 6540 | 5550 | 4443 | 4443 | 1.1e-09 | prod | — |
| 4 | 16 | 4.00 | yes | 1.0015 | 1.0034 | 16.02 | 16.06 | 6640 | 6550 | 4444 | 4444 | 1.2e-09 | prod | — |
| 5 | 5 | 1.00 | yes | 1.1760 | 1.3820 | 29.40 | 34.55 | 22100 | 21110 | 11111 | 11111 | — | heis_pr8 | — |
| 5 | 10 | 2.00 | yes | 0.5836 | 0.5574 | 14.59 | 13.93 | 33310 | 33220 | 22222 | 22222 | 6.6e-10 | smoke | heis_pr8 2e-14 |
| 5 | 11 | 2.20 | no | 0.9707 | 0.3007 | 24.27 | 7.52 | 33320 | 33320 | 32222 | 32222 | 5.4e-10 | prod | — |
| 5 | 12 | 2.40 | no | 0.7042 | 0.1761 | 17.61 | 4.40 | 33330 | 33330 | 33222 | 33222 | 8.8e-10 | prod | — |
| 5 | 13 | 2.60 | no | 0.6829 | 0.7552 | 17.07 | 18.88 | 44320 | 43330 | 33322 | 33322 | 7.7e-10 | prod | — |
| 5 | 14 | 2.80 | no | 0.6155 | 0.5074 | 15.39 | 12.69 | 44420 | 44330 | 33332 | 33332 | 1.0e-09 | prod | — |
| 5 | 15 | 3.00 | yes | 0.7911 | 0.3762 | 19.78 | 9.41 | 54330 | 44430 | 33333 | 33333 | 1.1e-09 | prod | — |
| 6 | 6 | 1.00 | yes | 0.7747 | 1.0000 | 27.89 | 36.00 | 222000 | 211110 | 111111 | 111111 | 9.0e-15 | smoke | heis_pr8 6e-15 |
| 6 | 7 | 1.17 | no | 0.4305 | 0.4103 | 15.50 | 14.77 | 222100 | 221110 | 211111 | 211111 | 1.7e-10 | prod | — |
| 6 | 8 | 1.33 | no | 0.1630 | 0.1304 | 5.87 | 4.69 | 222200 | 222200 | 221111 | 221111 | 4.4e-10 | prod | — |
| 6 | 9 | 1.50 | no | 0.1026 | 0.0410 | 3.69 | 1.48 | 222210 | 222210 | 222111 | 222111 | 5.9e-10 | prod | — |
| 6 | 10 | 1.67 | no | 0.0000 | 0.0000 | 0.00 | 0.00 | 222220 | 222220 | 222220 222211 | 222220 | 7.2e-10 | prod | — |
| 6 | 11 | 1.83 | no | 0.5102 | 0.5596 | 18.37 | 20.15 | 333110 | 322220 | 222221 | 222221 | 6.4e-10 | prod | — |
| 6 | 12 | 2.00 | yes | 0.5435 | 0.4193 | 19.57 | 15.10 | 333210 | 332220 | 222222 | 222222 | 8.7e-10 | prod | — |
| 7 | 7 | 1.00 | yes | 0.6348 | 0.7530 | 31.11 | 36.90 | 2221000 | 2111110 | 1111111 | 1111111 | 8.0e-11 | smoke | — |
| 7 | 8 | 1.14 | no | 0.3288 | 0.3628 | 16.11 | 17.78 | 2222000 | 2211110 | 2111111 | 2111111 | 2.0e-10 | prod | — |
| 7 | 9 | 1.29 | no | 0.2150 | 0.1740 | 10.54 | 8.53 | 2222100 | 2221110 | 2211111 | 2211111 | 4.6e-10 | prod | — |
| 7 | 10 | 1.43 | no | 0.0833 | 0.0555 | 4.08 | 2.72 | 2222200 | 2222110 | 2221111 | 2221111 | 8.1e-10 | prod | — |
| 7 | 11 | 1.57 | no | 0.0574 | 0.0191 | 2.81 | 0.94 | 2222210 | 2222210 | 2222111 | 2222111 | 7.3e-10 | prod | — |
| 7 | 12 | 1.71 | no | 0.0000 | 0.0000 | 0.00 | 0.00 | 2222220 | 2222220 | 2222220 2222211 | 2222220 | 8.3e-10 | prod | — |
| 8 | 8 | 1.00 | yes | 0.4721 | 0.5858 | 30.21 | 37.49 | 22220000 | 21111110 | 11111111 | 11111111 | 5.2e-10 | smoke | — |
| 8 | 9 | 1.12 | no | 0.3094 | 0.3154 | 19.80 | 20.19 | 22221000 | 22111110 | 21111111 | 21111111 | 6.1e-10 | prod | — |
| 8 | 10 | 1.25 | no | 0.1764 | 0.1713 | 11.29 | 10.96 | 22222000 | 22211110 | 22111111 | 22111111 | 7.7e-10 | prod | — |
| 8 | 11 | 1.38 | no | 0.1263 | 0.0892 | 8.09 | 5.71 | 22222100 | 22221110 | 22211111 | 22211111 | 6.8e-10 | prod | — |
| 8 | 12 | 1.50 | no | 0.0484 | 0.0276 | 3.10 | 1.77 | 22222200 | 22222200 | 22221111 | 22221111 | 8.3e-10 | prod | — |

### Anomalies: Dc = 0 at (n, N) = (6, 10) and (7, 12), and very small Dc at incommensurate N

At (6, 10), E(2,2,2,2,2,0) = E(2,2,2,2,1,1) = −9.1178364540433 (difference 2e-14). At (7, 12),
E(2,2,2,2,2,2,0) = E(2,2,2,2,2,1,1) = −11.2531466986455. The all-species content *is* a ground content at ε = 0,
but only as a lower weight of an SU(n) multiplet whose highest weight leaves one species empty.

[numerical identification of the ground multiplet + proved implication; not reviewed] Let the ground multiplet's highest weight λ have λ_n = 0. Every
content p it contains satisfies p ≼ λ in dominance, so ε·λ < ε·p for any increasing spread. For Dc_one,
ε·λ = 0 < D·p_n. The depleted content therefore wins for every D > 0, and Dc = 0 exactly. This is not a numerical
failure. It is the SU(n) multiplet structure at a filling where the ground irrep has fewer than n rows.
This is specific to the untwisted periodic ring. On the open chain the (6, 10) ground content is (2,2,2,2,1,1)
alone, with n²Dc_lin = 13.65 and n²Dc_one = 5.48. In the ring's K = π momentum sector both are 21.41
(corrected after adversary, see adversary/ATTACK.md A4).

The other incommensurate points with N < 2n show the same effect weakly. The ground highest weight has all species,
but an irrep with a depleted highest weight lies just above it. This gives n²Dc between 0.9 and 6 at
(6, 8), (6, 9), (7, 10), (7, 11), (8, 11) and (8, 12). These are finite-size level crossings between SU(n)
multiplets. They set the finite-ring tolerance at that N. They do not measure a thermodynamic tolerance.

### Answers

**1. Does n²·Dc settle near 16–18 as N grows at fixed n?** Not cleanly. [numerical]

* n = 2: Dc_lin = Dc_one = 4 exactly at every even N. Here n²Dc = 16, and the takeover is the fully polarised
  content, so Dc is the saturation field. H = Σ P = Σ (1/2 + 2 S·S), so J_SS = 2 and h_sat = 2J_SS = 4
  [recalled: spin-1/2 Heisenberg saturation field]. This is the one point with a known thermodynamic value.
  (Corrected after adversary, see adversary/ATTACK.md A3.) On the ring, N − E_k ≤ 4k for every k because the bond
  singlet projector satisfies Π_s ≤ n↓_i + n↓_{i+1}. Equality needs a one-magnon momentum π, so Dc = 4 holds exactly
  only for even N [proved]. For odd N the ring gives 2 + 2cos(π/N) < 4, for example 3.879 at N = 9. The open chain
  at N = 12 gives 3.93 [numerical].
* n = 3, commensurate N = 6, 9, 12, 15, 18 (m = N/n = 2…6):
  * n²Dc_lin = 12.0, 19.6, 16.2, 20.2, 16.2. The even and odd values of m form two branches: even m stays at ≈ 16.2
    for m = 4 and 6, while odd m rises from 19.6 to 20.2.
  * n²Dc_one = 9.0, 16.4, 11.2, 15.5, 12.2. The even branch rises (9.0, 11.2, 12.2) and the odd branch falls
    (16.4, 15.5). They have not met by N = 18.
  * Incommensurate N = 16 and 17 lie inside the same ranges: 16.4/11.7 and 19.6/14.8.
* n = 4, commensurate N = 8, 12, 16:
  * n²Dc_lin = 20.7, 18.0, 16.0, falling monotonically.
  * n²Dc_one = 12.1, 7.9, 16.1, which is not monotone.
  * Incommensurate N = 13, 14, 15 give 15.7/16.3, 19.5/12.8 and 16.9/8.7.
* n = 5, commensurate N = 10, 15: n²Dc_lin = 14.6 and 19.8; n²Dc_one = 13.9 and 9.4. Incommensurate N = 11–14 give
  Dc_lin values of 15.4–24.3 and Dc_one values of 4.4–18.9.
* n = 6, commensurate N = 12: 19.6/15.1. No larger commensurate size was run.

Summary of the commensurate data, n = 3–6 [numerical]. At N/n ≥ 2, n²·Dc_lin lies in [12.0, 20.7] and n²·Dc_one
lies in [7.9, 16.4]. The low value 12.0 is the 6-site ring at n = 3. At N/n ≥ 3, n²·Dc_lin lies in [16.0, 20.2] and
n²·Dc_one still lies in [7.9, 16.4]. The quoted (16–18)/n² fits Dc_lin roughly, with an even/odd-in-m spread of about ±2.5,
and does not drift away from it up to N = 18 (n = 3), 16 (n = 4) and 15 (n = 5). It overstates Dc_one by up to a
factor of 2: n = 4, N = 12 gives 7.9, and n = 5, N = 15 gives 9.4. Dc_one is not the worst case over spreads
(corrected after adversary, see adversary/ATTACK.md A2). Over all ε ∈ [0, D]^n, an exact LP gives the following
commensurate worst cases. At N/n ≥ 3 the minimum is 7.9 (n = 4, N = 12, one raised) and the range is 7.9–16.4. The
worst case is 12.25 at n = 4, N = 16, below Dc_one there. At N/n = 2 it is 9.0–12.1, lower than Dc_one when two
species are raised at n = 5 and 6. None of the sequences is converged. Parity in m is still a 20–40 % effect for
Dc_lin and a factor of 2 for Dc_one at n = 4 at the largest N, so a limiting value cannot be read off [extrapolation would be needed and is not made].

**2. Scaling with n at comparable sites per species.** These are log-log least-squares effective exponents p in
Dc ∝ n^−p, all [numerical, 3–5 points each]:

| N/n | n range | p (Dc_lin) | p (Dc_one) |
|---|---|---|---|
| 1 | 5–8 | 1.88 | 1.83 |
| 2 | 3–6 | 1.49 | 1.25 |
| 2 | 2–6 | 1.80 | 1.95 |
| 3 | 3–5 | 2.00 | 3.16 |

Dc decreases with n at an effective power between 1.25 and 3.2. The data are consistent with 1/n² as an order-of-magnitude
law but do not fix the exponent. At N = n, n²Dc ≈ 28–37 for n = 5–8. That is the N/n = 1 finite-size value and is
not evidence for the asymptotic constant. Incommensurate points with N/n < 2 (all of n = 7, 8 beyond N = n) are
dominated by the multiplet crossings described above and cannot be used for n-scaling.

**3. Takeover content.** At the commensurate thresholds the content that takes over always empties exactly one
species, the top one (raised or highest ε). Under Dc_lin its particles go mostly to the lowest-ε species (e.g.
n = 3: (6,6,6) → (10,8,0); n = 4: (4,4,4,4) → (6,6,4,0); n = 5: (3,3,3,3,3) → (5,4,3,3,0)). Under Dc_one they
spread almost evenly over the remaining n − 1 species ((9,9,0), (6,5,5,0), (4,4,4,3,0)). (Corrected after
adversary, see adversary/ATTACK.md A5.) Below the threshold the raised species usually empties in a staircase, not
in one step. Examples: n = 3, N = 15, lin: (5,5,5) → (6,5,4) → (7,5,3) → (8,6,1) → (9,6,0); n = 4, N = 16, lin:
(4,4,4,4) → (5,5,3,3) → (6,4,4,2) → (6,6,4,0). Single-step drops occur only for Dc_one at (4,12), (5,10) and (5,15),
and at small N [numerical]. The data do not determine whether depletion is first order or continuous in the
thermodynamic limit. The n = 2 analogue, saturation, is continuous.

### Defensible statement of the tolerance

> [numerical; SU(n) Heisenberg ring H = J_s Σ P_{i,i+1} with untwisted periodic boundary conditions, exact
> diagonalisation of every content sector at n = 2–8 and N ≤ 18/16/15/12/12/12 for n = 3/4/5/6/7/8; no Bethe ansatz,
> no thermodynamic extrapolation.]
> At commensurate filling with at least three sites per species (n = 3–5), all n species remain in the ground
> content of this ring while the spread of the species self-energies stays below
> Δε_c ≈ (16–20)·J_s/n² for a linear spread, and below (8–16)·J_s/n² when a single species is raised. For the worst
> spread (exact LP over all ε ∈ [0, Δε]^n) the range is (8–16).
> With two sites per species (n = 3–6), the ranges are (12–21), (9–15) and (9–12) for the worst spread.
> The sequences in N oscillate with the parity of N/n and are not converged. At the same (n, N) the open chain, or a
> ring restricted to label momentum 0 or π (a proxy for the omitted charge twist), changes these thresholds by
> factors of 0.75–3.5 and can make them vanish (n = 5, N = 10, K = π). At n = 2 the value 16·J_s/n²
> (= the saturation field) is exact for every even N on the ring [proved]. On finite untwisted rings with N not
> divisible by n, the tolerance can be much smaller. It is exactly zero at (n, N) = (6, 10) and (7, 12), where the
> ground SU(n) multiplet's highest weight already has an empty species [numerical identification + proved
> implication]. The open chain at (6, 10) gives 13.65/5.48. (Statement corrected after adversary, see
> adversary/ATTACK.md.)

Consequences for PR8 and for any family whose c relies on n separately conserved label species:

* (Corrected after adversary, see adversary/ATTACK.md A2.) About 8·J_s/n² is the finite-size lower envelope over all
  spreads at commensurate N/n ≥ 3 on the untwisted ring. It is not 16–18. It is also not a safe design value: in
  the K = 0 sector n = 4, N = 12 gives 6.0, and the envelope is not converged in N. Any family should be checked
  against the worst spread, not only against a single detuned species.
* The filling should be commensurate (N a multiple of n). Otherwise, finite-size multiplet structure can remove
  the tolerance entirely on the untwisted ring.
* The 1/n² exponent itself is only supported at the level of effective exponents 1.25–3.2 over n ≤ 6.

Limits: finite N, with at most 6 sites per species at n = 3 and 3 at n = 5. These are PBC rings with no flux or
momentum resolution. The model is the squeezed label Hamiltonian only, with the charge-twist coupling omitted as in
manybody §4. The adversary's momentum-sector and open-chain runs show that this omission changes the finite-N
numbers at O(1) (corrected after adversary, see adversary/ATTACK.md A2(d)). A thermodynamic value needs the nested
Bethe ansatz of the SU(n) Sutherland model. That would give the zero-density chemical potential of the n-th species
in the SU(n−1) background. It has not been done.

Reproduce: `python3 contrib/typhon_species_selection_20261211/analyze_results.py --perm` from the repository root,
after fetching the runs listed above.

## Files

`pr8_big.py` (solver, combine, bench) · `analyze_results.py` (checks and table, pure Python) · `run.sh` (Typhon wrapper: `smoke`, or `n:N[,…] [i/k] [ncv]`) · `jobs/*.job.json` · `adversary/` (independent checks and verdicts, [ATTACK.md](adversary/ATTACK.md)).
