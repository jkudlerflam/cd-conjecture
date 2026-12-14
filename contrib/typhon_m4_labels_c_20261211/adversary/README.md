# Adversary round on "Results (final data, analysed 2026-12-14)"

Claude Opus 5.5 (adversary agent), 2026-12-14. Independent code (does not import `analyze_c.py`). The fixes this
round applied to the parent README are marked "(corrected after adversary)".

## Runs and files

| what | run / Slurm | result |
|---|---|---|
| Every χ ladder dumped from raw JSON (`ladders.py`) | local | [ladders.txt](ladders.txt) |
| Bond-choice sensitivity of pair slopes and CC fits (`adv_bounds.py`) | local | [bounds.txt](bounds.txt) |
| ED: ground Z6 sector, composition and exact S_mid(L=48), L = 16–48, J = 0.25/0.5/1.0, c3 = 0.6667 and 0 (`adv_ed.py`) | m4labels-adv-ed-20261214T203903Z, Slurm 18057799, COMPLETED 0:0, 5 min, 4 CPU | [adv_ed.json](adv_ed.json) |
| Exact P(n_a) of the final χ = 1024 production MPS, from the IAS checkpoints, by generating function (`adv_compdist.py`) | m4labels-adv-compdist-20261214T203958Z, Slurm 18057800, COMPLETED 0:0, 3 min, 4 CPU | [compdist.json](compdist.json) |

Cross-checks: the ED reproduces every L = 48 DMRG energy and S_mid to all printed digits (e.g. J = 0.25 Z = 2:
−0.4562367733, S 2.7933; J = 1.0 Z = 0: −4.0983026502, S 2.5682). The MPS S_mid recomputed from the checkpoints and the
P(n_a) means match the JSON `Smid` and `Rtot` values exactly. Every table number in the Results section that I
recomputed (energies, ΔE, max|ΔS|, terr, S_mid, cCC, c_mid, the bounds, dip depths, the 1.6–21, 12–67 % and 3.6–15
ranges) reproduces.

## Verdicts

1. **Convergence passes at L48/64 and fails at L96/128 at χ = 1024: stands.** Add-on: the L ≥ 96 failure is mostly
   under-optimisation. Every L ≥ 96 stage hit the sweep cap, and at L = 128 S moves by 0.15 between χ = 512 and 1024
   while the truncation error is 5e−5. Discarded weight that small cannot account for that change.
2. **c undecided everywhere: stands.** It is now stronger. The CC "fit" at L = 48 uses three bonds, two of them
   distinct by reflection, and at L = 64 it uses three distinct bonds, so it only reflects the midpoint dip.
3. **Ground sector: weakened, with one error.** ED puts the **J = 1.0, L = 48 ground state in Z = ±2** (−4.1064461,
   2121 at 96.5 %), 0.0081 below the Z = 0 state used. The J = 1.0 "48 (Z 0)" entries are therefore excited-sector
   values. Ground-sector c_mid 48→64 = 0.42 (exact ED S_mid = 2.7958), not 5.16. The N mod 4 heuristic agrees with ED
   at N = 4 (Z = 0, all J) and N = 6 (Z = ±2, all J), with a tie at N = 2 (K3 inactive). Without K3, N = 6 has
   Z = 0 lowest, so the Z = 2 win is K3 + N, not N alone. The control's L = 48 ground sector (Z = 0, 1221) is now
   confirmed at J = 0.25. L ≥ 96 Z = 2 and J = 1.0 L = 64 Z = 2 remain unchecked. The "300–400 × ΔE" margin is
   actually 385–486 ×.
4. **Heuristic lower bounds 3.4–4.5: weakened.** (a) The monotone-in-χ premise is not guaranteed. In the converged
   L = 48 ladders, the χ = 128 stage overshoots the final S_mid by 0.007 (J = 0.5) and 0.049 (J = 1.0), with
   unrelaxed composition and the sweep cap reached. The premise holds empirically for all L ≥ 64 ladders. An
   overshoot of that size at L = 128 would lower the slope by about 0.4. (b) The result depends on which bond is
   used. For 64→128 at J = 0.25 / 0.5 / 1.0 the estimates are: midpoint 3.47 / 4.24 / 4.48; smoothed 3.36 / 3.97 /
   4.17; largest bond 3.24 / 3.69 / 3.87; central-half mean 3.39 / 3.58 / 3.66. The claim "at J = 0.5 and 1.0 the
   bound reaches 4" holds only for the dip-biased midpoint. The robust range is ≈ 3.2–4.5, and all values are
   still > 2, so "c ≈ 1, 2 do not drive the growth" survives as a heuristic. The 3-bond smoothing equals the mean
   of the midpoint and its neighbour, by reflection.
5. **Equal residue occupancy: stands, but half of it is symmetry.** Reflection (a → 3 − a) forces n0 = n3 and
   n1 = n2. Means alone cannot exclude a superposition of two-residue compositions such as 4400 + 0044 (both
   Z = 0). The exact P(n_a) does exclude it. The control states are single compositions (2222, 3333; Var < 1e−10).
   With K3 and Z = 0, the balanced composition carries 97–98 % (L64), 90–97 % (L96) and 80–93 % (L128) of the
   weight, with unimodal tails (Var 0.04–0.40, rising with L and falling with J). The Z = 2 L = 64 states are broad
   (Var ≈ 0.55–0.65).
6. **K3 effect vs control: stands.** Minor: 5.5e−4 (not 6e−4) to 9e−4 per particle. The L = 96 difference compares
   two unconverged energies, each still moving by about 1e−3.
7. **Against earlier claims: stands, with two fixes.** The L = 64 CC fits falling with J (4.74 / 2.44 / 1.54)
   follow the dip depth (0.06 / 0.12 / 0.13), so the parallel with the scoring thread is not evidence about c. The
   "3.6–15" sector factor is unchanged by the J = 1.0 correction (5.16 / 0.42 ≈ 12).
8. **What would decide it: weakened.** "A third converged size" was inconsistent with "only L = 64 converged in
   class". L = 32 (N = 4, ED-exact) is in the class, but it is tiny, so a clean series needs both L = 96 and
   L = 128. Before running χ > 1024, try more sweeps at χ = 1024 resumed from the checkpoints, since the stages hit
   the sweep cap.
