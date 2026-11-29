# IAS runs

| UTC submission | Run | Slurm | Resources | Purpose |
|---|---|---:|---|---|
| 2026-11-29 14:22 | `d7-micro-literal-20261129T1423Z` | 17809523 | 1 CPU, 2 GB, 5 minutes, typhon/physics/short | Normalized n=3 and n=4 full Fock projection. Deterministic. |

The [recipe](literal.job.json) includes both source and physical inputs,
and the previous numerical record used for comparison. Each verified snapshot includes the working-tree input bytes.

Job 17809523 completed on typhon-node11 in 2 s with exit 0:0. The largest
relative solve residual was 6.43e−16, the physical transitions had zero
leaks and the n=3 reference hopping and raw quartic matrix agreed to
3.47e−18 and 6.51e−19. The new n=4 full-Fock quadratic residual was
2.17e−19. The independent rational hopping comparison gave 1.05e−17
at n=3 and 2.09e−17 at n=4. [Allocation, output and snapshot
hashes](data/literal/).
