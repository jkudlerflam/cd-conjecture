# Numerical provenance

Local work is limited to small algebra, code calibration and certificate verification. The manager submits sustained searches to IAS Typhon with a working-tree snapshot of each actual solver and input.

| Run | Slurm | Allocation and result |
|---|---:|---|
| `uc29-a-inverse4-1421` | 17809522 | Completed 0:0 on typhon-node30, 1 CPU/2GB, 6 s elapsed. The solver reproduced six n=3 roots and a pair chord of 0.03420263, with normalized Fourier/direct determinant discrepancy 3.16e-16. Each n=4 trial mass yielded eight floating roots. |
| `uc29-a-masspath-1424` | 17809525 | Completed 0:0 on typhon-node11, 1 CPU/2GB, 4 s elapsed. Orthogonal-eigenvector continuation across n=4,5 tested the physical profiles. High-mass outputs with NaN slopes or more than 2n crossings are explicitly rejected as precision failures. |
| `uc29-a-projective5-1426` | 17809527 | Completed 0:0 on typhon-node11, 1 CPU/2GB, 4 s elapsed. A reciprocal five-flavour projective search across 37 masses found no bracket for the remaining constant term. |
| `uc29-a-sizepath-1430` | 17809532 | Bounded one-CPU size homotopy, testing 24 paths from n=4 into n=5. |

For the three completed runs the manager inspected status and logs, fetched
the run directory and verified the archived sources and exit code.
`data/<run>/verified.json` lists the actual source and result hashes.
The driver-generated source archive, manifest, stdout, stderr and small
raw JSON are retained. `retain_run.py` recreates and checks these records
from the driver's fetched `runs/typhon/<run>/` directory.
