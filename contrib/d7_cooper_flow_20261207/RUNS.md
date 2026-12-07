# IAS reproduction

The manager submitted one deterministic IAS job through the repository Typhon wrapper. Slurm **17873215**, run `uc07-d-reciprocal-flow-20261207t2139z`, completed on **typhon-node8** on December 7, 2026, in **15 seconds**. Its allocation was one CPU and 2 GB for five minutes on partition `typhon`, account `physics`, QoS `short`. Exit was **0:0** with empty stderr. All seven calculation and audit steps passed. The manager fetched the run and verified the actual archive, source files, checksums, runtime and scientific outputs. No Team D jobs remain active. [Slurm row](run/accounting.psv) · [Stdout](run/stdout.txt) · [Runtime versions](run/runtime.json).

The recipe enumerates the physical literal kernel, rational seed and root certificate, project imports, both ODE solvers, the independent cone audit, the sea response and the momentum-patch calculation. All 18 listed source/input files and the two Typhon shell helpers matched the fetched archive. Its SHA-256 is `2cf5db5f27cee4f493b09cc61e662e8b9423a678c1141827060272ad78c83cf2`. The snapshot was taken from the working tree after the physical checkpoint `dd74d17e`. The cluster used Python 3.13.5, NumPy 2.1.3, SciPy 1.16.0 and mpmath 1.3.0. [Submission recipe](reciprocal.job.json) · [Manifest](run/manifest.json) · [Source and result verification](run/comparison.json).

| Check | IAS result |
|---|---:|
| Rational physical vertex and exact interval ODE outputs | Both byte-identical to the local certificates |
| Reduced RK4 trajectory and high-precision dispersion output | Both byte-identical to local results |
| Independent tensor pole, two tolerances, s units | .620176857520545 and .620176857521476 |
| Largest tensor-pole discrepancy across machines, s units | 8.0 × 10⁻¹⁶ |
| Largest total self-energy discrepancy across machines, g²τ units | 4.34 × 10⁻¹⁸ |
| Largest independent tensor versus rational vertex difference, g²τ units | 7.19 × 10⁻¹⁷ |

The integer interval solve took 10.18 s on the compute node. The numerical current audit, cone comparison and self-energy used the physical archived quartic. The fourth-conversion many-body coefficient was independently recomputed in rational arithmetic by the vertex stage. [Per-stage hashes and times](run/verification.json) · [IAS current tensor](run/IAS-current-audit.json) · [IAS cone check](run/IAS-cone-audit.json) · [IAS quadrature](run/IAS-filling.json).

From the repository root, the following commands reproduce the calculation or check a fetched copy. The numerical environment needs NumPy, SciPy and mpmath. The rational projection and validated ODE use the Python standard library.

~~~sh
python3 contrib/d7_cooper_flow_20261207/reproduce.py --output-dir /tmp/d7-cooper-reproduction
python3 tools/typhon/typhon.py fetch uc07-d-reciprocal-flow-20261207t2139z
python3 contrib/d7_cooper_flow_20261207/verify_run.py runs/typhon/uc07-d-reciprocal-flow-20261207t2139z
~~~
