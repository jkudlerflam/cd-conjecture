# Calculations and reproducibility

No Team C IAS job was needed or launched. These are bounded finite-matrix
and local-coefficient calculations, not sustained many-body simulations.
The largest literal cluster has 2448 states; the independent auditor's
largest reconstructed carrier inverse has 36 dimensions and its explicit
CAR density matrix has 16 states. No central charge was fitted.

The manager reran all six scripts successfully in dependency order at
2026-11-28 23:56:53 UTC. The environment was Python 3.12.3, numpy 2.5.5 and
scipy 1.18.1, using `/tmp/quartet-20261125-venv/bin/python` with
OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. Python AST parsing and local
Markdown link checks also passed.

From the repository root, use a Python environment with numpy/scipy:

```sh
python3 contrib/unbounded_d9_ir_20261128/matching/matching.py
python3 contrib/unbounded_d9_ir_20261128/channels/check_channels.py
python3 contrib/unbounded_d9_ir_20261128/matching/d_team_point.py
python3 contrib/unbounded_d9_ir_20261128/channels/check_dpoint.py
python3 contrib/unbounded_d9_ir_20261128/matching/common_couplings.py
python3 contrib/unbounded_d9_ir_20261128/auditor/audit_checks.py
```

| Script | Measured process wall time, including interpreter startup | Check |
|---|---:|---|
| matching/matching.py | .318s | Physical carrier roots/slopes and finite-difference derivative comparison |
| channels/check_channels.py | .337s | Literal conversion through g^16, full Fock reconstruction, chiral tensors, exact mixed source |
| matching/d_team_point.py | .509s | Full finite-g K2, one-edge K4, filled-sea Hartree-Fock and converged density quadrature |
| channels/check_dpoint.py | .278s | Independent literal full finite-g chiral projection and marginal-channel classification |
| matching/common_couplings.py | .592s | D8 coefficient tests, conversion-tail bound, fixed finite-order local budget |
| auditor/audit_checks.py | .378s | Independently assembled clocks, carrier, Gaussian covariance, CAR and Wick traces |

The much smaller per-script computation times in their JSON files exclude
interpreter/import overhead. [verification.json](verification.json) records
all exit codes, stdout, versions, measured runtimes and SHA256 hashes of
the final scripts, outputs and imported model sources. No large data or
checkpoint file is included; the whole contribution is below 0.5 MB.

## Precision and convergence limits

The saved roots are numerical values, not interval certificates. Physical
slopes use Euclidean normalized null vectors, never congruence eigenvalues.
The literal K22/carrier hopping match has relative error below 8e-16;
the onsite comparison is limited by scalar subtraction. All Fock sectors
are retained, including higher-body residuals.

Manager QA rejected the initial D8 density quadrature difference 3.26e-4.
The corrected routine inserts panels near the narrow avoided crossings,
compares orders 128/256 and raises on differences above 1e-10. Final density
differences are 1.92e-15 at D8 and 1.27e-15 at Team D's point. The independent
16-state trace audit reproduces the Wick self-energy within 1.92e-24.
These checks validate finite-matrix computations and the Hartree-Fock
contraction, not Hartree-Fock accuracy for the full microscopic IR.

The D8 g=.13 vacuum quadratic loses its four roots; the replacement g=1e-4
retains four in the computed g^16 symbol. The finite Neumann tail bound is
recorded separately from floating-point and CAR-extraction uncertainty.
The sufficient local-budget example has h_L around 2.33e-185; it is an
arithmetic feasibility check, not a practical spectroscopy target.
