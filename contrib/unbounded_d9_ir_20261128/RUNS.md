# Calculations and reproducibility

## Focused three-cell follow-up

Team C submitted no new IAS job. The accepted literal matrices come from
Team D's run `uc28-d-m3-polished-20261129t0003`, Slurm 17797422:
COMPLETED, exit 0:0, 82 seconds, one CPU, 4 GB. Its same-coefficient
predecessor 17797377 is retained as rejected provenance because its basis
was insufficiently orthonormal. The accepted data, accounting, manifest
and snapshot hash are copied under
`matching/threecell_inputs/polished_job17797422/`.

At 2026-11-29 00:14:07 UTC, the manager verified the following with Python
3.12.3, numpy 2.5.5 and scipy 1.18.1, one numerical worker:

| Check | Process wall time including imports | Outcome |
|---|---:|---|
| finite_cluster_gap.py | .073s | Rational positivity and finite-M3 isolation passed |
| channels/connected_fourth.py | .899s | Complete coefficient, literal n1 control and n2 tensor calculation passed |
| matching/reference_projection_check.py | .915s | Separate physical reference bands reproduce the two eta values |
| matching/threecell_budget.py, rejected raw input | .847s | Unpolished matrices rejected as required |
| matching/threecell_budget.py, accepted polished input | .865s | Full-Fock K2+K4 comparison and uncertainty algebra passed |
| auditor/m3_audit_checks.py | 1.111s | Independent recursion, n2 matrix, polished comparison and integer gap certificate passed |

The coefficient calculation avoids the 84672-state n2M3 inverse; it uses
the existing 2448-state pair inverse and 64-state matrix products. Its
literal control is n1 with 3136 states. The complete contribution, including
small accepted and rejected raw matrices, is about 3 MB. No large checkpoint
or sustained microscopic solve was run on the Mac.

Reproduce from the repository root, in this order:

```sh
python3 contrib/unbounded_d9_ir_20261128/finite_cluster_gap.py
python3 contrib/unbounded_d9_ir_20261128/channels/connected_fourth.py
python3 contrib/unbounded_d9_ir_20261128/matching/reference_projection_check.py
python3 contrib/unbounded_d9_ir_20261128/matching/threecell_budget.py --exact-k4 contrib/unbounded_d9_ir_20261128/channels/connected_fourth_matrices.npz
python3 contrib/unbounded_d9_ir_20261128/auditor/m3_audit_checks.py
```

The rejection test passes `--input-dir
contrib/unbounded_d9_ir_20261128/matching/threecell_inputs` explicitly and
must fail with the nonorthonormal-Ritz diagnostic. The default input is
the accepted polished subfolder. [verification_followup.json](verification_followup.json)
records every exit code, source/input/output hash, runtime and dependency
version. Python syntax and local Markdown links also passed. The observed
post-K4 residuals lie below the stated numerical floor; the saved apparent
sixth-order ratios are not promoted to a resolved sixth-order result.

## Initial audited checkpoint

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
checkpoint file is included; the initial checkpoint was below 0.5 MB.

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
