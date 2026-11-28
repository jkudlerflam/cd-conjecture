# Reproduction and resource ledger

2026-11-28. No Team B IAS submission or running job. This checkpoint required
only tiny exact linear algebra and analytic-formula checks, not sustained
many-body computation. All source and small raw outputs are in this folder.

| Command from repository root | Output | Actual check / resource |
| --- | --- | --- |
| `python3 contrib/unbounded_minimality_20261128/audit/exact_checks.py` | [audit/checks.json](audit/checks.json) | Independent auditor's Laurent determinant, exact 8-dimensional JW equality, 51 rational determinant points, ranks through n=12, 1,560 support/block cases, normalized XX velocity; manager rerun passed at 23:49 UTC, about 0.005 seconds |
| `python3 contrib/unbounded_minimality_20261128/alternatives/checks.py` | [alternatives/checks.json](alternatives/checks.json) | Exact local CAR, 64-dimensional full three-site JW equality, ten-monomial Pauli expansion, 1,023 blocking cases and exact finite-simulation norm; manager rerun passed at 23:49 UTC, about 0.003 seconds |

Both scripts use Python's standard library. Exact rational or binary-exact
identities are distinguished in their output from decimal displays of
analytically known roots/speeds. There is no central-charge fit, finite-size
extrapolation, variational convergence claim or thermodynamic numerical result.
The largest matrix checked is 64 by 64 and is handled sparsely in the
alternate researcher's script.

The first researcher's separate check is being converted to the same
standard-library-only environment; it will be recorded after successful
execution. Team A cross-audit computations will have separate files and
scope labels rather than being folded into these completed checks.
