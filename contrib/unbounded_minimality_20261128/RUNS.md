# Reproduction and resource ledger

2026-11-28. No Team B IAS submission or running job. This checkpoint required
only tiny exact linear algebra and analytic-formula checks, not sustained
many-body computation. All source and small raw outputs are in this folder.

| Command from repository root | Output | Actual check / resource |
| --- | --- | --- |
| `python3 contrib/unbounded_minimality_20261128/audit/exact_checks.py` | [audit/checks.json](audit/checks.json) | Independent auditor's Laurent determinant, exact 8-dimensional JW equality, 51 rational determinant points, ranks through n=12, 1,560 support/block cases, normalized XX velocity; manager rerun passed at 23:49 UTC, about 0.005 seconds |
| `python3 contrib/unbounded_minimality_20261128/alternatives/checks.py` | [alternatives/checks.json](alternatives/checks.json) | Exact local CAR, 64-dimensional full three-site JW equality, ten-monomial Pauli expansion, 1,023 blocking cases and exact finite-simulation norm; manager rerun passed at 23:49 UTC, about 0.003 seconds |
| `python3 contrib/unbounded_minimality_20261128/restricted/checks.py` | [restricted/checks.json](restricted/checks.json) | Independent Ising/BdG multiplicity and tilt checks, sharp qR examples, reflection determinant and physical velocities; manager rerun passed at 23:52 UTC, about 0.0004 seconds |
| `python3 contrib/unbounded_minimality_20261128/audit/team_a_exact.py` | [audit/team_a_exact.json](audit/team_a_exact.json) | Owned n2 input snapshot, independent polynomial inverse, four simple roots and all ten pair products; manager rerun passed at 23:57 UTC, 0.0035 seconds |
| `python3 contrib/unbounded_minimality_20261128/alternatives/seven_state_checks.py` | [alternatives/seven_state_checks.json](alternatives/seven_state_checks.json) | Separate n2 inverse, full payload control projection, 1,078 local contexts, independent pair margin >1/4; manager rerun passed at 23:57 UTC, 0.0074 seconds |
| `python3 contrib/unbounded_minimality_20261128/restricted/TEAM_A_controls.py` | [restricted/TEAM_A_controls.json](restricted/TEAM_A_controls.json) | Full Fock projected controls through n=5 and rank checks through n=8; manager rerun passed at 23:56 UTC, 0.002 seconds |
| `python3 contrib/unbounded_minimality_20261128/alternatives/n3_controls.py` | [alternatives/n3_controls.json](alternatives/n3_controls.json) | Exact Q(sqrt(5)) physical map, 1,284 walk / 642 conversion / 5,460 source gauge contexts, n3 full payload onsite cancellation and cross hopping; manager rerun passed November 29 at 00:03 UTC, 0.032 seconds |
| `python3 contrib/unbounded_minimality_20261128/restricted/TEAM_A_n3_membership.py` | [restricted/TEAM_A_n3_membership.json](restricted/TEAM_A_n3_membership.json) | Independent exact control membership, literal counts, two coefficient ratios and direct determinant/e2 physical slopes; manager rerun passed at 00:03 UTC, 0.00024 seconds |
| `python3 contrib/unbounded_minimality_20261128/audit/n3_slice_audit.py` | [audit/n3_slice_audit.json](audit/n3_slice_audit.json) | Independently checks the narrow real matched-swap centered-root obstruction with 64-point unisolvent interpolation and exact interval signs; manager rerun passed at 00:03 UTC, 0.037 seconds |

The n3 full certificate and robustness check is reproduced by:

```sh
python3 contrib/unbounded_minimality_20261128/audit/n3_exact.py \
  --candidate contrib/unbounded_minimality_20261128/audit/inputs/team_a_seed7_n3_20261128.json \
  --output contrib/unbounded_minimality_20261128/audit/n3_candidate_audit.json
```

The manager rerun at 00:03 UTC passed in 0.015 seconds. It writes
[the independent certificate](audit/n3_candidate_audit.json) and
[the sufficient robustness bound](audit/n3_robustness.json). It reconstructs
T by a degree-nine polynomial, verifies six simple roots, all 21 pair
products, a positive physical leading-speed bound and a sufficient uniform
quadratic perturbation radius. The last radius is not a necessary tuning
precision or an interacting microscopic stability radius.

All these scripts use Python's standard library. Exact rational or binary-exact
identities are distinguished in their output from decimal displays of
analytically known roots/speeds. There is no central-charge fit, finite-size
extrapolation, variational convergence claim or thermodynamic numerical result.
The largest matrix checked is 64 by 64 and is handled sparsely in the
alternate researcher's script.

The first researcher's initially attempted NumPy environment was unavailable;
the check was rewritten using the standard library, with no installation.
Team A cross-audit computations have separate files and scope labels rather
than being folded into these completed checks.

One earlier exploratory [n3 probe](alternatives/n3_probe.json) tested 4,000
specified matched/independent control points on 256 momenta and found at
most four sign changes (about 0.33 seconds). It was stopped. The separately
certified positive six-root point supersedes it as evidence about feasibility.
The probe is retained only as a failed route; it cannot prove an upper bound.

[MANIFEST.json](MANIFEST.json) records the final source and small-output
hashes. No worker submitted a job, performed a Git mutation, installed a
dependency or started an unattended computation. All three workers completed
their assigned checkpoint.
