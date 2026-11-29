# Reproduction and inputs

All Team B computations in this round were small local finite-matrix or algebraic checks. No IAS allocation or batch job was submitted. All verifiers use the Python 3 standard library. Run from the repository root. Each command takes about a second or less on the development machine at the recorded sizes. Scratch outputs below use distinct files in /tmp.

~~~sh
base=contrib/d7_all_n_20261129
python3 "$base/path_transfer.py" --n 2 3 4 6 8 --mass 2 --output /tmp/d7-b-transfer-matrices.json
python3 "$base/harmonic_witness.py" --output /tmp/d7-b-fourier.json
cmp /tmp/d7-b-fourier.json "$base/n4_harmonics.json"
python3 "$base/flow/verify_cut.py" > /tmp/d7-b-four.json
cmp /tmp/d7-b-four.json "$base/flow/small_checks.json"
python3 "$base/flow/balanced_example.py" > /tmp/d7-b-six.json
cmp /tmp/d7-b-six.json "$base/flow/balanced_n6.json"
python3 "$base/audit/check.py" > /tmp/d7-b-grid.json
cmp /tmp/d7-b-grid.json "$base/audit/checks.json"
python3 "$base/transfer/check_transfer.py" --output /tmp/d7-b-pole.json
cmp /tmp/d7-b-pole.json "$base/transfer/small_checks.json"
python3 "$base/transfer/check_trace.py" > /tmp/d7-b-trace.json
cmp /tmp/d7-b-trace.json "$base/transfer/halfline_check.json"
python3 "$base/limiting_margins.py" > /tmp/d7-b-margin.json
cmp /tmp/d7-b-margin.json "$base/limiting_margins.json"
python3 "$base/modular_audit.py" > /tmp/d7-b-modular.json
cmp /tmp/d7-b-modular.json "$base/modular_audit.json"
python3 "$base/n6_harmonics.py" > /tmp/d7-b-six-harmonics.json
cmp /tmp/d7-b-six-harmonics.json "$base/n6_harmonics.json"
~~~

The compact [source ledger](audit/README.md) covers earlier literal controls, independent audits and the path data. The four-flavour input is copied byte-for-byte from [Team A’s first four-flavour source](../d7_larger_n_20261129/candidate4_initial.json), SHA-256 `4477fe95ba9e8f027dc8adae126d945708a6e3f3c68f32ee3522050410442132`. The six-flavour scripts use the [first chiral input](../d7_larger_n_20261129/audit/input_n6_chiral.json) and [second chiral input](../d7_larger_n_20261129/audit/input_n6_high_mass.json) committed in `0fff8f9b`, with both hashes in [the output](n6_harmonics.json). These scripts compute real-path hopping independently of Team A's grid and use the physical, unbiased clock weights. The modular witness controls and the coordinator's sizes 2 through 20 are in [the campaign certificate](../d7_campaign_20261129/NONRESONANCE.md).

The limiting-shape verifier isolates its four real tangent roots over the exact quadratic field before bounding every pair-product chord. The direct grid checker uses rational arithmetic for the full finite-path inverse and both four-flavour tests. The six-flavour near-center test uses exact quadratic Fourier arithmetic. Dyadic interpolation for the six-flavour five-pair checks has a rigorous error bound at the unrounded source parameters. High-precision decimal pole limits, half-line Simpson integrals and the tabulated $n=5,7$ near-center field fits are diagnostics of the analytic proofs. The latter fits and command are recorded in [the independent balanced-cut audit](audit/BALANCED_CUT.md).
