# Reproduction

All computations for this round ran locally. The original physical resolvent is a $64\times64$ matrix, and each Bloch matrix is $7\times7$. No IAS jobs were submitted. The research environment used Python 3.12, python-flint 0.9.0, NumPy and SciPy. The rational checker uses only the Python standard library.

From this contribution's directory, the following commands rebuild the central point from the physical grid, the exact rational transfer, and a separate physical-vector audit. They then check the two-parameter selector witnesses and the independently perturbed leading-symbol box. A point takes about a second per verifier on the research Mac.

```sh
python ../d7_seven_bit_retuning_20261203/certificate/certify.py strongest_input.json
python ../d7_seven_bit_retuning_20261203/witnesses/rational_check.py strongest_input.json
python audit/point.py strongest_input.json
python audit/stability.py strongest_input.json --mass-radius 3e-14 --weak-radius 1e-15 --shift .0002
python quantized/shape_bound.py
python audit/shape_check.py
```

The exact arc widths for each of the other boxes and commands for independent phase and deletion checks are in the [audit runbook](audit/README.md#reproduction-and-provenance). Point and box assertions check all ten roots and all 1,485 pair-product distances. The compact output embeds the input parameters. The global neighborhood proof covers the projective charts with case subdivisions and verifies complete dyadic volume coverage.

The [coordinated-rounding script](quantized/round_fields.py) screens exact decimal values for the four physical real coefficients. It tries all 24 orders, fixes the coarsest available decimal by local signed-extremum inequalities, and uses the physical determinant for the subsequent certificate. The default starts from the December 3 seed. The tied and larger single-phase searches used the `tied` and `one` members of [the recorded phase centers](quantized/phase_centers.json) with signed-extremum thresholds .005 and .03 in units of $10^{-10}\tau$. [Fixed-phase search and checks](phases/README.md#reproduction) · [Deletion routines and parameters](sparse/README.md)
