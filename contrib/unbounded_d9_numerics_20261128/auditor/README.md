# Independent audit

2026-11-28. Worker `/root/auditor`, requested model `gpt-6-astra`, reasoning
`max`. This is agent auditing, not independent human review. The manager
alone submits IAS jobs and handles Git synchronization.

The audit reads the complete campaign specification, the modified all-n
and uniform-matching sources, and the original two-cell/ring checks for
comparison. No original-model hypothesis is transferred to the modified
family.

The completed audit is in [`AUDIT.md`](AUDIT.md). The final independently
recomputed checks are in [`final_audit.json`](final_audit.json): the
polished n=2 three-cell literal band matches the complete finite-g K2
model with fourth-order port error; an independent full-Fock coefficient
matches the 80-digit implementation; and the corrected prior root source
reproduces its saved numbers. [`THREE_CELL_PARITY.md`](THREE_CELL_PARITY.md)
proves exactly 64 low states in this complete selected finite sector.
Global tiling selection and CFT matching remain open.

## Independent implementation

`independent_audit.py` reconstructs the nine-letter Hermitian bond without
importing the author bond or cluster assembler. The physical local states
are L0, L1, R0, R1, W, A, B, XA and XB. Repeating the same two-site matrix,
with half of each on-site energy on each incident bond, gives the stated
one-site translation-invariant nearest-neighbour microscopic operator.

The implementation uses a different physical basis order, independently
enumerates every transition and checks leakage, and constructs normalized
products of physical W-clock ground vectors for every logical Fock word.
It obtains K2/K4 by wave-operator recursion rather than the author's
closed fourth-order formula. Exact finite-coupling low spectra use dense
charge blocks, including charges absent from the code when checking the
first excluded energy. The canonical frame uses an SVD polar factor.

The optional author import occurs only after the independent data are
built and compares matrices after explicitly matching physical words.
The n=2 leading symbol is reconstructed from the independently computed
full-Fock g² coefficient, rather than importing the scalar carrier formula.

The open calculation includes inert R0/L0 endpoint words. The periodic
calculation includes all cyclic bonds and both oriented ports at two cells.
Both are exactly invariant sectors; neither silently discards active or
express heads. The physical dimension is 9, while 2448 is a two-cell sector
dimension and 16 is its physical vacuum-clock code dimension.

## Commands

Dependencies are numpy and scipy. Run on IAS through the manager:

```sh
python contrib/unbounded_d9_numerics_20261128/auditor/independent_audit.py \
  --n 2 --chi .2 --lambdas .12,.06,.03 --output audit_open.json \
  --compare contrib/markerless_uniform_matching_20261118/cluster.py

python contrib/unbounded_d9_numerics_20261128/auditor/independent_audit.py \
  --n 2 --cells 2 --ring \
  --parameters contrib/unbounded_d9_numerics_20261128/auditor/ring_parameters.json \
  --chi 2.5e-9 --lambdas .1,.05 --output audit_ring.json
```

Syntax compilation passed locally. The available local Python interpreters
did not contain numpy, so no local numerical result is claimed. IAS job
17797333 completed with exit 0:0; its independently reproduced finite
spectra and decisive failures of two proposed bulk proxies are recorded
in [`AUDIT.md`](AUDIT.md).

## Scope constraints

- The q=.21, w=.4, D=2, Delta=3, g=.13, t_d=.08 point is a coefficient
  diagnostic. Its chi=.2 field makes mixed and field-square terms visible;
  it is not a two-mode infrared point.
- For n=2 and q=.21 the proved clock bounds give
  3.4560441440e-6 <= gamma <= 3.7822859361e-6. The conservative
  lambda=gamma_lower/(10 sqrt(2)) is 2.4437922503e-7. The diagnostic
  .12, .06, .03 ports exceed even the upper possible sufficient threshold
  gamma/(5 sqrt(2)) by factors at least 224343, 112171 and 56086.
  Failure of a sufficient condition does not prove a sector instability.
- Combining the solver's approximately 4.8e-13 hopping per lambda² with
  this conservative lambda gives approximately 2.87e-26. This explains
  why direct double-precision order-one spectra cannot test that scale.
- The ring diagnostic q=.5, w=.8, D=1, Delta=.5, g=.1, t_d=.01,
  chi=2.5e-9 violates q<=1/4, w<=1/2 and Delta=3 in the existing selector
  theorem. Its exact invariant-sector spectrum is legitimate, but its
  global ground-sector status is unknown.
- A two-cell ring has extra winding cross terms already at port order
  two. It cannot be replaced by two independent open bonds. In linear
  Jordan-Wigner order the wrapping bond has a parity factor, so a
  higher-degree ring coefficient is not automatically a bulk interaction.
- No central charge is extracted from any of these finite matrices.
