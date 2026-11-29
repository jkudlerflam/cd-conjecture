# Generated interaction channels and readout endpoint control

2026-11-28. Author: Team C researcher `/root/channels`, requested/selected
`gpt-6-astra`, reasoning `max`. Independent agent audit: `/root/auditor`
with the same model setting. This is AI-assisted mathematical and numerical
work, not independent human review.

**[Proved; independently agent-checked]** The actual nonnegative L1 readout
has a relative endpoint-source bound with constants polynomial in the
number of data sites. Consequently the complete two-cell mixed fourth-order
coefficient obeys a bound proportional to the source visibility `zeta`,
replacing the previous loose `sqrt(zeta)` contribution. See
[READOUT_BOUND.md](READOUT_BOUND.md).

**[Numerical; independently agent-checked at the readout/CAR level]** At the
shared four-root n=2 diagnostic, the literal conversion quartic generates a
nonzero transfer between opposite-moving pairs. Its mismatch is
`0.0012867512653` in cell momentum and its coefficient divided by
`W vhat_min` is approximately `1.22930 g^2`. The full projected channel
matrix and actual attractive readout term are retained in
[CHANNELS.md](CHANNELS.md) and [checks.json](checks.json).

These are finite-order local matching results. They do not prove an exact
thermodynamic elimination, control the fully dressed Fermi momenta, or
identify a microscopic compact unitary Virasoro CFT.

**Follow-up, 2026-11-29 — [proved factorization; independently checked
numerics]:** [CONNECTED_FOURTH.md](CONNECTED_FOURTH.md) gives the complete
three-cell K4 from pair matrices, including the actual mixed/readout terms,
the field-square inclusion-exclusion correction, and exact exclusion of
triangle lambda^3 processes. The connected operator has an improved
O(n zeta^2) norm bound. At Team D's point the complete M=3 centered K4 norm
is `1.90188907554e-7` before multiplying by lambda^4.

**[Numerical; independently reproduced from the literal cluster]** At
Team D's separate moderate-coupling point, the full finite-g quartic has
forward relative norm `0.0344032` and smallest actual four-distinct-branch
quartet mismatch `0.1075775`. The stricter repeated-pair margin is smaller
but belongs to a higher-dimension vertex. See [DPOINT.md](DPOINT.md) and
[dpoint_checks.json](dpoint_checks.json). This point has no transferred
ground-sector certificate.

Reproduce the bounded two-cell coefficient calculation from the repository
root using Python with numpy and scipy:

```sh
python contrib/unbounded_d9_ir_20261128/channels/check_channels.py
python contrib/unbounded_d9_ir_20261128/channels/check_dpoint.py
python contrib/unbounded_d9_ir_20261128/channels/connected_fourth.py
```

The saved run used `/tmp/quartet-20261125-venv/bin/python`, one numerical
worker, 2,448 literal even-charge states, a sixteen-dimensional code, and
about 0.08 seconds including the nonzero-g mixed-bound check. It performs
no many-cell eigensolve or scaling fit.
All even conversion coefficients through `g^16` are retained for the
matching researcher's separate finite-order self-energy calculation.

Inputs are the current literal modified d=9 bond, the earlier exact-cluster
implementation, and [the physical band diagnostic](../matching/diagnostic.json).
Input hashes are recorded in the output. No cluster job or Git mutation
was performed by this worker.
