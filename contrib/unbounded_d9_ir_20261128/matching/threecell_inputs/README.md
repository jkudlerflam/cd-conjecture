# Provenance of the copied small inputs

The top-level `ring_three_cell.json`, `accounting.psv`, `manifest.json`
and `snapshot.sha256` belong to Team D's first M3 job17797377. They are
retained only as **rejected raw input provenance**: the sparse low
eigenvectors were not sufficiently orthonormal before construction of
the polar frame. `threecell_rejected_raw_audit.json` records this failure.

The accepted comparison uses `polished_job17797422/`, copied from
`runs/typhon/uc28-d-m3-polished-20261129t0003/`. This run completed0:0
with1CPU,4GB in82seconds and explicitly performs QR plus Rayleigh-Ritz
before trimming each requested eigenspace. Its accounting, manifest and
snapshot hash are copied next to the raw polar matrices.

The copied `effective_chain.json` and `resolvable_80.json` come from
`contrib/unbounded_d9_numerics_20261128/data/precision/`. Their hashes are
respectively `88d16afc37e7ddbbe275efca315f2952685c6007dc0821b6e749d8de0f2a6c31`
and `2f4544aec97bf99644fbd6b0ecf0f9b208dc7cc1681e80bb4abb09a25d501214`.
The first contains the complete second-order64-state periodic Fock
matrix; the second contains the finite-g80-digit physical pair
coefficient, with scalar subtraction performed before floating-point
embedding.

`threecell_budget.json` records actual hashes of all accepted numerical
inputs and the channels agent's exact fourth-order matrix archive.
No job was submitted by the matching researcher, and no microscopic
many-body calculation was rerun locally.
