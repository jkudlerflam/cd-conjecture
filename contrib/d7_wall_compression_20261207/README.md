# A seven-state wall with an arbitrary number of leading Fermi pairs

December 7, 2026. For each $n\ge1$, the seven physical states $0,1,A,B,X_A,X_B,W$ support a one-site translation-invariant Hermitian nearest-neighbour bond whose leading quadratic symbol has exactly $n$ simple Fermi pairs. Its selected cell has three consecutive markers and $n$ data sites. All microscopic parameters and the prescribed weak-coupling schedule can be chosen as functions of $n$; the transfer coefficient is independent of ring length. The sector comparison applies to the successive low-energy reduction on sufficiently long finite rings of length divisible by $n+3$. Matching the physical chain at a fixed nonzero coupling as length tends to infinity remains open. [Derivation and explicit physical bond](TRIMER.md) · [Finite-ring scalar selection](wall_device/SELECTOR_AUDIT.md)

The physical changes from the eight-state wall are a signed emission from two adjacent markers, a large adjacent-head penalty and a bridge that leaves the third marker between the two heads. The resulting paths have aligned conversion positions. Their large-express-mass transfer is a positive definite Gram matrix with separated eigenvalues at small ordinary hopping. This supplies a proof for all payload lengths. The real construction has equal sums for distinct opposite-momentum pairs when $n\ge2$. The proof needs 15 reversible bond transitions and sizable coefficient hierarchies. [Literal table](trimer.py) · [Peer interface](INTERFACE.md)

## Reproduction

Run these programs from this directory within the repository. The first uses Python 3, python-flint and SymPy via the earlier exact Sturm checker. The remaining four use standard-library Python. Each writes its result as JSON to standard output. The adjacent JSON files preserve the outputs.

```sh
python3 trimer.py
python3 audit/trimer_check.py
python3 audit/check.py
python3 wall_device/check_device.py
python3 shared_rail/check.py
```

Exact rational checks give two, four and six transverse roots for $n=1,2,3$ at the inputs in the saved output. The independent word-level audit reconstructs the full occupation-space operator for one junction between two logical cells at $n=1,2$, and enumerates all 5,376 neutral marker masks at lengths 8, 10 and 12. [Root certificates](trimer_checks.json) · [Word-level outputs](audit/trimer_checks.json)

## Source ledger

| Source | Use in this contribution |
| --- | --- |
| [December 4 wall derivation](../d8_wall_band_20261204/DERIVATION.md) | Signed two-species source, parity gauge, quadratic return and heat-kernel method |
| [December 4 scalar selection](../d8_wall_band_20261204/SELECTOR.md) | Endpoint deficit method adapted to unequal rail lengths and variable marker-run lengths |
| [December 4 compression checks](../d8_wall_band_20261204/compression/README.md) and [December 3 seven-state obstructions](../d7_obstruction_audit_20261203/README.md) | Distinct restricted architectures challenged here |
| [December 4 exact checker](../d8_wall_band_20261204/check_finite.py) | Generic rational pair solve and circle-root count used by the new independent trimer geometry builder |
| [November 29 seven-state transfer](../d7_all_n_20261129/README.md) | Earlier physical alphabet and transfer with a different wall protocol |
| [Independent trimer audit](audit/TRIMER_SELECTOR.md) and [separate endpoint bounds](shared_rail/TRIMER_SELECTOR_CHECK.md) | Reconstructed source, mask return, scalar comparison and deficit estimates |

[Claims and limitations](CLAIMS.md) · [Team provenance and checkpoints](PROGRESS.md) · [Campaign summary](SHARED_SUMMARY.md)
