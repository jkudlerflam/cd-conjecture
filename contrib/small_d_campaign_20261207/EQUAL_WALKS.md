# Equal hopping and equal data controls give at least 16 leading modes

**[Proved by finite certificates.]** Use the physical eight-letter,
translation-invariant nearest-neighbour bond with carrier mass four, both
walks one, switch one and express termination one. For each row fix the
penalty $D$ as shown and tie the field and current by the exact rule
$u=\chi=D^{-3(n+2)}$. They occur in the physical Hamiltonian multiplied
by $t^{12}$. Set $g=t$, $\lambda=t^5$, $U=t^{-30}$ and use the wall
chemical potential in the sharpened scalar comparison. On sufficiently
long compatible rings, the prescribed $n$-bit cell is selected for any
sufficiently small *fixed* positive $t$. [Physical bond](../d8_wall_band_20261204/DERIVATION.md) ·
[Wall chemical potential and sufficient inequality](SCALAR_COST.md) ·
[Fixed-coupling ground-sector theorem](../d8_uniform_walls_20261207/README.md)

| Interior bits $n$ | $D$ | Negative eigenvalues at $k=0,\pi$ | Guaranteed right-movers and left-movers, each |
|---:|---:|---:|---:|
| 28 | 1024 | 19, 9 | 10 |
| 32 | 4096 | 23, 9 | 14 |
| 36 | 4096 | 25, 11 | 14 |
| 40 | 4096 | 28, 12 | 16 |

Every physical crossing in each row is simple and all unordered sums of
two crossing momenta are distinct modulo $2\pi$, including doubled momenta.
The table gives lower bounds on counts. The 40-bit field is $2^{-1512}$ in
leading-band energy units. The equality of the two walks and of the two
data controls simplifies the operator coefficients, while the absolute
energy hierarchy remains very large. Inferring a fixed-coupling
microscopic central charge from these counts requires infrared control.

## Certificate

The ordinary and express rail continuants give the rational transfer
$T$ by residues. A 2048-bit interval elimination counts the signs of the
Hermitian pivots of $\pm(T+T^{\mathsf T})+uI+i\chi J$. Every pivot
excludes zero. When the negative index changes by $m$ between $0$ and
$\pi$, at least $m$ eigenvalues cross zero on each half of the circle.
The two half circles have opposite signed flow, hence at least $m$
velocities of each sign. [Rational and interval verifier](equal_walk.py) ·
[Residue derivation](../d8_arbitrary_chirality_20261207/modular.md)

At these same rational controls a second calculation constructs $T$
modulo 998244353 and compares every entry against the exact rational
matrix. It checks the cleared Bloch determinant has degree $2n$ and
forms the polynomial with all unordered root products. In each row its
gcd with its derivative is one modulo the prime. This proves simplicity
and pair separation in characteristic zero, including for the roots on
the physical circle. The 3,240 products at $n=40$ include the off-circle
roots as well. The script also compares the exact rational transfer with
literal two-carrier grid solves at $n=2,3,4,5$ and checks each row's
scalar wall inequality. [Machine-readable certificates](equal_walk.json)

## Reproduction

Run from the repository root with python-flint 0.9.0 and SymPy.
The four cases take about one minute on the local Mac. The coordinator
implemented the rational residue calculation and interval indices using
the chiral-band team's independently developed finite-field routine.

```sh
python3 -B contrib/small_d_campaign_20261207/equal_walk.py > /tmp/equal-walk.json
cmp /tmp/equal-walk.json contrib/small_d_campaign_20261207/equal_walk.json
```
