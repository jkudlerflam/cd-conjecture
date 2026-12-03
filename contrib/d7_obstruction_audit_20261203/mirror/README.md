# What the mirror transfer establishes

December 3, 2026. This audit concerns the leading quadratic symbol of the original seven-state bond in the selected cell sector. We use the identical real path carriers, hopping $w=1$, and positive path gap $a-2\cos[\pi/(n+2)]>0$. Here $n$ counts payload bits and $a$ is the diagonal entry of the one-carrier Hamiltonian. The exact field counts below refer to simple Fermi momenta. The microscopic interacting Virasoro central charge remains open. Codex (GPT-6) derived the tests and ran them locally. This is AI review.

## Mirror indexing and the tuning argument

**[Checked.]** The left and right carrier are created at opposite ends of their own cells, at a common physical junction. Reflecting the left path puts the two sources at the same path coordinate. A mixed derivative with respect to one site potential on each path inserts both conversions into the pair resolvent. The two orders have identical matrix elements. Differentiating the product of the single-path return kernels yields the full positive Gram $G$. On the physical sites the hopping is

$$T_{ij}=-G_{n-i,j},\qquad 0\le i,j<n.$$

The reversal uses the full $n+1$ path coordinates, then discards a different endpoint in the row and column coordinates of $G$. The full Gram is strictly positive definite by the distinct short-time powers of its loop functions. On the unreduced path the even and odd reflection blocks of $JG+GJ$ are definite with opposite signs. Compression removes one coordinate. At $M=0$ the endpoint inertia difference between $k=0$ and $k=\pi$ has magnitude at most two for every admissible mass and every $n$. Oppositely directed crossings cancel in this difference. The earlier proof already establishes these assertions. [Gram identity](../../d7_all_n_20261129/transfer/README.md) · [Compression and inertia proof](../../d7_all_n_20261129/audit/COMPRESSION.md)

**[Heuristic.]** An isolated two-orbital dimer with hoppings $t_s,t_w$ can cross zero when $M_1M_2$ is between $(|t_s|-|t_w|)^2$ and $(|t_s|+|t_w|)^2$. The literal transfer has nonzero entries between every pair of payload positions. The physical background can also mix adjacent orbitals. Applying a separate dimer condition to each pair assumes a reduction and independence of tunings that the mirror identity does not establish. The existing four-root cap at sufficiently high mass fixes $n$ and a compact set of normalized controls whose two swap amplitudes stay jointly away from zero. Its threshold depends on both. [Actual high-mass theorem](../../d7_all_n_20261129/audit/HIGH_MASS_CAP.md)

## Independent reconstruction of the 30 mass points

**[Certified finite matrices.]** We formed the pair Hamiltonian directly on the $(n+1)^2$-site grid, inserted both position projectors, and solved for the transfer using 768-bit ball arithmetic. We used the six even cell sizes and five gap-to-spacing ratios in the November 30 scan, including the exact trigonometric threshold in each mass. Every full reflected Gram passed symmetry compatibility and positive-minor checks. The physical $T+T^t$ has signature $(n/2,n/2)$ at all 30 points, including the three for which the stored double-precision signatures omitted small eigenvalues. At these points **every** adjacent singular-value ratio $s_j/s_{j+1}$ lies strictly between 3.7096 and 17,354. The smallest ratio is approximately 3.70961, the largest 17,353.15. The bounds cover these 30 mass points. [Independent verifier](mirror_scan.py) · [November 30 data](../../small_d_unbounded_20261130/certificates/literal_mirror.json)

**[Numerical rerun.]** With the reconstructed physical $T$, we reproduced all 30 recorded maxima from the original 92 scalar fields and 1,501 half-zone momenta. The scan sums absolute changes in the positive-eigenvalue count between successive grid momenta. Crossings can cancel within one interval, and a field grid can miss a narrow band. This last effect occurs in every largest-gap row, where the grid reports zero. [Original scan](../../small_d_unbounded_20261130/literal_mirror.py)

**[Certified fields missed by the scan.]** At the smallest tested gap, 0.03 times the level spacing, all six sizes admit exactly four simple momenta with a scalar field alone. The original scan found two at $n=4,8,10,16$ and four at $n=6,12$. In order of increasing $n$, verified values of $\mu$ are $0.0019,0.00853,0.01514,0.0205,0.02462,0.03026$ in the unscaled path-transfer units of the first equation. At $n=4$, for example, the actual specified mass is $(103\sqrt{3}-3)/100$. At every stated field we used interval arithmetic at that exact mass, interpolated the reciprocal determinant in $x=2\cos k$, and verified two simple roots in $(-2,2)$ by a Sturm chain ending in a nonzero constant. This establishes four throughout the Brillouin zone. [Sturm verifier](mirror_scan.py)

**[Proved.]** For each fixed admissible mass and $n$ there is an open interval of scalar fields with exactly two simple Fermi points. Write $E_0$ for the bottom eigenvalue of $T+T^t$. All $T_{ij}<0$ by the heat kernel of the connected path. Perron–Frobenius gives a simple $E_0$. In the Rayleigh quotient for $H(k)=e^{ik}T+e^{-ik}T^t$, bound each off-diagonal term below by its value at $k=0$ on the componentwise absolute vector. Keeping the diagonal contribution gives

$$\lambda_{\min}(H(k))\ge E_0+2(1-\cos k)\min_i(-T_{ii}).$$

The lowest eigenvalue is even in $k$ and analytic near its simple minimum. This inequality gives strictly positive curvature. Compactness keeps the spectrum away from $E_0$ outside a small neighborhood of zero, and the other bands stay separated there by simplicity at zero. A field with $-\mu$ just above $E_0$ therefore gives one simple crossing on either side. The interval can shrink with the mass and size.

## Counts over all scalar fields

**[Certified.]** At each fixed $(n,a)$ below, we computed the maximum over the entire real line for $M=\mu I$, with the other weak coefficients zero. The entries count simple momenta around the full Brillouin zone.

| Payload bits $n$ | Carrier mass $a$ | Maximum over $\mu$ |
|---|---|---:|
| 2 through 8 | 2 | 2 at each size |
| 4 | 7/4 | 4 |
| 5 | 29/16 | 4 |
| 6 | 37/20 | 4 |
| 7 | 47/25 | 4 |
| 8 | 61/32 | 4 |

Reciprocity makes $\det(\mu I+zT+z^{-1}T^t)$ a polynomial $P(x,\mu)$ of degree at most $n$ in $x=z+z^{-1}$. The calculation uses exact rational hopping and polynomial interpolation, including a check at an unused point and a nonzero constant leading coefficient in $x$. For these inputs the discriminant in $x$ is nonzero as a polynomial in $\mu$. We isolate all real zeros of the square-free part of

$$P(-2,\mu)P(2,\mu)\operatorname{disc}_x P.$$

In each complementary field interval the number of simple roots in $-2<x<2$ is constant. A Sturm count at one rational sample gives this number, and each root gives two distinct momenta. At an exceptional field every simple interior root persists under a sufficiently small field change. At $x=\pm2$ the momentum derivative of $P(2\cos k,\mu)$ vanishes. This proves the tabulated maxima even after including the exceptional fields. The known five-pair nonreciprocal original bond uses additional controls. [All-field verifier](scalar_fields.py) · [Counts of field intervals](scalar_fields.txt) · [Original finite certificates](../../d7_campaign_20261129/README.md)

From the repository root, the first two commands take about two and fifteen seconds on the audit machine. The optional higher-degree field isolations in the third command take about two minutes together. NumPy, SymPy, and python-flint were used.

```sh
python3 contrib/d7_obstruction_audit_20261203/mirror/mirror_scan.py
python3 contrib/d7_obstruction_audit_20261203/mirror/scalar_fields.py
python3 contrib/d7_obstruction_audit_20261203/mirror/scalar_fields.py 7:47/25 8:61/32
```
