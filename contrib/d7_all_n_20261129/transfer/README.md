# Seven-state path transfer

November 29, 2026. **[Proved]** The full endpoint susceptibility of the
two independent real path carriers is a positive definite Gram matrix.
The physical hopping reverses its first index and discards a different
endpoint in each coordinate. This gives a uniform scalar-field window
bound at the finite seeds' mass and an exact description of the two
singular scales that diverge at the finite-path pole.

- [Uniform corner and field-window bounds](CORNER_BOUNDS.md) include the
  original mass $a=2w$ and the stronger estimate at fixed $a>2w$.
- [Exact half-line trace](SHARP_TRACE.md) bounds the total measure of
  scalar fields giving at least $2p$ transverse crossings by
  $0.499867/(p w^3)$ for $a\ge2w$.
- [Pole hierarchy and the order-three counterexample](POLE_AND_MINORS.md)
  give fixed-cell asymptotics and the limit of one total-positivity argument.
- [Check script](check_transfer.py) and [small outputs](small_checks.json)
  compare the literal two-coordinate resolvent with spectral integrals.

These statements concern the normalized leading quadratic symbol. Its
weak energy unit is $W=\lambda^2g^2|v_0v_n|^2$. The coefficients of
each finite microscopic Hamiltonian must be fixed before taking the
chain-length limit. On compatible finite rings the [small-port sector
comparison](../../d7_campaign_20261129/NONZERO_PORT.md) selects the
target cell pattern when its gap and background bounds hold. The
interacting spectrum within that pattern, higher-order matching uniform
in chain length, and its infrared central charge remain open.

## Exact Gram identity

Let $A$ be the adjacency matrix of the path on $0,\ldots,n$.
Take $w>0$, $C=aI-wA$, $a>2w\cos(\pi/(n+2))$, and two identical
real carriers. The potential-free pair resolvent is
$R=(C\otimes I+I\otimes C)^{-1}$. The port is at $(n,0)$.
The two equal-magnitude port branches cancel their leading same-cell
onsite contribution up to a scalar. The cross-cell conversion gives

$$
 T_{ij}=-2 X^T P_i^L R P_j^R X,\qquad
 X=R|n,0\rangle,\quad 0\leq i,j<n .
$$

Here $P_i^L=|i\rangle\langle i|\otimes I$ and
$P_j^R=I\otimes |j\rangle\langle j|$. These physical hypotheses and
the scale $W$ are recorded in the [prior literal-carrier
audit](../../unbounded_minimality_20261128/audit/TEAM_A_N3_AUDIT.md).

Reflect the left path to put the port at $(0,0)$, and write
$r=n-i$ and $s=j$. Define

$$
 K(t)=e^{wtA},\qquad
 g_r(t)=\int_0^t K(u)_{0r}K(t-u)_{r0}\,du,\qquad
 G_{rs}(a)=\int_0^\infty e^{-2at}g_r(t)g_s(t)\,dt .
$$

Then $T_{ij}=-G_{n-i,j}$. To see the factor of two, add site
potentials $uP_r^L+vP_s^R$ to $R^{-1}$ in the reflected coordinates.
Differentiating the endpoint resolvent element with respect to both
potentials gives the sum of the two insertion orders. They are equal by
reality and symmetry, so their sum equals $-T_{ij}$.
Alternatively the same endpoint element is the time integral of the
product of the two one-path heat kernels. Differentiating each kernel
once gives $-e^{-at}g_r(t)$ and $-e^{-at}g_s(t)$. Their product
integrates to $G_{rs}$. All derivatives converge under the strict
pair-gap hypothesis.

The shortest path from $0$ to $r$ has length $r$ and is unique.
The walk power series and the beta integral give

$$
 g_r(t)=\frac{w^{2r}t^{2r+1}}{(2r+1)!}+O_{n,r,w}(t^{2r+3}).
$$

The leading powers for $0\le r\le n$ are distinct. Thus the functions
are linearly independent and the full $(n+1)\times(n+1)$ matrix $G$
is strictly positive definite. With $J$ the reflection of this full
path and $P:\mathbb R^n\to\mathbb R^{n+1}$ the inclusion of sites
$0,\ldots,n-1$, the physical transfer is $-P^T J G P$. In
increasing distance order its rows use $1,\ldots,n$ and its columns
use $0,\ldots,n-1$.

For the path determinant $D_m(z)=\det(zI-wA_{P_m})$, set $D_0=1$
and $D_1=z$. Expansion at an endpoint gives
$D_m=zD_{m-1}-w^2D_{m-2}$. The convolution theorem and the endpoint
cofactor give

$$
 \mathcal L[g_r](z)=\big[(zI-wA)^{-1}_{0r}\big]^2
 =w^{2r}\frac{D_{n-r}(z)^2}{D_{n+1}(z)^2}.
$$

The cofactor contains the unique length-$r$ path and the remaining
tail determinant. Its highest power is $z^{-2r-2}$ after squaring, in
agreement with the shortest-walk check.

## Reproduction and attribution

Run from the repository root

```sh
python3 contrib/d7_all_n_20261129/transfer/check_transfer.py \
  --output /tmp/d7_transfer_check.json
cmp /tmp/d7_transfer_check.json contrib/d7_all_n_20261129/transfer/small_checks.json
```

The standard-library calculation takes under one second locally and
does not use a cluster. For $n=2,3,4$, it inverts the entire pair path
at $w=1,a=2$ using fractions. It separately integrates the single-path
spectral partial fractions at 90 decimal digits. The largest observed
absolute discrepancy is $2.2\times10^{-90}$. The active $n=2,3$
fractions agree exactly with the saved finite-seed tables. Three
chiral physical control points with the same six coefficients verify
the cut gauge entry by entry with residuals below $3.2\times10^{-17}$.
The output contains the actual source table hashes and the full exact
Gram matrices. It also reports the pole diagnostics and two temporal
minors.

The factorization, half-line estimate and pole calculation were derived
by the GPT-6.2 Astra/Max transfer researcher. The team manager and
dedicated auditor independently derived the full Gram identity. The
auditor independently checked the half-line constants, corner gauge,
physical scalar-field window, and sign-changing minor. The [four-root
construction](../flow/README.md) and its [independent
audit](../audit/FOURIER_CUT.md) give a positive consequence of the
large-mass asymptotic. The transfer researcher checked its physical
scales, endpoint cases, determinant valuation and chiral controls. This
is AI review.

The finite inputs are the [two-bit
seed](../../unbounded_smaller_d_20261128/compression_rules/exact_seed7.py)
and [three-bit
seed](../../unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.py).
The six physical projections are obtained from the [background-control
calculation](../../unbounded_minimality_20261128/restricted/TEAM_A_CONTROLS.md).
The determinant recurrence and half-line resolvent used here are derived
in full. The trigonometric representation of the second-kind Chebyshev
polynomial is also available in [NIST DLMF, Eq. 18.5.2](https://dlmf.nist.gov/18.5.E2).
