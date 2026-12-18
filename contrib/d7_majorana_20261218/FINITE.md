# Two finite seven-state certificates

Use the [physical bond](README.md) at the controls below. All entries
other than $t$ are fixed before taking a length limit. The results are
for the leading free theory, with the [fixed-coupling wall theorem](SELECTOR.md)
valid for sufficiently small $t>0$. There is no numerical estimate
here of the largest admissible $t$.

| Quantity | 14 bits | 16 bits |
|---|---:|---:|
| $w$ | $1/2$ | $1/4$ |
| $R$ | $2^{22}$ | $2^{23}$ |
| $\rho$ | $1/8$ | $1/10$ |
| $\xi$ | $1/128$ | $1/128$ |
| $u$ at center | $2^{-180}$ | $2^{-229}$ |
| certified relative radius in $u$ | $2^{-14}$ | $2^{-13}$ |
| $\nu$ | $(1145\pm1)10^{-9}$ | $(704\pm0.2)10^{-9}$ |
| scalar surplus per unit $W$, in $\lambda^2$ units, before higher orders | $>2.83\cdot10^{-11}$ | $>6.78\cdot10^{-13}$ |
| simple phases | 28 | 32 |
| distinct pair sums | 393 | 513 |
| minimum pair-sum separation at center, radians | $>0.00020$ | $>0.00016$ |
| minimum speed at center in cells per time, divided by $\tau$ | $4.25077\cdot10^{-55}$ | $8.66157\cdot10^{-70}$ |

The $u$ and $\nu$ intervals form a product. Moving the chemical
coefficient by $\delta$ from the exact selector value replaces
$\kappa$ by $\kappa-\delta R/(M+1)$. This remains positive.
The scalar margin in (1) of the selector proof falls by at most
$|\delta|/(M+1)$ in $\lambda^2$ units, since the change in the
number of walls is bounded by $W/(M+1)$. The quoted surplus includes
the worst drift over the entire rounded interval.

## How to check the coefficients

[finite.py](finite.py) uses exact rational arithmetic. For a path let
$A_j,X_j,B_j$ denote the determinants of the first $j$ rows and
columns of its shifted matrix, in the notation of the band proof,
with determinant one at length zero. The B minors include only the
actual endpoint contacts. At size $m$ the determinant of the two
joined rails is $H=A_m X_m-A_{m-1}X_{m-1}$. Deleting the express tip
gives $A_mX_{m-1}-A_{m-1}X_{m-2}$ and deleting the ordinary root
gives $A_{m-1}X_m$. Endpoint Green numerators to a site at distance
$j$ are the product of the $j$ hop magnitudes times the complementary
path determinant, by tridiagonal expansion. Thus the transforms of
the two conversion convolutions have common denominator $H B_m$.
The terms in $F(M,M)$ use the inner products of the two separate
diagonal heat entries, padded to the same denominator.

The [companion Lyapunov identity](../d7_all_n_20261129/COMPANION.md)
applies to any such stable monic denominator, including multiple
poles. Solving its $3m$ moment equations over the rationals and
multiplying by the numerator coefficient matrices gives $T,F$.
The last part of the script checks these against [model.py](model.py)
using two independent insertion orders and Sylvester solves, at
moderate controls through five bits.

## How to check the phases, velocities and exchange interval

[certify.py](certify.py) uses 768-bit Arb enclosures. For even $n$ the
Laurent determinant of $D(z)=zT-z^{-1}T^t+uJ$ is reciprocal since
$D(1/z)=-D(z)^t$. It is a polynomial in $x=z+z^{-1}$ of degree at most
$n$, with leading coefficient $\det T$. The script interpolates at
$n+1$ positive rational values of $z>1$, divides by the leading
coefficient and brackets $n$ sign changes in $(-2,2)$. These exhaust
the degree, proving simplicity. On converting each bracket to angles
$\pm\arccos(x/2)$ it sorts all sums except the duplicated zero and
verifies every circular gap by disjoint intervals. Sorting uses
floating midpoints only to propose the order.

At a center root the absolute speed in cell momentum units follows
by differentiating the determinant of $iD$, a Hermitian matrix. The
derivative of its vanishing eigenvalue equals the derivative of its
determinant divided by the trace of its adjugate. The quasiparticle
matrix for (1) is $2iD$, since the real Majoranas square to one.
For the monic interpolant $p$ the resulting magnitude is
$4|\det(T)p'(x)\sin k|/|\operatorname{tr}\operatorname{adj}(D)|$.
All principal minors are evaluated at enclosed roots. Multiply by
$(n+3)\tau$ for speeds in physical sites per time at leading order.

Finally, bracket each positive root at angles within 0.101 times
the displayed separation lower bound. At each bracket endpoint
interpolate the determinant as a degree-at-most-$n$ polynomial in
$y=u'/u-1$ on $n+1$ distinct integers. Bound all nonconstant terms
by the sum of the absolute coefficients times powers of the stated
radius. The opposite endpoint signs survive for the entire interval.
Negative roots follow by conjugation. Each pair-sum difference moves
by at most 0.404 times the separation lower bound. This proves the
open exchange window, in addition to the center checks.
[All center angles and speeds](certificates.txt)

## Occupation-space check

[words.py](words.py) extracts the physical blocks from the 49-by-49
bond, with no prefix gauges or tree spectra. It builds a one-head
matrix on literal ordered words and the Kronecker sum on two
neighbouring intervals. With $Y=V K_0^{-1} S$, it computes
$-Y^\dagger K_0^{-1}Y$ on the entire pinned code and removes its
trace part. It compares with (1) of the band proof and checks the
data control separately. At $w=3/4,R=3,\rho=1/4,\xi=1/2$ the
relative maximum errors through $n=3$ were below $2\cdot10^{-10}$.
The largest test includes all 57,600 two-head words and all 64
pinned occupations. This checks the signs at well-resolved parameters.
The certificates at 14 and 16 bits use the analytic reduction and
ball arithmetic.
