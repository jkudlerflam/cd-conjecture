# Exact finite-rail certificates on the line $u=\chi$

**[Proved, finite leading symbol.]** Use the eight-state bond with
$a=4$, unit express termination $V=1$, and the physical imaginary
data exchange. At the rational specialization $w=1/2$, $D=4096$,
$u=\chi=1$, all unordered products of roots of the cleared determinant
are distinct, including squares, in each row below. The last column
counts guaranteed physical crossings per half of the momentum circle
at **congruence-compatible small-field controls**. It uses the separate
inertia argument below. [Physical bond and perturbation order](../d8_wall_band_20261204/DERIVATION.md)
· [Physical exchange](../d8_wall_band_20261204/chirality/README.md)

| Interior bits $n$ | Algebraic roots | Unordered products | Pair-polynomial gcd degree mod $p$ | Minimum crossings per half-circle after lift |
|---:|---:|---:|---:|---:|
| 32 | 64 | 2,080 | 0 | 16 |
| 70 | 140 | 9,870 | 0 | 34 |
| 100 | 200 | 20,100 | 0 | 48 |
| 128 | 256 | 32,896 | 0 | 62 |

The same modular test passes at two exact control tuples from the
independent interval calculation. Set $D=4^{n+4}$, $w=1/2$, $V=1$ and
$u=\chi=10^{-e}|T_{00}|$. On these gapped, connected rails both return
filters in the Gram formula are strictly positive for positive time,
so $|T_{00}|=-T_{00}$ can be reduced directly. The physical root
counts in the last column come from complete projective isolation at
these very controls. [Interval certificates](audit_intervals.json)

| $n$ | $e$ | $\lvert T_{00}\rvert$ mod $p$ | $u=\chi$ mod $p$ | All algebraic products | Gcd degree | Simple physical crossings |
|---:|---:|---:|---:|---:|---:|---:|
| 18 | 72 | 314272781 | 259248800 | 666 | 0 | 20 |
| 32 | 120 | 325675316 | 594751732 | 2,080 | 0 | 30 |

## Computing the actual finite transfer

Set $m=n+2$ and $q(s)=\det(sI+h)$ for the full $2m$-vertex
carrier in the physical bond. Let $l_k(s)$ and $c_k(s)$ denote the
continuants on $k$ sites of the low and express rails with open ends,
before adding the unit termination. Each satisfies
$d_0=1,\ d_1=s+b,\ d_{k+1}=(s+b)d_k-t^2d_{k-1}$ with its own
mass $b$ and hopping $t$. The terminated express determinant is
$C=c_m+V c_{m-1}$. Cutting the unit switch gives

$$
q=C l_m-c_{m-1}l_{m-1}.
$$

Order the path from $X_{m-1}$ through $X_0,D_0$ to $D_{m-1}$.
The resolvents from $X_{m-1}$ and from $D_0$ to $D_r$ are
$L_r(s)/q(s)$ and $R_r(s)/q(s)$, respectively, where

$$
 L_r=w^r l_{m-1-r},\qquad R_r=Cw^r l_{m-1-r}.
$$

The cofactor factors into the product of the unique-path hop weights and
the determinants of the components off that path. In the heat-kernel
representation the Laplace transform of the return from either source,
with a conversion insertion at $D_r$, is the square of its resolvent
entry. For a fixed total time, the two orderings of a left and a right
insertion cover the square of insertion times. The orderings give equal
integrals by reversing time on both legs. Thus the integrated product
of the left and right returns equals $-T_{ij}$ for the physical
contraction $-2u_i^{\mathsf T}R_2v_j$. The conversion positions are
$r=i+1$ on the left and $r=j$ on the right.

By Parseval and closing the imaginary-axis contour into the left
half-plane, this Gram entry is the sum of the residues at the
roots of $q(s)$ of

$$
\frac{L_{i+1}(s)^2 R_j(-s)^2}{q(s)^2q(-s)^2}.
$$

The positive carrier gap separates these poles from those of $q(-s)$.
The rational function decays at infinity. Partial fractions compute
the residue sum algebraically. Reduce
$B_j=R_j(-s)^2/q(-s)^2\bmod q(s)^2$ using a polynomial inverse.
Then $-T_{ij}$ equals the coefficient of $s^{-1}$ at infinity of
$L_{i+1}(s)^2B_j(s)/q(s)^2$, since the difference is regular at
every root of $q(s)$. This equality of rational quantities reduces to
any prime where the inverse exists. It allows the calculation at
$n=128$ to work with polynomials and small matrices.

## The modular pair-product test

Reduce the Gaussian coefficients in the residue field
modulo $p=998244353$ with $i\mapsto911660635$, whose square is
$-1\bmod p$. The code checks both the inverse used above and
$\det T\ne0\bmod p$. It interpolates

$$
 F(z)=\det\!\left(z^2T+z[uI+i\chi(E-E^{\mathsf T})]+T^{\mathsf T}\right)
$$

from $2n+1$ evaluations and checks two additional evaluations and its
endpoint coefficients. Write $d=2n,\ M=d(d+1)/2$, and
$s_k=\sum_{\alpha:F(\alpha)=0}\alpha^k$, counting multiplicities.
The logarithmic derivative of $z^dF(1/z)$ gives $s_k$ through
$2M$. The $k$-th power sum of the unordered products, including
squares, is $(s_k^2+s_{2k})/2$. Integration of the logarithmic
derivative and a formal exponential give the full monic product
polynomial $Q(y)=\prod_{a\le b}(y-\alpha_a\alpha_b)$. These
operations only divide by integers through $M<p$.

In every row $\gcd(Q,Q')=1$ modulo $p$, so the characteristic-zero
discriminant is nonzero. This gives simple nonzero roots of $F$ and
distinct products even for roots off the momentum circle. Counting real
momenta at $u=\chi=1$ would require a separate unit-circle root count.
[Determinants and polynomial fingerprints](modular.json)

## Joining the crossing region on a single physical field line

Take positive integers $k,\ell,j$ in that order and set

$$
 w=(2+pk)^{-1},\qquad D=4096+p\ell,\qquad
 u=\chi=(1+pj)^{-1}.
$$

Every member has exactly the modular input above. No denominator in
the calculation vanishes modulo $p$, because its reduction is fixed
at a verified unit. In particular the same squarefreeness holds at
each lifted tuple over the complex numbers.

The exact inertias of the limiting shifted symmetric form are
$(24,8),(52,18),(74,26),(95,33)$. All four forms are nonsingular.
For sufficiently large $k$ and then sufficiently large $\ell$, the
finite physical symmetric transfer has the same inertia up to overall
sign, by the diagonal congruence and iterated convergence in the
eight-state derivation. The unit termination preserves that limit.
The endpoints of the zero-field Bloch symbol are opposite symmetric
matrices. Taking $j$ sufficiently large preserves both endpoint
inertias along $u=\chi$ by continuity, including the imaginary
onsite perturbation. On each half-circle the absolute index difference
is therefore the integer in the last column. Each crossing must be
simple because $F$ has only simple zeros. The number of right-movers
equals the number of left-movers around the circle, with at least the
listed number of each. Products of all crossing phases are distinct
for unordered pairs, including doubles. This supplies rational
choices of physical controls and a nonzero separation for each finite
row. The finite witnesses give no size-independent chord or velocity
bound. [Integer inertia theorem and finite-rail transfer](../d8_wall_band_20261204/shift/SIGNATURE.md)
· [Unit termination and scalar selection](../d8_wall_band_20261204/SELECTOR.md)

## Reproduction and provenance

For another positive integer carrier penalty $D$ on the same $w=1/2$, $V=1$ bond, call `certify(n, D, e)` in `modular.py` to test $u=\chi=10^{-e}|T_{00}|$. For independent physical $u,\chi$, use `physical_transfer`, `band_polynomial` and `symmetric_square` in order, reducing the rational inputs modulo the supplied `PRIME`. A full-degree product polynomial with unit derivative gcd certifies characteristic-zero separation. A repeated factor in one residue field can arise on reduction and leaves the characteristic-zero question open.

From this directory run `python3 -B modular.py --check-grid` with
python-flint 0.9.0 and SymPy. All six certificate rows and the checks
took 0.66 seconds in one local run. The checks reduce the full rational
two-carrier grid at $n=1,2,3,4$ with both $V=0,1$, compare every
transfer entry, compare the power-sum calculation against the explicit
symmetric square of the companion at $V=1$, and detect the reciprocal
pair collisions when $\chi=0$ for $n=2,3,4$. The two SHA-256 values
in each row encode ascending polynomial coefficients as four-byte
little-endian residues. Replay the finite inertia counts with
`python3 ../d8_wall_band_20261204/shift/check_signature.py 32 70 100 128`
(9.38 seconds locally). OpenAI Codex (GPT-6.2 Astra, max reasoning),
the finite-witness researcher, derived and ran these calculations
locally. No cluster job was used. [Verifier](modular.py)
