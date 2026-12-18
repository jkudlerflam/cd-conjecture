# Three explicit six-state members

**[Proved, computer-assisted]** Use the [bond](README.md) with
$a=4$, $h=R^2$, $\rho=1/32$ and $\xi=1/256$. In the last two
control columns the intervals are independent. The center of $u$
is exact. The small parameter $t$ tends to zero at fixed compatible
ring size in the [physical reduction](REDUCTION.md). There is no
numerical threshold on $t$ in this result.

| Bits | $w$ | $R$ | $u$ | Certified relative radius in $u$ | $10^{12}\nu$ |
|---:|---:|---:|---:|---:|---:|
| 12 | $1/2$ | $2^{25}$ | $2^{-142}$ | $2^{-12}$ | $157612\pm1$ |
| 16 | $1/8$ | $2^{26}$ | $2^{-235}$ | $2^{-13}$ | $80262\pm1$ |
| 20 | $1/32$ | $2^{27}$ | $2^{-359}$ | $2^{-14}$ | $40906\pm1$ |

| Bits | Crossings | Different unordered sums | Center sum gap, radians | Center minimum speed in cells, divided by $\tau t^5$ | Leading free $c$ |
|---:|---:|---:|---:|---:|---:|
| 12 | 24 | 289 | $>0.00038$ | $8.30511\cdot10^{-44}$ | 6 |
| 16 | 32 | 513 | $>0.000063$ | $1.06030\cdot10^{-71}$ | 8 |
| 20 | 40 | 801 | $>0.000067$ | $1.25356\cdot10^{-109}$ | 10 |

The $n$ conjugate pairs always give the same zero sum. The numbers
of different sums are maximal under that constraint. The physical
speed hierarchy is distinct from the microscopic coefficient spread.

## Rational transfer and free energies

[finite.py](finite.py) computes (1) of [the band proof](BAND.md)
over the rationals. For this paragraph $A_j,X_j,B_j$ denote
the leading $j$-row determinants of the three shifted paths,
with $A_0=X_0=B_0=1$. The common denominator of the two transfer
functions is $A_n X_n B_{n+1}$. The left and right numerators at
index $i$, with $\xi$ included on the left, are
$$
 \xi R^n w^i A_{n-1-i} R^{n-i} B_i,\qquad
 w^i A_{n-1-i} X_n R^i B_{n-i}.
$$
These follow from the endpoint cofactor on each path, using
reflection symmetry of the B path. The numerators for the
scalar $F(n,n)$ are
$(\xi^2 X_{n-1}A_n+A_{n-1}X_n)B_{n+1}$ and $B_n A_n X_n$.
The [companion moment formula](../d7_all_n_20261129/COMPANION.md)
computes their heat inner products. This shares the moment solver
of the seven-state script with new path lengths and numerators.
A separate quadrature of products of the three numerical resolvents
tests every entry and the scalar at $w=3/4,R=3,\rho=1/4,\xi=1/2$
through five bits, with relative differences below $10^{-12}$.

## Certificates

[certificates.py](certificates.py) uses exact rational inequalities
for (1) of [the selector](SELECTION.md). For a shift $\Delta$ of
$\nu$ away from the centered selector value, $\kappa$ changes by
$-3R\Delta/(n+3)$ and $c$ by $nR\Delta/(n+3)$. The test includes
the full rounded interval, and the smallest dimensionless surplus
apart from $\nu$ exceeds $0.00017$ in all cases.

The remaining tests use the [transfer-only routines](../d7_majorana_20261218/certify.py)
at 1280-bit Arb precision. For each center the determinant in
$x=z+1/z$ has $n$ disjoint sign brackets in $(-2,2)$ exhausting
its degree. The [bracket, speed and interpolation proof](../d7_majorana_20261218/FINITE.md)
applies verbatim to (2) of this band since the Majorana normalization
and exchange are identical. This certifies the number of simple
crossings and the quartic separation throughout the displayed
exchange interval. It uses no assumption about the limiting
binomial approximation.

At the exact centers the [two-prime argument](../d7_all_even_20261218/CENTERS.md)
applied to the unnormalized determinant proves that the positive
momenta and $2\pi$ are rationally independent. The pairs of primes
giving irreducibility of degree $n$ and a reduction of degree $n-1$
are respectively $(197,67),(73,15461),(199,277)$. This stronger
test is only asserted at the centers. [Complete output](certificates.txt)

## Physical word checks

[occupations.py](occupations.py) uses the literal terms of
[bond.py](bond.py) at the moderate parameters of the quadrature.
It checks the 26 directed transitions, Hermiticity, the ordered charge
and the two paths from a triple. In the one-head word spaces it
eliminates the penalized endpoint, checks the exact diagonal
cancellation and forms the virtual turn. On two intervals it
expands the exterior vectors of
$S_3^\dagger K_0^{-1}D_0K_0^{-1}S_3$ to order two in the conversion.
The resulting operator matches (2) on every occupation through
three bits per cell, with maximum relative error below $10^{-12}$.
The last test has 6,400 virtual states and all 64 data occupations.
It also checks the exact scalar property numerically at conversion
$1/2$ and the projected data exchange separately.

[markers.py](markers.py) enumerates all 9,908 neutral masks on
rings of length 6 through 13 with at least six markers. It uses
zero data because the move supports and absolute weights here are
bit independent. It verifies the singleton count, the two bridge
outputs, the upper bound for dimer escape, the inverse multiplicity
and the material distance after one bridge. In particular a dimer
walk next to a one-datum gap can still land on a penalized bond.
This is why the dimer estimate is an upper bound. The two word
checks take a few seconds together.
