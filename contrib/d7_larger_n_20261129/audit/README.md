# Independent seven-state leading-symbol audit

2026-11-29. **[Proved and checked, finite leading symbol.]** The two
independently proposed mass-two four-flavour tuples in this directory both
have eight simple Fermi points. Each of their 36 unordered momentum-pair
products (including repetitions) is distinct. Team A's independent
auditor was `/root/certifier29`, GPT-6.2 Astra, max reasoning. No human
audit is implied.

| Literal input | Minimum root chord exceeds | Minimum pair-product chord exceeds | Minimum absolute physical slope exceeds | Weak matrix-unit magnitude spread | Weak real-quadrature spread |
|---|---:|---:|---:|---:|---:|
| [Manager, first tuple](input_n4_first.json) | .5572754 | .01911280 | 7.16444e-11 | 4.482635 | 5.402613e8 |
| [Continuation researcher, second tuple](input_n4_second.json) | .6692892 | .00237911 | 8.44193e-11 | 247.9020 | 1.3903351e9 |
| [Continuation, n=4 mass 1.85](input_n4_mass185.json) | .6795391 | .00140645 | 6.92400e-10 | 240.0399 | 6.322627e9 |
| [Continuation, n=5 mass 1.89, six crossings](input_n5_partial.json) | .6562932 | .04389005 | 1.314461e-8 | 3.378164 | 2.000539e6 |

The weak spreads use the four literal coefficients
`mu+eta,mu,kappaL,kappaR`, or their six real field/exchange quadratures
after dropping zero coefficients and removing the common scale. The
small imaginary exchanges account for the large quadrature spreads. The
microscopic walk, conversion, port and common weak scale have additional
relative sizes. The separate velocity values refer to the orthonormal
clock ground-state code and site-independent cell momentum. Multiplying
by `t0=lambda² g² w_0²` gives the leading energy derivative. Microscopic
site momentum introduces another factor of the cell length `n+1`.

## Carrier, self-energy and controls

The physical inputs are the seven states L0,L1,R0,R1,W,A,B, the
equal-cost real A/B path walks (A has the crossed-occupation sign),
the antisymmetric WW to BA/AB port, the single AR1 to BR0 conversion,
the L1/R1 fields and the two independent complex same-side exchanges.
The weak backgrounds are measured in units of `t0`. These hypotheses
are the [literal bond and control family](../../unbounded_smaller_d_20261128/candidate_checks/bond7_background.py)
with the optional WR1 projector set to zero.

Let `s=n+1`, `m=Delta+2cos(pi/(n+2))`, `R=(2m I - adjacency of the
s-by-s open square)^(-1)`, and `x=R e_(n,0)`. The physical port acts
only at this corner. At second order in the conversion, changing the left
and right bit at vertices i and j gives

```
T_ij = -2 < (Pi_i tensor I)x, R (I tensor Pi_j)x > .
```

Both carrier species have the same real R. The two same-side conversion
Gram matrices are real symmetric. After removing the anticommutator
constant, the pair of opposite port channels takes the difference of
each Gram matrix and its transpose. The generated onsite coefficient
therefore vanishes at this order. To track its signs explicitly, write
`c_i,d_j` for the *within-cell* Jordan–Wigner annihilators and
`P=(-1)^N_left`. Operators from the two cells commute in this notation.
The crossed-bit gauge multiplies the port injection into AB by `-P`
and into BA by `+1`. Writing `U_i=(Pi_i ⊗ I)x` and
`V_j=(I ⊗ Pi_j)x`, the two first-conversion amplitudes are

```
F_BB = -sum_i U_i c_i P + sum_j V_j d_j ,
F_AA =  sum_i U_i c_i†  - sum_j V_j d_j† P .
```

The coefficient `-F_BB†R F_BB-F_AA†R F_AA` has the same-side sums
`c_i† c_j + c_i c_j†` (and analogously d) against a symmetric Gram
matrix. Anticommutation leaves only the scalar. The cross-terms give
`-2 U_i^T R V_j (c_i† P d_j + h.c.)`. The string P is precisely the
one needed to concatenate the two cells into a single fermionic Fock
space. This calculation uses neither the payload size nor a restriction
on its occupancy. The detailed physical reduction and the
earlier all-64-state n=3 Fock check are in the
[prior audit](../../unbounded_smaller_d_20261128/independent_audit/N3_AUDIT.md).
The current script checks the resulting finite scalar reduction at n=4.

[physical.py](physical.py) solves the pair-grid equation independently
by transfer across rows. If `D=2mI-A_path`, it propagates
`y_(r+1)=D y_r-y_(r-1)-b_r` from a trial first row, enforces the far
Dirichlet boundary with a single s-by-s inverse, and checks every original
linear equation exactly. It reconstructs the three field/exchange
profiles by acting on literal one-particle W words, without reading a
logical matrix from the search. For n=4 the clock probabilities are
`(1,3,4,3,1)/12`, the L1 profile is `(11,8,4,1)/12`, and the upper
LL/RR exchange profiles are `(8,4,1)/12` and `(1,4,8)/12`.

## Exact crossings and velocities

The Hermitian orthonormal-code symbol is `h=M+exp(ik)T+exp(-ik)T^T`.
For `q=tan(k/2)` define

```
D(q) = (1+q²)M+(1+iq)²T+(1-iq)²T^T,
P(q) = det D(q),    C(q) = sum_j det D(q) with row and column j deleted.
```

Their degrees are at most 2n and 2n−2. [certify.py](certify.py) evaluates
real determinants and their principal minors by signed subset expansion.
Exact rational interpolation recovers P,C and checks them at further
off-grid arguments. A rational Sturm chain isolates *every* finite real
root and detects multiplicity. The degree deficit of P gives the
multiplicity at k=pi in the reciprocal chart. Both n=4 cases have
degree eight, terminal Sturm degree zero and endpoint variations 8,0.
Their determinants of T are nonzero as well.

At a simple zero of P, the unique zero eigenvalue of D has derivative
`P'/C`. On its normalized eigenvector the term differentiating the scale
`1+q²` vanishes, and `(1+q²)dk/dq=2`. Thus the *physical* derivative
`d epsilon/dk=P'/(2C)`; the reciprocal chart `u=cot(k/2)` contributes
the opposite sign. Interval Horner evaluation gives a signed enclosure
at every reported root. Each rational momentum interval yields a rational
unit-circle centre and a disc radius bounded by its interval width,
using `|dz/dq|<=2`. Product-disc radii add. Rational square-root lower
bounds minus those radii give the quoted chord margins.

The [first certificate](certificate_n4_first.json) and
[second certificate](certificate_n4_second.json) include exact input,
T, M, primitive determinant, rational brackets and physical-slope
enclosures. The [n=3 calibration](calibration_n3.json) reproduces the
previous rational carrier and physical slopes, including the smallest
absolute slope 1.212665156739e-6.

From this directory, run:

```sh
python3 certify.py --calibrate -o calibration_n3.json
python3 certify.py input_n4_first.json -o certificate_n4_first.json
python3 certify.py input_n4_second.json -o certificate_n4_second.json
python3 certify.py input_n4_mass185.json -o certificate_n4_mass185.json
python3 algebraic_n5.py input_n5_partial.json -o certificate_n5_partial.json
```

Each uses only the Python standard library and small exact matrices.
No cluster job was submitted by the auditor. Finite-coupling sector
selection, interaction control, thermodynamic matching and unbounded
microscopic unitary compact Virasoro c are separate open steps.

## Five-flavour cubic clock and a partial result

**[Proved and checked, finite leading symbol.]** At the literal
[m=1.89 n=5 tuple](input_n5_partial.json), the algebraic-clock
[certificate](certificate_n5_partial.json) finds exactly six simple Fermi
points. The degree-ten secular polynomial has four further nonreal
degrees, counted with multiplicity. The nearest pair-product chord is
above .04389005. This member has three right- and three left-moving
crossings. The successful n=4 members have four of each.

For n=5 write r=2cos(2pi/7). Its equation is
`r³+r²−2r−1=0`, with the physical root the unique one in (1,3/2).
This follows by summing the seventh roots of unity and pairing
conjugates. The values `2cos(2j pi/7)` follow from their second-order
Chebyshev recurrence. The exact path probabilities take the form

```
w_0,w_1,w_2 = (2−r, 4−r², 1+r+r²)/14 ;  w_(5-j)=w_j .
```

[algebraic_n5.py](algebraic_n5.py) brackets r by rational bisection
and bounds the difference between each exact w and its rational centre
using the derivatives of these three quadratics. Multiplying by the
actual field and exchange coefficients bounds the Hermitian onsite
operator-norm error. The carrier T is still rational at rational m.
At each integer Cayley interpolation node the determinant error is at
most `(B+e)^n−B^n`, from Weyl and the product expansion, with a verified
matrix norm bound B and perturbation bound e. Each principal minor obeys
the analogous estimate. Lagrange interpolation and outward rounding
therefore enclose every coefficient of the **actual** P,C.

On each chart `q=tan(k/2)` and `u=cot(k/2)` with coordinate in [-1,1],
interval Horner arithmetic either excludes zero on a whole subinterval
or proves a strict derivative sign there. In the latter case endpoint
signs determine whether it contains exactly one simple root or none.
The two chart seams are checked explicitly. The sign of the leading
coefficient excludes a zero at k=pi. The remaining root intervals are
refined before the slope and unit-circle product checks. The coverage
proves the exact real count even when fewer than ten momenta cross.
Every numerical projection or determinant in this certificate is backed
by rational enclosures.
