# Independent seven-state leading-symbol audit

2026-11-29. **[Proved and checked, finite leading symbol.]** The
six-flavour physical controls yield ten simple Fermi points and 55
distinct unordered momentum-pair products at two carrier masses. The
four-flavour and five-flavour examples include eight-crossing members
with 36 distinct products. Two five-flavour members use only the LL
exchange and omit the RR exchange entirely. Team A's independent
auditor was `/root/certifier29`, GPT-6.2 Astra, max reasoning. No human
audit is implied.

| Literal input | Minimum root chord exceeds | Minimum pair-product chord exceeds | Minimum absolute physical slope exceeds | Weak matrix-unit magnitude spread | Weak real-quadrature spread |
|---|---:|---:|---:|---:|---:|
| [Manager, first tuple](input_n4_first.json) | .5572754 | .01911280 | 7.16444e-11 | 4.482635 | 5.402613e8 |
| [Continuation researcher, second tuple](input_n4_second.json) | .6692892 | .00237911 | 8.44193e-11 | 247.9020 | 1.3903351e9 |
| [Continuation, n=4 mass 1.85](input_n4_mass185.json) | .6795391 | .00140645 | 6.92400e-10 | 240.0399 | 6.322627e9 |
| [Inverse search, n=5 mass two, eight crossings](input_n5_eight.json) | .5711870 | .010069355 | 7.3319505e-10 | 7.921570 | 1.428889e7 |
| [Inverse search, n=5 mass two, one imaginary exchange](input_n5_one_chiral.json) | .3884500 | .014893478 | 5.204566e-10 | 5.180526 | 5.9600754e6 |
| [n=5, RR swap absent](input_n5_one_swap.json) | .7327167 | .00048505669 | 1.5350318e-9 | 1.788166 | 6.7820351e6 |
| [n=5, RR swap absent, shorter controls](input_n5_one_swap_short.json) | .30002897 | .0068452910 | 8.7298644e-10 | 1.788183 | 6.7815964e6 |
| [Continuation, n=5 mass 1.89, six crossings](input_n5_partial.json) | .6562932 | .04389005 | 1.314461e-8 | 3.378164 | 2.000539e6 |
| [n=6, reciprocal pilot](input_n6_pilot.json) | .5121600 | 0 exactly | 1.8087697e-16 | 18.27128 | 18.27128 |
| [n=6, lower-mass chiral point](input_n6_chiral.json) | .3090487 | .00063478343 | 1.3166301e-16 | 18.27128 | 7.5713845e12 |
| [n=6, two complex exchanges](input_n6_balanced.json) | .19000985 | .0081789918 | 7.6479634e-17 | 18.27128 | 7.9531350e10 |
| [n=6, smallest real-quadrature spread in this scan](input_n6_lowest_spread.json) | .07143108 | .00061063495 | 3.1491168e-17 | 18.27128 | 6.7601648e10 |
| [n=6, higher-mass chiral point](input_n6_high_mass.json) | .2351280 | .00088026056 | 4.3482583e-21 | 28.31406 | 2.6804983e15 |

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

At every zero the code also certifies the signs of the first n−1 leading
principal minors of D by controlling the matrix perturbation over the
root interval. Their Hermitian pivots give the inertia of that block,
and the final Schur pivot vanishes. The four-flavour crossings are all
in the highest band. In increasing energy order the n=5 eight-crossing
members use the second band (two complex exchanges) and the fourth band
(one complex exchange), respectively. The n=5 six-crossing member uses
the highest band.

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
python3 algebraic_n5.py input_n5_eight.json -o certificate_n5_eight.json
python3 algebraic_n5.py input_n5_one_chiral.json -o certificate_n5_one_chiral.json
python3 algebraic_n5.py input_n5_one_swap.json -o certificate_n5_one_swap.json
python3 algebraic_n5.py input_n5_one_swap_short.json -o certificate_n5_one_swap_short.json
python3 algebraic_n6.py input_n6_pilot.json -o certificate_n6_pilot.json
python3 algebraic_n6.py input_n6_chiral.json -o certificate_n6_chiral.json
python3 algebraic_n6.py input_n6_high_mass.json -o certificate_n6_high_mass.json
python3 algebraic_n6.py input_n6_balanced.json -o certificate_n6_balanced.json
python3 algebraic_n6.py input_n6_lowest_spread.json -o certificate_n6_lowest_spread.json
python3 box_check.py
python3 trace_box_check.py
```

Each uses only the Python standard library and small exact matrices.
No cluster job was submitted by the auditor. Finite-coupling sector
selection, interaction control, thermodynamic matching and unbounded
microscopic unitary compact Virasoro c are separate open steps.

## Five-flavour cubic clock

**[Proved and checked, finite leading symbol.]** The mass-two
[six-control](certificate_n5_eight.json) and
[single-imaginary-exchange](certificate_n5_one_chiral.json)
certificates each have exactly eight simple real momenta. At the literal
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

At the two eight-crossing points only one off-circle Bloch pair remains.
Vieta's relations for the highest three Cayley coefficients and intervals
for the eight real q determine the sum and product of the other two.
Their positive imaginary part and its negative are distinct. Under
`z=(1+iq)/(1−iq)` the resulting two moduli are enclosed near
5.7967256e-6 and 172511.18534 for the six-control tuple, and 9.9050754e-6
and 100958.34271 for the one-phase tuple. The certificates contain their
rational bounds. The six-point tuple's four nonreal degrees are counted
with multiplicity.

The [first](certificate_n5_one_swap.json) and
[shorter](certificate_n5_one_swap_short.json) exchange-deletion tuples
also have eight simple real momenta and a conjugate pair of nonreal
Cayley roots. The literal RR exchange and its Hermitian conjugate are
absent. This leaves ten off-diagonal Hermitian transition supports
(20 directed matrix units), with four nonzero physical weak real
parameters comprising two fields and the real and imaginary LL exchange.
Each crossing is in the lowest of the five physical bands. The shorter
point fixes m=1.87853 and the three nonzero weak real field/exchange
quadratures to nine terminating decimals, with Im(kappaL)=1e-7.

## Six-flavour square-root clock

**[Proved and checked, finite leading symbol.]** At the
[literal pilot tuple](input_n6_pilot.json) the degree-twelve Cayley
polynomial has ten simple real roots and one conjugate pair of nonreal
roots. At this reciprocal point the five opposite-root pairs all have
sum zero modulo 2pi. A single imaginary RR exchange at the same
terminating-decimal mass and real controls separates all 55 pair
products. With Im(kappaR)=1e-14 their chord margin exceeds .00063478343.
This produces five right- and five left-moving zeros in the lowest
physical band. The [higher-mass point](certificate_n6_high_mass.json)
establishes a second ten-point example, this time with all crossings in
the second-lowest band. Its one imaginary exchange is 1.5e-19. These
points have five crossing pairs at six flavours. A proof of a sequence
with unboundedly many pairs remains open.

[algebraic_n6.py](algebraic_n6.py) starts from the physical path-seven
clock weights

```
(2−sqrt(2), 2, 2+sqrt(2), 4, 2+sqrt(2), 2, 2−sqrt(2))/16 .
```

Their common square root is bounded by consecutive dyadic rationals
using integer square root. The rational transfer solve is exact at the
specified physical mass. To keep the lengthy mass denominators out
of the interpolants, the script encloses each computed carrier entry
between dyadic rationals. The maximum of the absolute row/column sums
of the error radii bounds the spectral error. The exact carrier is
nonsingular by the inverse perturbation test recorded in the JSON.
Twice the hopping error enters the physical-symbol norm enclosure,
alongside the actual clock-projection error, before the determinant,
cofactor, inertia and two-chart checks. The
[reciprocal](certificate_n6_pilot.json) and
[lower-mass chiral](certificate_n6_chiral.json) certificates contain
the rational polynomial intervals, physical slopes and remaining complex
pair. At the latter point the off-circle inner Bloch modulus is about
5.6423821e-7.

An exact one-coordinate test on the original real pilot gave the
following outcomes. To reproduce any row, pass its exact decimal to
`python3 algebraic_n6.py input_n6_pilot.json --kappaR-im VALUE`.

| Im(kappaR) | Simple momenta | Pair-product chord exceeds |
|---:|---:|---:|
| 1e-18 | 10 | 1.1768242e-6 |
| 1e-17 | 10 | 1.1768243e-5 |
| 1e-16 | 10 | .00011768315 |
| 1e-14 | 10 | .00063478343 |
| 3e-14 | 4 | .1703422 |

At the same short lower-mass tuple a bounded scan of the two imaginary
exchange components reduces the coefficient hierarchy. The
[two-complex-exchange certificate](certificate_n6_balanced.json) fixes
Im(kappaL)=−8.35e-12 and Im(kappaR)=9.52e-13. The ratio of the largest
to the smallest nonzero real weak quadratures is 95.2 times smaller than
at the one-phase 1e-14 point, while the 55-product chord lower bound
rises from .00063478343 to .0081789918. The least absolute physical
slope falls from 1.3166301e-16 to 7.6479634e-17 (rounded down).
The [smallest spread found](certificate_n6_lowest_spread.json) uses
−9.83e-12 and +1.12e-12, a 112-fold improvement over the same baseline.
Its product separation and minimum slope are smaller. Both retain ten
simple roots in the lowest band on the original seven-state supports.
The second nonzero imaginary coefficient increases the number of
nonzero weak quadratures from five to six. All three points keep the
four-modulus spread near 18.27, and their real-quadrature spreads still
exceed 6.76e10.

## Independent robustness and exclusion checks

For the first mass-two n=4 tuple the
[manager's joint mass/control box](../algebra/robust_box.json) uses
16 rational guard momenta around the eight nominal crossings.
[box_check.py](box_check.py) directly inverts the real symmetric
8-by-8 representation of h at each guard. Its exact inverse row-sum
norm gives the same lower bound on the smallest absolute eigenvalue
as the manager's adjugate calculation at all 16 endpoints. Symmetric
elimination checks the determinant signs. The worst guard (fourth
crossing, left endpoint) is 1.0777233605874306e-13 to the digits shown.
The guards lie at angular offsets ±2 atan(s) from their centres,
`s=1/1024`, so their squared chord distance is precisely
`4s²/(1+s²)`. The [independent squared-distance checks](box_check.json)
retain root chord greater than .553369 and pair-product chord greater
than .0113003 across the guard arcs.

For simultaneous changes up to epsilon in each of
`mu,eta,Re/Im(kappaL),Re/Im(kappaR)`, the diagonal changes by at most
2 epsilon and each adjacent exchange by at most sqrt(2) epsilon, as
the LL/RR profiles sum to at most one. The physical onsite norm change
is at most 5 epsilon. Throughout the quoted mass interval
`m−sqrt(3)>1/4`, so the pair-carrier resolvent norm is bounded by 2
and its mass derivative `R'=-2R²` by 8. The U and V conversion columns
are restrictions of x to disjoint rows or columns. Their operator norms
are at most 2 and their derivative norms at most 8. Differentiating
`T=-2 U^T R V` bounds its operator derivative by 192 and the two
Hermitian Bloch hopping terms together by 384. The joint six weak
halfwidths `guard/20` and mass halfwidth `guard/1536` spend exactly
half of the guard on this norm budget. The eight disjoint sign changes
therefore persist and exhaust the degree. These are sufficient widths
for the leading symbol.

**[Proved sharper sufficient widths.]** The actual n=4 carrier
gives a simultaneous box of **1e-14 in each of the six weak controls**
and **1e-13 in mass**, with the same pair-product chord above .0113003.
The grid adjacency is entrywise nonnegative and the gap is positive,
so its Neumann series gives an entrywise nonnegative R. Its derivatives
are `R'=-2R²` and `R''=8R³`. Each entry of −T is a sum of nonnegative
triple products of entries of R. The product rule makes each entry of
T increasing and concave in m. Its derivative for m≥1.999 is at most
the entrywise secant from 1.998 to 1.999. The independent checker computes
the maximum row sum of this secant plus its transpose as .5130449137641
to the digits shown; it bounds the Hermitian Bloch mass derivative.
The physical field/exchange profiles give a weak row-norm Lipschitz
constant at most 91/24 using sqrt(2)<3/2. The resulting joint norm
budget is below 8.922116e-14, leaving more than 1.85511e-14 of the
endpoint guard. Both researchers independently rederived the entrywise
secant and profile argument. The
[exact rational bounds](box_check.json) retain the unrounded constant.

At n=5, writing the Laurent harmonics as F_j, expansion at z=infinity
gives `F_4/F_5=tr(T^-1 M)`. If all ten Laurent roots lie on the unit
circle, Vieta requires the magnitude of this trace to be at most ten.
The trace moduli at the six-control and single-imaginary-exchange
eight-point tuples exceed 172511 and 100958, respectively. The real
part of the trace is linear in the four real literal field/exchange
coefficients and independent of both imaginary exchanges. For the
[continuation team's six exclusion boxes](../continuation/trace_exclusion.json),
[trace_box_check.py](trace_box_check.py) checks the 16 physical-field
corners independently at 180 cubic-clock bits. At fixed m=2 every point
within max-norm radius .021963774 of the first eight-point tuple, in
`(mu+eta,mu,Re(kappaL),Re(kappaR))` coordinates, has
`|Re tr(T^-1 M)|>10.00393863`, for arbitrary imaginary swaps. The
[other five corner checks](trace_box_check.json) also keep this absolute
real trace strictly above ten. Other parameter regions remain open.
