# When a second physical conversion changes the slow-clock root count

November 29, 2026. **[Proved for leading full-Fock coefficients, checked
by exact finite arithmetic.]** A tuned complex second conversion on the
literal seven-state bond gives four simple Fermi points for four payload
bits and arbitrarily small positive active walk. All four lie in antipodal
pairs. This supplies a sharp exception to the fixed-rung-ratio result
and gives a constraint on how the projected onsite terms can help at
any cell size. The free theory in the tuned example has two pairs of
Fermi points. Microscopic interacting Virasoro central charge is open.

## A cut bound for physical diagonal fields and swaps

Use the equal A/B carrier, balanced nonzero ports and the normalization
of the [literal bond](PHYSICAL_BOND.md). Write `z=exp(ik)`,
`x=(w/(2a))²`, `D_ii=x^min(i,n−1−i)` and choose the positive scalar
`b(x)` which gives a nonzero finite transfer after dividing
`D⁻¹ T D⁻¹` by `b(x)`. For a uniform active diagonal, one choice is
`(2a)^−3` for two nonzero fixed rungs, or `x(2a)^−3` for a one-sided
rung or the critical tuning below. Overall constant factors can be
absorbed in the transfer. Physical energy units also include
`lambda²g²|v_0 v_n|²`. The diagonal congruence preserves determinant
zeros and their orders. Physical slopes require the original orthonormal
code.

Suppose that the same normalized background, `D⁻¹ M D⁻¹ / b(x)`, has
a finite limit as `x→0`. Every first-order L1/R1 field and LL/RR bit swap
gives a tridiagonal M, even for a biased, bit-independent W clock. The
following proof allows any such finite tridiagonal limit, which includes
controls that depend on x. The physical Hamiltonian for each n and x is
fixed before the length of the chain grows.

In the limit the transfer has entries only from the left half (columns)
to the right half (rows), by the exponents
`n−1−i+j−min(i,n−1−i)−min(j,n−1−j)`. For odd n include the central
index in both halves. No rank or positivity assumption on this
remaining block is required. On the circle change basis by the diagonal
unitary equal to z on the strict right half and 1 elsewhere. For even n
the transfer across the halves becomes constant and only the single
physical tridiagonal bridge carries z. For odd n all remaining terms
proportional to z lie in the center row, including its diagonal and the
bridge to the right. Their adjoints occupy the center column. Thus in
both cases the limiting matrix has the form

    H_const + z u v† + z⁻¹ v u†.

Multilinearity of the determinant gives Laurent degree at most one.
If the limiting determinant is not identically zero, at most two
unit-circle zeros, counted with multiplicity, can survive at sufficiently
small positive x. Indeed the finite determinants have uniformly bounded
degree n. Their coefficients converge, hence the polynomials converge
uniformly on compact annuli. Apply Rouché on small disjoint circles
around the limiting unit roots and use uniform nonvanishing on the
rest of the unit circle. This also handles a limiting double root.
If the limiting determinant vanishes identically, or the congruence
leaves diverging onsite entries, this bound does not decide the count.
The finite-mass larger-cell seeds can therefore be tested with their
own physical controls.

## Critical tuning of the left conversion

Take uniform active diagonal a, balanced ports `p=−1,q=+1`, right
conversion `r=1`, and left conversion `l=ν x`. The left return
filter now receives two contributions of the same order. Set
`t=conjugate(ν)` and

    H_ab = binom(2a+2b+2,2a+1),
    C_ab(t) = H_(a+1,b) − t H_ab.

Here a,b in matrix subscripts denote integer distances. In the
uniform-carrier return filters the leading degree for distance d is
`exp(−a s) w^(2d) s^(2d+1)/(2d+1)!` in time s. Their integral and
the relative minus from the physical left conversion give C, with a
common minus for the specified port signs. The right filter has its
ordinary distance j at this order. All omitted normalized entries are
real analytic in x, Re ν and Im ν at fixed n. This follows also by
expanding the finite pair inverse around the diagonal. A return to
the source traverses an even number of path edges.

For an m-by-m block with consecutive indices starting at zero, det C
is a polynomial of degree m with leading coefficient
`(−1)^m det H_m ≠ 0`. The factorial moment Gram makes H_m positive
definite. The first m−1 rows are the successive row differences
`H_(a+1,*)−t H_(a,*)` of H_m. They are independent for every t by
the unit superdiagonal in this row operation. A singular leading square
block has exactly one missing direction. The exceptional t need not be
real. Away from these roots in the pertinent m and m+1 minors the
zero-background edge-half proof gives 0 (even n) or 2 (odd n) simple
unit roots. The direct finite exception below exploits such a missing
direction in the limiting problem.

## Four simple roots along an explicitly characterized n=4 tuning

Let n=4, m=2, and order the two right-half indices in reverse. In the
scaled hopping the right-from-left block limits to C on indices 0,1,
up to the common sign already specified. Its determinant is exactly

    104 − 88t + 24t² = 8(13−11t+3t²).

Choose either root `t₀=(11±i√35)/6`. At this simple root the derivative
of the complex determinant with respect to the two real coordinates of
t has nonzero real Jacobian determinant. The implicit function theorem
gives a real-analytic t(x) near zero for which the **finite** scaled
right-from-left block has zero determinant. It keeps rank one by
continuity. This defines the coefficient `l=x conjugate(t(x))` without
fitting any chain-length-dependent data.

Take analytic normalized kernel vectors of that finite block and its
adjoint on the left and right two-dimensional halves. The leading
hopping that couples these halves annihilates both kernel directions
exactly. Its nonzero singular value stays bounded away from zero. The
reverse hopping across the halves is of order x², uniformly in z. Within
the two separate halves the order-x hopping has only the last row on
the left and the last column on the reversed right. The remaining
coupling between low and high directions is O(x). Schur elimination
on the high directions contributes O(x²) to the two-dimensional kernel
matrix, uniformly on the circle and for a momentum derivative.

Drop the common sign and positive normalization factors. At x=0 write
`v=(−C_01,C_00)`, `u=(−conjugate(C_10),conjugate(C_00))`, with C
evaluated at t₀. The two diagonal coefficients of the reduced hopping
at order x are

    L = conjugate(v_1) (C_(2,*) v) = 112 − 80 t₀,
    R = (u† C_(*,2)) u_1           = 872/3.

Use indices 0,1 for each asterisk. These identities follow by division
by `3t²−11t+13`; the code checks the remainders over the rationals.
Consequently the two scaled low eigenvalues approach
`2 Re(z L)/||v||²` and `2 Re(z R)/||u||²`, to the same overall
sign. Because R is real nonzero and Im L is nonzero, their combined
determinant has four distinct simple circle roots. Uniform convergence
in C¹ of the reduced determinant after division by x² preserves one
simple root in each small isolating arc and excludes all other roots.
All four are leading free Fermi points. The exact antipodal symmetry
`h(k+π)=−h(k)` makes the strict pair-sum margin zero.

## Finite rational discriminator

The coefficients `a=2,w=1/4,r=1,l=19/2560+i/256` with the same
ports and no backgrounds have four simple leading roots by a rational
Sturm certificate. The half-angle determinant has degree 8, gcd degree
zero and variations 6 and 2 at opposite infinities. Its leading
coefficient excludes a root at k=π. The root angles are approximately
−1.469702, −.503648, 1.671891 and 2.637945. The magnitudes of the
physical cell-momentum slopes are approximately 4.1831e−10 and
1.6497e−10 in the energy units above. This rational point lies near
the tuned curve at finite x. Its ratio ν=1.9+i is not the limiting
algebraic exceptional value. The finite certificate does not assume
that the rational point lies on the exact curve.

The squared-walk tuning introduces a small physical coefficient. At
this point the right-to-left conversion modulus ratio is about 119.2
and the nonzero real quadratures range over a factor of 256. Both the
finite mechanism and the limiting curve remain resonant. Sector
selection is treated in [SELECTOR.md](SELECTOR.md).

The exact polynomial, brackets and unwhitened velocity diagnostics are
in [critical_rung.json](critical_rung.json), produced by
[critical_rung.py](critical_rung.py). The baseline right-only factorial
limit was also derived by [Team B](../d7_all_n_20261129/INTERFACE.md).
