# A test allowing mixing within two-dimensional primary spaces

**[Proved, conditional test. Numerical, exploratory application.]**
The [mixed vertices](CROSS.md) assumed one dimension for
each lattice probe. Suppose instead the two same-sign
columns $O=(n,D_1)^t$ and $(K_1,D_2)^t$ each close on
a real span of two primaries, with any invertible mixing.
The constant mixing refers to physical units, including
the length scaling of the primaries in their definition.
Write $\mathcal D$ for the matrix of dimensions in the
measured basis in each sector, and $C$ for the corresponding
two-point matrix. The [strip identity](WARD.md) gives
$$
      G=vD+v(\mathcal D B_l+B_r\mathcal D^t).
$$
This follows by linearity in each field, with all
derivatives acting on the measured $C$. The weight matrices
are those of [the separated test](CROSS.md), now for all
four entries. Require one $v>0$. In particular the two
dimension matrices may be nonsymmetric and need not agree
between signs.

## At one length

The [design matrix](mix.py) uses columns for $v$ and each
entry of $v\mathcal D$ in the two blocks. All columns are
divided by their row's observed $G$. Two different error
comparisons are useful.

* With the two-point inputs frozen, minimize the maximum
  relative change of $G$ only. The result at radius three
  is 12.22%, 7.01%, 7.07% for 128 even, 256 even, 256 odd.
  With each dimension **trace** constrained to $[0,4]$
  these become 30.21%, 15.12%, 12.94%. The trace is basis
  invariant. The matrices attaining the constrained minima
  can have negative eigenvalues. This is a relaxation.
* With [independent signal errors](CROSS.md), allow every
  design input its own fractional change before dividing
  by $G$, combining contributions to one parameter in a
  single row first. Write $\theta$ for the parameters.
  Then $|1-X\theta|\le\epsilon(1+|X||\theta|)$ entrywise.
  For fixed signs of the four entries of each $v\mathcal D$
  these are linear inequalities on the magnitudes and $v$.
  A trace range gives two more linear inequalities. Minimize
  and maximize $v$ in each of 16 sign choices per block, and
  intersect the unions at positive speed. Zero coefficients
  are allowed in either sign. The [sign calculation](signs.py)
  finds feasible intervals in all three states at 5% error
  with traces in $[0,4]$, and none at 2%. This allows severe
  cancellations, correlated rows to change independently,
  and even nonphysical dimension spectra.

Thus the large diagonal-basis discrepancy in [the earlier
test](CROSS.md) need not persist with mixing. These two
error metrics should not be compared as if they allowed
the same changes. [Fits and speed intervals](mix.txt).

## Cross the two grids

Under the additional assumption of the same strip state
and the same operators at two sizes in even parity, the
connected correlation matrices at matching fractional
positions satisfy
$$
        C_{256}=F C_{128} F^t,\quad F=2^{-\mathcal D},\qquad
 \operatorname{tr}\mathcal D=-\tfrac12\log_2
                              (\det C_{256}/\det C_{128}).
$$
This follows by dilation on the two primaries and then any
fixed change of basis. It survives identical normalized
spatial filtering. The stored filters are **different**:
their box widths are 5 and 9. Match them by using the
128 filter on the left and the 256 filter on the right at
both sizes, and repeat with the sides reversed. One end
is then a stored filter at either size and the other can
use the free-site data. Interpolate in site coordinates
$i+1/2$ at the free end by Lagrange weights on the closest
$2r$ grid points, $r=1,2,3$. All sites are inside the
measured halo. [The code](scale.py) checks all moments
through degree $2r-1$.

The [result](scale.txt) at radius three for the 18 crossed
filters is a trace range 1.768–1.825 and 2.061–2.149 in the
two blocks. These intervals give the spread of the 18 central
estimates. The individual maximum matrix condition numbers are
19 and 40 to rounding. At radius two the corresponding extrema
are 1.768–1.825 and 2.051–2.138. Separate least-squares fits
of the full congruence starting at the identity for $\mathcal D$
give complex eigenvalues. They are ill-conditioned and do
not supply physical scaling dimensions.

To allow for corrections, let **each** measured entry of
each $C$ move independently by up to 5% of its magnitude,
including all interpolation and finite-size discrepancies.
Every determinant is multiaffine, hence its extremes on
this box occur among 16 corners. Orient both determinants
of a pair by the same observed sign. For a positive lower
bound on one determinant the other must also be positive
in an exact dilation fit. Divide its lower bound by the
opposite upper bound to bound the ratio in that direction,
omitting a bound when its numerator could vanish. Intersect
over all filters. Necessary trace ranges from the two blocks
are $[.9446,2.5604]$ and $[.7628,3.2183]$ to rounding.

## A simultaneous test

Use just the positive block $n,D_1$ with the padded trace
range $[.94,2.57]$. Require $\mathcal D$ and $v$ to be common
to the **two even sizes**. With 5% independent Ward errors
the possible row-major signs for the dimension action are
$(+,+,-,-)$ at 128 and $(+,+,+,+)$ at 256. There is no
common sign choice. Stacking the equations directly still
has no solution at 6%, and admits one at 7% in the trace
relaxation. See [the last rows](mix.txt).

This conclusion uses a separate 5% budget for the crossed
two-point signals. None of these percentages is a bound on
state error. Failure of size-independent closure, energy
improvements, boundary effects, finite bond dimension and
additional fields can all affect the test.

## Reproduction

From the [matched measurements](WARD.md) place the three
sets in DIR. With NumPy and SciPy run
`python3 scale.py DIR/*_P0*vertex.npz` for 128 then 256 even,
and `python3 signs.py DIR/*vertex.npz` for 128 even, 256 even
and 256 odd in that order. Total runtime about five seconds.
All feasibility results here use floating point. Codex
(GPT-6), 2026-12-19. No independent review.

A [stronger test](DILATION.md) uses the full matrix
congruence in both directions, with a separate exact
certificate for the 5% and 20% budgets.
