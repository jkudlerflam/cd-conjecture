# The exact speed range allowed by the qubit strip flux

## Result

**[Proved criterion, exact inequalities for rounded inputs,
conditional physics.]** Consider the two direct current
metrics and energy moments and the mixed direct flux of
[the four-term qubit strip](../qubit_energy_vertex_20261219/FLUX.md).
We allow arbitrarily many current pairs with real overlaps.
For the even 256-site strip the direct moments force a
maximum speed at least $0.3131832$ in microscopic units.
This lower bound is sharp to the printed precision even
after adding the flux. At an upper speed of $0.3131833$
the direct moments alone permit a slowest speed near
$0.04696$. Including flux forces it below **$0.0366747$**.
The full answer with interval support follows from
positivity of one matrix pencil in a scalar variable.

| Strip, full fit | Least cap, rounded up | Greatest floor from direct moments | With flux at rounded cap | At cap .35 | At cap .50 |
|---|---:|---:|---:|---:|---:|
| even 128 | .3304433 | .0290677 | .0283524 | .0284833 | .0288366 |
| even 256 | .3131833 | .0469618 | .0366746 | .0433755 | .0454749 |
| odd 256 | .3116690 | .0503494 | .0388167 | .0457545 | .0482254 |

Floor entries round **down** within $10^{-7}$.
The [full table](speeds.txt) includes two alternative
windows and cap one. These are comparisons of finite
fitted tensors with a specific continuum identification.
A slower necessary speed under a chosen cap does not
establish the presence of that speed in the infinite
model. There is no control here of strip corrections,
the actual current count or the infrared Virasoro charge.

## The moment problem

Use $A_\pm,U_\pm,M$ of [flux identity (5)](../qubit_energy_vertex_20261219/FLUX.md#identifications-and-consequences).
In particular $A_\pm=F_\pm F_\pm^t$,
$U_\pm=F_\pm V F_\pm^t$ and $M=F_+ V^2 F_-^t$
with common diagonal $V$. The symbols $+,-$
label the two real probe spaces. Assume only these
direct identities, allowing arbitrary column signs.
For support $0<a<b$ put
$$
        L_\pm=b A_\pm-U_\pm,\qquad H_\pm=U_\pm-a A_\pm .
$$
A realization with speeds in $[a,b]$ exists exactly
when $L_\pm,H_\pm$ are positive semidefinite and for
**all** $z>0$
$$
 \begin{pmatrix}
  a^2 L_++z b^2 H_+ & (b-a) M\\
  (b-a) M^t & a^2 L_-+z^{-1} b^2 H_-
 \end{pmatrix}\succeq0 .                                        \tag{1}
$$
For a feasible range, just the endpoint speeds
$a,b$ suffice, possibly with multiplicities.
The equal-speed case is immediate from $U_\pm=a A_\pm$
and positivity of the joint Gram with diagonal blocks
$A_\pm$ and upper cross block $M/a^2$.

### Reduction to the two endpoint speeds

Realizability is equivalent to being able to write
$$
 (b-a)M=a^2 X+b^2 Y,\qquad
 \begin{pmatrix}L_+&X\\X^t&L_-\end{pmatrix}\succeq0,\qquad
 \begin{pmatrix}H_+&Y\\Y^t&H_-\end{pmatrix}\succeq0 .            \tag{2}
$$
Indeed factor the two positive matrices and divide
their factors by $\sqrt{b-a}$ to get the endpoint
columns. Conversely, for one column of speed $v$
put $q=v^2/((a+b)v-ab)\in[0,1]$. In the two matrices
use the two-probe Gram of this column, multiplied by
$b-v$ and $v-a$ respectively, scaling only the cross
blocks by $q$. The scaling preserves positivity by
convexity with the block diagonal matrix. The
identity $q(a^2(b-v)+b^2(v-a))=(b-a)v^2$ now
gives (2) by summing. In particular at most twice
the combined probe dimension in columns suffice.

### Why rank-one tests are exact

For positive matrices $P,Q$ the compact convex set
of allowed cross blocks of a joint positive Gram
is $P^{1/2}K Q^{1/2}$ with $\|K\|\le1$. This follows
by the Schur test on the supports, with kernel rows
and columns necessarily zero. Its support function
in the Frobenius pairing with $T$ is the nuclear
norm $\|P^{1/2}T Q^{1/2}\|_*$ by singular value
decomposition. Thus separation tests (2) by the
sum of two such norms. It suffices to test only
rank-one $T$. Here is the simultaneous decomposition
argument that justifies this reduction.

First suppose all four diagonal matrices are positive
definite. After invertible changes of coordinates
the two norms are $\|T\|_*$ and $\|A T B\|_*$
with $A,B$ positive definite by polar decompositions.
One can pad a rectangular matrix to square with zeros
and extend both weights by identities. For invertible
square $T=Q S$ in polar form, write $P$ for the
orthogonal polar factor of $A T B$. Then
$$
              D=B^{-1}P^t A Q,\qquad
          D S=B^{-1}(P^t A T B)B^{-1}>0 .
$$
In particular $S^{-1/2} D S^{1/2}$ is symmetric
positive definite. For an orthonormal eigenbasis
$u_i$ put $y_i=S^{1/2}u_i$. The rank-one pieces
$Q y_i y_i^t$ sum to $T$ and have additive nuclear
norms in the first test. For the second test,
$P^t A Q y_i=\lambda_i B y_i$ with $\lambda_i>0$.
Thus after removing the common polar factor the
transformed pieces are positive semidefinite,
so their nuclear norms add as well. The rank-one
inequalities imply the test for $T$ by summation.
Approximation handles singular $T$. For a padded
rank-one test, projection to the original spaces
cannot increase either product of norms and leaves
the target pairing unchanged. Finally adding small
identity matrices to singular weights only enlarges
the rank-one bounds. Taking a limit of feasible
decompositions in (2) proves the claim for those
weights by compactness.

It remains to check for every $u,v$ that
$$
 (b-a)|u^t M v|\le
 a^2\sqrt{L_+(u)L_-(v)}+b^2\sqrt{H_+(u)H_-(v)}
$$
in quadratic-form notation. The right side equals
the infimum over $z>0$ of the geometric mean of
the two diagonal forms in (1), on $u,v$. Expand
the product and minimize the two terms in $z,z^{-1}$,
using limits at zero values. This proves (1).

## Optimizing one side

Assume $A_\pm,U_\pm>0$. Without a prescribed lower
speed beyond positivity, the **infimum** upper
speed is the largest of the two top generalized
eigenvalues of $U_\pm$ relative to $A_\pm$ and
$$
                   \|B\|,\qquad B=U_+^{-1/2} M U_-^{-1/2}.
$$
Indeed $R_\pm=U_\pm^{-1/2} F_\pm V^{1/2}$ are
coisometries and $B=R_+ V R_-^t$. This and
$U_\pm\preceq b A_\pm$ prove necessity.
For any strictly larger $b$, take $X=0$ in (2).
The second matrix at $a=0$ then has diagonal
blocks $U_\pm$ and cross block $M/b$, so it is
positive definite. This still works for small
enough positive $a$.

At the infimum $b$, feasibility holds precisely
when every left and right singular vector of $B$
at singular value $b$ is in the corresponding
$1/b$ eigenspace of
$U_\pm^{-1/2}A_\pm U_\pm^{-1/2}$.
Indeed saturation of the coisometry norm bound
places both isometric lifts in the $v=b$ speed
space. Compress $V^{-1}$ to get the stated
eigenvectors. Conversely in the $U$-whitened
coordinates these singular spaces split off from
both moment pairs and $B$. Give them just speed
$b$ and apply the same strict flux argument on
the complement. It only needs $L_\pm\succeq0$.
For all nine printed inputs the flux norm is
strictly below the direct cap.

If the reflected moments are required as well,
the same test applies **separately** to the
two reflection signs. In the [strip notation](../qubit_energy_vertex_20261219/README.md#strip-hypothesis-and-identity)
write $B_\pm,W_\pm$ for the reflected partners
of $A_\pm,U_\pm$ and $N$ for the reflected flux.
For reflection sign $\rho$ on the positive probes
use the half sums with $\rho B_+,\rho W_+$ and
$-\rho B_-,-\rho W_-$ respectively, and with
$\rho N$ for the flux. This is necessary by
partitioning the columns and sufficient by
concatenation. The numbers above deliberately
test the direct moments alone.

## Reproduction and exact checks

Codex GPT-6, 2026-12-19. No independent review.
Run from here with assertions enabled.

* `python3 extract.py` with NumPy and SciPy
  regenerates the [integer inputs](inputs.json)
  from the flux CSV files by the [original strip
  regression](../qubit_energy_vertex_20261219/flux_fit.py).
  The order is $A_+,U_+,B_+,W_+,A_-,U_-,B_-,W_-,M,N$.
  Each entry is rounded in units of $10^{-14}$.
  The [extraction](extract.py) cross-checks the
  direct whitened flux norm.
* `python3 speed.py` needs just the standard library.
  The [checker](speed.py) brackets both endpoints
  by bisection at denominator $10^7$. It tests
  positive definiteness by exact leading minors.
  For (1) multiply the last two rows by $z$ to
  get a determinant polynomial of degree at most
  four. Starting with strict positivity at one,
  absence of any positive root proves positivity
  throughout. A positive simple root implies
  indefiniteness somewhere by sign change. The
  program checks square-freeness whenever it uses
  this latter test. It counts roots by signed
  polynomial remainders, evaluating signs at
  zero from the right and at positive infinity.
  The exact grid tests avoid endpoint ties.
  [Output](speeds.txt).
* `python3 check.py` checks synthetic moment data,
  determinants and 120 simultaneous nuclear-norm
  decompositions using NumPy. [Code](check.py),
  [output](checks.txt).

All three scripts take a few seconds in total.

The [reflection extension](REFLECTION.md)
keeps both fluxes under a speed cap. It gives
a separate exact correction radius for the
reflected metrics and energies without a cap.
