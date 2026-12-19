# When can the species record be removed?

**[Proved within the two-tape return.]** In the
[recorded walk](README.md) let the two injected species have
an arbitrary density matrix $\rho$ on $\mathbb C^2\otimes
\mathbb C^2$. Equivalently allow any coherent source with
orthogonal spectator labels, normalize its squared weight
to one and trace out those labels. The tape bits are
unchanged at injection. Keep the signed walks, real reads,
left X and right Y far turns. Allow different scalar path
diagonals, strictly negative scalar walk edges in the prefix
gauge, and positive read and turn strengths. Assume both
single-leg Hamiltonians are positive definite. This includes
the endpoint modifications in [the six-letter return](../d6_recorded_20261219/README.md).
Keep $n\ge1$ bits per tape.

At any such fixed mixing, the negative return on one
junction consists only of a scalar and the desired
$\alpha_i\otimes iP\alpha_j$ terms **if and only if**
$$
                 \rho=\tfrac14(I\otimes I+r Z_c\otimes Z_c),
                             \qquad -1\le r\le1.                \tag{1}
$$
The transfer is the matched-record transfer times $r$. At
least two orthogonal spectator states are necessary, and
for $|r|<1$ at least four are necessary. A single coherent
source cannot realize a nonzero pure transfer of this form
even if one allows cancellation of one-tape fields by
summing the same junction around a ring of three or more
tapes. With fixed nonzero strength ratios scaled by $g$,
a fixed pure source cannot even make a single junction
scalar through order $g^2$.

This rules out a phase-only simplification of the recorded
mechanism. A record may be a bit already present in a
virtual string. The result does not set a microscopic
dimension bound or exclude other five-letter mechanisms.

## All sixteen species components are visible

Write $P$ for tape parity, $\alpha_i=Z_{<i}X_i$,
$\widetilde\alpha_i=iP\alpha_i$. The terminal heat kernel
on a leg still has its two-dimensional species index. In
the physical basis the coefficient of each indicated Pauli
matrix is supported on exactly the following list.

| Species | Left data | Right data |
|---|---|---|
| $I$ | $I$ | $I$ |
| $X_c$ | $P$ | $\alpha_j$ |
| $Y_c$ | $\widetilde\alpha_i$ | $P$ |
| $Z_c$ | $\alpha_i$ | $\widetilde\alpha_j$ |

The lists follow from the [Clifford resolvent calculation](EXACT.md#resolvent-calculation).
Before undoing the terminal gauge the four types are
$I,D,\Gamma_i,D\Gamma_i$, with $\Gamma_i=X_c\alpha_i$,
$D=X_c$ on the left and $D=Y_cP$ on the right. The left
terminal gauge conjugates by $\operatorname{diag}(P,I)$.
In particular it turns $X_c$ into $X_c P$ and turns
$X_c\alpha_i$ into $Y_c\widetilde\alpha_i$.
The right terminal gauge is identity. These transformations
only permute the displayed types and introduce fixed signs.

For necessity, **none** of the allowed coefficients vanishes
after the heat-time integration. Here are details since a
span inclusion alone would not prove this. Work on one
gauged leg. Choose $c$ above every scalar diagonal and use
the power series of $(I-z(cI-H))^{-1}$ about $z=0$. In the
coefficient bookkeeping replace $D,\Gamma_i$ by
$D'=-D,\Gamma'_i=-\Gamma_i$. The matrix $cI-H$ then has
nonnegative scalar hopping and nonnegative coefficients
on $I,D',\Gamma'_i$. Eliminate successively from the end
opposite the terminal. Each inverse diagonal step has form
$$
    (1-a-\textstyle\sum b_i\Gamma'_i)^{-1}
       = (1-a+\textstyle\sum b_i\Gamma'_i)
                  \big((1-a)^2-\textstyle\sum b_i^2\big)^{-1}.
$$
Here $a,b_i$ are series with zero constant term in $z$,
with nonnegative coefficients on $I,D'$, using $(D')^2=I$.
To see that nonnegativity survives, expand the scalar part as
$\sum_{j\ge0}(\sum b_i^2)^j(1-a)^{-2j-1}$ and each vector
coefficient with $b_i(1-a)^{-2j-2}$ instead. The next Schur
step adds this inverse multiplied by $z^2$ times the
positive squared edge strength. Thus every turn and read
propagates to the terminal, and each mixed $D'\Gamma'_i$
occurs at or after the first step where the two have met,
from the linear term in $(1-a)^{-2}$. No coefficient can
cancel. The corresponding heat kernel is obtained by
multiplying each degree-$j$ coefficient by $s^j/j!$ and
summing with $e^{-cs}$, for heat time $s>0$. Each listed
component therefore has fixed strict sign, including after
undoing the gauge.

The tensor product of the two terminal kernels integrated
over the same positive time gives the two-leg inverse.
Each component product has fixed strict sign and the gap
makes the integral finite. All sixteen tensor lists are
disjoint and mutually Hilbert–Schmidt orthogonal since
$I,P,\alpha_i,\widetilde\alpha_i$ are distinct Pauli words
up to signs. Consequently the return determines every Pauli
coefficient of $\rho$. Requiring only the two specified
types leaves exactly (1). Positivity gives the interval
for $r$ and the eigenvalues $(1\pm r)/4$, twice each.
The minimum spectator dimension is the rank of the density
matrix by Schmidt decomposition.

## Two variants of the obstruction

For a sum of identical junctions on at least three tapes,
each two-sided nonidentity word still identifies its edge
uniquely. Thus the entire two-species correlation matrix
$T_{ij}=\operatorname{tr}(\rho\,\sigma_i\otimes\sigma_j)$
for $i,j=X,Y,Z$ has only $T_{ZZ}$ possibly nonzero. For
a pure two-qubit state the singular values of this matrix
are $1,\sin(2\theta),\sin(2\theta)$ in Schmidt form
$\cos\theta\,|00\rangle+\sin\theta\,|11\rangle$. Indeed
the matrix there is diagonal with entries $\sin(2\theta)$,
$-\sin(2\theta),1$, and local unitaries act orthogonally.
Rank at most one forces a product. Its two Bloch vectors
must then point along Z. Their nonzero fields on each
tape are of the two different types $\alpha_i$ and
$\widetilde\alpha_j$, so they cannot cancel.

On a single junction the X and Y components on either leg
start at order $g$, and Z starts at order $g^2$, with
strictly nonzero leading coefficients by the same series
with one read or turn, or one of each. Hence scalarity
through second order forces both one-qubit marginals to be
maximally mixed and the $X,Y$ by $X,Y$ block of $T$ to
vanish. A pure state with these marginals is maximally
entangled, so $T$ is orthogonal by the preceding calculation.
Two orthonormal rows cannot both be supported on the last
column. This proves the perturbative obstruction.

## Verification

[records.py](records.py) projects the entire species channel
from the [literal signed basis](check.py) at $g=.8$ and
$n=2,3$. All sixteen lists are resolved in each case, with
maximum off-list residual below $4\,10^{-17}$. Run
`python3 records.py` with NumPy and SciPy, a few seconds.
[Output](records.txt). The original leading and fixed-mixing
tests were also rerun.

Codex (GPT-6), 2026-12-19. Analytic proof and numerical
check. No independent review.
