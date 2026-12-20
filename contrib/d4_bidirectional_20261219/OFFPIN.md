# Two ordinary interference terms at a finite pin

**[Proved.]** Keep the [fixed-wall rule](FIXED.md)
with fixed pin $g>0$, the [contact](CONTACT.md),
invertible real hopping, zero field and the same
length selection and terminal hypotheses as in the
[quadratic calculation](QUADRATIC.md). The following
modification realizes the [ordinary control](ORDINARY.md)
without an infinite pin. It also makes the excited
wall contribute an independently weighted resolvent
to the same quadratic link. The weight can have
either sign. Both controls preserve the
[reflection formula](REFLECTION.md) for symmetric
hopping. They need not give independent changes in
the roots for any particular walk.

## Eight added reversible pairs

Fix real $\tau,s$ and put $a=(1-i)\tau$.
In the original two-bit basis add
$-(2\sqrt2/11)\lambda(A+B+\mathrm{h.c.})$
per bond. The only nonzero submatrices, with
outgoing labels first, are
$$
\begin{array}{ll}
 A:\ (X_0 X_0,X_1 X_0)\to(Y_0 X_0,Y_1 X_0),
   &\begin{pmatrix}-a-is&a-s\\a-s&a+is\end{pmatrix},\\[3pt]
 B:\ (Y_0 X_0,Y_1 X_0)\to(Y_1 Y_0,Y_1 Y_1),
   &\begin{pmatrix}a-is&a+s\\a+s&-a+is\end{pmatrix}.
\end{array}
$$
These are in place of the four added pairs in
[the pinned-only proposal](ORDINARY.md). With the
fixed-wall source the total is 32 reversible pairs
and eight diagonal positions for generic parameters.
In addition to its seven normalized controls this
adds $\tau,s$ and allows $g$ to vary. The high
exchange and the other scale costs are still present.

On regular input and output, $A$ requires a Y
immediately before the two sites and X after them
by the singleton test. The YX in $B$ is already
a wall and the next X must be free for a right
shift. Thus these terms induce the same move of
the middle wall. Write $w=\Omega$, $v=\Omega^\perp
=-(I\otimes X)w$. For old and new labels $o,f$
the ordinary map, after removing the common factor,
is
$$
 (I\otimes\langle f|)(I\otimes A+B\otimes I)
                       (|o\rangle\otimes I).
$$
Multiplication gives the following three entries,
with $D=|1\rangle\langle0|$,
$$
 w\to w:\ \operatorname{diag}(-\tau,i\tau),
 \qquad w\to v:\ -isD,
 \qquad v\to w:\ sD .
$$
The last entry is used through its adjoint.
No return at order two uses $v\to v$.

## Resolvent with the extra price

The right shift with the wall still pinned is
(14) with $t_0=-\tau,t_1=\tau$. Its reverse also
agrees. For a final excited wall the two shifts
out of the pinned space, right and left respectively,
are now
$$
 \begin{aligned}
  &-F_R\otimes J_{L,1}^\dagger
          -is J_{R,1}\otimes J_{L,0}^\dagger,\\
  &-i J_{R,0}^\dagger\otimes F_L
          +s J_{R,1}^\dagger\otimes J_{L,0}.
 \end{aligned}
$$
Here the terms independent of $s$ are
[the fixed-pin amplitudes](FIXED.md#the-excited-pin-channel).
The squares of individual terms are scalar using
the same fixed-bit compressions. For the first
cross product remove a common minus sign. Relative
to the left deletion in [the ordinary formula](ORDINARY.md#extra-deletion-vector),
the deleted bits have been interchanged. Their
Hermitian sum is unchanged. In the reverse move
the deleted bits have also been interchanged, so the
anti-Hermitian difference changes sign. The ordinary
amplitude $+s$ in place of $-s$ cancels that change.
Thus in both products the additional vector has the
same sign as for a pinned ordinary control $s$.

More precisely add to the pinned $B$ of (9),(15)
the matrix
$$
 s\sum_y
 \frac{Y_R(y)\mathcal E_L(2E-y-g)^t-
           \mathcal E_R(2E-y-g)Y_L(y)^t}
      {(E-y)(y-E)(y-E+g)} .                                   \tag{16}
$$
The $Y$ vectors include the terminal normalization
and rotations as in (15). The extra $1/(E-y)$
from the two ground equations on deletion does not
change. The inverse for the intermediate pair
acquires the price $g$, moving the extension
argument to $2E-y-g$ and changing its old denominator
from $E-y$ to $E-y-g$. Equivalently in the
[heat integral](BRIDGE.md#eliminating-the-long-path-spectrum)
only the extension argument and its denominator
are shifted when integrating against
$e^{-(y-E+g)t}$. This gives (16). For a symmetric
walk both ends use the same shifted functions,
so multiplying by the reflection still gives a
skew matrix.

## Uniform comparison

The [constant-pin proof](WINDOW.md) applies with
the modified link and the same error
$O(\lambda^3+U^{-1/2})$ per site. Indeed the added
terms are bounded times $\lambda$ on every local
space. On regular patterns every move out of the
perfect buffer is one of the same middle-wall
shifts, costing the same length gap and either
zero or $g$ in pin energy. In particular none
returns through a spectator. With $g$ in place of
one the inverse bounds only change by fixed
constants. This accounts for all changes to the
length-uniform argument. Any use of the subsequent
thermal or entropy formulas requires checking the
new link's crossing hypotheses.

## Verification

Run `OPENBLAS_NUM_THREADS=1 python3 offpin.py`
here with NumPy and python-flint 0.9.0, assertions
enabled, about one second. The [test](offpin.py)
checks the three physical maps and uses
[the direct paths](ordinary.py) for two and four
bits with symmetric and asymmetric hopping and
four control settings. The errors in the entire
return after scalar subtraction are below
$2\cdot10^{-12}$. The [interval implementation](bridge.py)
also passes the [reflection checks](reflection.py)
at two, four, six and eight bits.

Codex GPT-6, 2026-12-19. No independent review.
