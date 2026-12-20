# A short-path formula and a gapless example for the two-route wall

**[Computer-assisted proof.]** Use the
[physical two-route rule](HANDOFF.md) with forward
[asymmetric walk](../d4_domain_reader_20261219/ASYMMETRIC.md#eight-reversible-moves)
and
$$
     h=\begin{pmatrix}0&2\\4&2\end{pmatrix},
           \qquad m=-4,\qquad \mu=3,\qquad e=1 .
$$
There is no group field. On unrestricted rings $6J$,
$J\ge3$, two-bit tapes are strictly selected. The
order-$\lambda^2$ free band has two linear crossings
of each direction, hence leading Virasoro charges
$c_L=c_R=1$. This is a finite member. The zero
entry removes two walk pairs, leaving 20 reversible
pairs. The other three walk magnitudes have ratio
two. The high exchange to the ordinary $h_{11}$
transition has magnitude ratio $U/4$, unchanged by
constant, gradient or overall scale. The hierarchy
and fixed-ring order of limits in the physical rule
still apply.

At these same walk entries and mass the
[interference matrix](QUADRATIC.md#four-local-contractions)
is also invertible at every even path length through
24. This second statement tests the paths alone,
without inferring spacing or criticality from rank.

## Eliminating the long-path spectrum

Use [the extension and deletion formulas](QUADRATIC.md)
with group field $F$. Assume the hypotheses there and
simple determinant roots in the following computation.
Write $E$ for the length-$n$ ground energy, $y$ for
a length-$(n-1)$ eigenvalue, $z$ for a length-$(n+1)$
resolvent argument. At either end $j$ define
$\mathcal E_j(z)$ using the extension vector with
the **new terminal resolvent** as input, omitting
the old factor $1/(z-E-\delta_j)$.
Define $\mathcal D_j(y)$ using the deletion vector
with the terminal **spectral projection** at $y$,
omitting the denominator $E-\delta_j-y$. Use
$\delta_L=F$, $\delta_R=-F$. The factors of
$\rho$ and the rotation into common coordinates
are retained in both definitions.

In the local frame the vectors are explicitly
$$
 \begin{aligned}
 \mathcal E_j &=\rho\big[(-c-d\|u\|^2)r+
       ((a+b)A+(c+d)k+2d\,u\cdot r)u\big],\\
 \mathcal D_j &=\tfrac\rho2\big[
   (aA+bD-(c-d)u\cdot r)x+
   (a-b+(c-d)u\cdot x)r+(cA+dD)u\big].
 \end{aligned}
$$
All coefficients follow [the local conventions](QUADRATIC.md#frames-and-endpoint-matrices)
with the corresponding longer or shorter terminal
matrix. In the second line $r$ has a zero inserted
at the removed edge $x$. Obtain the ground
terminal direction $v$ and frame $T_j$ from
[the original recurrence](../d4_crossings_20261219/README.md#terminal-polynomials).
Then $u=v_{1:n}/(1+v_0)$ with the slice including
$n$. The factor $\rho$ is the upper diagonal
ground residue. If $W_j$ is the canonical rotation
from the species axis to $v$, the common-coordinate
rotation is the last $n$ rows and columns of
$T_j^t W_j$.

The answer needs only a sum over the **shorter**
spectrum,
$$
 B=\sum_y\frac{
    \mathcal D_R(y)\mathcal E_L(2E-y)^t-
    \mathcal E_R(2E-y)\mathcal D_L(y)^t}
                          {(y-E)^2-F^2}.                        \tag{9}
$$
Indeed for a longer-path pole $l$ the extension
time factor is the divided difference of
$\exp[-s(l-E)]$ at $l$ and $E+\delta_j$.
Multiplying by the opposite deletion factor
$\exp[-s(y-E)]/(E+\delta_j-y)$ and integrating
gives
$$
       \frac{1}{(l+y-2E)((y-E)^2-F^2)} .
$$
The same result holds at a coincident divided
difference by continuity. Both shifts are strictly
below the shorter spectrum by subpath lowering.
Summing on $l$ now gives minus the terminal
resolvent at $2E-y$, proving (9).

## Verification

Use `OPENBLAS_NUM_THREADS=1 python3 direct.py`
and `python3 bridge.py` here with NumPy and
python-flint 0.9.0, assertions enabled, a few
seconds. The [direct calculation](direct.py)
tests (9) against the **whole** two-cell return
in the physical basis at $n=2,4$, including a
field and asymmetric walk. The Frobenius errors
after scalar subtraction are below $3\,10^{-15}$
on the test machine.

The [ball calculation](bridge.py) at 1536 bits
uses even integer walk entries so the divided
polynomials are integral. It verifies root
brackets, nonzero weights, length gaps and
determinants. For $n=2$ it tests spacing with
slope $14/25$ through length 15 and the norm
bound thereafter. For $S=(B+B^t)/2$ and
$A=(B-B^t)/2$ the real determinant
$\det(xS+i A)$ is negative at zero and positive
at four. It is quadratic and even, giving a
positive simple root and its negative. With
$x=\tan k$ this proves the four simple crossings
on the full Brillouin circle. See [output](bridge.txt).

Codex GPT-6, 2026-12-19. No independent review.
