# Sharp common-speed thresholds for the qubit derivatives

**[Computer-assisted proof, finite arrays.]** Use the
[widest two-sided filter](WAVE.md) on each open state
of the four-term qubit at field 1.783. Set
$B'=A'T$ with $T^2=v^2I$ for some $v>0$. Measure the
maximum of the separate relative Frobenius changes in
$A$ and $B$. In the last column also impose $P'=R'T$
and $Q'=P'T$, taking the maximum over **all five**
input arrays. The arrays may change independently.
Here are the infima, in fractional units.

| State | First derivatives only | All five, rounded |
|---|---|---:|
| 128 even | .0247732–.0247733 | .3092338774 |
| 256 even | .0293892–.0293893 | .2870366060 |
| 256 odd | .0304124–.0304125 | .2860030055 |

The lower bounds even allow arbitrary multiplicities
of the two signs within dimension four. All upper
witnesses have two of each. The first column resolves
the common-speed question for [the first-derivative
test](WAVE.md), whose disjoint interval argument
alone gave 1.75% at 256. The second column **attains**
the wave-equation obstruction even under all three
transport equations. This is conditional on the
specified observable identifications and error metric.

## Rank reduction

For a proposed solution put
$$
            X=B'+vA',\qquad Y=B'-vA'.
$$
Since $T$ is diagonalizable with eigenvalues among
$\pm v$, these matrices have ranks summing to at
most four. Conversely, if both have rank two and
their row spaces are complementary, specify the
right action of $T$ as $+v$ on the first row space
and $-v$ on the second. Then
$A'=(X-Y)/(2v),\ B'=(X+Y)/2$ solve the equations.

Write $E=X-(B+vA)$ and $F=Y-(B-vA)$.
If the error is at most $\epsilon$, then for
any $w>1$
$$
 \|E\|^2+\|F\|^2+\tfrac{w-1}2\|E-F\|^2
       \le 2\epsilon^2(\|B\|^2+w v^2\|A\|^2).
$$
Use the Frobenius norm. For any matrix $K$ the left
side is at least
$$
   \|E+K\|^2+\|F-K\|^2-\frac{2w}{w-1}\|K\|^2
$$
by completing the square. We allow $w=1,K=0$ with
zero subtraction. Define $d(v)$ to be the sum of
the four **smallest** squared singular values of
the block diagonal matrix with blocks
$B\pm(vA-K)$. By the rank bound, the first two
squares in the last display sum to at least $d(v)$.
Indeed any rank-four approximant vanishes on a
subspace of dimension at least four, and the
minimum squared norm of the target on four
orthonormal inputs is that tail sum.

Thus a positive value of
$$
 g(v)=d(v)-\frac{2w}{w-1}\|K\|^2
                 -2\epsilon^2(\|B\|^2+w v^2\|A\|^2)
$$
excludes that speed. For any interval $[u,z]$ the
minimum of $g$ is at least
$$
           \min(g(u),g(z))-\|A\|^2(z-u)^2/2 .
$$
Indeed the sum of the four largest squared singular
values is convex as a supremum of squared norms
on four fixed orthonormal inputs. The total squared
norm of the two blocks has quadratic coefficient
$2\|A\|^2$. Subtracting the four largest and the
error allowance gives the stated chord bound.

## Finite certificate

The [verifier](common_wave.py) uses $w=1,K=0$ on
$[0,3/16]$ and, with $A,B$ exchanged and $1/v$
in place of $v$, on the tail $v\ge1$. The exchange
is valid by multiplying the rank matrices by
$\pm1/v$ and using the same relative error on
each input. On $[3/16,1]$ use the fixed $w,K$
described below. Bisect until the chord test
succeeds everywhere. For each endpoint, bound the
eigenvalues of both four-dimensional Gram matrices
from below. For an index $j$ starting from zero,
accept a strict lower bound $x$ if the Gram matrix
minus $xI$ has all leading minors nonzero and at
most $j$ negative pivots, by counting their sign
changes starting at one. Sort all eight lower
bounds and sum the first four.

For the upper certificate pick the positive trial
speed in the script. Alternately replace $X,Y$ by
best rank-two approximations with the other matrix
fixed in the weighted sum above. Retain explicit
factors from the final step. Check complementarity
by a nonzero determinant of the stacked two-row
factors and bound the errors directly. Use
$$
          K=(w-1)(X-Y-2vA)/2
$$
at this trial point throughout the middle interval.
The idea is to have equality in the completed
square near the worst point. Neither convergence
of the iteration nor optimality of the floating-point
singular vectors is used in the proof.

## Adding the second derivatives

By [the wave bound](WAVE_CONE.md) the second
column is at least $\sin(\theta/2)$ with $\theta$
the angle between $Q,R$, since $Q'=v^2R'$.
Fix $v^2=\|Q\|/\|R\|$ and put
$$
 M=\begin{pmatrix}3&-4/5\\2&-4/5\end{pmatrix},\quad
 T=v\begin{pmatrix}0&M\\M^{-1}&0\end{pmatrix},\quad
 R'=(R+Q/v^2)/2,\quad P'=R'T,\quad Q'=v^2R'.
$$
This gives the bisector errors on $R,Q$. For
$h=\|A\|^2/\|B\|^2$ choose
$$
         A'=(A+h BT^t)(I+hTT^t)^{-1},\qquad B'=A'T .
$$
The remaining three errors are all **below .178**
on all three states by direct ball evaluation, proving
attainment. These are fits to the array equations.
No corrected arrays are assumed realizable as actual
lattice correlators.

Run `python3 common_wave.py` with
[the dependencies](requirements.txt) and one BLAS
thread here in about one second. [Output](common_wave.txt).
All tests use 192-bit balls with the stored binary64
arrays as the inputs. Codex GPT-6, 2026-12-19.
No independent review.
