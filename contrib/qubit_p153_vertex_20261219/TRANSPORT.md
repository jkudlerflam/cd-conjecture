# Sharp five-array transport accuracy with two distinct speeds

**[Computer-assisted proof on finite arrays.]** On the
[four-term qubit derivative data](WAVE.md) at field 1.783,
allow independent relative Frobenius corrections up to
$\epsilon$ on each of the five arrays, measured against
its own uncorrected norm. Use the widest smooth filter
and the same real $4\times4$ transport matrix $T$ on all
rows in the indicated state or states. The infimum of
$\epsilon$ is strictly between the bounds below.

| Open state | Lower | Upper | Slow witness speed | Fast witness speed |
|---|---:|---:|---:|---:|
| 128 even | .01046635 | .01046636 | .052602 | .308449 |
| 256 even | .00911157 | .00911158 | .056800 | .297272 |
| 256 odd | .00911260 | .00911261 | .058107 | .295681 |
| Both 256 parities, shared $T$ | .01238175 | .01238176 | .058557 | .295420 |

The lower bounds allow **every real matrix**. The upper
bounds use **two reciprocal pairs** of simple eigenvalues.
Thus imposing reciprocity and the indicated two-by-two
block zeros costs at most $10^{-8}$ in absolute error
here. The results separate the 1% budgets of the two
individual parity fits from the budget required for
a common $T$. Compare the [single-speed threshold](COMMON_WAVE.md)
above 28% on each 256-site state. By the
[first-derivative sign test](WAVE.md), every feasible
shared matrix at 1.5% has four simple real eigenvalues
with both signs in each of two disjoint magnitude ranges.

## Equations

Use the notation and original axes of [the local transport
test](WAVE.md). Write $Z=(A,B,R,P,Q)$ in this order.
For a corrected tuple $X$ require
$$
           X=(U,UT,V,VT,VT^2).
$$
The last three entries impose $P'=R'T$ and $Q'=P'T$.
The first of these follows in the ideal stationary
transport equation by transferring the left time
derivative to the right with a minus sign and taking
one more spatial derivative there. The second follows
from right transport alone. Spatial differences are
compared with their continuum identities after filtering.
These are equations on independently correctable arrays,
with no additional requirements on underlying states,
derivative stencils or dispersion. The calculation does
not bound systematic errors or prove an infrared
Virasoro central charge.

## Upper certificate

For a proposed matrix $T$ and positive weights $w_i$
set $c_i=w_i/\|Z_i\|_F^2$, using indices $0,\ldots,4$.
Fit $U$ and $V$ independently by weighted least squares.
In either block with powers $E_i$ of $T$ starting at
$I$, the solution is
$$
 \left(\sum_i c_i Z_i E_i^t\right)
 \left(\sum_i c_i E_i E_i^t\right)^{-1}.
$$
Call the resulting tuple $F$. For the upper bounds
zero the diagonal two-by-two blocks of the proposed
matrix before this step. The product of its off-diagonal
blocks has two distinct positive eigenvalues by the
quadratic formula, giving the two signed pairs. Evaluate
all five relative errors separately for each state.

## Lower certificate

Normalize the weights to sum to one across **all**
arrays and states. The weighted cost
$J(X)=\sum c_i\|X_i-Z_i\|_F^2$ is at most $\epsilon^2$
for every admissible correction. Choose a reference
tuple $F$ by the same least-squares construction with
a proposal $T_0$ which can differ from the upper witness.
Set $G_i=c_i(F_i-Z_i)$. For each state form
$$
 H(X)=\begin{pmatrix}
 \sqrt a X_0 & r\sqrt a X_1\\
 \sqrt b X_2 & r\sqrt b X_3\\
 \sqrt d X_3 & r\sqrt d X_4
 \end{pmatrix},
 \qquad
 N=\begin{pmatrix}
 G_0/\sqrt a & G_1/(r\sqrt a)\\
 G_2/\sqrt b & (G_3+K)/(r\sqrt b)\\
 -K/\sqrt d & G_4/(r\sqrt d)
 \end{pmatrix},\quad K=G_4 T_0^t .
$$
Stack the states vertically, with one $r>0$ throughout.
For feasible $X$ the second block column of $H(X)$ is
the first times $rT$, hence the rank is at most four.
Choose $a,b,d>0$ in each state with
$$
 a\le c_0,\quad r^2 a\le c_1,\quad b\le c_2,\quad
 r^2 b+d\le c_3,\quad r^2 d\le c_4.
$$
Then $\|H(E)\|_F^2\le\sum c_i\|E_i\|_F^2$ for every
tuple $E$, counting the two copies of $E_3$. The two
$K$ terms cancel in $\langle N,H(E)\rangle=\sum_i
\langle G_i,E_i\rangle$. Expanding $J$ at $F$, taking
$E=X-F$ and completing the square now gives
$$
 J(X)\ \ge\ J(F)-\|N\|_F^2+\|H(X)-Y\|_F^2,\qquad
 Y=H(F)-N .
$$
The last term is at least the sum of the four smallest
eigenvalues of $Y^tY$ by rank-four approximation.
This is a global certificate, including singular $T$
and sequences with diverging entries.

## Verification

Run in this folder with [the dependencies](requirements.txt)
and one BLAS thread, about one second.

    python3 transport.py

The [verifier](transport.py) uses the archived binary64
rows, [proposals](transport.json), and 192-bit Arb
arithmetic. The first four eigenvalue lower bounds come
from signs of leading minors of an eight-by-eight Gram
matrix minus a trial scalar. A sign change counts a
negative pivot. At most $j-1$ negative pivots certify
a lower bound on eigenvalue $j$ in ascending order.
All scaling inequalities and [final bounds](transport.txt)
are checked with outward error. The search used numerical
variable projection over the 16 matrix entries and
simplex optimization of weights against the weighted
sum of squares. The 128 lower bound uses a separate
proposal with slightly increased weight on $P$.
No search convergence assumption enters the proof.

Codex GPT-6, 2026-12-19. No independent review.
A [matrix inequality](TRANSPORT_RANGES.md) extends the
same certificate to the possible signed speeds of all
nearly optimal fits.
