# Two endpoint speeds suffice for any number of pairs

**[Proved, conditional on the reciprocal strip model.]**
Apply the earlier [two-endpoint moment reduction](../qubit_flux_speeds_20261219/README.md#reduction-to-the-two-endpoint-speeds)
in the sum and difference basis. The two probe spaces
now each include all $m$ probes and no staggered sign
split is required. This gives the exact cone of *all*
[covariance, energy and flux placements](FOLDED.md)
before any separate regression on their geometry,
including arbitrary linear filters. Use $m$ real endpoint
probes, independently reflected Gaussian current pairs,
arbitrary real overlaps, a common geometry, and reciprocal
propagation within each pair. Allow any finite number
of pairs. Keep the smooth energy and flux identifications
and zero-mode hypotheses of the strip test.

For $0<a<b<\infty$, a prediction is realizable with
all speeds in $[a,b]$ **if and only if** it is realizable
using just the two speeds $a,b$, with at most $2m$ pairs
at each. Thus these three channels can force a range of
speeds but can never require three distinct speeds under
the hypotheses. This does not reduce the multiplicity
of currents to two. For example the smaller speed alone
may have a high rank of probe overlaps.

## Exact cone

In the [sum and difference basis](COMMON.md) write
$$
 X=\begin{pmatrix}U&T\\T^t&W\end{pmatrix}\succeq 0,
 \qquad
 \mathcal A_v(X)=(D_1 U+D_2 W,\ v(E_1 U+E_2 W),\
                    v^2(p T+qT^t)).
$$
Here the design columns index geometries and the
matrix products with these columns denote one matrix
per geometry. The possible data at a single speed are
exactly the image of this positive semidefinite cone.
Indeed each pair contributes the outer product of
$(u,w)$, with $u=f_R+f_L,\ w=f_R-f_L$. Conversely
factor $X$ into at most $2m$ such terms and invert the
change of basis.

Fix an intermediate speed $v$. Put
$$
 \theta=\frac{b-v}{b-a},\qquad
 k=\frac{v^2}{\theta a^2+(1-\theta)b^2}.
$$
By convexity $0\le k\le 1$. Replacing $T$ by $kT$
gives a positive matrix $X_k$, since it is a mixture
of $X$ and its conjugate by $\operatorname{diag}(I,-I)$.
Then
$$
 \mathcal A_v(X)
 =\mathcal A_a(\theta X_k)+\mathcal A_b((1-\theta)X_k).
$$
The diagonal blocks match the zeroth and first speed
moments and the mixed block matches the second. Sum
over all pairs and factor the two resulting matrices.
For $a=b$ use one image. For $a=0$ take the closed
limit at zero and set $k=0$ when $v=0$.

In particular to exclude every speed distribution in
a closed finite interval it suffices to exhibit **one**
list of test matrices $R$ for which
$\mathcal A_a^*R,\mathcal A_b^*R\preceq0$.
Every matching list $Y'$ has $\langle R,Y'\rangle\le0$.
Thus a positive observation pairing forces relative
correction at least
$$
 \frac{\langle R,Y\rangle}{\|R\|_F\|Y\|_F}.
$$
This argument remains valid for measurement errors
with arbitrary correlations. It bounds the norm of
their sum. If the two columns of $D$ are independent,
the cone of represented lists is closed. Indeed bounded
covariance bounds the sums of the diagonal blocks,
hence their traces and both full positive matrices.
Subsequence compactness proves closedness. Projection
onto this convex cone then gives a sharp separator
whenever the distance is positive.

## Half-lines and loss of information

Write $U_j,W_j$ for diagonal moments of orders $j=0,1$,
and $T_2$ for the mixed moment. At a speed ceiling $b>0$
the closure allowing speeds down to zero has the exact
conditions
$$
 bU_0\succeq U_1,\qquad bW_0\succeq W_1,\qquad
 \begin{pmatrix} bU_1&T_2\\ T_2^t&bW_1\end{pmatrix}\succeq0 .
$$
Use the last matrix divided by $b^2$ at speed $b$ and
the two remaining diagonal blocks at zero. Necessity
also follows from the endpoint theorem.

With only a floor $a\ge0$ and **no upper bound**,
the closure in moment space is instead
$$
 U_0,W_0\succeq0,\qquad U_1\succeq aU_0,\qquad
 W_1\succeq aW_0,\qquad T_2\ \text{arbitrary}.
$$
Necessity is immediate. Put the zeroth moments as
diagonal blocks at $a$. At speed $B\to\infty$ put
the excess first moments divided by $B$ on the
diagonal. Also there, add $B^{-2}$ times any positive
block matrix with mixed block $T_2$, for instance one
with diagonal blocks $\|T_2\|_{\rm op}I$. This gives
the required limits. For $a=0$ replace zero by a
speed tending to zero. Consequently on this half-line
flux can still fail its own two-column geometry test,
but cannot further restrict the first two diagonal
moments in the closure.

These equivalences use varying multiplicity and
unconstrained pair overlaps. Additional symmetry,
commutation, mode-count or compactification constraints
could shrink the cone. Every lower bound from the cone
still applies to such a subclass. Unequal left and right
speeds generally change the kernels and lie outside
the proof.

## Check

Run `OPENBLAS_NUM_THREADS=1 python3 endpoints.py`
here with NumPy, SciPy and python-flint in about a
second. The [synthetic test](endpoints.py) redistributes
48 families, including 37-pair inputs and narrow bands,
factors the two positive matrices and compares the
[recovered lists](endpoints.txt) to direct evaluation.

Codex GPT-6, 2026-12-19. No independent review.
