# Uniform estimate when singleton paths interfere

This proves [(15)](ALL_SOURCES.md). Use (17) on both sides.
All norms on lists of matrices below are Euclidean sums
of entry squares followed by a square root. If $w=0$
both paths vanish, so normalize $\|w\|=1$ by homogeneity
of their joint estimate. Scale $A,B$ by the same positive
factor to give both determinant one, absorbing the change
in the base matrices $F,G$ by a common rescaling and
in the free columns in (17). In particular
$|\det F|=|\det G|$ still holds. Orient so the eigenvalues
are $x,1/x$ for the left spectator cost and $y,1/y$
for the right, $x\ge y\ge1$.

For a path of the form (17) use $s,1/s$ for its spectator
eigenvalues and $t,1/t$ for the bit cost eigenvalues.
Thus the left has $(s,t)=(x,y)$ and the right after
reversal has $(s,t)=(y,x)$. Write $G_0$ for its base
matrix, $M_\pm=M_{\pm,\pm}$, $M_*=(M_++M_-)/2$ and
$e$ for its own spectator error. In particular
$$
 \|M_+-M_-\|\le 2e,\qquad
           \|M_{ji}\|\le\sqrt2 e\quad(i\ne j).
$$
The two errors $e_L,e_R$ satisfy $e_L^2+e_R^2=\ell^2$.
Matrices of form $D_0\bar b$ are direct, with the common
input-head factor restored. We may discard any such
term. A term of the form $D_0\bar b$ times a fixed
bit matrix, with $D_0$ rank one, has realignment of
rank at most one by the common output-bit direction
and input-head factor. These facts persist after the
reversal on the other side.

## Two useful bounds

For the **left path** when $x\ge2$, write $C$ for the
bit cost matrix. Subtract
$M_+(C+xI)-M_-(C+x^{-1}I)$ entrywise as a list in $b$.
By (17) this difference is direct. Consequently the
distance of $M_*$ to the direct space is at most
$$
    e_L\frac{2y+x+x^{-1}}{x-x^{-1}}\le5e_L .                  \tag{18}
$$
Multiplication by the cost is done before realignment,
and the Frobenius distance is unchanged by realignment.

On **either path** let $v_i$ denote the list of rows
$u_i\bar b$ as $b$ ranges over the three allowed heads.
Then $1\le\|v_i\|\le\sqrt2$ by summing over all four
basis matrices and deleting a term of squared norm at
most one. Define
$$
          q_i=\sqrt{\lambda_i}\|v_i K_i\| .
$$
The extra correction to the $i$th diagonal block has
norm $\|a_i\|q_i$, while its off-diagonal partner at
the other input has norm $\|a_i\|q_{-i}\le\sqrt2 e$.
In particular, if $t\le2$, both $q_i$ are between
$1/(3\sqrt s)$ and $2\sqrt2/\sqrt s$. Indeed the
eigenvalues of $\sqrt{\lambda_i}K_i$ are
$\sqrt{\lambda_i}/(\lambda_i+r)$ with
$1/2\le r\le2$. Thus deleting the extra terms changes
each diagonal block by at most $12 e$.

## Case $x\le2$

We may delete the extra terms on both sides. This
changes the joint average by at most $12(e_L+e_R)$.
The new total spectator error is at most $13\ell$ by
the diagonal difference bound, since the off-diagonals
are now zero. Apply [(10)](VIRTUAL.md) to those two
paths. Its proof uses only the equal-determinant
conditions and applies unchanged in this normalization.
The second singular value of the projected residual
is at most $[12\sqrt2+13(1+2\sqrt2)]\ell$.

## Case $x\ge2$, $y\le2$

On the left the diagonal difference after deleting
extras has norm at most $26 e_L$. For $1/2\le r\le2$
one has
$$
             (x^{-1}+r)^{-1}-(x+r)^{-1}\ge 1/8
$$
by the endpoints $x=r=2$. By (17) and
$\sum_b\|G\bar b\|^2\ge\|G\|^2$ this gives
$\|G\|\le208 e_L$.

On the right choose the input $i$ with smaller $q_i$.
Its extra term costs at most $\sqrt2 e_R$, and using
this diagonal block in place of the average costs
at most $e_R$. The remaining block has base matrix
with the singular values of $F$ and $\|K_i\|_{\rm op}\le2$.
Replacing the base by a best rank-one approximation
therefore costs at most
$2\sqrt2\,\sigma_{\min}(F)\le2\|G\|$, using equal
absolute determinants. The new term has realignment
rank at most one. Combining with (18) bounds the second
singular value by $421e_L+(1+\sqrt2)e_R$.

## Case $x\ge y\ge2$

Use (18) on the left. For the right path in reversed
coordinates let $P_-$ be the rank-one projection onto
the bit eigenvalue $1/x$, and write
$$
 K_i=k_i P_-+h_i(I-P_-),\qquad
 k_i=(\lambda_i+1/x)^{-1},\qquad
 h_i=(\lambda_i+x)^{-1}.
$$
Here $0<h_i\le k_i$ and $k_+/k_-\le2/5$ since
$\lambda_+=y,\lambda_-=1/y$ and $x\ge y\ge2$.
Define the lists
$$
       T=G_0\bar b P_-,\qquad
       T_i=\sqrt{\lambda_i}a_i u_i\bar b P_- .
$$
The difference of diagonal blocks restricted to $P_-$
gives
$$
        \|(k_+-k_-)T+k_+ T_+-k_- T_-\|\le 2e_R .
$$
After discarding direct terms from $M_*$ only
$\sum_i(k_i-h_i)(T+T_i)/2$ remains. Eliminate $T$
by this last inequality. Its total coefficient is
at most $(k_++k_-)/2$, which divided by $k_--k_+$
is at most $7/6$. Thus the result differs by at most
$3e_R$ from a combination of the two rank-one lists
$T_i$ with coefficient magnitudes at most $2k_i$.

Choose $i$ with the smaller
$k_i\sqrt{\lambda_i}\|v_i P_-\|$. This implies
$k_i\|T_i\|\le\sqrt2 e_R$ by the off-diagonal block
with input $-i$ and output $i$, projected to $P_-$.
We may therefore discard one of the lists for a
further $2\sqrt2 e_R$ error. This leaves rank at most
one and proves the desired bound also in the final case.

All comparisons are by Frobenius errors before the two
contractive realignment projections. Such errors bound
the operator norm of the projected errors. Every case
is thus within $500\ell$ of rank at most one in the
projected residual. The target lower bounds now follow
from [the last step of the two-path proof](VIRTUAL.md#uniform-tradeoff).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
