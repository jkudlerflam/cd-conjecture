# A two-dimensional proof for the whole anisotropic reader family

**[Proved, fixed-ring high limit.]** The
[arbitrary bond classification](GENERAL.md) holds at
**every** $\kappa>0$, with any $0<t<1$ replacing the
wrong-pair mixing $1/2$, and any transverse angle
$\theta$ replacing $\pi/4$. Keep all the other
hypotheses there including all allowed boundary
labels. This is an analytic argument. It also
covers the costs between the three earlier
computer-assisted cases.

Before rotating the transverse axes to X the high
costs in spatial order are
$$
 \begin{aligned}
   XY &: J(I+t X)J^\dagger,\qquad J=(|00\rangle,|11\rangle),\\
   YX &: \kappa(I+X\otimes S_\theta),\qquad
                  S_\theta=X\cos\theta+Y\sin\theta .
 \end{aligned}
$$
Thus the physical dimension is four. With only a
direct bond and a possible rank-one junction left,
the full no-data condition on its normalized wrong
column $p$, $x=\langle X\rangle_p$, $y=\langle Y\rangle_p$,
is now
$$
   (1+2\kappa-t^2)(x\cos\theta+y\sin\theta)
                =2t\cos\theta\,(1+\kappa-t x).                 \tag{35}
$$
In particular the common-sign restriction on the
two standard channels persists throughout this family.

## Reduction to one end

The [source splitting](GENERAL.md#splitting-the-source)
is independent of the high eigenvalues. The
[reverse-swap trace](OPPOSITE.md#allowing-every-central-spin-state)
is strictly positive at all the parameters here.
The other swap thus outputs wrong XY. With neither
head touching, eliminate the two odd middle states
of cost $2\kappa$. The two flips of strength
$\kappa$ give the subtracted term
$\kappa(I+b S_\theta)$ on the wrong subspace,
where $b$ is the exterior $X\otimes S_\theta$ sign.
The two inverse matrices are therefore
$$
       G_b=((1+\kappa)I+tX-b\kappa S_\theta)^{-1}.
$$
Their difference is invertible. The same joint
trace forces rank at most one, and equating the
two expectations gives (35), with no division by
$\cos\theta$. When a head touches, the
[four-copy calculation](../d4_domain_reader_20261219/JUNCTION.md#reduction)
still works. Each flip toggles middle parity, and
a contact detects its own flip. Conjugating the
high costs changes only operators on the terminal
labels or the wrong middle pair. Thus a free
exterior bit stays untouched.

It remains to handle the one-site changes. For
this part alone rotate to transverse axes X as in
[the interference reduction](CANCEL.md#reducing-the-interfering-sources).
Put $d=2\kappa$ and write the two costs as
$$
   D=J h J^\dagger,\quad
   h=\begin{pmatrix}1&z\\ \bar z&1\end{pmatrix},
       \quad z=t e^{i\theta},\qquad
   F=d Q,\quad Q=(I+X\otimes X)/2 .
$$
Use (33) there. In particular on an X triple the
source is $V=A_{12}+B_{23}+T_2$ with $P A=A$,
$Q B=B$, $P=JJ^\dagger$. We will force $T=0$
using only the **head end** of this run and the
uniform X condition. The proof for purely forbidden
emissions can then be used unchanged on both runs.

## Two blocks of the inverse

Use $G=D_{12}+F_{23}$ on the intermediate XYX
triple. Put $\mathcal Z=Z_1 Z_2$, $\mathcal X=X_2 X_3$.
By anticommutation,
$$
 G^{-1}=(I-\mathcal X)D_{12}^+(I-\mathcal X)
                +(I-\mathcal Z)F_{23}^+(I-\mathcal Z).
$$
Multiplication on the right by $D_{12},F_{23}$
gives $(I-\mathcal X)P_{12}$ and
$(I-\mathcal Z)Q_{23}$, which sum to the identity.
Define
$$
   Z_s=\langle 1-s|_3 G^{-1}V|s\rangle_3,\quad
   N=(I\otimes X)J,\qquad
   U=J^\dagger Z_s,\quad W_s=N^\dagger Z_s .
$$
The $P$ part is independent of $s$ since multiplying
$G^{-1}$ by $P$ on the left gives $D_{12}^+(I-\mathcal X)$.
Only the $T$ term then flips site 3. In particular
$$
              U=-h^{-1} J^\dagger(I\otimes XT).
$$
In the two coordinates $J,N$ the diagonal block
$\langle s|_3 G^{-1}|s\rangle_3$ is
$\operatorname{diag}(h^{-1},h^{-1}+2I/d)$ for both
$s$. This follows by dropping the single $X_3$
terms in the inverse.

Now add the cost $D_{34}$ at the head and take
the inverse update [as in (32)](FLIPS.md#the-last-two-bits).
Since $G$ leaves site 4 fixed, the compression
of $G^{-1}$ to the wrong $34$ pair is diagonal
in that pair with the two identical blocks just
found. Write
$$
 \begin{aligned}
 a&=(1-t^2)^{-1},\quad b=-az,\qquad
 h^{-1}=\begin{pmatrix}a&b\\\bar b&a\end{pmatrix},\\
 A_q&=h^{-1}+(a+q)I,\quad
 R_q=(A_q^2-|b|^2I)^{-1},\quad C_q=A_q R_q,\qquad l=2/d .
 \end{aligned}
$$
On the $J$ or $N$ part of sites 1 and 2 the
middle matrix of (32) is the inverse of
$\left(\begin{smallmatrix} A_q&bI\\\bar b I&A_q\end{smallmatrix}\right)$
for $q=0,l$ respectively. Its diagonal blocks are
$C_q$ and the off-diagonal ones are $-b R_q$ and
its adjoint. All $C_q,R_q$ are positive definite.
## Constraints and ranks

The update in the head basis uses $Z_s$ on input
$|s,1-s\rangle$. By the
[uniform and right-end equations](CANCEL.md#three-necessary-equations)
the other data-dependent summand acts on sites
2 and 3 only. In particular it leaves site 1
untouched and has zero matrix element between
the two heads since their site 4 indices differ.
We obtain, dividing the off-diagonal test by its
nonzero scalar,
$$
 \begin{aligned}
   C+W_s^\dagger C_l W_s &= I_1\otimes M_s,
       &C&=U^\dagger C_0 U,\\
   H+W_0^\dagger R_l W_1 &= c I_4,
       &H&=U^\dagger R_0 U,                                   \tag{36}
 \end{aligned}
$$
where $M_s\ge0$ and $c$ may be complex.

Suppose $T\ne0$. The rows of $J^\dagger(I\otimes XT)$
are $\langle i|\otimes\langle 1-i|T$, $i=0,1$.
They are orthogonal, with norms $r_i$. On their
nonzero normalized adjoints the matrices $H,C$
are the corresponding principal blocks of
$$
   D_r H_* D_r,\qquad D_r H_*(h^{-1}+a I)D_r,\qquad
   D_r=\operatorname{diag}(r_0,r_1),
$$
where
$$
        H_*=h^{-1} R_0 h^{-1}=(2I-h)/4 .
$$
Indeed $h$ has eigenvalues $1\pm t$ and
$1+2a\lambda+a\lambda^2=4a\lambda$ at each of
them. When both rows are nonzero, the eigenvalue
ratio of $H$ on its range satisfies
$$
               \operatorname{cond}(H|_{\rm ran})\ge
                         (1+t)/(1-t)>1.                       \tag{37}
$$
The trace divided by the square root of the
determinant is minimized at equal $r_i$, and it
is increasing in the eigenvalue ratio.

Now $c=0$. Otherwise $cI-H$ having rank at most
two requires two nonzero eigenvalues of $H$ equal
to $c$, impossible by (37) or rank one.

* If only one row is nonzero, $C,H$ have rank
  one and the same range. Each $I\otimes M_s$ has
  rank at most three, hence two. Its range is the
  span of both first-bit states tensored with the
  common normalized second-bit vector of that row.
  On this range $W_s^\dagger C_l W_s$ is diagonal
  in the first bit. It is positive on the unused
  row and also on the used row, since otherwise
  $W_0^\dagger R_l W_1=-H$ fails there. Thus both
  $W_s$ are invertible from that common range to
  two dimensions. Their cross product has rank
  two, a contradiction.
* If both rows are nonzero, $W_0^\dagger R_l W_1=-H$
  has rank two. Both $W_s$ have rank two with
  $\ker W_s=\ker H$ by taking right and left
  kernels. Hence $I\otimes M_s$ has the same
  two-dimensional range as $H$, and on it equals
  $\gamma_s I$ for some $\gamma_s>0$.

## Incompatible condition numbers

Restrict to this common range in the second case.
Write $B_s=(\gamma_s I-C)^{-1/2}$, well defined by
(36) and invertibility of $W_s$ there. Both
$C_l^{1/2}W_s B_s$ are unitary. Therefore
$B_0 H B_1$ has the singular values of
$C_l^{-1/2} R_l C_l^{-1/2}=A_l^{-1}$. Their ratio is
$$
     \frac{a+l+(1-t)^{-1}}{a+l+(1+t)^{-1}}
                   <\frac{1+t}{1-t}.
$$

But multiplying by the $B_s$ cannot decrease
the condition number of $H$ here. To see this,
the two matrices before diagonal scaling, $H_*$
and $H_*(h^{-1}+aI)$, have constant diagonals
and off-diagonals proportional by a positive
real factor. Both are strictly decreasing
functions on the two eigenvalues of $h$. After
scaling by $D_r$ the diagonal differences still
have the same sign. Thus the traceless parts of
$H,C$ have nonnegative trace inner product. In a
basis diagonalizing $H$ in decreasing order this
means $C_{11}\ge C_{22}$. Each $B_s$ is an increasing
function of $C$, hence affine in $C$ with positive
slope on the two eigenvalues. Its first diagonal
entry is at least $\sqrt{\det B_s}$ and the product
$(B_0)_{12}(B_1)_{21}$ is nonnegative. Consequently
$$
   \|B_0 H B_1\|\ge (B_0 H B_1)_{11}
            \ge \|H\|\sqrt{\det B_0\,\det B_1}.
$$
Squaring and dividing by the absolute determinant
proves the claim about the ratio of singular values.
This contradicts (37).

We have proved $T=0$. The telescoping terms in (33)
can now be dropped. The [forbidden-emission proof](FLIPS.md)
and the [cross-term reduction](GENERAL.md#off-diagonal-blocks-and-sufficiency)
finish the classification.

## Checks

Run `python3 contrast.py` with NumPy here, under
a second. The [test](contrast.py) compares the
update blocks with 400 direct inversions, including
vanishing and rank-deficient site maps, and checks
the spectral inequalities on the rank-two ranges.
It uses the generator in [flips.py](flips.py),
seed 743150. The proof does not require sampling.

Codex GPT-6, 2026-12-19. No independent review.
