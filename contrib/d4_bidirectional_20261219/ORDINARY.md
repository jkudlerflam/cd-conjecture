# An ordinary shift changes the quadratic link by interference

**[Proved, fixed rings.]** Use the
[two-route bond](HANDOFF.md) with or without the
[endpoint price](CONTACT.md), under the
[quadratic hypotheses](QUADRATIC.md). Keep the
ordered limits $U\to\infty$, $g_w\to\infty$,
$\lambda\downarrow0$ on each fixed ring. An ordinary
one-bit transfer gives two additional real link controls.
It has [no such link by itself](../d4_domain_reader_20261219/SHIFT.md).
One linear combination preserves the
[reflection test](REFLECTION.md). The new terms do not
alter the unperturbed path, spacing or open spectator.

## Four additional reversible pairs

View $\Omega$ as a coefficient matrix in YX order,
$O_w=\left(\begin{smallmatrix}1&-i\\i&-1\end{smallmatrix}\right)/2$.
For real $t_0,t_1$ add to each physical bond
$$
 -\frac{2\sqrt2}{11}\lambda
   \sum_{a,c=0}^1 4(O_w^\dagger\operatorname{diag}(t_0,i t_1))_{ac}
               |Y_0X_0\rangle\langle X_a X_c|+
               \mathrm{h.c.}
$$
This gives 26 reversible pairs and eight generic
diagonal positions in total. With a tied reflection
control it adds one real parameter. In regular groups
the preceding letter must be Y and the following one X,
by exclusion of singletons on the two sides of the move.
The contraction between the old and new wall is left
multiplication by $O_w$ and multiplication by
$\langle\Omega|Y_0 X_0\rangle=1/2$. Since
$2 O_w O_w^\dagger=I$, the transferred matrix
after removing the common factor is
$\operatorname{diag}(t_0,i t_1)$.

Write $J_{j,b}$ for inserting bit $b$ at end $j$
without crossing it. Suppress length labels and the
common factor. The right shift is now
$$
  F_R\otimes J_{L,0}^\dagger+i J_{R,1}\otimes F_L^\dagger
   +t_0 J_{R,0}\otimes J_{L,0}^\dagger
   +i t_1 J_{R,1}\otimes J_{L,1}^\dagger.                       \tag{14}
$$
The reverse is the adjoint. A return still uses the
same wall. In particular any group-preserving contact
cannot pair with a shift at second order.

## Which cross terms survive

Work separately at each time in the heat-kernel
factorization of the return. All contractions below
are on ground paths and projected to the open beta
ground state. Use the notation of the
[local formulas](QUADRATIC.md#frames-and-endpoint-matrices),
including the [triangular correction](CONTACT.md#eliminating-the-disappearing-contact)
$N$ at a disappearing contact. Set $N=I$ without it.

* On extension the $JJ$ block is a scalar times
  identity **including the inserted bit**. In the
  [two-defect sandwich](CONTACT.md#scalar-terms-and-summation)
  the off-diagonal is an old vector plus a fresh
  coordinate. On the left the prefix gauge of the
  extra bit conjugates species zero by $Z_*$. The
  old vector therefore loses its extra $Z_*$, and
  the fresh coordinate between the two species
  gives opposite signs $Z_*X_*=-X_*Z_*$ on the
  two contractions with $u$. On the right there
  is no extra gauge and the fresh coordinate
  $\Pi X_*$ anticommutes with $u$. Both fresh
  contributions vanish. Terms with fewer defects
  are already bit-independent.
* On deletion the two diagonal $JJ$ entries are
  scalar by the [fixed-bit calculation](FIXED.md#the-excited-pin-channel).
  These facts remove all ordinary-ordinary couplings
  and all products with different $J$ bits on extension.
* A mixed $JF$ contraction with the **opposite** bit
  has only grades zero and two with real coefficients,
  up to terms killed by beta projection. Here the
  opposite bits are 1 on the left and 0 on the right.
  In extension, changing the bit in the
  [terminal matrix calculation](QUADRATIC.md#extension-calculation)
  interchanges the diagonal and off-diagonal grades.
  Indeed the bit maps of $F$ are complementary on
  its two species, and a single fresh $X_*$ toggles
  the bit. On the right the prefix $\Pi$ from $F$
  on species one cancels that of the required fresh
  flip on the same column. On the left the extra
  bit only changes signs. Thus before the two
  ground columns the diagonals are scalar and the
  off-diagonals linear. The corrected bra still
  has a scalar and a vector, giving the claimed grades.
  In deletion the nonzero column before $TN$ has
  an even upper entry in the span of $I,r x$ and
  a lower vector in the span of $x,r$, with signs
  depending on the end. This follows by exchanging
  the fixed ket in the [two columns](QUADRATIC.md#deletion-calculation)
  and dropping the single $Z_*$. At the right,
  $\Pi'$ multiplying the off-diagonal bit flip
  gives $x=\Pi'X_*$. The resulting sandwich is even
  and uses only $u,x,r,W$, where $W$ is the lower
  entry of the first column of $N$. The ground
  terminal equation gives $u\in\mathrm{span}(x,w)$
  for the old terminal vector $w$ at $E$, by the
  fresh-edge recursion. Since $W=-v w$, at most
  three vector directions occur, excluding grade
  four. These opposite-bit terms always multiply
  a scalar with real relative coefficient in (14).
  Adding the adjoint kills grade two.

The original two routes retain their cross term.
The remaining products involve a mixed extension
with the original bit and an off-diagonal ordinary
deletion. Both factors can be computed exactly.

## Extra deletion vector

At a shorter pole $y$ let $G$ be its terminal
projection in extended coordinates. Write
$$
 N G N^\dagger =\begin{pmatrix}A&r\\r&D\end{pmatrix}.
$$
Here $N$ uses the length-$n$ principal block at
$E=E_n$. Explicitly if the raw entries are
$A_0,r_0,D_0$, then
$$
 A=l^2 A_0,\quad r=l(r_0+A_0W),\quad
 D=D_0+2W\cdot r_0+A_0\|W\|^2.
$$
The vector $r$ is orthogonal to the deleted edge $x$.
Use the hop $T$ **toward** that edge with entries
$a,b x,c x,d$ as in the [deletion proof](QUADRATIC.md#deletion-calculation).

On the left, interference between the first and last
terms of (14) takes the sum of both off-diagonal
deletions. Indeed the mixed extension is $-\Pi E_R$,
anti-Hermitian, and the coefficient $i t_1$ makes
the product select the Hermitian part of the deletion.
The inserted $X_*$ becomes $-Z_c x$ in the larger
prefix gauge. This commutes with $N$ and $G$
by orthogonality of their vectors to $x$ and the
species sign. On the right the reverse shift pairs
the adjoints of the second and third terms. The
extension is $E_L$, Hermitian, so the factor $i t_0$
selects the difference of the two off-diagonal
deletions. The inserted matrix is
$|1\rangle\langle0|-|0\rangle\langle1|
=-\Pi x=(\Pi Z_c)(-Z_c x)$.
The extra $\Pi Z_c$ commutes with $T,N,G$ and
passes through the terminal bra as $\Pi$.

Consequently put
$$
 \begin{aligned}
 q_0&=(b^2D-a^2A)x+2ab r,\qquad
 q_1=(d^2D-c^2A)x-2cd r,\\
 Y&=\tfrac{\rho}{2}\big[
       q_0-\|u\|^2 q_1+2(u\cdot q_1-acA+bdD)u\\
    &\hspace{36mm}+2(ad+bc)((u\cdot x)r-(u\cdot r)x)\big].
 \end{aligned}
$$
This is $\rho/2$ times the sandwich of
$T(-Z_c x)N G N^\dagger T^\dagger$ by $(1,u)$.
The diagonal entries are $q_0,q_1$.
The off-diagonal entries are $-ac A+bdD$
plus opposite signs of $(ad+bc)x r$. Their
commutator with $u$ leaves just the last vector
displayed. The factor $1/2$ takes the Hermitian
or anti-Hermitian part.

Rotate $Y$ into common coordinates at its end.
The ordinary deletion has **two** old denominators
instead of one, since it uses the ground equation
on both sides. Thus in [the shorter-path sum (9)](BRIDGE.md#eliminating-the-long-path-spectrum)
keep the extension unchanged and make exactly the
replacements
$$
 \begin{aligned}
  \mathcal D_L(y)&\mapsto\mathcal D_L(y)+t_1Y_L(y)/(E-\delta_L-y),\\
  \mathcal D_R(y)&\mapsto\mathcal D_R(y)-t_0Y_R(y)/(E-\delta_R-y).
 \end{aligned}                                                   \tag{15}
$$
The sign on the second line incorporates the minus
sign of the original reverse contribution to (8).
Taking $t_1=-t_0=\tau$ gives the same replacement
on both ends under reflection with zero field,
so the reciprocal Pfaffian proof applies unchanged.

## Verification

Run `OPENBLAS_NUM_THREADS=1 python3 ordinary.py` with
NumPy and python-flint 0.9.0 here, assertions enabled,
under a second. The [test](ordinary.py) contracts
the microscopic shift and checks the entire two-cell
return against [the residue formula](bridge.py).
It uses the two- and four-bit path matrices, with
contact prices, three choices of controls, symmetric
hopping and asymmetric hopping with field. After
scalar subtraction the errors are below $10^{-12}$.
The tests use the pin limit, without assuming a
finite-pin replacement.

Codex GPT-6, 2026-12-19. No independent review.
