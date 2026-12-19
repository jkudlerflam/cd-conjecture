# A spectator cost for virtual shifts of the three-state boundary

## Result and class

**[Proved, successive high limits.]** A natural extension of
the [four-state direct walk](README.md) is to create a pure
YX wall temporarily inside a shifting XY boundary. With
unequal costs for the two singleton runs, this gives extra
matrix elements on the three sites. The same two paths act
on exterior bits. We show that if those effects are small
then at most **one** missing direction of the realigned
step can be supplied at appreciable size. In particular
this cannot implement the [read table](ERROR.md) together
with a unitary neutral hop.

Use physical letters $X_0,X_1,Y_0,Y_1$ and a one-site
translation invariant Hermitian nearest-neighbour bond.
Identify any two-qubit ket with its coefficient matrix,
using the physical order. On a fixed ring take the bond
$$
 \begin{split}
   &U(P_{YX}-|\Omega\rangle\langle\Omega|)
       +V|Q\rangle\langle Q|+\sqrt V (W+W^\dagger)+K,\\
   & W=|\Omega\rangle\langle\bar F|_{YY}
             +|G\rangle_{XX}\langle\Omega|
             +|\Omega\rangle\langle w|_{XY}.                   \tag{8}
 \end{split}
$$
Here $\Omega$ on YX and $Q$ on XY have unit norm and
invertible matrices. The allowed XY space $\mathcal C=Q^\perp$
has orthonormal basis $c_s$ with one state $N$ designated
neutral. Take $w\in\mathcal C$, arbitrary complex matrices
$F,G$ and any bounded Hermitian bond $K$. Take $U$ then $V$
to infinity. Impose
$$
                        F\Omega+\bar\Omega G=0 ,                \tag{9}
$$
so the regular wall stays still at order $\sqrt V$.
This class allows both one-group flips at the wall, one
swap and arbitrary ordinary counterterms. Other growing
sources, different high projectors and comparable high
scales are outside the theorem.

Consider a single interior right shift with arbitrary
spectators at sites 0 and 4, with additional free X sites
to the left and Y sites to the right. Number sites 0 to 4.
The group change is $XXYYY\to XXXYY$. Let $D$ be the
bounded-order matrix of this transition between the regular
spaces. Take its normalized partial trace over the spectators
to obtain the three-site step $M$, and put
$$
       \ell=\tfrac12\|D-I_0\otimes M\otimes I_4\|_F .
$$
Realign $M$ by grouping (output bit, input boundary) as rows
and (output boundary, input bit) as columns as in
[the direct distance calculation](ERROR.md). Write
$\mathcal R(M)=(I-P_L)M_{\rm realigned}(I-P_R)$ there.
Then, independently of the conditioning of the wall or test,
$$
             \sigma_2(\mathcal R(M))\le(1+2\sqrt2)\ell ,          \tag{10}
$$
where $\sigma_2$ is the second largest singular value.
With **zero** spectator dependence, the stronger exact
conclusion $\mathcal R(M)=0$ holds at every nonsingular
choice in (8).

Let $T$ be a target with zero mixing, active realignment
$\kappa$ times a unitary and neutral step $T_N$. This
includes the original read table at $\kappa=\sqrt{w_0^2+g_0^2}$
in terms of its two hop coefficients. We obtain
$$
 \boxed{\displaystyle
    \|M-T\|_F+(1+2\sqrt2)\ell\ \ge\
        \max\{\min(\kappa,\sigma_{\min}(T_N)),
                          \ \kappa\sigma_{\min}(N)/\sqrt2\}.}    \tag{11}
$$
Thus a neutral unitary step of fixed nonzero magnitude
cannot be recovered even by taking singular limits of
encodings. With a maximally entangled neutral ket the
right side is at least $\kappa/2$ even if it stays still.
This test concerns a desired local transition, with no
claim about a Virasoro charge or general four-state bonds.

## Two intermediate patterns

Take $U\to\infty$ at fixed $V$, retaining a pure $\Omega$
at every YX. The projected XY test at a singleton on the
left or right of a wall acts on the free bit as
$$
        A=(Q\bar\Omega)(Q\bar\Omega)^\dagger,\qquad
        B=(\Omega\bar Q)^\dagger(\Omega\bar Q)
$$
respectively, by contraction. Both are positive definite.
An XY test touching walls on both sides has positive scalar
cost by full rank of the two reduced states. The next kernel
therefore has no singletons, the pure YX walls and an
arbitrary state from $\mathcal C$ at each XY. In regular
words the swap creates singletons in either direction.
The only regular action of the other terms of $W$ and
their adjoints is wall motion. From a Y bit followed by
$\Omega$ to $\Omega$ followed by an X bit the two terms
have coefficient matrices $F\Omega$ and $\bar\Omega G$
in input-output order. This proves (9) cancels the full
compression, including at the shortest permitted runs
where the exterior tests can further project the answer.

Finite-dimensional Schur elimination now gives the
compression of $K$ minus the return through the positive
projected test inverse, with error $O_L(V^{-1/2})$ after
the first limit. The contribution of $K$ to this step
is direct, so it vanishes under $\mathcal R$.

To change only site 2 in two moves requires one swap and
one flip. The masks in (8) give precisely two routes.

* $X\Omega YY$ comes from the old head by swapping it
  into $\Omega$. The wall is then erased into XX by $G$.
* $XX\Omega Y$ comes from the first two free Y sites
  by applying $F$. The new wall swaps into the output head.

The opposite order for each pair is excluded by the
input groups of the one-site flips. More distant bonds
cannot cancel the other changed group. Both intermediate
costs on the two adjacent free bits are
$A\otimes I+I\otimes B$. Denote its inverse by $J$.
For input boundary $c$ and output $b$ in the basis the
two corrections, in physical bit order on the remaining
three slots, are exactly
$$
 \begin{aligned}
   D_{\rm L}(b,c)&=-\langle w,c\rangle
               [(I\otimes G\bar b)J]\otimes I,\\
   D_{\rm R}(b,c)&=-\langle b,w\rangle
                I\otimes[J(cF\otimes I)] .                     \tag{12}
 \end{aligned}
$$
The first has a left spectator and the second a right
one. Equal determinants $\det A=\det B=d$ imply
$$
          J=\frac{I\otimes I+d A^{-1}\otimes B^{-1}}
                              {\operatorname{tr}(A+B)}.        \tag{13}
$$
Indeed at each pair of eigenvalues $x,y$ one has
$x+y+d/x+d/y=\operatorname{tr}(A+B)$.

## Uniform tradeoff

In (13) write $A^{-1}=\alpha(I+aZ)$ and
$B^{-1}=\beta(I+b_0 Z')$ with $\alpha,\beta>0$,
$0\le a,b_0<1$, $Z,Z'$ traceless Hermitian involutions.
The identity product in (13) contributes only direct
matrices of form (1) in [the classification](README.md).
For the second term put
$$
        p=d\alpha\beta\|w\|/\operatorname{tr}(A+B),\quad
        f=\|F\|_F,\quad g=\|G\|_F.
$$
Let $\ell_L,\ell_R$ be the corresponding spectator errors.
They add in quadrature by tracelessness on distinct
sites. The three-site averages of these second terms have
norms $\ell_L/a,\ell_R/b_0$ respectively when the denominators
are nonzero. Directly from (12),
$$
 \begin{aligned}
 \ell_L&=pa\left(\sum_b\|G\bar b(I+b_0 Z')\|_F^2\right)^{1/2}
                                  \ge pa(1-b_0)g,\\
 \ell_R&=pb_0\left(\sum_c\|(I+a Z)cF\|_F^2\right)^{1/2}
                                  \ge pb_0(1-a)f.              \tag{14}
 \end{aligned}
$$
For example the sum of $\|cF\|_F^2$ over a whole matrix
basis is $2f^2$ and the omitted $Q$ term is at most
$f^2$. The same argument applies on the left. Since
$|\det F|=|\det G|$ by (9) and $F,G$ vanish together,
zero leakage forces either both virtual paths zero or
both inverses scalar. This proves the exact claim.

Suppose $a\ge b_0$, the other case interchanging the two
paths. If $b_0>0$, the norm of the surviving residual is
at most $\sqrt2\,\ell/b_0$ by the two averages. For a
second bound, drop the identity parts of $I+a Z$ and
$I+b_0 Z'$ in the three-site averages. They are direct.
The left contribution now has Frobenius norm at most
$p b_0\sqrt2 g$. In the right contribution replace $F$ by
a best rank-one approximation. The resulting realignment
has rank at most one since the rows of $F$ in $c F$
have a common input-bit factor and the output-boundary
factor is fixed. Its error is at most
$p a\sqrt2\,\sigma_{\min}(F)\le p a g$, since
$\sigma_{\min}(F)^2\le|\det G|\le g^2/2$.
For the exchanged argument the rank-one $G$ gives a
common output-bit factor. The two projections cannot
increase rank or error. Therefore
$$
   \sigma_2(\mathcal R(M))\le(1+\sqrt2)p a g
                      \le\frac{1+\sqrt2}{1-b_0}\ell .
$$
The smaller of the two bounds never exceeds
$(1+2\sqrt2)\ell$, by their intersection. This proves
(10), also when $b_0=0$.

Finally, the full target realignment has smallest
singular value $\min(\kappa,\sigma_{\min}(T_N))$.
In the four-dimensional right complementary space one
can impose two further linear conditions requiring its
image to be left complementary. This proves the first
lower bound on $\sigma_2(\mathcal R(T))$. Alternatively
restrict the input to the at least two-dimensional
intersection of the active space with the right complement.
Its image is all active and scaled by $\kappa$.
The left complementary projection on active vectors has
minimum stretch at least $\sigma_{\min}(N)/\sqrt2$ by
the [principal basis calculation](ERROR.md#orthogonal-residual),
since the neutral compression of $P_L$ is
$N(2I-Q^\dagger Q)^{-1}N^\dagger\ge NN^\dagger/2$.
This proves the second lower bound. The singular value
perturbation inequality gives (11).

## Reproduction

Run `python3 virtual.py` here with NumPy, about one second.
The [script](virtual.py) checks 500 complex examples with
singular ratios through $10^{-3}$, including 12 contractions
of the literal five-site spin matrices. It uses singular
values of $Q\bar\Omega,\Omega\bar Q$ to avoid forming an
ill-conditioned inverse by elimination. [Output](virtual.txt).
Codex GPT-6, 2026-12-19. Analytic proof and numerical
self-checks, no independent review.
