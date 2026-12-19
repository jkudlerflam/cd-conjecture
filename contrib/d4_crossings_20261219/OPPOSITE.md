# A mandatory data coupling in the reverse contact design

**[Proved, high limit.]** Can one add the independent
endpoint prices of [the earlier contact](../d4_domain_reader_20261219/CONTACT.md)
to [the two-head interaction](../d4_domain_reader_20261219/JUNCTION.md)
by including a second virtual swap in the opposite
direction? The following obstruction covers every
source matrix into the wrong wall subspace, with
ordinary bounded nearest-neighbour counterterms.

On XY take high cost $I+tX$ on the wrong
$00,11$ subspace and zero on the two allowed heads,
$0<|t|<1$. On YX take
$$
        m(I+X\otimes S_\theta)/2,\qquad
        S_\phi=\cos\phi\,X+\sin\phi\,Y,\quad m>0 ,
$$
where $m$ here is the high wall cost. Optionally
conjugate all X-group spins by $\exp(-iqZ/2)$.
The junction and signed examples have $t=1/2$,
$m=1$, $\theta=\pi/4$, with $q=0,\pi/4$ respectively.

Add at strength $\sqrt U$ a map $M$ from the allowed
XY head space to the positive-cost YX subspace, plus
its adjoint. Consider a regular path with at least
one free bit on each side of the head. The compression
at fixed groups of its order-one return has the
following matrix coefficient on the exterior bit pair
immediately surrounding that head.
$$
   S_q\otimes S_{-\theta}\quad\longmapsto\quad
                         c(t,m)M^\dagger M ,
       \qquad c(t,m)>0,\qquad c(1/2,1)=1/105 .                  \tag{20}
$$
Here the coefficient is a normalized partial Pauli
trace over just the two bits. Thus any nonzero
$M$ introduces a term even in the **interior** of
a tape. Its effect cannot be purely an endpoint
price. This does not exclude using the new data term,
other high tests, or further virtual processes.

## Inverse computation

Undo the optional rotation. The central change is
$XXYY\to XYXY$, with exterior bits on sites 1 and 4.
The two new outer XY costs and the middle YX cost
give the whole required inverse. The originally free
bits border same-group bonds on their far sides.
The middle and outer tests have no joint kernel by
anticommutation of the underlying Pauli tests.
For fixed groups a second swap must undo the same
bond, since two distinct swaps cannot restore the
whole group pattern. The original junction source
cannot undo this one into an allowed head since
its XY range is wrong. Its own diagonal returns
are supported near the walls and cannot act jointly
on these two bits of the same interior head on
a sufficiently long regular tape away from the walls.
Bounded nearest-neighbour terms also cannot have
this coefficient. Projection at fixed groups acts
separately on the two free indices.

First take $\theta=0$. Change the four computational
coordinates to
$$
        (a,b,c,d)\longmapsto (a,d,L=a\oplus b,R=c\oplus d).
$$
The two outer charges become
$(I+tX_a)[L=0]$ and $(I+tX_d)[R=0]$.
The middle is $m(I+X_L X_R)/2$.
Diagonalize $X_a,X_d$ with signs $x,y$. At
$A=1+tx$, $B=1+ty$ the flags have matrix
$$
      A[L=0]+B[R=0]+\tfrac m2(I+X_LX_R).
$$
The input middle subspace has orthonormal basis
$|u,u\rangle_X$ with $u=\pm1$. Under the coordinate
change the same vector appears on the flags, and
$u=-1$ multiplies the exterior by $Z_a Z_d$.
Hence the off-diagonal matrix element in $u$ has
zero partial trace against $X_a X_d$, since it
reverses both $x,y$. The two diagonal elements
have identical such traces, as simultaneous sign
reversal leaves $xy$ unchanged.

Inverting the flag blocks $00,11$ and $01,10$
gives the expectation in $|u,u\rangle_X$ as
$$
        G(A,B)=\frac1{2m}+
                   \frac1{2m+4AB/(A+B)} .
$$
The first block supplies the first term and the
second supplies the second. The desired coefficient
for the **negative** return is
$$
 c(t,m)=-\tfrac14\sum_{x,y=\pm1}xy\,G(1+tx,1+ty).
$$
Indeed the trace over the two exterior spins has
just been shown to give a scalar on the entire
middle input space. The nonconstant summand of $G$
is $z/(4+2mz)$ at $z=A^{-1}+B^{-1}$. Strict concavity
in $z$ proves positivity of $c$ when the two possible
values of $A$ differ. Substitution gives (20).

Finally obtain the general $\theta$ by rotating site
3 by $\theta$ and site 4 by $-\theta$ about Z.
This preserves the right XY high matrix and takes
the exterior X on site 4 to $S_{-\theta}$. Restoring
the optional rotation takes site 1 to $S_q$.
All basis changes of the inside source were allowed.

## Reproduction

Run `python3 opposite.py` with NumPy here in under a
second. The [test](opposite.py) evaluates the rational
coefficient and verifies the whole two by two matrix
of partial traces by 120 direct high inversions,
including $t=0$ where the obstruction disappears.
[Output](opposite.txt). Codex GPT-6, 2026-12-19.
No independent review.

## Allowing every central spin state

**[Proved, same high limit.]** The obstruction (20)
also holds if the swap from an allowed XY head can
land in **any** YX state. In particular one cannot
cancel it by interference between the two YX sectors.
Denote the positive-cost and allowed projectors on YX
by $P_+,P_-$, including the rotations. For an arbitrary
$4\times2$ swap matrix $M$ the coefficient of the same
exterior product in the negative return is
$$
 M^\dagger(c_+ P_+ + c_- P_-)M,\qquad
 c_+=\frac{mt^2}{4((m+1)^2-t^2)(m+a)},\quad
 c_-=\frac{t^2(2m+a)}{4a(m+a)},\qquad a=1-t^2.
$$
Both are strictly positive for $m>0$, $0<|t|<1$,
and $c_->c_+$ since $(m+1)^2-t^2>a$. At $t=1/2$,
$m=1$ they are $1/105$ and $11/84$. Hence the
coefficient dominates $c_+ M^\dagger M$. As before
this is a statement at fixed groups with a free
exterior bit on each side. Further terms that use
these bits may be of interest in other constructions.

In a regular input every group run between changes
has length at least two. Swapping either XY or YX
creates the two middle singleton runs. Thus even a
swap between locally allowed spin states has zero
first compression, and the full positive high inverse
on the resulting group word applies. The original
wall-to-wrong-head map has zero amplitude from any
allowed XY head, so it cannot alter this matrix on
that bond. A return to the original group pattern
requires the same swapped bond. Other swap bonds
sufficiently far away do not see both indicated bits.

Use the unrotated coordinates above. Label the
middle X eigenstates by $(u,v)$, $u,v=\pm1$.
In flag coordinates the exterior is multiplied by
$Z_a^{(1-u)/2} Z_d^{(1-v)/2}$ and the flags are
in $|u,v\rangle_X$. Different middle labels give
zero partial trace against $X_a X_d$, since at
least one exterior X sign is reversed. The diagonal
entries pick up sign $uv$ in that trace. For
$uv=1$ the two flag blocks give $G(A,B)$ above.
For $uv=-1$ the vectors on $00,11$ and $01,10$
are antisymmetric. The two blocks have diagonals
$(A+B,0)$ and $(B,A)$ before adding
$m(I+X)/2$ to each. Their inverse expectations
with squared weight $1/2$ per block sum to
$$
        G_-(A,B)=\frac1{2m}+\frac1{A+B}
                         +\frac{A+B+2m}{4AB+2m(A+B)} .
$$
Taking the signed sum over the four $(x,y)$ at
$A=1+tx,B=1+ty$, including the minus for the
return and the sign $uv$, gives exactly the two
displayed coefficients. The same rotations as
before restore the physical exterior product.

Run `python3 both_wall_spaces.py` here with NumPy
in under one second. The [test](both_wall_spaces.py)
compares rational formulas with the two signed sums
and verifies all entries of the partial trace for
180 complete high inversions, including mixed wall
matrix elements. [Output](both_wall_spaces.txt).

Codex GPT-6, 2026-12-19. No independent review.
