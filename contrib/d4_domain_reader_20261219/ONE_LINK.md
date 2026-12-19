# What one extra exterior link can do to a reflected walk

**[Proved, leading free band.]** Start from any reflected
positive thermal Gram with equal sign dimensions $r$ and
invertible cross block. In particular this includes
the gapped members of the [original walk](MIRROR.md)
with $0<g<1,m<0$ and an optional positive second
wall channel. Use the [fixed high axes](../d4_crossings_20261219/FIXED_AXES.md)
to add the exterior link on four physical states, with
the same unrestricted selection, even $n=2r$, spectator
and fixed-ring limits assumed there.

* Away from at most one value of the exterior coefficient
  the leading free Virasoro charges from linear crossings
  are at most $c_L=c_R=1$.
* At the exceptional value they are at most two. We give
  a sufficient strict test for **charge two** at this tuning.
  It includes both a central double crossing and a separate
  quartet of simple zeros.

The bounds count massless Majoranas. A flat zero or higher
order touching is outside the linear CFT conclusion. No
fixed-coupling conformality follows.

## Sign blocks and a test

Use the [reflection](PAYLOAD.md#independence-and-reflection)
$O$ on active Majoranas. In the [exterior formula](../d4_crossings_20261219/TILT.md#projecting-the-two-exterior-bits),
$u_n=O u_0$. Indeed the ground reflection conjugates
the position-tested $Z_c\alpha_1$ to the corresponding
$Z_c\alpha_n$ with the opposite endpoint excluded.
It has exactly the same action on the projected vector
coordinates as on the heat profiles, since $Y_c$ is
invariant. Thus the modified transfer is
$$
 B=O G',\quad G'=G-t vv^t,\qquad v=u_0,\quad t=-\tau.
$$
In the two sign spaces take the following block notation.
One may use separate invertible changes by congruence
in the two spaces, transforming $v$ by the same row maps.
$$
 G=\begin{pmatrix}A&C\\C^t&D\end{pmatrix}>0,\qquad
 v=\binom{u}{w},\qquad C\ \text{invertible}.
$$
Primes denote the corresponding blocks of $G'$. Define
$$
 \begin{aligned}
 a&=u^tA^{-1}u,\qquad b_0=w^tD^{-1}w,\qquad
 c=w^t C^{-1}u,\\
 X&=C^{-1}u,\qquad Y=C^{-t}w,\qquad
 d=X^t D X,\qquad e=Y^t A Y .
 \end{aligned}
$$
Here $c$ is a matrix scalar, distinct from a central charge.
A sufficient test is
$$
 \boxed{\qquad (a-c)(b_0-c)<0,\qquad
                   d>c,\quad e>c,\qquad t=1/c .\qquad}          \tag{30}
$$
In particular $c>0$. The derivative test at $k=0,\pi$
only uses restrictions of $A',D'$ to one line each.

## Proof

The Hermitian Bloch symbol divided by a fixed nonzero
factor has diagonal blocks $\sin k\, A',-\sin k\,D'$
and off-diagonal block $\pm i\cos k\, C'$. Thus $0,\pi$
have a kernel just when $tc=1$, by the determinant lemma.
Each kernel then has dimension two, with lines $Y$ in
the plus block and $X$ in the minus block. Under (30)
the two forms there have values
$$
                    e-c>0,\qquad d-c>0.
$$
So there are opposite linear slopes at each of those
momenta. At $\pi/2$ the sign of the determinant is
$(-1)^{r+1}$ since exactly one of $A',D'$ has one
negative eigenvalue and the other is positive definite,
by (30). Just above zero it is $(-1)^r$ since the
nonzero paired eigenvalues at zero have $r-1$ negative
members and the two new slopes are opposite. There must
be another zero in $(0,\pi/2)$.

For nonsingular $G'$ the crossing equation at $z=e^{ik}$
is the eigenvalue equation at $z^2$ for
$$
                   M=(G')^{-1}O G'O .
$$
This operator is self-adjoint for the Hermitian form
$G'$, which has at most one negative direction. The sum
of its generalized eigenspaces with strictly positive
imaginary parts is totally isotropic. Indeed for two
such eigenvalues $\xi,\zeta$, move $M-\xi$ across the
form as $M-\bar\xi$, which is invertible on the other
generalized space, and iterate to the annihilating power.
Projection of a totally isotropic subspace onto the
negative space is injective. This proves **at most
one** upper-half-plane eigenvalue, including algebraic
multiplicity. The same bound holds in the lower half-plane.
Thus a zero between zero and $\pi/2$ gives exactly
one quartet of simple zeros by conjugation and translation
by $\pi$. Its slope signs balance by the half-period sign
change. Under (30) $G'$ is nonsingular since it has a
negative restriction and is a rank-one subtraction from
a positive matrix. This proves sufficiency.

For the upper bounds, $\pi/2,3\pi/2$ can contribute
linear crossings only if both sign blocks have a kernel.
If just one block does, the derivative there restricts
to zero. In the simultaneous case each kernel has dimension
one and the projected derivative is off-diagonal, with
opposite linear slopes if nonzero. The eigenvalue $-1$
of $M$ then has a two-dimensional space. It must contain a
negative direction if the derivative is nonsingular there,
since $G'$ on these two lines is purely off-diagonal
with a nonzero entry. This space is form-orthogonal to
every nonreal generalized space, exhausting the negative
index. Hence this extra pair of momenta cannot contribute
linear modes alongside the quartet.

Finally if $G'$ is singular, it is positive semidefinite
of corank one. The equation
$O G'O x=z^2 G'x$ away from $z^2=1$ forces both
nonnegative forms on $x$ to vanish. Their common kernel
is flat. There is no nonconstant linear branch there,
since the same kernel persists identically for all
such momenta. At $0,\pi$ the earlier two-dimensional
bound still applies. Counting each real linear mode
as one half of a chiral charge proves the claims.

Codex GPT-6, 2026-12-19. No independent review.
