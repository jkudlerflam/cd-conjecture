# A momentum moment for the physical staggered bonds

**[Proved.]** For the qubit line of [(177)](SQUARED_LOG.md)
let $p=|g|\to0$, $\lambda=\log(1/p)$ and
$\tau=h/(p^2\lambda)$ vary in a fixed compact set.
In an invariant thermodynamic ground state write
$\nu$ for the structure measure of the physical
$B_j=Y_j X_{j+1}$, $v=|q-\pi|$ on $[0,2\pi]$,
$W(a)=\nu(v\le a)$ and
$w_*=\pi(\tau\langle B_0\rangle-E(\tau))$.
Set $m=p^{7/8}$. Then
$$
   |W(m/2)-w_*|\le C/\lambda^2,\qquad
   \int_{v\le m/2}\min(1,v^2/p^2)\,d\nu\le C/\lambda .          \tag{182}
$$
The first bound follows from (18) and (160)
with the improved error (167), (180), so the
same bound holds with $m/3$ in place of $m/2$.
We prove the second bound by a row normalization
and a commuting approximation to the low square.

## The square at a growing cutoff

Use the finite-ring restriction of the state
with length $n$ tending to infinity first at
fixed $p$, as in (43). All estimates normalized
by $n$ below allow errors vanishing in this limit.
Use $P$ for the real low one-particle projection
of the active species on the two arcs of radius
$m$ at zero and $\pi$. Use $T,V$ of
[(46)](SECOND.md#the-low-part-with-no-perturbative-expansion),
and as in (50) take dimensionless matrices
$$
 X=P(T/p+\operatorname{sgn}(g)V)P,\qquad
 K(k)=\frac2p\sqrt{\sin^2 k+p^2 w_*\cos^2 k}
$$
on $P$, extended by zero with inverses on the
range only. The state can be purified to a vector
$\psi$ and $y\psi$ denotes the column of active
Majoranas acting on it. Then
$$
        \|K^{-1/2}(X+K)y\psi\|^2\le Cpn/\lambda .              \tag{183}
$$
Indeed take $x=\lambda/8$ in (157), so $p e^x=m$.
The proof retained the low square with
$\rho=\sqrt{w_*}$, discarding precisely $p/4$ times
the left side in the total energy as in [(50)](SCALE.md).
All normalized errors in (157) are now $O(1/\lambda)$
by (159), (167), (180), including the trial bound.
Retain this positive term and compare to the trial,
dropping the nonnegative deficit. This proves (183).

Set $A=K^{-1}(X+K)$. Its operator norm is bounded
since $\|K^{-1}\|\le C$, $\|K^{-1}T_P/p\|\le1$
and $\|V\|\le2$. Its squared vector bound as in
(183) remains $Cpn/\lambda$.

## A commuting approximation after compression

For $s$ an even integer of order $m^{-1/2}$ take
the ring length divisible by $4s$. On disjoint
blocks $I$ of $s$ sites put
$$
      D_I=s^{-1}\sum_{j\in I,\ j+1\in I}(-1)^j B_j,\qquad
      B'_j=(-1)^j D_I\quad(j\in I).
$$
All $D_I$ commute with one another and the active
fields, including in the presence of a seam.
Use primes for matrices built with these replacements,
keeping $K$ fixed. We claim
$$
              \|P(V-V')P\|\le C(sm+1/s)\le C'\sqrt m .         \tag{184}
$$
The norm acts on position tensored with the
physical Hilbert space.

To see this let $S$ be the forward one-site shift
with seam sign and $B$ the diagonal operator of
the $B_j$. Then $V=-i(BS-S^\dagger B)$ with the
shift orientation of $T$. On each arc $S$ is
within $Cm$ of its value $+1$ or $-1$ at the
centre. Thus the same-arc compressions of $V,V'$
are $O(m)$, and the cross term reduces to the
cross compression of $B-B'$ at bounded cost.
Multiplication by $(-1)^j$ sends the $\pi$ arc
to the zero arc. It remains to bound the zero-arc
compression of the diagonal $(-1)^j(B_j-B'_j)$.

Let $Q$ project to position vectors constant on
each block. For the zero-arc projection $P_0$,
$\|(I-Q)P_0\|\le Csm$, by telescoping differences
within a block and $\|(S-I)P_0\|\le Cm$.
Inserting $Q$ on both sides of the diagonal
therefore costs $O(sm)$. The block average of
the diagonal has norm at most $1/s$ since just
the final bond was omitted. This proves (184)
without commuting any overlapping bonds.

We have $\|A-A'\|\le C\sqrt m$ on the compressed
space, and $\|P y\psi\|^2=\operatorname{tr}P\le Cmn$
by the reality of $P$ and the CAR. Hence
$$
             \|A' y\psi\|^2\le C(p/\lambda+m^2)n .             \tag{185}
$$

## The scalar matrix inequality

On each joint spectral subspace of the $D_I$ the
entries of $A'$ are scalars. Write $a_i=(A'y)_i$
and
$$
 C'=K^{-1} X'-X'K^{-1},\qquad
                 A'(A')^t=P-K^{-1}(X')^2 K^{-1}+C' .
$$
The first two terms are real symmetric, and $C'$
is imaginary symmetric because $X'$ is imaginary
antisymmetric and $K$ real symmetric. On a unit
vector in this subspace,
$$
  \operatorname{tr}(C'^\dagger C')
       =\operatorname{Re}\sum_{ij}(C'^\dagger)_{ij}
                                           \langle a_i a_j\rangle.
$$
This follows by symmetrizing with the CAR. By
Cauchy–Schwarz the right side is at most
$$
      \sqrt{2}\|A'\|\,
       \sqrt{\operatorname{tr}(C'^\dagger C')}\,
       \left(\sum_i\|a_i\psi\|^2\right)^{1/2}.
$$
Indeed for each column of $C'^\dagger$ the
corresponding combination of adjoints $a_i^\dagger$
has operator norm bounded by $\sqrt2\|A'\|$ times
the Euclidean column norm. This bound uses a
Hilbert–Schmidt factor that also occurs on the
left. Square after cancelling that factor and
average the resulting inequality over the joint
spectral subspaces, which are invariant under
the $y_i$. Equation (185) gives
$\langle\operatorname{tr} C'^\dagger C'\rangle
\le C(p/\lambda+m^2)n$.

Now restore $C=K^{-1}X-XK^{-1}$. The squared
trace cost of the difference is at most $C m^2 n$
by (184) and the rank of $P$, using the operator
norm on the tensor product. Since $m^2=o(p/\lambda)$,
we obtain
$$
          \langle\operatorname{tr} C^\dagger C\rangle
                                      \le C_0pn/\lambda .       \tag{186}
$$

## The displacement test

In the Fourier grid the left side is
$$
    \sum_{k,l\in P}|K(k)^{-1}-K(l)^{-1}|^2
                            |e^{ik}-e^{-il}|^2 w(l-k),
$$
in the notation of (51). For $l-k=\pi+u$ with
$|u|\le m/2$ use $p\le |k|\le2p$ on the same side
of zero as $u$. There are at least $cpn$ choices
and both momenta are retained. The bond factor
is bounded below. For $|u|\le p$, differentiation
of the reciprocal at scaled distances in $[1,3]$
bounds the reciprocal difference below by $c|u|/p$,
uniformly for small $p$ and the permitted $w_*$.
For larger $|u|$ use monotonicity up to distance
$m$ to keep a positive constant. This proves the
moment bound on the grid. For the thermodynamic
limit one can use the same estimate up to $2m/3$
and a continuous taper equal to one on $v\le m/2$.
Equation (43) gives (182), without endpoint assumptions.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
Run `python3 moment.py` with NumPy in this directory
for [matrix checks](moment.py) of the scalar inequality
and staggered block compression. The latter tests the
projection identity with noncommuting input matrices.
[Output](moment.txt), under a second locally.
