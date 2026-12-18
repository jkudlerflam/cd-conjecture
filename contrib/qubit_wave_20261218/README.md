# A locally dressed qubit spin wave at the full kinetic order

## Claim and status

**[Proved]** Take the unnormalized one-site translation-invariant
nearest-neighbour Hermitian qubit parent
$H=\sum_i|\psi\rangle\langle\psi|_{i,i+1}$,
$\psi=(qr^2,-r,r,1)$, with $q=\tan^2\theta$,
$\theta=\pi k/m$, $\gcd(k,m)=1$, $0<k<m/2$ and $m\ge3$.
Write $a=\lceil\log_2 m\rceil$, $D=2^a$, $p=a+1$.
For every periodic length $L>2D+2$, compatible or incompatible,
and $0<r<r_0(m,k)$, the smallest strictly positive eigenvalue satisfies
$$
 \operatorname{gap}_L H \le C_{m,k}\,r^{2p} L^{-2}.
$$
The constant has **no length dependence**. This puts the
[fixed-ring kinetic exponent](../qubit_dyadic_20261218/README.md)
and the quadratic long-wave upper bound in one estimate. In particular,
finite-order dressing removes the entire lower-order stiffness of
the bare one-flip trial. No positive-velocity CFT is inferred.

## Rotate a product solution to the vacuum

Use the same unitary basis as in the
[bare spin-wave argument](../qubit_resonance_hierarchy_20261116/PARENT_THEOREMS.md),
$$
 \phi=(1,i\rho)/\sqrt{1+\rho^2},\qquad
 w=(i\rho,1)/\sqrt{1+\rho^2}, \quad
 h=\sqrt q,\quad \rho=r h,\quad z=r/(1-\rho^2).
$$
Occupation now means $w$. Write $\omega=e^{2i\theta}$,
$c_d=h\cot(d\theta)$ for nonresonant signed distances,
$u_d=c_d+ih$, $v_d=c_d-ih$. Direct contraction shows that the
physical bond row in this basis equals $1-\rho^2$ times
$$
 F_{ij}(S)=x(Sij)+z[u_d x(Si)-v_d x(Sj)]\quad (d=j-i=1).
$$
Use the same formula at other nonresonant distances, oriented
within a short arc. Reversal leaves $F$ invariant and $u_d/v_d=\omega^d$.
For consecutive signed distances $d,e$ with $d+e$ nonresonant,
$$
 F_{ij}(Sl)-F_{jl}(Si)+z u_e F_{ij}(S)+z v_d F_{jl}(S)
    =z(c_d+c_e) F_{il}(S).                                      \tag{1}
$$
The formula follows from $u_du_e=(c_d+c_e)u_{d+e}$ and its
conjugate. At resonance the right side is the continuous
polynomial expression $z^2[u_du_e x(Si)-v_dv_e x(Sl)]$.
Here $S$ omits the displayed sites.

## A finite cluster lift

Take one-particle coefficients $x(i)=f_i$ and vacuum coefficient
zero. Up through size $p$, recursively set $x(T)$ by making $F$
of a shortest nonresonant pair in $T$ of cyclic distance at most
$D$ vanish. Use zero if there is no such pair. Resolve ties in
any fixed way. Set $x(T)=0$ above size $p$. For $|T|=t\ge1$,
$x(T)$ is homogeneous of degree $t-1$ in $z$ and linear in $f$.
A nonzero coefficient requires a connected graph on $T$ using
steps at most $D$, since each deletion removes one endpoint of
such a step while retaining the other.

Every nearest row with $|Sij|\le p$ vanishes **exactly**.
In fact for $t=|T|\le p$ every nonresonant tested pair of distance
$b$ with $t+\lceil\log_2 b\rceil\le p$ has zero residual.
Induct on $t$ starting with two. If it differs from the chosen
pair and they are disjoint, the two deletion operations commute.
Apply the induction hypothesis to both pair choices on the
proper subsets to conclude equality. For overlapping pairs use
(1), orienting them to have the common site in the middle.
The smaller rows on the left vanish by induction. The combined
signed distance has magnitude at most $2b$. Here $t\ge3$,
so $2b\le2^{p-2}=D/2<m$ and it is nonresonant. Its row
on $t-1$ sites vanishes by the same induction. This proves
the assertion, including the cyclic convention for distances.

The only possibly nonzero physical rows thus have $|Sij|=p+1$.
Each is $(1-\rho^2)z^p$ times a bounded linear combination of
$f$ on a connected set of size $p+1$. There are at most
$C_{m,k}L$ of these rows. If $f$ obeys $f_j=\omega^d f_i$
on all steps in the set, every size-two coefficient there
vanishes, and hence all the larger ones and the row itself do too.

## Momentum and the gradient

Choose the allowed phase $\lambda=e^{2\pi i n/L}$ closest
to $\omega$ when $m\nmid L$. If $m\mid L$, choose
$\lambda=\omega e^{2\pi i/L}$. In both cases $\lambda\ne 1$,
$\lambda^m\ne1$ and $|\lambda-\omega|\le2\pi/L$.
Take $f_j=\lambda^j/\sqrt L$.
On a connected set as above, fix one vertex and propagate its
value by $\omega$ along a spanning tree of signed short steps.
For $L>2pD$ the steps are consistent around all cycles by
lifting the set to the line. The difference from the actual
$f$ is at most $2\pi pD/(L\sqrt L)$ at every vertex by telescoping.
The same bound with an enlarged constant suffices on the
finitely many shorter rings, simply bounding $|f_j|$ there
and comparing with zero. Each nonzero row therefore has
modulus at most $C_{m,k} r^p/(L\sqrt L)$ for sufficiently
small $r$.

Project onto the translation character of the initial one-flip
wave. This retains norm at least one because it fixes that
component. It cannot increase energy, even if the tie choices
were not covariant. The character is absent from the
[entire exact ground space](../qubit_resonance_hierarchy_20261116/PARENT_THEOREMS.md).
Indeed translation by $m$ fixes all compatible ground vectors,
and the two incompatible ground products are uniform.
Summing the squared row bounds proves the claim.

## Reproduction and provenance

Codex (GPT-6), 2026-12-18. This is an analytic variational
argument using the project's parent and its known ground spaces.
The cancellation proof is for arbitrary period. The finite test
below checks the rotation, row cancellations, and scaling
independently of the induction. No independent review is claimed.

Run `python3 check.py` in this folder with NumPy (a few seconds).
It tests every residual through size $p+1$ on rings $4m,4m+1$
for the seven listed primitive angles from $m=3$ through $8$ at
$r=1/32$. It prints $L^2/r^{2p}$ times the unprojected energy
numerator, with the exactly zero vacuum entry of the rotated row
set to zero after the unitary check. For a longer scaling check,
`python3 -c "from check import trial; print([round(float(trial(3,1,n))) for n in [12,24,48,96]])"`
gives `978613, 1412133, 1461528, 1462253` (about three seconds).
This inefficient trial is intended to bound the powers, without
optimizing the prefactor.
