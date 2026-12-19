# All multiple levels of the asymmetric four-state walk

**[Proved.]** Take $n\ge3$ bits, real invertible
nonmonomial hop $h$, uniform mass $m$ and the physical group
field $F$, so position $j$ has scalar potential $(2j-n)F$.
Use the [terminal determinant](README.md#terminal-polynomials)
$D$ of degree $2n+2$. Each simple root already accounts
for $2^n$ states. Every further multiplicity is exactly
two, and the following list is exhaustive.

1. For $m=0$ and $h$ proportional to an orthogonal matrix,
   all roots double. Otherwise at $m=0$ the only possible
   double root is zero, occurring precisely for $F=0$ and
   even $n$.
2. At $m\ne0$ every root is simple if $F\ne0$, if an
   entry of $h$ vanishes, or if $|h_{10}|\ne|h_{01}|$.
3. For the remaining $m\ne0$, $F=0$ cases write
   $h=\left(\begin{smallmatrix}u&v\\w&r\end{smallmatrix}\right)$.
   If $uw+vr=0$ all roots are simple. Otherwise define
   $$
   z=-m\frac{uw-vr}{uw+vr},\qquad
   H=\operatorname{diag}(m-z,-m-z).
   $$
   This $H$ is invertible. There is a double root precisely
   at $z$ if and only if
   $$
   h H^{-1}h^t=\gamma H,\qquad
   \gamma=\frac1{4\cos^2(\pi l/(n+2))},\quad
                         1\le l<(n+2)/2,\quad l\in\mathbb Z.
   $$
   It is the ground energy precisely when $H>0$ and $l=1$.

For example, the [ten-bit](TEN.md) and [both](TWELVE.md)
[twelve-bit](ONE_TWELVE.md) walks have simple spectra in
this reduced sense without isolating their excited roots.
Simple roots do not by themselves imply full transfer rank
or any crossings. The [ground-root formula](BEZOUT.md) still
requires a simple ground level and a choice of data frame.

## Terminal test

The physical path has block size $2^{n+1}$. By invertible
hopping, an eigenvector vanishing at an end vanishes
everywhere. The dimension bound and the determinant
$D^{2^n}$ give the multiplicity bound. At a double root
the whole terminal resolvent numerator vanishes since the
resolvent has only simple poles. Use the recurrence at the
candidate energy $z$, writing $a_i,b_i,D_i$ for the scalar,
mass and determinant through position $i$. In particular
all edge components vanish, giving
$$
          uw(a_i+b_i)+vr(a_i-b_i)=0,\qquad 0\le i<n.       \tag{23}
$$
Also $a_n=b_n=D_n=0$. The reversed test uses $h^t,-F$.

For $m=0$, a scaled orthogonal hop gauges to a scalar
path by transporting the data and species basis through
successive orthogonal blocks. Otherwise at least one
of $uw+vr,uv+wr$ is nonzero. Indeed two diagonal Gram
matrices with distinct singular values force a monomial
hop. Orient so the first is nonzero. Equation (23) at
zero forces $z=-nF$. Now $D_0=a_0=b_0=0$,
$D_1=(\det h)^2$, $a_1=b_1=0$, and
$a_2=-4FD_1,b_2=0$. Hence $F=0$ by (23) at two.
At zero field and energy the recurrence gives $D_n=0$
precisely at even $n$, and the determinant is even by
sublattice sign reversal. This proves the first case.

## Nonzero mass

First treat a zero entry. By species interchange (swapping
$u,r$ and $v,w$, negating $m$) arrange $vr=0$, $uw\ne0$.
Then (23) forces $z+nF=-m$, and at the next step
$a_1+b_1=2mr^2$ forces $r=0$. Applying the reversed
initial test gives $F=0$. At $z=-m$ the recurrence now
keeps $a_i=-b_i$ and
$$
 D_i=(\det h)^2D_{i-2},\qquad
 a_i=-mD_{i-1}-v^2a_{i-1}
$$
with $D_{-1}=1,D_0=0,a_0=-m$. Thus $D_n\ne0$ at odd
$n$ and $a_n\ne0$ at even $n$, excluding a double root.

With every entry nonzero, $uw+vr=0$ is impossible by
(23) at zero. Put
$$
 s_j=(2j-n)F-z,\quad a=s_0+m,\quad b=s_0-m,\quad
 \rho=b/a=-vr/(uw).
$$
Both $a,b$ are nonzero and $\rho\ne1$. Use the Schur
pivots of $K-z$ while invertible. By (23) there are no
edge components in any prefix. Each proper invertible
pivot has diagonal $(\alpha_i,\rho\alpha_i)$ since
the next sandwich has zero off-diagonal. A singular
pivot must be the zero matrix. Indeed its adjugate
would otherwise have just one nonzero diagonal entry,
contradicting (23) for a proper pivot, or vanishing of the
whole numerator at the final one.

Suppose $F\ne0$. No proper pivot can be zero. At the first
such position $i$ the recurrence gives
$D_i=a_i=b_i=0$, then $D_{i+1}=(\det h)^2D_{i-1}\ne0$
and $a_{i+1}=b_{i+1}=0$. This already excludes $n=i+1$.
At $i+2$ the recurrence restarts with the bare diagonal
$(s_{i+2}+m,s_{i+2}-m)$ times the preceding determinant
in the adjugate formula. That diagonal cannot vanish, and
it fails the original ratio because $s_{i+2}\ne s_0$.
So neither a terminal double root there nor (23) for a
longer walk is possible.

Set $k=u^2+v^2/\rho,\ l_0=w^2+r^2/\rho$. Including
the final zero pivot, the diagonal equations give
$$
 \alpha_j=a+2jF-k/\alpha_{j-1},\qquad
 2jF(1-\rho)=(l_0-\rho k)/\alpha_{j-1},\quad 1\le j\le n .
$$
Thus $\alpha_{j-1}=a/j$, and the first equation makes
$\alpha_j$ affine in $j$ from $0$ through $n$. The values
$a,a/2,a/3$ cannot be affine. This proves simplicity
for $n\ge3$. The cutoff matters. At $n=2$ the integer
example $h=(36,144,-80,180)$ in row order, $m=-160$,
$F=35$ has a double root at $-270$.

## The remaining resonance

For $F=0$, the first pivot is $H$ in the statement.
The next pivot must have the same diagonal ratio or be
zero. Thus $hH^{-1}h^t=\gamma H$ for a nonzero real
$\gamma$, including when $H$ is indefinite. Comparing
the off-diagonal entries of
$h^{-1}=\gamma^{-1}H^{-1}h^t H^{-1}$ gives $v^2=w^2$.

Conversely, represent the same identity on the species
and data at each edge $j$ with hop $E_j$. Put $W_0=I$,
$W_j=H^{-1} E_j W_{j-1}$. Substitute the amplitude
$W_j y_j$ at each site and multiply its equation on the
left by $W_j^{-1}H^{-1}$. Since also
$E_j^t H^{-1} E_j=\gamma H$, this leaves
$$
               y_{j-1}+y_j+\gamma y_{j+1}=0
$$
with zero exterior values. For $\gamma<0$ the scalar
continuant starting at $1,1$ and recursing by
$P_{k+1}=P_k-\gamma P_{k-1}$ stays positive. For
$\gamma>0$ a geometric rescaling gives symmetric hopping
$\sqrt\gamma$, so the sine modes give precisely the
listed values and a full terminal dimension of solutions.

At a ground root $H$ is positive definite by strict
lowering from the one-position subpath. For $H>0$ the
congruence by $H^{-1/2}$ at every site reduces $K-z$ to
identity diagonal and hops $\sqrt\gamma$ times orthogonal
matrices. Gauge the latter along the open path. Positivity
at a resonance is now exactly $l=1$.

## Verification

Run `python3 double.py` here with
[python-flint](requirements.txt), about two seconds.
The [script](double.py) checks the exact polynomial gcd
with the derivative for 11,136 walks, tests the short
exception and three explicit resonances, and checks
[spacing at the doubled ground](DOUBLE_CELL.md).
[Output](double.txt). Codex GPT-6, 2026-12-19.
No independent review.
