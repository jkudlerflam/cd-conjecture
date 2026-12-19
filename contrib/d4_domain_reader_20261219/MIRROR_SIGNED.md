# Exactly half as many gapless windows as bits in the signed reflected walk

**[Proved, leading free band.]** For every even $n=2r\ge2$
and every fixed wall gap $b>0$ there is a physical
$d=4$ nearest-neighbour family with **exactly $r$ disjoint
open intervals** of the signed weight $\eta\ge0$ giving
linear crossings. The leading free Virasoro charges in
each interval are $c_L=c_R=1$. These are different
intervals of one control. The number of simultaneous
modes stays bounded.

Take [the signed wall](../d4_crossings_20261219/SIGNED.md)
with [early spectator splitting](../d4_crossings_20261219/EARLY.md),
ordinary hop one, symmetric read $g>0$, no group
field and mass $m=-D/2$. The wall gap called $g$ in
that construction is $b$ here. Use its source ratio
$\sqrt{-\eta\det D_p/\det D_q}$ and spectator
coefficient one. Take the [price of the reflected
gap proof](MIRROR.md#selection-and-genericity). For
each sufficiently large $D$ and then every sufficiently
small fixed $g>0$ the claim holds. As there, use
$L=(n+4)J$, $J\ge3$, take the high limit followed
by the weak limit at fixed size and study the infinite
chain of the first active coefficient. The comparison
uses all sectors. These changes add no terms to the
signed bond. They retain its large microscopic
hierarchy, require a large species separation and
small read and involve intervals narrowing as $1/D$
at fixed $n$. The result leaves fixed-coupling
conformality open.

Off the closed intervals the active band is gapped.
Each endpoint has a quadratic touching at $\pi/2$
and its half-period partner. In the interior there
are four simple zeros with equal absolute velocities,
apart from one value per interval at which they form
two double zeros at $0,\pi$ with nonzero linear slopes.
The two slopes at each of these double zeros have
the same sign.

## A strictly oriented family of functions

Use $l_i$ of [the large separation limit](MIRROR.md#a-positive-matrix-in-the-large-separation-limit)
and define
$$
 Q(\eta)_{ij}=\int_0^\infty(1-\eta e^{-bs})l_i(s)l_j(s)\,ds.
$$
Write $Q_r$ for the first $r$ rows and columns.
Its determinant has $r$ distinct real roots
$\eta_j>1$. Take a real kernel vector $v$ at any
one of them, normalized by $v^t(-Q'_r)v=1$. Then
$$
       v_r\ne0,\qquad a_j=v_r\sum_{i=1}^r
                    Q(\eta_j)_{r+1,i}v_i>0 .                    \tag{22}
$$

Indeed, with $x_l$ the increasing excited eigenvalues
of $T$ and $\phi^{(l)}$ their eigenvectors, write
$\phi^{(l)}_i/\phi^{(l)}_0=P_i(x_l)$.
The scalar recurrence gives $P_i$ of degree $i$
and leading coefficient $(-1)^i$. Thus the $l_i$
are sums of exponentials $e^{-s(x_l-E)}$ with
common positive weights $p(x_l-E)|\phi^{(l)}_0|^2$
and polynomial factors
$-(P_i(x_l)-P_i(E))/(x_l-E)$ of degree $i-1$ and
leading coefficient $(-1)^{i-1}$.
For each first $j$ functions the evaluation determinant
at $j$ increasing distinct times is strictly positive.
In the Cauchy–Binet expansion the polynomial and
exponential minors both have sign $(-1)^{j(j-1)/2}$.
For the latter, divide a linear combination by one
of its exponentials and differentiate to prove the
zero bound by Rolle induction, then take coalescing
ordered times for the sign by the Vandermonde
determinant of the negative rates.

Both unweighted and $e^{-bs}$ Grams are positive
definite and their difference is positive definite.
This gives $r$ roots above one with multiplicity.
At a root put $f=\sum_{i\le r}v_i l_i$. Then
$(1-\eta_j e^{-bs})f$ is orthogonal to the first
$r$ functions, so has at least $r$ interior sign
changes. In fact if it had $h<r$, use the determinant
on the first $h+1$ functions with the $h$ change
points followed by the variable time as rows.
It alternates signs precisely there, contradicting
orthogonality. The evaluation determinant bounds
the number of distinct zeros of $f$ by $r-1$.
Consequently $f$ has exactly $r-1$ sign changes,
all distinct from the weight zero, and $v_r\ne0$.
A repeated eigenvalue would allow $v_r=0$, proving
simplicity. The same determinant construction at
the $r-1$ changes makes the final sign of $f$ the
sign of $v_r$, since its last coefficient is positive
in the determinant normalization. Use all $r$ changes
in a test with last coefficient one on $l_{r+1}$.
The pairing with the weighted $f$ has sign $v_r$,
and only the last coefficient contributes. This
proves (22).

## Widths and the entire real crossing test

Use the rescaled matrix in (20), first at $g=0$ in
the limiting sense after division by $g^2$. Set
$\delta=D^{-1}$ and let $M$ be the weighted Gram of
$D^i L_i$ from (19) in the original edge order.
This matrix is affine in $\eta$, with both coefficients
converging to those of $Q$. Its first $r$ by $r$ block
$M_r$ has simple determinant roots $c_j(D)\to\eta_j$.
For each $j$ the endpoints of the gapless interval
at vanishing read are
$$
                 c_j(D)\ \pm\ 2a_j/D+o(D^{-1}) .               \tag{23}
$$
The double-zero weight is $c_j(D)+o(D^{-1})$.
All three values vary continuously for sufficiently
small positive read at each such $D$.

To see this, in the paired order of (20) the rescaled
transfer before forming the Bloch matrix has blocks
$$
     \begin{pmatrix}
        \delta e_r u^t+O(\delta^2)&O(\delta^2)\\
        M_r&\delta u e_r^t+O(\delta^2)
     \end{pmatrix},\qquad u_i=M_{r+1,i}.
$$
This follows directly from reversal and the diagonal
powers $D^{\min(i,n+1-i)}$. On a reversed index $i$
of the second half, $1\le i\le r$ in paired order,
the left profile is scaled down by $D^{2i-1-n}$.
Only $i=r$ contributes through first order.

At $\eta=c_j(D)+\delta t$, for bounded $t$, use
the null vector of $M_r(c_j(D))$ in both halves,
normalized by $-M'_r$ and tending to $v$. Complete
each to a converging real basis with invertible
complement. At $z=e^{ik}$ eliminate the complement
in the rescaled Bloch matrix at energy zero. The
Schur correction is $O(\delta^2)$ uniformly in
momentum since the off-block is $O(\delta)$ and
the complement is uniformly invertible. The surviving
two by two matrix, divided by $\delta$, converges to
$$
        \begin{pmatrix}
         -2a_j\sin k & i_{\rm im}\bar z\,t\\
         -i_{\rm im} z\,t & -2a_j\sin k
        \end{pmatrix}.
$$
Thus after dividing the determinant by $\delta^2$
and a nonzero constant of sign $(-1)^{r-1}$ from
the complement and the basis, the limit is
$$
             4a_j^2 x-t^2,\qquad x=\sin^2 k.
$$
The convergence includes both first derivatives
in $x,t$. Indeed the determinant is a polynomial
of bounded degree in both variables. Even order
and transposition remove odd powers of the sine
and cosine, and interpolation at a fixed grid
gives coefficient convergence. Congruence and
rescaling do not change zeros or nullities.

No zeros can be missed beyond a large fixed range
of $t$ around these centers. Divide the original
transfer by $1+\eta$ to compactify the parameter
interval. The block with only $M_r/(1+\eta)$ in
the lower left yields a Bloch matrix with least
singular value bounded below by a constant times
the distance to its nearest threshold in coordinate
$\eta/(1+\eta)$. Indeed the positive pencil has
simple separated roots and a uniformly definite
coefficient at infinity. The other blocks are
$O(\delta)$ in this normalization. This excludes
all but $O(\delta)$ neighbourhoods, including all
sufficiently large weights. Fix windows wide enough
for this argument. At sufficiently large fixed $D$
all strict exclusions, derivative bounds and simple
endpoint zeros in the parameter persist for $g>0$
sufficiently small by continuity of the rescaled
transfer as in (19).

Inside each such window the normalized determinant
is strictly increasing in $x$. At $x=0$ its sign
is nonpositive, being minus a positive multiple
of a squared real Pfaffian. Its Pfaffian has one
simple root in $t$, since after a constant rescaling
and choice of sign it converges to $t$ by the same
block calculation at $z=1$ (or by polynomial
convergence of the squares). At $x=1$ the determinant
has two simple zeros in $t$ near $\pm2a_j$, and is
positive between them. This proves (23) and the
claimed crossings, including uniqueness of $x$
at every admissible weight.

At the Pfaffian root the nullity at $k=0$ is two
by simplicity of that root. The determinant vanishes
quadratically in momentum with nonzero coefficient,
so both branches there are linear. Their slopes
have the same sign because the complementary
eigenvalues occur in opposite pairs at zero and
the normalized determinant increases with $x$.
At either interval endpoint the kernel at $x=1$
is simple by the nonzero weight derivative, giving
quadratic momentum dependence. Elsewhere inside
the intervals the simple roots give two slopes
of each sign by $H(-k)=-\overline{H(k)}$ and
$H(k+\pi)=-H(k)$, with equal absolute velocities.
These symmetries also give the slope partners at
the double zeros. The leading count follows by the
[Majorana convention](PAYLOAD.md#crossing-criterion).

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 mirror_signed.py`
with NumPy and SciPy here, about one second.
[The check](mirror_signed.py) compares both endpoint
and Pfaffian thresholds on the derivative matrices
through eight bits with (22),(23). At $g=0$ after
rescaling, the endpoint pencils use the sums and
differences of reflected profile pairs, and the
Pfaffian uses the mixed block of those pairs, as
in (18). [Output](mirror_signed.txt). These are
illustrations of the analytic limits.

Codex GPT-6, 2026-12-19. No independent review.

The [uniform wall-gap proof](ALL_GAPS.md) permits the read
to be chosen before an arbitrary positive wall gap.
