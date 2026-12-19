# Joint gap law on intervals and closing rings

**[Proved]** For the [physical parents](README.md), on open
intervals and on rings with $m\mid L$,
$$
           c\,r^{2p}/L^2\le\operatorname{gap} H
                             \le C\,r^{2p}/L^2.                  \tag{1}
$$
The constants depend only on $m,k$, for all sufficiently large
$L$ and sufficiently small $r>0$, without a condition on $Lr^2$.

## Reduction to a weighted boson estimate

Use [the weighted comparison](README.md). Multiply occupation
amplitudes by the phases $x_T=(\prod_{j\in T}u^j)x'_T$.
This commutes with within-class symmetrization. On sites in
classes $i,j$ the contracted amplitude, up to phase, now reads
$$
         \alpha(x'_{Si}-x'_{Sj})+(u^i-u^j)x'_{Sij}.
$$
Here the subscripts denote the two particular sites. Within
each symmetric class introduce bosonic annihilators $a_i,b_i$
for empty and occupied, of fixed total boson count $N_i$ equal
to the class size. Put $\rho=|\alpha|$, $d_i=-u^i$ and use
$$
        F_i=\alpha a_i+d_i b_i,\qquad
        D_{ij}= F_i b_j-F_j b_i \quad(i<j).
$$
Up to sign this gives the displayed contraction when divided
by $\sqrt{N_iN_j}$, by the normalized occupation basis. The
$N_iN_j$ choices of sites cancel the squared normalization.
Thus for $D$ the column of these minors and
$A=1+\rho^2 L+\sum b_i^*b_i$, the distinct-class row sum
for one orientation equals $\|A^{-1/2}D x'\|^2$ on that
subspace. Write $\lambda=\rho^2 L$.

The common zero space of the within-class differences and
the interclass rows is the physical kernel, of dimension $L+1$.
Indeed the nearest rows are present and the forward inclusion
follows from the arc identity. Equivalently see the
[transformed symmetric kernel](../qubit_elliptic_20261219/README.md)
with parameters $u^i/\alpha$. This representation uses
$\alpha\ne0$. All estimates below are uniform down to that
excluded endpoint.

We show
$$
          \|A^{-1/2}Dx\|^2\ge c\,\operatorname{dist}
                              (x,\ker D)^2 .                    \tag{2}
$$
Take $x$ here in the symmetric class space. For large $\lambda$
this is [the weighted derivative estimate](LARGE.md).
The proof for every fixed bounded range of $\lambda$ follows.
The two arguments have overlapping domains.

## Bounded $\lambda$ by elimination in occupation coordinates

Fix $0<\lambda\le K$. Call a normalized occupation vector
$|s\rangle$, $s=(s_1,\dots,s_m)$, mixed when it has at least two
nonempty classes. Write $l=\sum s_i$. Choose deterministically
the two largest occupations $s_i,s_j$ on a mixed vector.
In the $ij$ component of the output space of $D$, use the
normalized vector with occupations $s-e_i-e_j$; the class sizes
there are reduced by one in each of those two classes.
Its image under $D^*$ contains $|s\rangle$ with coefficient
of magnitude $|d_i-d_j|\sqrt{s_i s_j}$. The other two
components can only be $|s-e_i\rangle$, $|s-e_j\rangle$.
After division by the first coefficient the coefficient
of $|s-e_h\rangle$ has modulus at most $C_m\sqrt{K/s_h}$
for $h=i,j$, since the corresponding empty-site creation
factor is at most $\sqrt L$. Here $C_m$ may include the
reciprocal separation of the fixed $d_i$.

Consequently as an identity of maps on input vectors
$$
                    I=D^* B+U+P_{\rm pure},
$$
where $P_{\rm pure}$ selects the vacuum and the single-class
occupations, $U$ lowers $l$ as above on mixed vectors and
vanishes otherwise, and $B$ makes the divided choice of output
vector. Different choices of $s$ produce distinct output labels
including the pair. Therefore $\|A^{1/2}B\|\le C_{m,K}$ from
$s_i s_j\ge l/m$ and $A=1+\lambda+l-2$ on those labels.

The series of $\|U^q\|$ is bounded independently of $L$.
For a path of $q$ deletions with $q_h$ from class $h$, the
modulus is at most
$$
        (C_m\sqrt K)^q\Big/\sqrt{\prod_h q_h!}
                  \le (C_m\sqrt{Km})^q/\sqrt{q!}.
$$
This follows by multiplying the successive remaining counts
and using the multinomial bound. The number of forward or
reverse paths per endpoint is at most $m^q$, so the absolute
row and column norm estimate is summable in $q$.

All $U$ paths terminate. The identity iterated to termination
expresses each vector as $D^*y$ plus a pure remainder, with
$\|A^{1/2}y\|\le C_{m,K}\|x\|$. The pure span has dimension
$1+\sum_i N_i=L+1$, exactly the codimension of the range of
$D^*$. Hence it is a direct complement by the spanning result.
For $x\perp\ker D$ the pure remainder must vanish. Taking
the inner product with $x$ and using the reciprocal weights
proves (2).

## Transfer to the microscopic gap

Apply (2) to the within-class projection in [the comparison](README.md).
For a state orthogonal to the kernel this projection remains
orthogonal, and its discarded norm is controlled separately
there. This proves the lower bound of (1).

The [dressed spin wave](../qubit_wave_20261218/README.md)
gives the upper bound on compatible rings. On intervals use
its same connected-set recursion without wrapping and with
singles $f_j=u^j e^{2\pi i j/L}/\sqrt L$. The short-row
cancellations require only pairs inside the interval.
The remaining size-$p+1$ rows have amplitudes bounded by
$C r^p/(L\sqrt L)$ because on each connected set the singles
differ from a constant times $u^j$ by $O(1/(L\sqrt L))$.
There are $O(L)$ such rows. In each residue the sum of the
unscaled phases $e^{2\pi i j/L}$ is $O_m(1)$ by the geometric
sum since $m N_i=L+O_m(1)$. Thus the single-occupation part
outside within-class symmetry has norm $1-o(1)$. Removing the
ground projection preserves at least this norm as well as the
energy, proving the upper bound.

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.

Run `python3 classes.py` here with NumPy (about one second).
[The finite test](classes.py) constructs the weighted contraction
from normalized occupation changes for four class-size lists,
three to six classes and five coupling magnitudes including
the limiting zero matrix parameter. All twenty predicted kernel
dimensions agree and the smallest positive weighted gap is
above 0.36. These numbers do not set the asymptotic constants.
