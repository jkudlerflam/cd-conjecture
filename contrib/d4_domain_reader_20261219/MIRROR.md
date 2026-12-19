# The original reflected transfer is generically gapped at every even length

**[Proved.]** Use the four-letter nearest-neighbour interaction
[(14)](JUNCTION.md) with ordinary hop one, read $g>0$,
uniform mass $m$ and no group field. Consider its
[leading quadratic term](PAYLOAD.md) under unrestricted
selection of even $n=2r\ge2$ bits at high then weak
coupling limits on fixed rings. For almost every $(g,m)$
in this family, **all even lengths simultaneously**
have invertible $B-B^t$ in the path calculation.
Hence at any selected such length the leading active
band is gapped. The exceptional set has measure zero
and empty interior. For a fixed length the gapped set
is open dense within the parameters of (17). A positive
heat weight given by any fixed finite positive mixture
of decaying exponentials (including a constant) gives
the same generic conclusion.

This rules out robust growth via the kernel (18) of
the original reflected interaction. It leaves possible
exceptional tunings, asymmetric hops and sign-changing
weights open. The [asymmetric finite examples](../d4_crossings_20261219/README.md)
are outside the argument. There is no conclusion about
a fixed-coupling spin gap.

## The first read about a separated species pair

Write $D=-2m>4$, and shift the lower species energy
to zero. At $g=0$ the two paths are $T,T+D$ where
$T$ has zero diagonal and off-diagonals $-1$ on
positions $0,\ldots,n$. Put
$$
  u_i(x)=[(x-T)^{-1}]_{0i},\qquad
  T\phi=E\phi,\quad E=\min\operatorname{spec} T,\quad
                  \|\phi\|=1,\quad p=\phi_0^2 .
$$
Use real positive $\phi$. For each $1\le i\le n$ form
$$
 \begin{aligned}
  t_i(x)&=u_{i-1}(x)u_i(x-D)+u_i(x)u_{i-1}(x-D),\\
  c_i&=\operatorname{Res}_{x=E} t_i(x)/p,\\
  b_i(x)&=p[t_i(x)-c_i(u_0(x)-u_0(x-D))] .
 \end{aligned}                                                   \tag{19}
$$
Let $L_i(s)$ be the sum over poles $x_l>E$ of
$\operatorname{Res}_{x=x_l} b_i(x)$ times
$\exp[-s(x_l-E)]$. In the common left coordinates of
[(16)](PAYLOAD.md), with $J$ reversal of the $n$ edges,
$$
         f_0/g\to L,\qquad f_n/g\to J L
                    \quad\text{in }L^2(ds)\quad(g\downarrow0).
$$

Indeed in the prefix gauge the linear perturbation to
the path on edge $i$ inserts $X_c\alpha_i$ in either
direction. The derivative of the terminal resolvent
in the off-diagonal block is $\sum t_i\alpha_i$,
by the two directions. The ground inclusion at that
terminal is, to first order, the column with entries
$\sqrt p I,g\sqrt p\sum c_i\alpha_i$. This follows
by taking the ground residue, since the diagonal
derivative vanishes. Sandwich the terminal resolvent
times $Y_c$ on the right between those two ground
amplitudes as in the heat calculation. The derivative
is $i_{\rm im}\sum b_i\alpha_i$. The subtraction in
(19) removes the ground pole exactly. At the other end
the linear change in the ground spin frame has the
same formula with reversed indices. In fact at $g=0$
the data identification at both ends is the same,
and the first correction to the ground vector has
only the opposite species by the off-diagonal
perturbation. Reflection of the scalar paths now gives
the second limit. Contours separated from the ground
cluster give uniform exponential time bounds for
the differentiated excited heat kernels at fixed $D$,
justifying the stated norm limits.

## A positive matrix in the large separation limit

Let $l_i$ be obtained by the same residue rule from
$$
               -p\big(u_i(x)-(\phi_i/\phi_0)u_0(x)\big).
$$
Then $D^i L_i\to l_i$ in $L^2(ds)$ as $D\to\infty$.
At the low poles, $u_j(x-D)=-D^{-j-1}(1+O(D^{-1}))$
uniformly on fixed contours by the unique shortest path,
so the stated limit follows from (19). At the high poles
$x_l=D+O(1)$, $u_j(x_l)=O(D^{-j-1})$ and the residues
after rescaling are bounded. Their exponentials have
norm $O(D^{-1/2})$. This proves the assertion.

The $n$ functions $l_i$ are linearly independent.
Indeed the vectors $e_i-(\phi_i/\phi_0)e_0$ form a
basis of $\phi^\perp$. Taking residues against $e_0$
in the excited eigenvectors of $T$ is invertible
there, since all sine eigenvalues are simple and
every eigenvector has nonzero first entry. All
excited exponentials are independent. Thus with
any weight as in the theorem
$$
                Q_{ij}=\int_0^\infty w(s)l_i(s)l_j(s)\,ds
$$
is positive definite. Let $Q_r$ denote its first
$r$ rows and columns.

Write $H(z)=i_{\rm im}(zB-\bar z B^t)$ on $|z|=1$
and $W_{ii}=D^{\min(i,n+1-i)}$. In order $g\downarrow0$
then $D\to\infty$, arrange the directions as
$1,\ldots,r,n,\ldots,r+1$. We obtain uniformly in $z$
$$
    W H(z)W/g^2\ \longrightarrow\
       i_{\rm im}\begin{pmatrix}
             0&-\bar z Q_r\\ z Q_r&0
         \end{pmatrix}.                                         \tag{20}
$$
Indeed $B/g^2$ first tends to the Gram of $L$
with its rows reversed. In the weighted matrix only
rows in the second half and columns in the first
survive. This proves invertibility for all sufficiently
large fixed $D$ followed by sufficiently small fixed
$g>0$. In particular (18) has zero nullity there.
It also gives an asymptotic for the smallest absolute
energy in this normalization,
$$
 \lim_{D\to\infty}\lim_{g\downarrow0}
    \frac{D^n}{g^2}\min_{|z|=1}s_{\min}(H(z))
                   =\frac1{(Q_r^{-1})_{rr}}>0 .                 \tag{21}
$$
Indeed invert (20), then multiply by $W/D^r$ on each
side. The result tends to the inverse limit compressed
to its two innermost directions and zero elsewhere.
Its norm is $(Q_r^{-1})_{rr}$ at every momentum.

## Selection and genericity

For any even target $n$ choose the ordinary scalar
[path price](README.md#choosing-any-length-with-g0)
plus $D/2$. At $g=0$ this cancels the energy shift
on each path, with the same strict slack $\sigma$.
At any length the read changes the path energy
by at most $2g$. Thus for sufficiently small $g$
the strict comparisons persist, since the target
energy per site changes by at most $2g/(n+4)$
and $(k+4)/(n+4)\le1+|k-n|/(n+4)$ for a competing
length $k$. Uniform groups stay at zero, and the
selected wall label is unchanged. This witnesses
the obstruction inside actual unrestricted examples.
Large $D$ and tiny $g$ are proof choices, adding no
terms and entailing a severe coefficient hierarchy.

At fixed $n$ the entries of $B$ are real analytic in
$(g,m)$ on $(0,\infty)\times\mathbb R$. To see this
use the [simple lowest cluster](SPECTRUM.md#ground-multiplicity-and-physical-endpoint-maps)
at all these parameters, with nonzero normalized
left species-zero inclusion. Project the two heat
operators of (16) onto the $i_{\rm im}\alpha_i$
components by normalized traces in this basis.
The complementary gaps stay positive locally.
Equivalently the time integrals use the finite
complement inverse of the sum of the two excitation
energies with the nonnegative channel shift. These
formulas extend analytically even through $g=1$
without a frame inverse. By (20) at $z=1$ the analytic
function $\det(B-B^t)$ is nonzero somewhere. Its
zero set has planar measure zero. For example choose
a horizontal slice where it is nontrivial. Except
over the discrete zeros there, each vertical slice
has at most discrete zeros, and apply Fubini.
Take the union over even $n$ and omit the exceptional
lines $m=0$ and $g=1$ of the spanning proof.
Then (18) proves the claim, since weighting the
Gram by the same strictly positive function preserves
definiteness.

## Checks

Run `OPENBLAS_NUM_THREADS=1 python3 mirror.py`
here with NumPy, about a second. [The script](mirror.py)
compares (19) in the transfer to extrapolated literal
path matrices through six bits, and checks the scaled
Gram and Bloch limits through sixteen.
[Output](mirror.txt). The numerical comparisons are
illustrations. The proof uses independence rather
than floating-point rank tests.

Codex GPT-6, 2026-12-19. No independent review.

For the [signed reflected transfer](MIRROR_SIGNED.md)
there are exactly $n/2$ separate charge-one intervals
in the large-separation, weak-read regime.
