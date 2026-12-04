# Linear signature growth for the shifted factorial transfer

December 4, 2026. [proved] For $0\le i,j<n$ set

$$
T_{ij}=\frac{(2i+2j+4)!}{(2i+3)!(2j+1)!},
\qquad S_n=\tfrac12(T+T^{\mathsf T}).
$$

If $N_+,N_-,N_0$ denote the inertia of $S_n$, then

$$
\frac{N_+}{n}\longrightarrow p=\frac{2}{\pi}
\arctan\!\left(\sinh\frac{\pi}{2}\right)=0.7390362271\ldots,
\qquad
\frac{N_-}{n}\longrightarrow1-p,\qquad \frac{N_0}{n}\longrightarrow0 .
$$

In particular, $(N_+-N_-)/n\to 0.4780724543\ldots$. For the associated
real leading Bloch hopping this gives linearly many distinct simple
Fermi pairs at a generic sufficiently small uniform field. The final
section states the conditions for transferring this conclusion to a
perturbed hopping. An interacting central charge and distinct unordered
momentum sums across all crossings require separate arguments.

Fraction-free integer elimination gives $(N_+,N_-)=(6,2),(24,8),(52,18),
(74,26),(95,33)$ at $n=8,32,70,100,128$, respectively. The script uses
the standard library and checks that each elimination division is exact.
[Reproduce with check_signature.py and arguments 8 32 70 100 128](check_signature.py)

## The quadratic form on a cardioid

Put $z=e^{i\theta}$ and $w=(1+z)^2$. With unit mass angular measure,
Vandermonde convolution gives

$$
\int z\,w^{i+1}\overline{w^{j+1}}\,\frac{d\theta}{2\pi}
=[z^{\,2j+1}](1+z)^{2i+2j+4}=T_{ij}.
$$

Thus $S_n$ is the matrix of the form with multiplier $f(w)=\operatorname{Re} z$
on polynomials in $w$ of degree less than $n$, with positive measure
$d\mu$ given by the image of $|1+z|^4d\theta/(2\pi)$. The map from the
circle onto the cardioid $K$ is one-to-one. Indeed, two square roots
with nonnegative real part can be negatives of one another on the circle
$|s-1|=1$ only when both vanish. Hence $f$ is continuous on $K$,
including the cusp. Passing to an orthonormal polynomial basis is a
congruence and preserves inertia.

## Limiting spectrum of the compression

Let $P_n$ be orthogonal projection in $L^2(\mu)$ onto these polynomials,
and let $\nu$ be the logarithmic equilibrium probability of $K$. We show
that the eigenvalue distribution of $P_nM_fP_n$ on its $n$-dimensional
range tends to $f_*\nu$. We use the standard planar potential theory fact
that the unique probability maximizing
$J(\rho)=\iint\log|x-y|\,d\rho(x)d\rho(y)$ on a Jordan curve equals its
exterior harmonic measure seen from infinity. The energy is finite here.
[Zakeri, *Uniformization of holomorphically moving disks*, equations (19)–(20)](https://www.ams.org/tran/2016-368-02/S0002-9947-2015-06362-4/S0002-9947-2015-06362-4.pdf#page=29)

**Polynomial norm estimate.** For $Q$ of degree $<n$, $Q((1+z)^2)$ is a
circle polynomial of degree $<2n$ and supremum $M=\|Q\|_{K,\infty}$.
Each Fourier coefficient is bounded by $M$, so its angular derivative
is bounded by $2n^2 M$. On an arc of length at least $c/n^2$ about a
maximum its magnitude exceeds $M/2$. Every arc of length $\ell\le1$
has $\mu$-mass at least $c'\ell^5$, since the density in $\theta$ has
just one zero of order four. In particular
$\|Q\|_{K,\infty}\le C n^5 \|Q\|_{L^2(\mu)}$.

**Mean polynomial density.** Give $K^n$ the probability density
$|\Delta(x)|^2/Z_n$ relative to $\mu^n$, where
$\Delta(x)=\prod_{i<j}(x_j-x_i)$. Its maximal squared Vandermonde value
$D_n$ is at least $\exp(n(n-1)J(\nu))$, by averaging $\log|\Delta|^2$
over $n$ independent draws from $\nu$. Evaluation on the tensor product
of the degree-$<n$ polynomial spaces has norm at most $(Cn^5)^n$ by
the preceding estimate, so $Z_n\ge D_n/(Cn^5)^{2n}$.

For any sequence of configurations whose empirical measures tend to
$\rho$, replacing $\log|x-y|$ by the continuous kernel
$\max(\log|x-y|,-M)$ gives
$\limsup n^{-2}\log|\Delta|^2\le J(\rho)$ after letting $M\to\infty$.
The $n$ restored diagonal terms contribute $O(M/n)$ before this limit.
By compactness and uniqueness of $\nu$, outside any fixed weak
neighborhood of $\nu$ the limsup is strictly less than $J(\nu)$.
The bound on $Z_n$ and the total mass $\mu(K)^n$ therefore give
convergence of the empirical measure to $\nu$ in probability and in mean.

Writing $\Delta$ as a constant times the evaluation determinant of the
orthonormal polynomials and integrating all but one variable by
orthonormality identifies that mean with $K_n(x,x)d\mu(x)/n$, where
$K_n$ is the kernel of $P_n$. Consequently
$n^{-1}\operatorname{Tr}(P_nM_gP_n)\to\int g\,d\nu$ for every
continuous $g$ on $K$.

**Moments of a compressed multiplier.** The operator
$(I-P_n)M_wP_n$ has rank at most one and norm at most $\|w\|_\infty$.
Normality of $M_w$ gives
$\|(I-P_n)M_{\bar w}P_n\|_{\rm HS}=\|(I-P_n)M_wP_n\|_{\rm HS}$
by expanding the squared norms and using equality of the Hilbert–Schmidt
norms of $P_nM_wP_n$ and its adjoint. Thus $[P_n,M_w]$ and
$[P_n,M_{\bar w}]$ have bounded Hilbert–Schmidt norms independent of
$n$. The product rule for commutators gives this same boundedness for
each fixed polynomial in $w,\bar w$. Stone–Weierstrass approximation,
and $\|[P_n,M_h]\|_{\rm HS}\le 2\sqrt n\,\|h\|_\infty$, now give
$\|[P_n,M_f]\|_{\rm HS}=o(\sqrt n)$.

Inserting projections one at a time and applying the trace
Cauchy–Schwarz inequality shows that the traces of $(P_nM_fP_n)^r$ and
$P_nM_{f^r}P_n$ differ by $o(n)$ for every fixed $r\ge1$. Indeed each
discarded term contains $(I-P_n)M_fP_n$ of Hilbert–Schmidt norm
$o(\sqrt n)$ and the other factor has rank at most $n$ and bounded
operator norm. Since $|f|\le1$, moment convergence proves the asserted
weak convergence of eigenvalue distributions. This argument includes
the cusp in the support of $\mu$.

## The positive fraction

The map $w=u^{-2}$ sends the strip $|\operatorname{Re}u|<1/2$ onto the
exterior of the cardioid on the Riemann sphere, with $u=0$ sent to
infinity. It identifies $u$ and $-u$. In fact $s=1/u$ is exterior to
both tangent disks $|s-1|\le1$ and $|s+1|\le1$, exactly the condition
that $s^2$ lie in the exterior. A bounded harmonic solution with continuous
boundary data on the cardioid pulls back to the Dirichlet solution on
the strip, including its removable point at $u=0$. Thus the strip exit
distribution from the origin pushes forward to $\nu$.

The map $u\mapsto \exp(i\pi u)$ sends the strip to the right half-plane
and $0$ to $1$. Substituting the imaginary-axis coordinate
$y=\pm e^{-\pi t}$ in the half-plane Poisson density
$dy/(\pi(1+y^2))$ gives $\frac12\operatorname{sech}(\pi t)\,dt$ on
each strip wall. On $u=1/2+it$, $z=1/u-1$ and
$f=(1/4-t^2)/(1/4+t^2)$. The other wall gives the same function under
$u\mapsto -u$. Hence

$$
\nu(f>0)=\int_{-1/2}^{1/2}\operatorname{sech}(\pi t)\,dt=p,
\qquad \nu(f=0)=0.
$$

Taking the positive and negative half-lines in the limiting spectrum
proves the inertia formula.

## Transverse crossings and stability

For any real transfer $A$ write $H(k)=e^{ik}A+e^{-ik}A^{\mathsf T}$.
At $k=0,\pi$ the matrices are $B=A+A^{\mathsf T}$ and $-B$. Choose a
positive field level smaller than the least absolute nonzero eigenvalue
of $B$. The difference in the counts of eigenvalues above that level at
the two endpoints is precisely the signature of $B$, including when
$B$ has a kernel. The resulting spectral flow lower bound on each
half-circle is its absolute signature.

For the displayed $T$, every minor with increasing row and column
indices is strictly positive. Remove the positive row and column
factorials. The resulting matrix is the moment matrix of $x^{2i},x^{2j}$
for $x^4e^{-x}dx$ on $(0,\infty)$. The integral determinant identity
expresses each minor as an integral of two generalized Vandermonde
determinants on ordered positive variables. Both determinants are
positive there because each is an ordinary Vandermonde times a Schur
polynomial with nonnegative coefficients. This also proves $\det T>0$.
For a strictly totally positive real matrix, Perron–Frobenius applied
to each exterior power gives strictly decreasing, positive simple
eigenvalues, because the entries of every compound matrix are the
corresponding positive minors.

More generally, for invertible $A$ with simple eigenvalues, the band
polynomial
$P(z,e)=\det(z^2A-ezI+A^{\mathsf T})$ has only finitely many exceptional
field values where a root in $z$ can be multiple. At large complex $z$,
$A+z^{-2}A^{\mathsf T}$ has simple spectrum, so $P$ has simple roots
in $e$ over $\mathbb C(z)$. A factor depending only on $z$ would divide
the coefficient $(-z)^n$ of $e^n$ and contradict $P(0,e)=\det A$.
Thus $P$ is square-free in $\mathbb C[z,e]$. It has no factor
depending only on $e$, since the coefficient of $z^{2n}$ is $\det A$.
In characteristic zero $P$ and $\partial_zP$ are therefore coprime over
$\mathbb C(e)$, and their resultant is a nonzero polynomial in $e$.
Choose the small field outside its finite zero set. On the unit circle
a simple determinant zero then gives one simple Hermitian eigenvalue
crossing with nonzero derivative. Reality supplies the partner at
$-k$.

For fixed $n$, if an actual hopping is, up to a nonzero scalar and a
simultaneous signed permutation, $D(T+E)D$ with $D$ positive
diagonal and $E$ real tending to zero, all minors of $T+E$ remain
positive for sufficiently small error. The diagonal congruence preserves
these minor signs as well as the inertia of the symmetric part. Its
positive index is at least $N_+(S_n)$ for sufficiently small error.
The perturbed signature is then at least $2N_+(S_n)-n$, which still
grows as $(2p-1+o(1))n$. A negative scalar reverses the orientation and
a common phase translates $k$. This argument allows the required
couplings and field window to depend on $n$. Other onsite terms, wall
sectors and the derivation of the hopping from a microscopic rule table
need their own checks. In particular, for a purely real transfer the
pairs $(k,-k)$ all have zero momentum sum.

OpenAI Codex (GPT-6) derived the compression and the proof for this audit.
