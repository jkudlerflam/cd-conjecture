# Uniform bounds at and above the half-line threshold

November 29, 2026. **[Proved]** Take the real seven-state path pair
with hop $w>0$, mass $a\ge 2w$, and the [exact Gram matrix](README.md).
The finite seeds use $w=1,a=2$. The estimates hold uniformly in the
number $n$ of active flavours. The choice of chemical potential and
the other five physical background controls is unrestricted. All
energies refer to the normalized leading symbol.

For $n\ge2$, put $m=\lceil n/2\rceil$. A cell-nearest-neighbour
quadratic symbol with at most two isolated zeros lies within distance

$$
 \frac{8n}{\pi w^3[4(m+2)^2-1]}+\varepsilon
$$

in uniform operator norm, for every $\varepsilon>0$. The comparison
symbol belongs to the space of quadratic perturbations of the logical
cell. The comparison changes the transfer entries. Its membership in
the microscopic six-control family is open. A separate bound uses an
actual physical control. At fixed other coefficients any interval over
which the scalar field $\mu$ gives at least $2p$ transverse zero-energy
crossings throughout has length at most

$$
 \frac{4-\pi}{p\,w^3}.
$$

These restrictions allow arbitrarily many small pockets at a tuned
sequence of physical coefficients. The number of modes at a point,
their separation and the interacting infrared theory are separate
questions.

## The half-line estimate

Write $K(t)=\exp(wtA)$ and $g_r=K_{0r}*K_{r0}$ as in the Gram proof.
The power series for each kernel counts positive-weight walks. Every
finite-path walk also occurs on the half-line $0,1,\ldots$. Therefore
$0\le g_r(t)\le g^\infty_r(t)$, and positivity reduces the upper
bound to $a=2w$ on the half-line.

For $\Re z>2w$, choose $\kappa$ with $\Re\kappa>0$ and
$2w\cosh\kappa=z$. The decaying solution of the half-line
resolvent recurrence is

$$
 (zI-wA_\infty)^{-1}_{r0}=w^{-1}e^{-(r+1)\kappa}.
$$

Indeed it solves $zv_0-wv_1=1$ and
$zv_r-wv_{r-1}-wv_{r+1}=0$ for $r>0$. Squaring gives
the Laplace transform of $g^\infty_r$. The nonnegative function
$f_r(t)=e^{-2wt}g^\infty_r(t)$ has integral $w^{-2}$ by
monotone convergence as $z\downarrow2w$. Its Fourier transform
is the continuous boundary value

$$
 \widehat f_r(\omega)
   =w^{-2}e^{-2(r+1)\kappa(2w+i\omega)}.
$$

Let $u=\Re\kappa$ and $v=|\Im\kappa|$. Then
$\cos v=\operatorname{sech}u$, $\sin v=\tanh u$, and

$$
 \frac{|\omega|}{2w}=y(u)=\cosh u-\operatorname{sech}u,\qquad
 y'(u)=\sinh u(1+\operatorname{sech}^2u)\le2\sinh u .
$$

In particular $\widehat f_r$ is integrable, since $r+1\ge1$.
Fourier inversion bounds $f_r$ on the half-line, so $f_r$ also lies
in $L^2$. Parseval, absolute values and
$\int_0^\infty e^{-b u}\sinh u\,du=1/(b^2-1)$ for $b>1$ imply

$$
 \begin{split}
 0<G_{rs}(a)
 &\le \int_0^\infty f_r(t)f_s(t)\,dt\\
 &\le\frac{2}{\pi w^3}\int_0^\infty
       e^{-2(r+s+2)u}y'(u)\,du\\
 &\le \frac{4}{\pi w^3[4(r+s+2)^2-1]} .
 \end{split}
$$

This comparison includes any $n$-dependent masses $a_n\ge2w$.
Below the half-line threshold the finite pair resolvent can still be
positive. The pole estimates in [POLE_AND_MINORS.md](POLE_AND_MINORS.md)
treat that different regime at fixed $n$.

## The physical flavour cut

The active transfer is $T_{ij}=-G_{n-i,j}$ on $0\le i,j<n$.
Let $T_{\rm c}$ retain only entries from $j<m$ to $i\ge m$.
Every omitted entry has $r+s=n-i+j\ge m$. The bound above gives

$$
 \|T-T_{\rm c}\|_2\le\|T-T_{\rm c}\|_{\rm F}
 \le\frac{4n}{\pi w^3[4(m+2)^2-1]} .
$$

Write $z=e^{ik}$, $h=M+zT+\bar zT^T$ and
$h_{\rm c}=M+zT_{\rm c}+\bar zT_{\rm c}^T$.
The literal field/swap projection has diagonal
$\mu+\eta\gamma_i$ and complex nearest-flavour entries
$\kappa_L\ell_i+\kappa_R r_i$, with all more distant entries zero.
In the gauge $U(k)=I_{\{i<m\}}\oplus zI_{\{i\ge m\}}$, the retained
transfer in $U^\dagger h_{\rm c}U$ becomes
$T_{\rm c}+T_{\rm c}^T$. There is only one possible phase-carrying
onsite link, between $m-1$ and $m$. Its coefficient is the actual
physical projection $M_{m-1,m}$. Multilinearity of the determinant
in columns now gives Laurent degree at most one. The product of both
phases on that link is constant. When the determinant is not
identically zero it has at most two zeros on the unit circle,
counting multiplicity. If necessary, add an arbitrarily small real
scalar onsite to avoid the finite spectrum of $h_{\rm c}(0)$ at zero.
The comparison error is at most $2\|T-T_{\rm c}\|_2$ plus that shift.
The gauge is periodic and unitary, so the bound on the zeros applies
to the comparison symbol in the original cell convention as well.

If $M_{m-1,m}=0$, the entire comparison spectrum is independent of
$k$. Each ordered eigenvalue of the actual symbol then varies by at
most $4\|T-T_{\rm c}\|_2$ over the Brillouin zone. The small omitted
entries can determine the entire Fermi-point count near a flat
comparison level.

## A stronger estimate for a fixed positive mass margin

Let $a>2w$ and choose any $\theta>0$ with
$d=a-2w\cosh\theta>0$. Conjugating the walk by the diagonal weight
$e^{\theta r}$ bounds $K(t)_{r0}$ by
$e^{-\theta r}e^{2w\cosh(\theta)t}$. Indeed the real symmetric part
of the weighted walk generator is $w\cosh(\theta)A$, of norm at most
$2w\cosh\theta$. Symmetry gives the same return bound. Consequently

$$
 e^{-at}g_r(t)\le t e^{-2\theta r}e^{-dt},\qquad
 G_{rs}(a)\le\frac{e^{-2\theta(r+s)}}{4d^3},\qquad
 \|T-T_{\rm c}\|_{\rm F}\le\frac{n e^{-2\theta m}}{4d^3}.
$$

The last bound is exponential in $n$ at fixed $a/w>2$ and $w>0$.
It does not provide an exponential rate uniform as $a/w\downarrow2$.

## Width in the actual scalar field

For fixed $M_0$ let $N(E)$ count transverse crossings at energy $E$
of $h(k)=M_0+zT+\bar z T^T$, including branch multiplicity. For
almost every $E$ the one-dimensional area formula applied to the
ordered eigenvalues gives

$$
 \int_{\mathbb R}N(E)\,dE
 =\sum_j\int_{-\pi}^{\pi}|\lambda_j'(k)|\,dk
 \le\int_{-\pi}^{\pi}\|h'(k)\|_*\,dk
 \le4\pi\|T\|_* .
$$

Here $\|\cdot\|_*$ is trace norm. The eigenvalues are Lipschitz,
and at differentiability points their derivatives are diagonal
expectations of $h'$ in a basis that resolves each degenerate
eigenspace. The sum of their absolute values is at most the trace
norm of $h'$. Constant bands contribute zero to the integrated
variation.

The full Gram formula $T=-P^T J G P$ implies
$\|T\|_*\le\operatorname{Tr}G$. The preceding half-line estimate and
the alternating series for $\pi/4$ give

$$
 \operatorname{Tr}G\le \frac4{\pi w^3}
 \sum_{j=1}^\infty\frac1{16j^2-1}
 =\frac{2/\pi-1/2}{w^3}.
$$

In the six-control family $M=M_0+\mu I$, so the zero-energy
crossing count is $N(-\mu)$. Any measurable set of scalar fields
with at least $2p$ transverse crossings almost everywhere has length
at most $(4-\pi)/(p w^3)$. The bound allows nonconsecutive sets and
does not assume independent flavour fields. In physical leading
energy units the width is multiplied by $W$.

On an exact cut with $M_{m-1,m}=0$, the same area argument in the
cut gauge gives the stronger estimate

$$
 \int_{\mathbb R}N(E)\,dE\le 8\pi\sqrt n\,\|T-T_{\rm c}\|_{\rm F}.
$$

Indeed the retained terms are constant. An entry of the omitted
forward term acquires a phase $e^{isk}$ with $s=0,1,2$.
Differentiating it and its adjoint increases the Frobenius bound by
at most a factor four. Trace norm is at most $\sqrt n$ times
Frobenius norm. This bound is $O_w(n^{-1/2})$ at $a=2w$ and
exponentially small up to a polynomial prefactor at fixed $a>2w$.
It applies to a cut at the central index chosen above. For another
internal cut $j$, replace $m$ in the decay bound by
$\min(j,n-j+1)$.
