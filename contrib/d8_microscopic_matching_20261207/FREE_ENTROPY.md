# Interval entropy of the limiting band

December 7, 2026. **[Proved, free state.]** Let $h(k)$ be the finite
Hermitian Bloch matrix of the pinned eight-state construction, in cell
momentum. Assume its zero set consists of $2F$ simple, transverse
single-band crossings. Fill its negative energies on the infinite chain.
For an interval of $\ell$ whole cells, with natural logarithms, its
von Neumann entropy $S$ and integer Rényi entropies $S_r$ satisfy

$$
\lim_{\ell\to\infty}\frac{S(\ell)}{\log\ell}=\frac F3,\qquad
S_r(\ell)=\frac F6(1+1/r)\log\ell+O_r(1),\qquad r=2,3,\ldots .
$$

This only requires simple crossings. The pair-sum condition will enter
the interacting question. All estimates below are at fixed orbital
number $n$. A cell has $n+3$ physical sites. Pinning its auxiliary sites
in product states preserves interval entropy. Including or omitting a
bounded number of boundary sites changes the von Neumann entropy by
$O_n(1)$.

## The determinant at a fixed counting angle

The one-body covariance on the infinite chain is the Fourier multiplier
$P(k)=1_{(-\infty,0)}(h(k))$. Write $E$ for projection onto the
interval and $C=EPE|_{\operatorname{ran} E}$ for its block Toeplitz
compression. The finite-interval density matrix of a filled free sea
factorizes in the eigenmodes of $C$ as Bernoulli occupations with
parameters given by the eigenvalues of $C$. The contiguous spin-word
interval has the same spectrum. In the charge-invariant state the
exterior Jordan–Wigner prefix cancels in every neutral interval
observable.

For fixed $|\theta|<\pi$, put
$\phi_\theta(k)=I+(e^{i\theta}-1)P(k)$. Its Toeplitz determinant is
$D_\ell(\theta)=\det(I+(e^{i\theta}-1)C)$. Between crossings
the spectral projector is analytic, including at degeneracies strictly
within the occupied or empty subspace. At a simple crossing its two
limits are nested and differ by one orthogonal rank-one projector.
The jump ratio of $\phi_\theta$ therefore has one eigenvalue
$e^{\pm i\theta}$ and all others one. The Hermitian part of
$e^{-i\theta/2}\phi_\theta$ is $\cos(\theta/2)I>0$. The same bound
with the conjugate rotation applies to $\phi_\theta^{-1}$. Both
half-line Toeplitz operators are invertible, so the Fredholm index is
zero and the constant in the block determinant asymptotic is nonzero.
The jump logarithms divided by $2\pi i$ have their real spectra in
$(-1/2,1/2)$. Their squared traces are $\theta^2/(4\pi^2)$ per
crossing. The extensive logarithm has zero real part since the
symbol has determinant of modulus one and the continuous determinant
used to remove its jumps also has modulus one. Hence

$$
\log |D_\ell(\theta)|=-\frac{2F\theta^2}{4\pi^2}\log\ell+O_\theta(1).
\tag{1}
$$

These are the hypotheses and exponent of the block Toeplitz determinant
theorem for piecewise smooth matrix symbols. [Basor, Ehrhardt and
Virtanen, Theorem 2.1, Corollary 2.4 and Remark 2.5](https://onlinelibrary.wiley.com/doi/full/10.1002/cpa.22223)

For integer $r\ge2$ take $\theta_j=\pi(2j+1-r)/r$ for $0\le j<r$.
The exact identity
$x^r+(1-x)^r=\prod_j(1-x+e^{i\theta_j}x)$ gives
$\log\operatorname{Tr}\rho_\ell^r=\sum_j\log |D_\ell(\theta_j)|$.
Summing the squares in (1) gives the stated Rényi formula.

## Control near empty and full occupations

Put $Q=C(I-C)$. Its eigenvalues belong to $[0,1/4]$. We first bound
the sum of their square roots. Since $P$ is a projection,
$\operatorname{Tr}\sqrt Q=\|EP(1-E)\|_1$. Twice integrating by parts
on the smooth pieces gives, for $d\ne0$, Fourier coefficients
$P_d=\sum_j e^{id k_j}A_j/d+O_n(|d|^{-2})$ with fixed matrices
$A_j$. Split the exterior of the interval into two half-lines.
On each half-line each leading term is, up to phase unitaries,
a fixed matrix times the rectangular Hilbert matrix
$(a+b+1)^{-1}$ with $0\le a<\ell$ and $b\ge0$. Integrate the
rank-one kernel $x^a x^b$ over $0<x<1$. This bounds its trace norm by

$$
\int_0^1 \frac{\sqrt{1-x^{2\ell}}}{1-x^2}\,dx=O(1+\log\ell).
$$

Indeed the numerator is at most $\min(1,\sqrt{2\ell(1-x)})$.
The Fourier remainder costs at most
$C_n\sum_{d\ge1}\min(d,\ell)/d^2=O_n(1+\log\ell)$ in trace norm
at each boundary. Thus $\operatorname{Tr}\sqrt Q=O_n(1+\log\ell)$.

For $\ell\ge2$, let $\mu_\ell$ put mass $q/\log\ell$ at each
eigenvalue $q$ of $Q$, with multiplicity. Its total mass is bounded
by the preceding estimate. With $z=4\sin^2(\theta/2)$ and $0<\theta<\pi$,
the identity $|D_\ell(\theta)|^2=\det(I-zQ)$ and (1) give

$$
\lim_{\ell\to\infty}\int \frac{-\log(1-zq)}q\,d\mu_\ell(q)
=\frac{F}{\pi^2}\theta^2 .
$$

The integrand has its continuous value $z$ at zero. The unique limit
measure is the image of $(F/\pi^2)\,dx$ on $[0,1]$ under
$x\mapsto q(x)=x(1-x)$. Indeed
$\int_0^1[-\log(1-zq(x))]/q(x)\,dx=\theta^2$. Its derivative in
$\theta$ is $2\sin\theta\,\int_0^1 dx/(1-zq(x))=2\theta$.
Every weak subsequential limit has the indicated integrals for
$0<z<4$. Their convergent power series around zero fix every moment
of that measure on $[0,1/4]$.

Finally let $s(x)=-x\log x-(1-x)\log(1-x)$. It is symmetric
under $x\leftrightarrow1-x$, so is a function of $q$. Near
$q=0$ it is $o(\sqrt q)$. Cutting $s/q$ off near zero therefore
costs at most
$\sup_{0<q\le\epsilon} s/\sqrt q$ times
$\operatorname{Tr}\sqrt Q/\log\ell$, uniformly for large $\ell$.
The same cutoff converges in the limiting integral. Consequently

$$
\lim_{\ell\to\infty}\frac{\operatorname{Tr}s(C)}{\log\ell}
=\frac F{\pi^2}\int_0^1\frac{s(x)}{x(1-x)}\,dx
=\frac F3.
$$

The last integral is $2\sum_{j\ge1}j^{-2}=\pi^2/3$. This argument
gives the leading von Neumann coefficient without continuation in the
Rényi index. Application to a microscopic state requires specifying
the order of its thermodynamic, weak-coupling and interval limits.
