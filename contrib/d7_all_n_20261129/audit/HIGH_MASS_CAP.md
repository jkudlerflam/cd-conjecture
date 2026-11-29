# A four-root cap for bounded normalized controls away from vanishing swaps

November 29, 2026. **[Proved and independently checked for the leading
symbol.]** Fix $n\ge3$. In the units $Ws_a$ of the
[physical cut construction](FOURIER_CUT.md), let $K$ be any compact
set of the six real background controls with
$\inf_K(|\kappa_L|+|\kappa_R|)>0$. There exists $u_*(n,K)>0$ such
that at every $0<u<u_*$ and every tuple in $K$ the physical band
determinant has **at most four unit-circle roots, counted with
multiplicity**. The two-pair schedule attains this cap. The manager
proposed the general compact statement. The auditor verified its
exponents, complex cofactor, limiting degeneracies and quantifiers.

Let $b_i=\kappa_L\ell_i+\kappa_R r_i$ for $0\le i\le n-2$. The
positive $\ell_i/r_i$ decrease strictly. Hence at most one $b_i$ can
vanish at a limiting point of $K$. The determinant Laurent
coefficients $d_q$ satisfy $d_{-q}=\bar d_q$. The valuation of a
permutation term from the [audited Fourier calculation](FOURIER_CUT.md)
gives, uniformly on $K$,

$$
d_q=O_{n,K}(u^{(q-1)n}), \qquad 1\le q\le n.
$$

Take any convergent sequence of control tuples from $K$ with $u\to0$.
If all limiting $b_i$ are nonzero, the limiting $d_1$ is nonzero:
the leading seam $-z$ closes the tridiagonal chain in the unique
forward cycle, with oriented coefficient proportional to
$\prod_{i=0}^{n-2}b_i$. Thus a nonzero Laurent polynomial of
degree at most one describes the limiting determinant.

Suppose the unique limiting vanished link is $b_c$, $0\le c\le n-2$.
At order $u^n$ in $d_2$, a determinant term must use two forward
transfer entries, no backward transfer entries, and only upper links
from all other background rows. Any such product retaining $b_c$ tends
to zero after division by $u^n$. The two transfer rows must therefore
be $c,n-1$, with remaining columns $0,c+1$. All other rows supply
their literal upper coefficients $b_i$, including their phases. Thus
the limit of $d_2/u^n$ is, up to a permutation sign,

$$
\frac{\prod_{i\ne c} b_i}{16}
\left[C_{n-c,0}C_{1,c+1}-C_{n-c,c+1}C_{1,0}\right].
$$

It is nonzero. For $q=c+1\ge1$,
$C_{p,q}/C_{p,0}=\prod_{h=1}^{2q}(2p+2+h)/(2q+1)!$ increases
strictly with $p$, and $n-c\ge2$. This proof allows $b_c$ to be
merely *approaching* zero along the sequence. The other minimal
permutations vanish in the stated limit with no required convergence
rate of $b_c$.

In this case the normalization $A=\max_{-n\le q\le n}|d_q|$ is at
least a positive constant times $u^n$ along the sequence. For
$q\ge3$ the quotient $d_q/A$ tends to zero. A subsequence of the
normalized determinant therefore has a **nonzero** Laurent limit of
degree at most two. Multiply by $z^n$ to obtain polynomials. On a
closed annulus containing the unit circle, one may choose small
disjoint disks around the limiting roots on the circle while excluding
all other roots (and excluding the origin). Uniform polynomial
convergence and Rouché's theorem preserve the total multiplicity in
these disks and exclude zeros elsewhere in a smaller annulus. At most
four roots can thus lie on the unit circle. Failure of a uniform
$u_*(n,K)$ would give a convergent subsequence contradicting one of
these two cases.

The scale matters. This cap applies when $n$ is fixed and the mass
tends sufficiently high relative to that $n$ and the chosen compact
set. It allows high-pocket points at other finite masses, including the
independently verified eight-root $n=4$, $a=2$ witness. It does not
exclude mass sequences below the $n$-dependent thresholds, normalized
swaps tending jointly to zero, or controls escaping every compact set.
Neither the n-independent number four in this bound nor a finite scan
gives a bound on the central charge of general seven-state chains.
