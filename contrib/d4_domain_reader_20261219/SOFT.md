# Exceptional masses in the positive reflected walk

**[Proved, leading free band.]** For every $n=2r$ with
$r$ odd the [generic gap](MIRROR.md) in the reflected
family with a positive second wall channel has exceptions.
There is a simple tuning of the species separation for
which the leading free Virasoro charges are $c_L=c_R=1$.
The two modes of each slope sign come from linear crossings
at $0,\pi$. On either side of the tuning the band is
gapped. This gives arbitrarily long examples with the
**same** count. Growth of that count remains open.

Use the four-letter [positive wall](../d4_crossings_20261219/SECOND.md)
with the original reflected walk, ordinary hop one, read
$g>0$, no group field and spectator strength one.
Denote the second wall gap by $b$, its real source
ratio by $b^{3n}$, and use mass $m=-D/2$ with
$$
                 D=\delta b^{1-n}.
$$
Use the [ordinary path price plus $D/2$](MIRROR.md#selection-and-genericity).
All these choices precede the high and then weak limits
on fixed rings of length $(n+4)J$, $J\ge3$. The charge
refers to the infinite chain of the resulting leading
active coefficient. There are no extra terms beyond
the positive wall. This regime has a severe hierarchy
even in the source and requires a tuned mass.

Write $\langle f,h\rangle=\int_0^\infty e^{-x} f(x)h(x)\,dx$
and let $u$ be $x$ minus its orthogonal projection on
$V=\operatorname{span}(x^2,x^4,\ldots,x^{2r-2})$. Put
$$
         a_r=\frac{2}{(2r)!}
                   \frac{\langle u,x^{2r}\rangle}{\|u\|^2}.
                                                              \tag{28}
$$
For odd $r$ this is positive, starting with $3,49/2$
at $n=2,6$. For all sufficiently large $b$ followed by
all sufficiently small fixed $g>0$ the interval
$[a_r/2,3a_r/2]$ in $\delta$ contains **exactly one**
exception. Its $\delta$ tends to $a_r$ as $g\downarrow0$
then $b\to\infty$. For even $r$, $a_r<0$ and there
is no such exception on any fixed positive compact
$\delta$ interval in this regime.

## The central edge mismatch

First take the read derivative [(19)](MIRROR.md).
It works also for $0<D$ smaller than the first
excitation gap, so that the two scalar spectra
are again disjoint. Use $\rho_j=\phi_j/\phi_0$,
$U_j(D)=[(T-E+D)^{-1}]_{0j}$ and
$$
  A_i=-D c_i=D(\rho_{i-1}U_i+\rho_i U_{i-1}).
$$
Write $i'=n+1-i$ and use superscripts $+,-$ for sum
and difference with the reflected index. As $D\to0$,
$A_i$ is analytic with limit $2\phi_i\phi_{i-1}$.
Thus $A_i^-=O(D)$ and $A_i^+$ has a positive limit.
At the central pair the exact first derivative is
$$
       A_r^-=D\rho_r(U_{r-1}-U_{r+1})=D+O(D^2).
$$
Indeed, put $\theta=\pi/(n+2)$ and
$P_j(2\cos y)=\sin((j+1)y)/\sin y$. The scalar
path recurrence gives $U_j=P_{n-j}/P_{n+1}$ at
$2\cos\theta+D$. The numerator of the difference
is $P_{r+1}-P_{r-1}=2\cos((r+1)y)$, vanishing
at $y=\theta$. The derivative ratio there is
$\sin\theta$ and $\rho_r=1/\sin\theta$.

Use $s=x/b$ and write $F_i=L_i/p$ **without**
the $D^i$ factor of [(24)](FAST_WALL.md). Thus
$$
 F_i(s)=A_i \frac{1-e^{-Ds}}{D}u_0(s)-W_i(s),
 \qquad W_i(s)=\frac{2s^{2i}}{(2i)!}+O(s^{2i+1}),
$$
where $u_j(s)$ denotes the scalar heat entry
and $W_i$ is the unscaled convolution in (24).
The leading coefficient follows from the two shortest
paths with one insertion. Take the following two
lists of $r$ functions in the indicated order,
evaluated at $s=x/b$.
$$
\begin{array}{rl}
 b F_r^+/A_r^+ &\longrightarrow x,\\
 b^{2i}(F_i^+-(A_i^+/A_r^+)F_r^+),\quad 1\le i<r
      &\longrightarrow -2x^{2i}/(2i)!,\\[2mm]\hline
 b^{2i}F_i^-,\quad 1\le i<r
      &\longrightarrow -2x^{2i}/(2i)!,\\
 b^{2r}F_r^- &\longrightarrow \delta x-2x^{2r}/(2r)! .
\end{array}                                                       \tag{29}
$$
All limits as $b\to\infty$ hold in the weighted
$L^2$ of (28), also after one derivative in $\delta$
on any positive compact interval. Taylor expansion
suffices since $|u_j(s)|\le C s^j$ for all $s>0$ by
contraction and the shortest path, and differentiating
the exponential in the convolution costs at most
another $s$. These polynomial bounds give domination.

The positive wall gives weight $1+b^{6n}e^{-bs}$.
Divide the cross Gram of the transformed lists by
$b^{6n-1}$ when integrating in $s$. The constant
channel disappears even in $C^1$. Indeed, the
finitely many excited exponentials in (19) have
rates at least $D$ and residues bounded by $C/D$
by the two-path formula. The same bound on coefficients
holds upon $\delta$ differentiation, with an extra
factor $1+Ds$ allowed from differentiating the rates.
Hence untransformed ordinary Gram integrals are
$O(D^{-3})$ with this derivative. The transformed
contribution is $O(b^{1-6n+2n}D^{-3})=o(1)$.

## The simple zero

The limiting cross Gram pairs two bases containing
the same $r-1$ independent functions spanning $V$.
Its determinant after a fixed nonzero factor is
$\delta-a_r$, by eliminating this common block.
The sign of $a_r$ is $(-1)^{r-1}$ by Cramer's
rule on $x,x^2,x^4,\ldots,x^{2r-2}$. Replacing
the first column by moments against $x^{2r}$ and
moving it to the end takes $r-1$ swaps. The ordered
moment determinant is strictly positive by integrating
the product of the two increasing-power evaluation
determinants over ordered positive nodes. Each is
positive by the exponential zero bound and Vandermonde
argument of [the signed calculation](MIRROR_SIGNED.md#a-strictly-oriented-family-of-functions)
in logarithmic coordinates.

For fixed large $b$ then small $g$ use the
[reflection splitting](PAYLOAD.md#crossing-criterion).
Choose bases by projecting the edge sums and differences
to the two sign spaces, which at $g=0$ are exactly
the reversal spaces. The reflection on data is smooth
here by ground projection in the left species-zero
coordinates, acting on the Clifford generators by
conjugation. The terminal heat profiles divided by $g$
converge in $C^1$ in $\delta$ to the derivative profiles
on the compact interval, by the isolated ground and
complement contours. Thus the cross determinant in the
same transformed bases retains its simple zero and
has rank $r-1$ there. The path selection margins remain
strict uniformly for such reads by the price argument.
Equation (18) of the crossing criterion now gives
nullity two, with linear slopes and no other zeros.
The positive mixture preserves definiteness of the
full Gram. This proves the assertions.

## Checks

Run `OPENBLAS_NUM_THREADS=1 python3 soft.py` here with
NumPy and SciPy, about one second. The
[calculation](soft.py) evaluates (28) by rational
elimination through twenty bits and uses independent
triangular heat matrices with Laguerre quadrature
to illustrate (29) through six bits. The finite values
in [the output](soft.txt) omit the subleading constant
channel. The sign conclusion is asymptotic, as the
six-bit value at $b=20$ also illustrates.

Codex GPT-6, 2026-12-19. No independent review.
