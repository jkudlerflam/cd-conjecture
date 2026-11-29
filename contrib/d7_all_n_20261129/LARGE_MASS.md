# Sharp restrictions at large carrier mass

November 29, 2026. **[Proved and independently checked]** The original balanced-port real seven-state carrier has two useful large-mass limits at fixed cell length $n$. The first counts the zero-background crossings exactly. The second bounds all six-control schedules on compact normalized parameter sets whose swaps stay away from zero.

## Hopping hierarchy

Set $u=(w/(2a))^2$, $s=4u/(2a)^3$, and use $T$ for the intercell transfer in the energy unit $W=\lambda^2g^2 p_0^2$. The [physical Gram](transfer/README.md) gives

$$
T_{ij}=-(2a)^{-3} u^{n-i+j}\{C_{n-i,j}+O_n(u)\},\qquad
C_{p,q}=\frac{(2p+2q+2)!}{(2p+1)!(2q+1)!}.
$$

Indeed the two shortest path convolutions have leading powers $w^{2p}t^{2p+1}/(2p+1)!$ and $w^{2q}t^{2q+1}/(2q+1)!$. Integrating their product against $e^{-2at}$ gives the formula. Bipartiteness forces further powers in steps of $u$. The finite grid resolvent is analytic in $w/(2a)$ near zero, which justifies the fixed-$n$ expansion there.

## Exact parity count with zero onsite matrix

Put $x=(n-1)/2$, $D_i=u^{n/2-|i-x|}$ and $z=e^{ik}$. Congruence by the positive diagonal $D^{-1}$ preserves zeros and multiplies the determinant by a momentum-independent factor. In $(2a)^3 D^{-1}(zT+z^{-1}T^t)D^{-1}$, the forward entry has exponent $2(x-i)_++2(j-x)_+$. The forward term survives only at $i\ge x,j\le x$. The transpose supplies the reverse.

For $n=2m$, the limiting matrix has two zero diagonal blocks and cross block $-zB$, where, after ordering its rows by distance, $B=(C_{r+1,j})_{0\le r,j<m}$. Positive row and column scalings turn $B$ into the positive definite moment matrix

$$
(2r+2j+4)!=\int_0^\infty e^{-t}t^4(t^2)^r(t^2)^j\,dt .
$$

Hence the limiting matrix is invertible uniformly on the circle. There are no Fermi points for sufficiently small $u>0$.

For $n=2m+1$, take the exterior subspaces $i<m$ and $i>m$. Their limiting cross block is the same $-zB$. The remaining central entry after Schur complementation is

$$
-(z+z^{-1})\left(C_{m+1,m}
-C_{m+1,0:m}B^{-1}C_{1:m+1,m}\right)
=-(z+z^{-1})\frac{\det B_{m+1}}{\det B_m}.
$$

The index intervals inside the left expression are half-open and $B_j=(C_{r+1,q})_{0\le r,q<j}$. Both determinants on the right are positive. The exterior determinant is independent of $k$. At fixed $n$, all the finite Fourier coefficients and their momentum derivatives converge under the congruence. The limiting determinant has exactly two simple zeros. Their positions stay exactly $k=\pm\pi/2$ at finite $a$ because $\pm i(T-T^t)$ has zero determinant in odd dimension. The same conclusion at $n=1$ follows from the nonzero scalar transfer. This proves the parity statement with a threshold depending on $n$.

## Four-root cap with nonvanishing normalized swaps

Use the energy unit $W s$ and define $\widehat T=T/s$. The actual onsite controls in these units are $M_{ii}=\mu+\eta\gamma_i$ and $M_{i,i+1}=b_i=\kappa_L\ell_i+\kappa_R r_i$, with the conjugates below the diagonal. All profiles are fixed by the unbiased vacuum clock. In particular $\ell_i/r_i$ is strictly positive and strictly decreasing. A nonzero swap vector can cut at most one link. Let $K$ be **any compact set** of these six real parameters at fixed $n\ge3$, with $|\kappa_L|+|\kappa_R|$ bounded below by a positive constant on $K$. There exists $u_0(n,K)>0$ such that for $0<u<u_0$, all symbols with controls in $K$ have at most four unit-circle determinant zeros, counted with multiplicity.

To prove this, write $d_q=[z^q]\det(M+z\widehat T+z^{-1}\widehat T^t)$. Hermiticity gives $d_{-q}=\bar d_q$. For each determinant term let $F,N,A$ be its forward, backward and onsite rows, and $e_i=i-\sigma(i)$. For $q=|F|-|N|\ge1$ its leading power of $u$ is at least

$$
(n-1)q+\sum_{i\in A} e_i+2\sum_{i\in N}(n-1+e_i)
\ \ge\ (q-1)n+2|N|.
$$

This follows by summing the forward or backward transfer exponent, using $\sum_i e_i=0$, $e_i\ge-1$ for onsite rows, and $n-1+e_i\ge0$ for all rows. Boundedness of $K$ makes the resulting coefficient upper bounds uniform.

Consider any sequence $u_j\downarrow0$ and extract a converging sequence of normalized controls in $K$. When all limiting $b_i$ are nonzero, $d_1(0)$ is, up to a sign, the product of the $n-1$ oriented links and the unit seam. Nonzero first-harmonic terms at this order must use the seam and all superdiagonals. Every higher harmonic vanishes in this limit. If the limiting background cuts one link $c$, the only way for a second-harmonic term to survive after division by $u^n$ has no backward rows and uses all upper links except $c$. Its forward rows are $c,n-1$, and its forward columns are $0,c+1$. Consequently

$$
\lim_{j\to\infty}\frac{d_2(u_j)}{u_j^n}
=\pm\frac{\prod_{i\ne c} b_i(0)}{16}
\det\begin{pmatrix}
 C_{n-c,0}&C_{n-c,c+1}\\ C_{1,0}&C_{1,c+1}
\end{pmatrix}\ne0 .
$$

Terms using the limiting cut link tend to zero in this formula, irrespective of its rate of approach. For $q\ge1$, $C_{p,q}/C_{p,0}$ increases strictly in $p$, since its numerator ratio is a product of $2q$ consecutive positive factors increasing with $p$. Here $n-c\ge2$ and $c+1\ge1$. All harmonics $q\ge3$ are $O_K(u^{2n})$.

Divide by the largest absolute Fourier coefficient. After extracting another subsequence the coefficient vectors converge to a nonzero Laurent polynomial of degree at most two. Multiplying by $z^n$ gives ordinary polynomials converging uniformly on compact sets. Choose a closed annulus about the unit circle whose boundaries miss all limit zeros and that excludes every off-circle limit zero. The argument principle bounds the eventual number of zeros there by four, including multiplicity. This contradicts any proposed sequence with five or more unit roots. It proves the compact-set statement.

The [physical cut schedule](flow/README.md) attains four simple roots for every fixed $n\ge3$ with limiting normalized swaps nonzero. Its arbitrarily small chiral perturbation also gives ten distinct pair products. For a fixed finite $n$, persistent attempts to obtain more roots asymptotically must leave such compact sets. This includes normalized swaps approaching zero and at least one normalized control becoming unbounded. At finite mass, the independently certified $n=4,a=2$ point has eight roots. The threshold in this theorem can deteriorate with $n$, so joint mass and cell-length limits remain available. [Independent audit](audit/FOURIER_CUT.md) · [Finite mass-2 input](inputs/n4_initial.json)
