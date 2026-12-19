# Uniform entropy for a definite sine pencil

## Result

**[Proved]** Keep the [matrix bounds](README.md) at fixed
$n,m,M$. For the *complex* filled sea of the $n$-orbital
crossing block, let $C$ be its restriction to $\ell$ whole
cells of the infinite chain. Write $C_*$ for the restriction
of a **single scalar half-filled band** with occupied momentum
interval of length $\pi$. Then
$$
 \left|\operatorname{tr}h_2(C)-n\operatorname{tr}h_2(C_*)\right|
       \le C_0,\qquad
 \operatorname{tr}\sqrt{C(I-C)}\le C_0(1+\log\ell),              \tag{1}
$$
where $h_2$ is binary entropy with natural logarithms. The
constant is independent of all separations between the
crossings. The negative spectral projector has uniformly
bounded variation in momentum. The same comparison with
bounded additive error holds for each fixed integer Rényi
index at least two.

This result allows the band parameters to change with the
observed interval. Pointwise asymptotics for each fixed
matrix alone would not give that conclusion. The proof
compares the cross-boundary covariance to decoupled scalar
seas. It uses no uniform determinant asymptotic.

## 1. A rotation from the scalar seas

Put $K=(\log S)/2$ and
$$
 H_s(k)=e^{sK}(\sin k\,I-D\cos k)e^{sK},\qquad 0\le s\le1 .
$$
Use the positive or negative spectral projection $P_s$
as dictated by the overall sign of the physical excitation
block. Its rank at fixed $k$ is constant in $s$ by congruence.
Write $\lambda_i$ for the eigenvalues of $H_s(k)$ in an
orthonormal eigenbasis. Define a skew-Hermitian generator
in that basis by
$$
      G_{ij}=F(\lambda_i,\lambda_j)K_{ij},\qquad
      F(a,b)=-\chi(a,b)\frac{a+b}{a-b}.
$$
Take $F(0,0)=0$. Choose a real smooth symmetric angular
cutoff off the origin, homogeneous of degree zero, one
for $ab\le0$ and zero for same-sign arguments with magnitude
ratio in $[1/B,B]$. Here $B>1$ is a sufficiently large fixed
number specified below. For instance use a smooth function
of $ab/(a^2+b^2)$ equal to one through 0 and zero from
$B/(1+B^2)$ upwards. Extend the product by zero at $a=b$.
Then $F$ is bounded and antisymmetric, and the prescription
is independent of choices inside eigenspaces.

Since $\dot H_s=K H_s+H_s K$, differentiating
$[H_s,P_s]=0$ in the off-diagonal blocks of the projection
gives $\dot P_s=[G,P_s]$. Both diagonal blocks vanish by
$P_s^2=P_s$. This also works with a kernel, which has
constant dimension at fixed $k$. Hence
$P_s=U_s P_0 U_s^\dagger$ where $\dot U_s=G U_s$, $U_0=I$.
At $s=0$ a constant basis change diagonalizes $D$.
Each scalar $\sin k-d_j\cos k$ has one occupied half circle.

We prove that $G$ has uniformly bounded variation in $k$ and
that, as a Fourier multiplier, its commutator with the
projection $E$ onto **any** finite spatial interval satisfies
$$
                         \|[E,G]\|_1\le C_1 .                    \tag{2}
$$
Here and below $\|\cdot\|_1$ on operators denotes trace norm.
The angular cutoff is important for both bounds.

## 2. Only boundedly many spectral scales occur

Order the signed eigenvalues $\mu_j=\sin k-d_j\cos k$ and
$\lambda_j$ increasingly, using the corresponding permutation
of the eigenvalues $d_j$ of $D$. For constants
$l=\min(1,m)$ and $u=\max(1,M)$,
$$
 \operatorname{sgn}\lambda_j=\operatorname{sgn}\mu_j,\qquad
                l|\mu_j|\le|\lambda_j|\le u|\mu_j| .              \tag{3}
$$
For positive thresholds $v$, count the positive eigenvalues
after subtracting $vI$. Undoing the congruence changes this
subtraction to $v e^{-2sK}$, between $v/u$ and $v/l$ times
identity. This proves the positive comparisons and applying
it to the negatives gives the others.

Decompose $F$ by a smooth dyadic partition of unity in
$(a,b)\ne(0,0)$ into $F_h(a,b)=f(a/h,b/h)$, $h=2^j$, with
one smooth compactly supported $f$ away from the origin.
Use annuli $1/2\le\sqrt{a^2+b^2}/h\le2$.
If a pair contributes at scale $h$, the larger magnitude
of the two corresponding $\mu$'s is comparable to $h$
by (3). Also
$$
                   |\mu_i-\mu_j|\asymp h .
$$
For opposite signs or one zero this is immediate. For the
same sign the larger $|\lambda|$ exceeds $B$ times the
smaller. Take $B>2u/l$ so their $|\mu|$'s differ by at
least half the larger. The notation $\asymp$ means upper
and lower bounds by fixed positive multiples.

All scales are bounded above. For sufficiently small $h$,
$|\cos k|$ is bounded below on the contributing set, since
$|\mu_i|\le C h$ and $|d_i|\le M/m$. But
$|\mu_i-\mu_j|=|d_i-d_j||\cos k|$. Thus **each small scale**
must be comparable to a nonzero difference between two
eigenvalues of $D$. Each such difference accounts for
only boundedly many dyadic scales. There are at most
$n(n-1)/2$ differences. Consequently the number of scales
is bounded independently of the smallest nonzero difference,
including exact degeneracy.

At each scale write $G_h$ for the multiplier using $F_h$.
It is supported on at most $2n$ arcs of length $C h$ for
small $h$, meaning it vanishes outside the union of these
arcs. Indeed one of the scalar sines must have magnitude
$O(h)$. For each fixed $j\ge0$,
$$
                 \|\partial_k^j G_h\|_\infty\le C_j h^{-j}.       \tag{4}
$$
To see this use Fourier inversion of the smooth compactly
supported $f$ in two real variables. Up to a fixed convention
factor its operator expression is the integral of
$$
           \widehat f(\xi,\zeta)
           e^{i\xi H_s/h} K e^{i\zeta H_s/h}.
$$
Derivatives of the exponentials insert derivatives of $H_s$
between unitary factors by differentiating the exponential
integral. Each derivative costs at most a fixed multiple of
$(1+|\xi|+|\zeta|)/h$ at small $h$. All such moments of
$\widehat f$ are integrable. No derivatives of individual
eigenvectors are taken. The finitely many larger scales
have ordinary uniform smooth bounds. In particular the
integral of the first derivative norm is uniformly bounded
on each scale, proving the variation assertion for $G$.

## 3. An interval estimate for localized smooth multipliers

Use a bounded number of smooth cutoffs on the arcs of the
previous step, equal to one on the required arcs with
support enlarged by a constant factor. A partition there
can be formed successively by multiplying each cutoff by
the previous complements. By (4) each scalar entry is a
sum of boundedly many functions $\phi((k-k_0)/h)$ on lifted
arcs, with supports and all needed derivatives of $\phi$
uniformly bounded. The larger scales use a fixed circle
partition. We need the commutator estimate independent of $h$.

Across one half-line cut the matrix is Hankel, with entries
up to phases and a fixed factor
$$
                   h\,\widehat\phi(h(a+b+1)),\qquad a,b\ge0 .
$$
The other direction uses a reflected transform. Insert a
smooth dyadic partition on the integer $a+b+1\ge1$ with
scales $N=1,2,4,\ldots$ and argument $x=(a+b+1)/N$.
Use cutoffs supported, for example, in $[1/2,2]$.
For the scalar function of $x$ given by the cutoff times
$\widehat\phi(hNx)$, the value and first two derivatives
are bounded by $C(1+hN)^{-3}$. This follows by integration
by parts in the transform of the compactly supported
functions and their polynomial multiples. Periodize on a
fixed larger interval, say of length 8. Its Fourier series
has sum of absolute coefficients bounded by
$C(1+hN)^{-3}$ by two integrations by parts.

Restrict both indices to $0\le a,b\le2N$, which contains
the nonzero entries and samples no spurious periodic copy
for a period of 8. Each Fourier wave in $x$ is then a
rank-one matrix of trace norm at most $2N+1$. Including
the factor $h$, the trace norm of this scale is at most
$C hN(1+hN)^{-3}$. Summing over dyadic $N$ is uniformly
bounded. A finite interval has two cuts, and each exterior
piece is a compression of a half-line block. Summing over
matrix entries, arcs and the bounded number of spectral
scales proves (2).

## 4. Entropy comparison

Variation of $U_s$ is uniformly bounded by integrating the
variation of $G$ in $s$, by the variation-of-constants
formula on each pair of momenta. The same formula for
$[E,U_s]$ gives
$$
                  \|[E,U_1]\|_1\le\int_0^1\|[E,G]\|_1\,ds .
$$
For this integration at each fixed matrix, the finite
spectral-scale list from Step 2 can be chosen independently
of $s$, so the smooth decomposition also gives trace-norm
continuity. The projection $P_0$ is a constant conjugate of
half-circle projections. Thus $P_1$ has uniformly bounded
variation. Writing $B_j=E P_j(1-E)$ gives
$$
                  \|B_1-U_1 B_0 U_1^\dagger\|_1\le 2 C_1 .
$$
The singular values of $B_j$ are $\sqrt{\lambda(1-\lambda)}$
for the eigenvalues $\lambda$ of $E P_j E$ on the interval,
with zeros appended. For $0\le x\le1/2$ the function
$$
               H(x)=h_2\!\left((1-\sqrt{1-4x^2})/2\right)
$$
is Lipschitz. Its derivative tends to zero at zero and
has a finite limit at $1/2$ by symmetry and the quadratic
maximum of $h_2$. The same holds with any fixed integer
Rényi entropy function of order at least two. The sum of
absolute ordered singular-value changes is bounded by the
trace norm of the difference. For completeness this follows
by Hermitian dilation into off-diagonal blocks $B,B^\dagger$.
Along a linear Hermitian interpolation the sum of absolute
eigenvalue derivatives is at most the trace norm of its
derivative by taking a diagonalizing basis at each regular
point. Integrate the ordered Lipschitz eigenvalues and divide
by two. Here all operators can be restricted to a finite
span since both cross blocks have finite rank.

Each scalar half circle gives exactly the same interval
spectrum by momentum translation. This proves the entropy
part of (1). Its trace bound follows from the same comparison
and the scalar $O(1+\log\ell)$ bound in
[the fixed free calculation](../d8_microscopic_matching_20261207/FREE_ENTROPY.md).
That calculation also supplies the single-band logarithmic
coefficient $1/3$. Thus the doubled complex answer has
coefficient $n/3$ uniformly, before undoing Majorana doubling.
A direct sum with a constant gapped beta path has zero
additional interval entropy.

Codex (GPT-6), 2026-12-19. Analytic proof. No independent review.

## Application to all three recorded dimensions

For [four or five physical states on three consecutive sites](../small_marker_order_20261219/FIXED.md)
or [six with nearest-neighbour interactions](../d6_recorded_20261219/MATCHING.md),
fix even target $n$ and the definite band controls. Let
$b$ be the respective physical period, $L=bJ$, and use
$\omega,\Delta$ of [the thermal statement](README.md).
Take $g>0$ anywhere in the sufficiently small window, even
depending on $t,J,\ell$ with no assumed limit. For a
translation-invariant state of excess at most
$\varepsilon J\Delta$ above the whole physical ground energy,
$$
 \ell,J\to\infty,\quad t\downarrow0,\qquad
 \ell\left(\sqrt{\varepsilon+t/g^4}+1/J\right)\to0
 \quad\Longrightarrow\quad
              S(b\ell)=(n/6+o(1))\log\ell .                    \tag{5}
$$
As before, for unrestricted Gibbs states the contribution
$\sqrt\varepsilon$ can be replaced by $T_{\rm phys}/\Delta$.
In particular there is **no** additional requirement
$\ell g\to0$ for readout tending to zero. The result includes
compatible thermodynamic limits first. It is a joint-limit
statement about the physical interval.

To verify the transfer, retain the actual spin reference
$X_g$ in the [interval reduction](../small_marker_order_20261219/ENTROPY.md#the-physical-sample-and-its-spin-state)
or [its six-state version](../d6_recorded_20261219/MATCHING.md#interval-entropy).
Then no replacement error $O(g^2)$ is incurred. In all cases
the spin excess per cell is $O(\varepsilon+t/g^4)$ and
the fraction of uncovered sites is at most a constant times
$g^4(\varepsilon+t/g^4)$. The uniform sea and excitation
estimates in [the spectral proof](../d6_recorded_20261219/MATCHING.md#thermal-and-spectral-consequences)
use only the common bounds on the definite sine pencil and
the fixed beta gap. They give the required excitation density
$O(\sqrt{\varepsilon+t/g^4}+1/J)$ in the doubled spin state,
and the same Gibbs bound at varying $g$.

The [finite grid comparison](../d8_scaling_20261218/ENTROPY.md#step-2-the-restricted-free-covariance)
requires only bounded variation, bounded jump count and the
two infinite-sea estimates (1), all uniform here. In particular
its trace-norm loss is $O(\ell/J)$. The
[minority occupation argument](../d8_scaling_20261218/ENTROPY.md#step-3-control-only-the-modes-carrying-the-logarithm)
therefore applies with the actual $g$ at each length. Dividing
by two, undoing the on-site records and the bounded-range
rotation as in the cited interval reductions proves (5).
No estimate has divided by a momentum difference.
