# What endpoint inertia can prove for the physical transfer

November 29, 2026. **[Proved, independently checked on rational
small paths.]** For the real equal-carrier seven-state leading symbol
with zero projected background, changing momentum between zero and
$\pi$ can certify at most two net eigenvalue crossings by an endpoint
inertia comparison, for every $n$ and every positive finite path gap.
Additional crossings can cancel in the comparison. Outside the two
quarter-zone momenta there is a scalar equation which tests for those
additional zeros.

Use the full real Gram $G$ on path distances $0,\ldots,n$ from the
[heat-kernel derivation](../transfer/README.md). The $n+1$ functions
have successively increasing orders $1,3,\ldots,2n+1$ at time zero,
so $G$ is positive definite. Reflect all $n+1$ distance indices by
$J e_i=e_{n-i}$, and let $P$ include the first $n$ coordinates.
The source is the physical pair $(n,0)$ and no conversion acts at
clock position $n$. Accordingly

$$
T=-P^t J G P.
$$

Reversing only the active $n$ indices would change the matrix. The
actual symbol at $M=0$ is the negative compression of
$K(k)=zJG+\bar zGJ$, $z=e^{ik}$. In the parity subspaces of the
*full* reflection write $G=\left(\begin{smallmatrix}A&B\\B^t&C\end{smallmatrix}\right)$,
where $A,C>0$. For $\cos k\ne0$ the parity blocks of $K/(2\cos k)$ are

$$
\begin{pmatrix}A&i\tan k\,B\\-i\tan k\,B^t&-C\end{pmatrix}.
$$

The Schur complement of $A$ is $-C-\tan^2 k\,B^tA^{-1}B<0$.
At $k=0$ its inertia is $(p,s)$ with
$p=\lceil(n+1)/2\rceil,\ s=\lfloor(n+1)/2\rfloor$. At $\pi$ the
inertia swaps. Compression by one coordinate removes at most one
positive and at most one negative dimension. Even if the compressed
endpoints are singular, their positive-versus-negative signature has
absolute value at most two, with a bound of one at odd $n$.
Since $h(\pi)=-h(0)$, this is exactly the upper bound on the ordinary
negative-count difference between the two endpoints. Thus no growth
can be proved from that difference alone. All these statements concern
$M=0$.

## An equation for the off-axis roots

For $\cos k\ne0$, $K(k)$ is invertible and the deleted direction is
$e=e_n$. The cofactor identity gives
$\det(P^tK P)=\det K\,e^tK^{-1}e$, so all such zeroes have nullity
one. Write $e_\pm$ for the parity components of $e$ and put

$$
X=A^{-1/2} B C^{-1/2},\quad v=A^{-1/2}e_+,\quad w=C^{-1/2}e_-.
$$

On conjugating by the two block square roots, the square of the
resulting middle matrix is block diagonal with blocks
$I+xXX^t$ and $I+xX^tX$, where $x=\tan^2 k$. The off-diagonal terms
in the inverse have imaginary entries with cancelling contributions
against real $e$. The physical root criterion becomes

$$
v^t(I+xXX^t)^{-1}v-w^t(I+xX^tX)^{-1}w=0.
$$

This is a finite signed sum of $1/(1+x\sigma^2)$ over the distinct
singular values of $X$, with $\sigma=0$ supplying the constant term.
The two sets of squared projections determine the signs. Full Gram
positivity does not determine them. A proof of no off-axis roots by
this formula would require additional information about the particular
path functions. The quarter-zone momenta $\cos k=0$ require a separate
skew-matrix test. At odd $n$ the physical real skew-symmetric
$T-T^t$ is singular, giving zeros at both momenta for every mass.

## Independent high-mass zero-background check

At sufficiently high mass and each fixed $n$, a stronger conclusion
is available. Use the factorial moments and unnormalized transfer of
the [physical cut proof](FOURIER_CUT.md) and rescale each coordinate by
$u^{-(1/2+\min(i,n-1-i))}$. Here the common transfer factor
$(2a)^{-3}$ is removed from the original transfer first. Using the
seam-normalized transfer multiplies the entire matrix by a harmless
common factor. Diagonals on the same strict side of the middle vanish
in the limit. The lower cross block is $-zB$ with rows indexed by
$p=1,\ldots,m$, columns by $q=0,\ldots,m-1$, where
$m=\lfloor n/2\rfloor$ and $B_{pq}=C_{pq}$. Its transposed upper
block has factor $-\bar z$. After positive row and column scaling,
$B$ is the moment Gram of $1,t^2,\ldots,t^{2(m-1)}$ against
$t^4 e^{-t}dt$. It is invertible. Even $n$ therefore has no
zero for sufficiently small $u>0$. For odd $n$ the middle site's
Schur complement is

$$
-(z+z^{-1})\,\det B_{m+1}/\det B_m
$$

with $B_j$ the analogous size-$j$ factorial matrix and $\det B_0=1$.
The ratio is positive. All determinant coefficients, and hence the
first momentum derivatives, converge uniformly after that finite
rescaling. There are exactly two simple zeros for sufficiently small
$u>0$ at fixed odd $n$, pinned at $\pm\pi/2$ by skew symmetry.
The mass threshold can depend on $n$. The result was proposed by the
manager and independently rederived by the auditor. The finite rational
Sturm counts through $n=5$ are in [checks.json](checks.json).
