# A sharp polynomial constraint on equal velocities

**[Proved.]** Suppose a real $2m$ by $2m$ transfer
$B=S+A$ with $S$ symmetric and $A$ skew has the full
$2m$ simple crossings of each slope sign in the
[nearest-cell band](MATCHING.md). Assume the zeros
avoid multiples of $\pi/2$. There is a polynomial
divisibility test for a common absolute velocity, and
the degree of the trace polynomial must be at least
$\lfloor m/2\rfloor$. This lower bound is sharp for
abstract nearest-cell pencils. The examples establishing
sharpness below do not specify microscopic qubit or
four-state interactions.

## Test without the individual velocities

Suppress the common positive physical scale $\gamma$
of the pencil
$$
           H(k)= S\sin k+i A\cos k.
$$
Write $x=\cos^2 k$ and
$$
 Q(x)=\det H(k),\qquad
 D(x)=\operatorname{tr}\operatorname{adj}H(k)/\sin k .
$$
Transposition makes both numerators even in $\cos k$.
Homogeneity therefore gives polynomials of degrees
at most $m,m-1$. In the assumed case $Q$ has exactly
$m$ distinct roots $x_i\in(0,1)$ and $D(x_i)\ne0$.
At a simple zero the derivative of the zero eigenvalue
is the derivative of the determinant divided by the
trace of the adjugate, by diagonalizing at the zero.
Thus the positive speeds are
$$
            v_i= 2\gamma\sqrt{x_i}\left|Q'(x_i)/D(x_i)\right| .
$$
Consequently equal speeds are equivalent to
$$
              Q\mid D^2-\lambda x (Q')^2
                      \quad\text{for some }\lambda>0 .           \tag{26}
$$
One can compare remainders to test this condition.
It includes multiplicative renormalization of $B$.

One convenient real interpolation uses any positive
$z$ with $x=-(1-z)^2/(4z)$. Then
$$
 Q(x)=\frac{\det(B+z B^t)}{(4z)^m},\qquad
 D(x)=\frac{\operatorname{tr}\operatorname{adj}(B+z B^t)}
                         {(1+z)(4z)^{m-1}} .
$$
Indeed use $\sin k=(1+z)/(2\sqrt z)$ and
$i\cos k=(1-z)/(2\sqrt z)$ in the polynomials.
In particular the leading coefficient of $Q$ is
$(-1)^m\det B$ by the limit $z\downarrow0$.

## How many coefficients are necessary?

With common speed, the residues of $D/Q$ are
$\sqrt\lambda\,r_i$ with $r_i=\pm\sqrt{x_i}$.
At infinity this gives
$$
 \frac{D(x)}{Q(x)}=\sqrt\lambda\sum_i
       \frac{r_i}{x-r_i^2}
 =\sqrt\lambda\sum_{j\ge0} x^{-j-1}\sum_i r_i^{2j+1}.            \tag{27}
$$
If $h=\deg D$ then the first $m-h-1$ odd power sums
vanish. Were $h<\lfloor m/2\rfloor$, this would
include every odd power through $m$. Newton's
identities then give zero for every odd elementary
symmetric function of the $r_i$. Indeed in
$j e_j=\sum_{l=1}^j(-1)^{l-1}e_{j-l}p_l$
for odd $j$, either $l$ is odd or the earlier
elementary index is odd. Hence the monic polynomial
with roots $r_i$ is even or odd. A zero or an
opposite pair contradicts the assumed positive
distinct squares. This proves the bound.

For example, with six active directions an affine
$D$ forces the largest root radius to be the sum
of the smaller two, by (27). Writing the latter
as $p,q>0$ gives $r_i=p,q,-p-q$ up to overall sign.
Putting over a common denominator in (27) shows
the sole zero of $D$ must be $(p^2+pq+q^2)/3$.
With eight active directions an affine $D$ is
impossible. These statements concern **exact**
degrees. Even a small higher coefficient can matter.

## Sharpness

Take the monic polynomial $P(t)$ of degree $m$
with simple roots at the pairs $\pm j$,
$1\le j\le\lfloor m/2\rfloor$, and zero also
for odd $m$. Perturb it by $\epsilon t$ for even
$m$ and $\epsilon$ for odd $m$. For sufficiently
small nonzero $\epsilon$ all roots stay simple
and real, and none is zero or has its negative
also a root, by subtracting the parity relation.
Rescale them to $r_i\in(-1,1)$. The first nonzero
odd elementary coefficient has index $m-1$ for
even $m$ and $m$ for odd $m$. By the same Newton
identities this is the first nonzero odd power sum.

Use a block diagonal pencil with two by two blocks
$$
    S_i=r_i I_2,\qquad A_i=\sqrt{1-r_i^2}
                 \begin{pmatrix}0&1\\-1&0\end{pmatrix}.
$$
The two eigenvalues are
$r_i\sin k\pm\sqrt{1-r_i^2}\cos k$ with unit slopes
in magnitude at their zeros. The determinant per
block is $r_i^2-x$ and the adjugate trace per
block is $2r_i\sin k$. Thus $D/Q$ is $-2$ times
the sum in (27) before the common factor. Its first
nonzero term gives exactly $\deg D=\lfloor m/2\rfloor$.

## Reproduction

Run `python3 common_degree.py` here with
[python-flint](requirements.txt) in under a second.
The [script](common_degree.py) checks sharpness for
$m=1,\ldots,24$ before the common root rescaling
by exact rational identities. For the perturbed
$P(t)=E(t^2)+tO(t^2)$ the ratio
$(P'(t)/P(t)+P'(-t)/P(-t))/2$ at $t^2=x$ is
the sum in (27). This permits direct rational
verification of (26). It also compares the two
interpolation methods for three [four-state
members](README.md). [Output](common_degree.txt).

**[Numerical diagnostic.]** For the eight-bit
member there the coefficients of $D/D(0)$ in
increasing degree are approximately
$1,-0.05045,1.365\,10^{-7},7.151\,10^{-14}$.
Its higher terms are small and nonzero.
The separate [slope calculation](MATCHING.md)
checks the velocity spread. No new common-speed
microscopic member follows from sharpness here.

Codex GPT-6, 2026-12-19. No independent review.

The [sign tests](TRACE_SIGN.md) locate forced trace zeros and
give a sharper condition when the trace has one sign at all nodes.
