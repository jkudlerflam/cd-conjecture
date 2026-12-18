# The six-state leading band

Use the paths of [the spacing proof](SELECTION.md) with $d=n$ on
both sides of a junction. The two inserted heads replace the outer
markers of a triple. Thus both tapes retain exactly the same $n$
ordered data, with no endpoints removed. The left source is at
position $n$ and the right at zero. The two orientations are
$\xi|X_n,B_0\rangle+i|B_n,A_0\rangle$.

## A scalar identity to all conversion orders

On each tape multiply a basis word containing A or X by the parity
of the data preceding the head. Leave the B words unchanged. The
walks become scalar paths, the turn $WAb\leftrightarrow WbX$
from (3) of [the physical reduction](REDUCTION.md) has amplitude
$-R$ in the coefficient of $\delta$, and each conversion at
position $j$ inserts
$$
 \alpha_j=Z_0\cdots Z_{j-1} X_j.
$$
Here $X_j,Y_j,Z_j$ are data Pauli matrices. The X source on the left
also has a full tape parity $P_L$ on the initial data. The A source
on the right has no prefix.

At zero turn the X path is separate. The A and B paths form a ladder
whose on-rung off-diagonal block at position $j$ is $t\alpha_j$.
For any real positive spectral shift, eliminate successive rungs from
one end toward the other. At each step the remaining terminal matrix
on the current rung has the form
$$
 \begin{pmatrix}pI&v\\v&qI\end{pmatrix},\qquad
 v=\sum_j c_j\alpha_j,\qquad v^2=\sum_j c_j^2 I .
$$
Indeed its inverse has the same form by the scalar denominator
$pq-\sum c_j^2$. Diagonal scalar hopping between rungs preserves the
form in the Schur complement. The extra B vertex at $n$ has a scalar
one-channel restriction and obeys the same rule in either direction.
All needed inverses exist by the carrier gap. Thus at either end
the diagonal resolvent in a specified channel is **exactly scalar**.
This extends to its heat kernel by expanding at large spectral shift
to get every power of the matrix. Tensoring the two independent
heat kernels and integrating proves that the entire first term of
(4) in the reduction is scalar on the target space. Opposite source
orientations cannot mix there because the left X is disconnected.

This step matters since an uncontrolled fourth-order data interaction
in $t$ would be larger than the desired order $t^5$ in the packet.

## A single turn

With exactly one turn only the opposite source orientations connect.
The turn must occur on the left. From X to B on the left, and B to A
on the right, an odd number of conversions is needed on each leg.
For the lowest order there is precisely one on each. In the negative
pair inverse, the three insertions contribute with a positive
resolvent-series sign, the turn has sign minus, and the conjugated
$i$ on $|B,A\rangle$ is $-i$. This gives $+i\xi$ times the positive
walk kernel times $\alpha_i P_L\otimes\alpha_j$. Its adjoint gives
the same term since $\alpha_i P_L$ is skew. The two conversions
on different tapes commute before including the left parity.

Write $G_A,G_X,G_B$ for $(s+\text{path})^{-1}$ on the three paths
at the desired size. With $0\le i,j<n$ define
$$
 \widehat l_i(s)=R (G_X)_{n,1}(G_A)_{0,i}(G_B)_{n,i},\quad
 \widehat r_j(s)=(G_A)_{0,j}(G_B)_{0,j},\qquad
 T_{ij}=2\xi\int_0^\infty l_i(t')r_j(t')\,dt'.                   \tag{1}
$$
The hats denote Laplace transforms. At fixed total heat time the
three allowed orderings interleave the two events on the left
(turn before conversion) with the right conversion. Their
integration domains tile the product of the two single-leg
simplices, giving the convolutions in (1). The factor two is the
adjoint orientation.

Including all previous tapes in the Jordan–Wigner prefixes and
putting $\beta_j=Z_0\cdots Z_{j-1}Y_j$ in one tape, the spin operator
in units of $\tau t^5$ is
$$
 i\sum_{r,i,j}\alpha_{r,i}T_{ij}\alpha_{r+1,j}
 +iu\sum_{r,i<n-1}(\alpha_{r,i}\alpha_{r,i+1}
                       +\beta_{r,i}\beta_{r,i+1}).               \tag{2}
$$
The second term uses $i\alpha_i\alpha_{i+1}=Y_iX_{i+1}$ and
$i\beta_i\beta_{i+1}=-X_iY_{i+1}$, giving precisely the displayed
physical exchange. The closing sign on a ring is the spin
parity twist. This calculation acts on arbitrary data occupations.
The conversion series has uniformly bounded denominators on
the two active intervals. Additional conversions in the one-turn
term first occur at $\delta t^4$.

## Simple roots for every even size

Use $s_0=w/(2a)$, $D_\rho=\rho(2+n\rho)$ and
$$
 q=\frac{\xi}{a(n+1) R^2 D_\rho^2},\qquad
 u=q s_0^{2n-3} b .
$$
Here $b$ is a tunable normalized exchange. The beta block in (2)
is gapped when $b\ne0$ and $n$ is even, by the nonzero determinant
of the skew path $J_{i,i+1}=1$. For the alpha block divide the
matrix inside $i$ by $q$ and take congruence by
$\operatorname{diag}(s_0^{-i})$. Its polynomial for zero momenta is
$$
 Y(z)=z^n\det(zU_0-z^{-1}U_0^t+bJ(s_0)),\qquad
 (U_0)_{ij}=T_{ij}/(q s_0^{i+j}),\quad
 J(s_0)_{i,i+1}=s_0^{2(n-2-i)} ,
$$
with skew subdiagonal. $z=\exp(ik)$ and $Y$ is reciprocal for
even $n$.

At fixed $n,w,\rho$ send $1/R$ to zero. The limiting transfer is
$$
 V_{ij}=(1+\rho i)C_{ij}(w)(1+\rho(n-j)),\qquad
 C_{ij}(w)=\frac{2a}{s_0^{i+j}}
 [(A_n\boxplus A_n)^{-1}]_{(0,0),(i,j)},\quad
 C_{ij}(0)=\binom{i+j}{j}.                                       \tag{3}
$$
Indeed the turn and X endpoint filter give
$R^n/\det(s+X_n)\to1/(n+1)$, bounded by $1/(n+1)$ on the imaginary
axis since the scaled limiting tridiagonal matrix has determinant
$n+1$ and is positive. The scaled B resolvents give the endpoint
rows of $J_{n+1}^{-1}$ as in the spacing proof and are bounded in
norm by that inverse. The two remaining A entries in Parseval have
an integrable product bound $O((1+|\operatorname{Im}s|)^{-2})$.
The shortest walks in the two A legs give the binomial coefficient.
All matrices after the pair inverses are rational in the controls,
so these are also algebraic specializations with removable singularities
at generic values of the remaining parameters.

Write $N=\operatorname{diag}(0,\ldots,n-1)$ and set $b=2\rho v$.
Near $z=1$ put $z=1+\rho y$. Divide the matrix by $2\rho$.
At $\rho=0$ it is
$$
 y C(w)+[N,C(w)]+vJ(s_0).
$$
Near $-1$ the equation is the same with $v$ replaced by $-v$
and $z=-(1+\rho y)$. At $w=0$ write $L_{ij}=\binom ij$ below
and on the diagonal. Then $C(0)=LL^t$ and $L^{-1}NL=N+S$ with
$S_{j+1,j}=j+1$. Congruence by $L^{-1}$ fixes $J_{\rm last}=J(0)$
and gives
$$
 y I+S-S^t+vJ_{\rm last}.
$$
For $0<|v|<1/2$ both signs have all links nonzero. Multiplication
of the skew part by $i$ gives a Hermitian tridiagonal matrix with
simple spectrum, since one endpoint determines an eigenvector
recursively. There is no zero eigenvalue by even size and nonzero
alternating links. Thus for $w$ sufficiently small, then $\rho$
sufficiently small and positive, the two clusters give $2n$ simple
roots. They are on the unit circle, since the involution
$z\mapsto1/\bar z$ sends $y$ to $-\bar y+O(\rho)$, keeping each
simple imaginary limiting root in its own neighbourhood. The
simple imaginary limits persist at small real $w$ also directly
by positivity of $C(w)$ and skew symmetry. These roots persist
for sufficiently large finite $R$ and meet the strict selector
conditions by choosing $\xi$ before $R$.

## All-order nonresonance

We give the changes needed for the
[one-pole argument](../d7_all_even_20261218/PROOF.md). In particular
the two clusters must be connected algebraically. Let $Y_0$ be
$Y$ with $V$ from (3) in place of $U_0$, over $\mathbb C(w,\rho,b)$.

First let $n\ge4$. In each cluster the limiting polynomial in $y$
with $v$ indeterminate is irreducible over $\mathbb C(w,v)$.
It suffices to check $w=0$ since the degree is preserved with
unit leading coefficient there. Put $P_0=1,P_1=y$ and
$P_j=yP_{j-1}+(j-1)^2P_{j-2}$. The last link gives
$$
 yP_{n-1}+(n-1\mp v)^2P_{n-2}.
$$
The two coefficients $yP_{n-1},P_{n-2}$ are coprime by the
recursion and $P_{n-2}(0)\ne0$. The ratio has a simple pole at a
root of $P_{n-2}$ by the tridiagonal simplicity argument. Thus
the quadratic in $v$ cannot split over $\mathbb C(y)$, proving
irreducibility by primitivity. Specialization back to variable $w$
uses the localized monic factor argument in the linked proof.

After substituting $b=2\rho v$ (an invertible change of rational
function field), lift the two sets of limiting roots in $y$ to
formal series in $\rho$ over a common splitting field. Distinct
roots lift uniquely by the derivative recursion. Coefficient
automorphisms act transitively within each cluster by the previous
paragraph. Hence a proper monic factorization of $Y_0$ could
only consist of two degree-$n$ factors, one per cluster. In that
case the symmetry $(z,b)\mapsto(-z,-b)$ interchanges the factors.

This alternative is impossible. At $\rho_*=-1/n$ exactly column
zero of $V$ vanishes, all row factors survive, and $\det V$ has
a simple zero. The next high coefficient of $Y_0$ is a unit
there. Indeed replacing column zero by
$-b s_0^{2(n-2)}|1\rangle$ leaves a nonzero complementary
minor, since removing row 1 and column 0 from $C(0)$ gives a
Vandermonde after dividing each remaining row by $i+1$. The
columns $j=1,\ldots,n-1$ then have consecutive degrees $j-1$.
By reciprocity there is just one root with a pole there and
one with a zero. Whether a monic factor contains a pole root
is detected by having a coefficient with a pole. All the
other roots are integral at this place by division by the
simple zero and pole pair, and a monic integral polynomial
cannot have a root of negative valuation. The symmetry taking
$b$ to $-b$ and $z$ to $-z$ preserves this place, so the two
putative factors would either both contain a pole or neither
would. This proves transitivity on all roots.

For $n=2$ specialize just $w=0$. The discriminant of the
Laurent determinant as a quadratic in $b$ is
$$
 -4(z-z^{-1})^2 (1+\rho)^2(1+2\rho-\rho^2),
$$
a nonsquare. The Laurent content is a unit and the degree in
$z$ is preserved. This proves irreducibility, and the same
column-zero calculation gives the single pole.

Thus all hypotheses of the logarithmic derivative proof hold.
Apply it with $\rho$ differentiated at fixed $b,w,1/R$, and
lift from $1/R=0$ to the finite rational family. In particular,
on each open simple-crossing box the positive angles and the
constant 1 are linearly independent as functions over the real
constants. For almost all controls and every
$\sigma>n(n+1)-1$ there is $c>0$ with
$\operatorname{dist}(a'\cdot k,2\pi\mathbb Z)\ge c\|a'\|_\infty^{-\sigma}$
for every nonzero integral vector $a'$. The derivative and
sublevel estimates are exactly those of the
[all-even proof](../d7_all_even_20261218/PROOF.md). Any fixed
finite order of nonresonance is open dense in this region,
so rational controls can be used for the quartic test.

Finally the $2n$ simple zero momenta give $n$ slopes of each sign
by periodicity of the inertia. The two members of an inverse pair
are adjoints with the same slope, giving $n/2$ chiral complex
fermions on each side. By the
[free Majorana counting convention](../d7_majorana_20261218/BAND.md)
the leading chiral Virasoro charges are each $n/2$. This conclusion
uses only the leading band.
