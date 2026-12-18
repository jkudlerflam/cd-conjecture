# The Majorana transfer and its roots

This proof concerns the coefficient of $\tau=\lambda^2g^2$ in the
[physical bond](README.md). The [selection proof](SELECTOR.md) derives
the coefficient in a local expansion uniform in ring length. Here $m=M=n+2$,
there are at least three cells, and both outer data bits of every
head-free interval are pinned to zero. Spin operators below have the
usual $Y|0\rangle=i|1\rangle$ convention.

## A two-carrier return on the whole code

For one wall let

$$
 L=|X\rangle\langle0|-i|0\rangle\langle B|,\qquad
 R_0=|A\rangle\langle0|+\xi|0\rangle\langle B|,\qquad
 C=L\otimes I+I\otimes R_0 .
$$

The flank coupling in the all-P wall block is $-\lambda C^\dagger C$.
On $00$ the two-head part, up to the common minus sign, is

$$
 S=\xi|X,B\rangle+i|B,A\rangle .
$$

The left head replaces the **last** data zero and the right head the
**first**. The ordered data remaining on the left are $(0,b_0,\dots,b_{n-1})$
and on the right $(b_0,\dots,b_{n-1},0)$. Head position $j$ counts data
to its left. Multiply a basis state with head A or X by the parity of
these $j$ data, leaving B alone. The walks lose their signs, the switch
at zero is unchanged, and the left X source now carries the full left
cell parity $P_L^{\rm bit}$. The right A source has no prefix.

On the ordered data, define
$\alpha_j=Z_0\cdots Z_{j-1}X_j$ and
$\beta_j=Z_0\cdots Z_{j-1}Y_j$. The real conversion in **either**
direction inserts exactly $\alpha_j$ when the head has position $j$
and there is a datum on its right. This is why the bond flips both
possible input bits. The symbols $X_j,Y_j,Z_j$ denote data Pauli
operators here. The express letter X has no conversion.

Write $H_m$ for the tree with two paths of length $m$ (numbers of
vertices), joined by the switch at their vertices 0. The ordinary
diagonal and hopping are $a,-w$, the express ones $a+2R,-R$ and the
switch is $-1$. The B path has matrix

$$
 B_m=aI+R J_m,\qquad J_m=\operatorname{Lap}(P_m)
      +\rho(|0\rangle\langle0|+|m-1\rangle\langle m-1|).
$$

The Laplacian is degree minus adjacency. At $m=1$ the two endpoint
terms are both present. Denote the four orientations of the pair
Hamiltonian at $g=0$ by the appropriate Kronecker sums of $H_m,B_m$.
Their direct sum is $K_0$. Let $V$ be the unit conversion on the two legs.
The second-order pair term is $-S^\dagger(K_0+gV)^{-1}S$.
Odd powers vanish since both orientations have exactly one A/X head.
The zero-order term is the scalar $-F(m,m)$ of the selector.

At order $g^2$ the two insertions on a **single** leg must return to
the starting orientation. For each orientation separately, reversing
the three real symmetric resolvents gives a symmetric kernel in the two
insertion sites. The sum of the corresponding products of Majoranas
is scalar by $\{\alpha_i,\alpha_j\}=2\delta_{ij}$. The two outer
parities on the X source preserve this result. No equality between the
two species' walks or return weights is needed.

With one insertion per leg the source changes orientation. From
$|X,B\rangle$ to $|B,A\rangle$, the negative resolvent sign and
the conjugate of $i$ give $+i\xi$. The spin product on the two cells
is $\alpha_i P_L^{\rm bit}\otimes\alpha_j$. Its adjoint is its
negative, so the reverse process **adds**. The remaining endpoint
zeros project away any cross term flipping them. Reusing $\alpha,\beta$
for the interior Majoranas and including all preceding cells in each
Jordan–Wigner prefix yields, modulo a scalar,

$$
 K= i\sum_{r,i,j}\alpha_{r,i} T_{ij}\alpha_{r+1,j}
     +iu\sum_{r,i<n-1}(\alpha_{r,i}\alpha_{r,i+1}
                         +\beta_{r,i}\beta_{r,i+1}).                 \tag{1}
$$

The second sum follows from $i\alpha_i\alpha_{i+1}=Y_i X_{i+1}$
and $i\beta_i\beta_{i+1}=-X_i Y_{i+1}$. On a ring the closing sign
depends on global parity, as usual for a spin chain. Equation (1) is
a spin-local claim on all occupations with that convention.

## Formula and limits

For $p=i+1$ and $q=j$, let $G=(s+H_m)^{-1}$ and $B=(s+B_m)^{-1}$.
Define two causal functions by their Laplace transforms

$$
 \widehat l_i(s)=G_{X_{m-1},A_p} B_{m-1,p},\qquad
 \widehat r_j(s)=B_{0,q} G_{A_q,A_0},\qquad
 T_{ij}=2\xi\int_0^\infty l_i(t) r_j(t)\,dt.                         \tag{2}
$$

Indeed express the three successive pair inverses as integrals of the
heat evolution on each leg. At fixed total time the two insertion
orders partition the square of the two insertion times. Thus each
leg gives its own convolution. The factor two counts the adjoint
source, separate from the two orders. The offset $p=i+1$ is essential.

Put $s_0=w/(2a)$ and $q_0=\xi/[a(m+1)R(2\rho R)^2]$. In the ordered
limits $R\to\infty$, $\rho\downarrow0$ and finally
$w\downarrow0$,

$$
 T_{ij}/(q_0s_0^{i+j+1})\longrightarrow
 C_{ij}=\binom{i+j+1}{j}.                                          \tag{3}
$$

Here and below the cell size is fixed for every limit. The three steps are as follows.

1. In Parseval's integral of (2), $R B(i\omega)$ tends to $J_m^{-1}$
   and is bounded in norm by $\|J_m^{-1}\|$. The express matrix
   $X_m$ has diagonal $a+2R$ and off-diagonal $-R$. Eliminating it gives
   $G_{X_{m-1},A_p}=R^{m-1}G_{A_0,A_p}/\det(s+X_m)$ by the endpoint
   cofactor. The ordinary block tends to the inverse of
   $s+aI-w\operatorname{Adj}(P_m)$, since the express inverse vanishes
   at fixed $m$. At $s=i\omega$,
   $(m+1)R^m/|\det(s+X_m)|\le1$ and the complex ratio with the
   determinant tends to one. Indeed the length-$m$ tridiagonal
   matrix with diagonal 2 and off-diagonal $-1$ is positive and has
   determinant $m+1$. The remaining two ordinary resolvent factors
   have uniform $O((1+|\omega|)^{-1})$ bounds by the gap.
2. Both endpoint rows of $2\rho J_m^{-1}$ tend to the row of ones
   as $\rho\downarrow0$. For example
   $(J_m^{-1})_{0j}=[1+\rho(m-1-j)]/[\rho(2+\rho(m-1))]$, from
   the linear difference equation with unit flux at 0. This and the
   previous bounds justify the limits under the integral.
3. For the ordinary path, the endpoint heat entry at distance $j$,
   divided by $w^j$, tends to $e^{-at}t^j/j!$ by the unique shortest
   walk. The walk series for $0<w\le1$ after division is dominated
   by $e^{-(a-2)t}$. The integral of the product at distances
   $i+1,j$ is $(2a)^{-i-j-2}\binom{i+j+1}{j}$, giving (3)
   with the stated prefactors.

## A uniform rule for splitting the momentum coincidences

Take $n=p-1$ with $p$ an odd prime bigger than 41. The same argument
works when $p>3$ and $3^j\not\equiv\pm1\pmod p$ for $1\le j\le4$
with $p$ prime. Write $J_{i,i+1}=1$, $J_{i+1,i}=-1$ for the skew
path. Choose one nonzero real $h$ and put

$$
 u=q_0 s_0^{2n-2} h.
$$

The beta block of (1) is gapped since $J$ is invertible for even $n$.
Apart from a conventional factor of two, the alpha symbol is
$i(zT-z^{-1}T^t+uJ)$, $z=e^{ik}$. Divide by $q_0 s_0$ and apply
congruence by $\operatorname{diag}(s_0^{-i})$. This preserves zero
momenta and inertia, without preserving physical velocities. The
limiting real Laurent matrix inside $i$ is

$$
 zC-z^{-1}C^t+hJ_{\rm last},
$$

where only the last skew link survives. With
$L_{ij}=\binom ij$ for $i\ge j$ and $N$ the upper shift, Vandermonde's
identity gives $C=L(I+N)L^t$. Congruence by $L^{-1}$ leaves the
last skew link unchanged. The tridiagonal determinant at $h=0$
satisfies $P_r=(z-z^{-1})P_{r-1}+P_{r-2}$, with $P_0=1$,
$P_1=z-z^{-1}$. Its value at even $r$ is
$\cos((r+1)k)/\cos k$ with removable singularities. The perturbed
last link therefore gives the determinant

$$
 \frac{\cos(pk)+(2h\cos k+h^2)\cos((p-2)k)}{\cos k}.                 \tag{4}
$$

At $h=0$ there are exactly $2n$ simple roots. Representatives in
$(0,\pi)$ are $k_l=\pi/2-l\pi/p$ and $k'_l=\pi-k_l$ for
$1\le l\le(p-1)/2$. The others are their negatives. They persist
as real angles for small $h$. At zero each representative and its
partner near $\pi-k_l$ have the **same** derivative

$$
 \dot k_l=\dot k'_l=4\sin k_l\cos^2 k_l/p
 = [\cos(l\pi/p)-\cos(3l\pi/p)]/p .                                 \tag{5}
$$

Suppose a momentum relation
$\sum_l(a_l k_l(h)+b_l k'_l(h))\in2\pi\mathbb Z$
with integral coefficients of total absolute weight at most four
holds at zero and has zero derivative there. The numbers
$\cos(l\pi/p)$ for $1\le l\le(p-1)/2$ are rationally independent.
Indeed for $\zeta=e^{2\pi i/p}$ they are
$(-1)^l(\zeta^{dl}+\zeta^{-dl})/2$ with $d=(p+1)/2$.
The nonzero residues occur once each. A rational relation gives a
degree at most $p-1$ polynomial vanishing at $\zeta$ with zero
constant term. The minimal polynomial is $1+\cdots+x^{p-1}$ by
Eisenstein after the shift by one, proving the assertion.

Tripling the index acts on this basis by a signed permutation with
cycles of length greater than four, since its permutation is
multiplication by three modulo $p$ up to sign. By (5) a nonzero
vector $(a_l+b_l)$ would have to occupy an entire cycle. Thus
$b_l=-a_l$ and $\sum|a_l|\le2$. The remaining relation at zero
requires $\sum l a_l=0\pmod p$, impossible for one or two signed
indices in this range after cancellations. Consequently every
nontrivial relation of weight at most four is absent for all
sufficiently small nonzero $h$. There are finitely many to check at
each $p$.

Choose such $h$, then sufficiently small positive $w$, sufficiently
small positive $\rho$, sufficiently small positive $\xi$ for the scalar
test, and sufficiently large finite $R$, in that order. The strict simplicity and separation
persist by (3), by continuity of (4) as a determinant and by the
Laurent degree bound. Increasing $R$ also gives the scalar wall test.
The normalization cancels $\xi$ from (3) exactly. All choices can be rational.

## Counting

The $2n$ simple zeros have $n$ slopes of each sign by periodicity
of the inertia. A real Majorana field relates $k$ and $-k$ by adjunction,
with the same slope. Thus the free theory has $n/2$ complex right
branches and $n/2$ complex left branches, or $c_L=c_R=n/2$.
For each simple crossing one obtains the chiral free-fermion kinetic
operator by linearization. In the convention $\psi(z)\psi^\dagger(0)
\sim1/z$, the complex field splits into two independent real ones.
For each real field the double contraction of $-:\psi\partial\psi:/2$
with itself gives $1/(4z^4)$, hence $c=1/2$. The parity constraint
changes the allowed spin structures and zero modes. It does not
duplicate the local stress tensors. Velocities need not agree.

Of the $2n(2n+1)/2$ unordered sums with repetitions, the $n$ conjugate
pairs give the same zero. All others are different, including doubles,
so there are $2n^2+1$ values. Equivalently, in the derivative-free
translation-invariant quartic sector momenta cancel pairwise and
only density products can survive after normal ordering. This is a
statement about the free expansion point. It leaves stability at fixed
couplings and the microscopic Virasoro identification open.
