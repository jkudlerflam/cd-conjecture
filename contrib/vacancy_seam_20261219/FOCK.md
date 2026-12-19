# Kinetic and translation identities for the charge insertion

**[Proved.]** Use the [one-particle insertion](ISOMETRY.md)
on the physical line. Let $J_x$ insert two positions
starting at $x$, with one additional particle. Precisely,
translate $V$ and both missing vectors by $x$ to get
$V_x=S^x V S^{-x}$ and $\eta_{\pm,x}=S^x\eta_\pm$.
On ordinary fermionic Fock space put
$$
   J_x=(-1)^n a^*(\eta_{-,x})\Gamma(V_x)
                \quad\text{on the $n$-particle space}.
$$
Here $\Gamma$ is exterior second quantization, $a^*$
creation and $a$ annihilation. The maps $J_x$ are
isometries. Put $H_0=d\Gamma(h)$ with $h=-S-S^*$.
Then both operators
$$
             H_0 J_x-J_x H_0+(4/\pi)J_x,\qquad
                            J_{x+2}-J_x                         \tag{7}
$$
are absolutely convergent sums or integrals of terms
$$
                      d(f)^*\,U J_x\,d(g).                     \tag{8}
$$
On the positive band $d(g)=a(g)$, and on the negative
band $d(g)=a^*(g)$. In each term the packets $f,g$
belong to the same band and are centred about $x$.
The $U$ are unitary, number preserving, and approximable
in norm by charge operators supported at bounded
distances from $x$. The coefficients obey the following
bounds for any fixed number of packet derivatives.

* At comparable scales $\delta$ the sum of absolute
  weights is at most $C\delta^2$ per dyadic scale.
* For the remaining pairs $\delta,\delta'$ the weights
  can be bounded by $C_b\delta^b(\delta')^b$ for any
  preassigned finite $b$. The comparability constant
  may depend on $b$.

Moreover $U J_x$ has a norm-convergent expansion in
ordinary finite-degree field products following a bare
insertion, with absolute sums weighted by every fixed
exponential of the degree. All these bounds are uniform
under translations. For the kinetic identity $U=I$.
This is a free algebra statement about both ways the
kinetic energy changes when the insertion follows a cut.
The formulas can also be read on finite occupation words
and extended by the indicated norm bounds.

## Kernel estimates needed below

The stronger off-scale decay follows by taking a
longer Taylor expansion in [the polar step](ISOMETRY.md#polar-normalization).
For any integer $b\ge2$ expand the inverse square root
through order $2b-1$ and write the remainder $E^b C_b E^b$
with $C_b$ bounded. Each finite power $E^k$ has smooth
kernels between comparable scales of weight
$O_k(\delta^k)$ by integrating the intervening packet
products. Constants in comparability may grow with
$k$. The two outer powers in the remainder give the
stated arbitrary-pair bound. This proves the two
estimates for $[h,V]$ and $[S^2,V]$ by (1), since
the commutation costs another scale on comparable
patches. The isometry $V$ and its adjoint preserve
packet bounds up to comparable patches and remainders
with the same arbitrarily high powers at both scales.
More explicitly $T,T^*$ preserve them by rule 2, the
finite powers of $E$ do so by rule 1, and applying
$E^b C_b E^b$ to a packet on scale $\delta$ gives a sum
of packets on scales $r$ with weights $O_b((\delta r)^b)$.
Take sufficiently many derivatives in these rules
before each of a bounded number of compositions.
The missing vectors have such expansions with weights
$O_b(\delta^b)$ by their flatness.

## Kinetic identity

Work at $x=0$ and suppress its index. The sign in
$J$ gives the positive intertwining formulas
$a^*(Vf)J=Ja^*(f)$ and $a(Vf)J=Ja(f)$. For the bare
map $T_b$ with position zero filled this means simply
inserting an occupied and an empty site in that order,
with positive matrix element on ordered configurations.
Indeed the minus signs on translated right particles,
the sorting sign from creation on the left, and
$(-1)^n$ cancel.

Write $D=hV-Vh$. On finite sectors the kinetic
commutator is
$$
 \sum_{i,j} D_{ij} a^*(i)J a(j)
 +\langle\eta_-,h\eta_-\rangle J+
                a^*(VV^*h\eta_-)a(\eta_-)J .                  \tag{9}
$$
Here $i,j$ denote orthonormal output and input
one-particle vectors in the same band. This follows
by applying $h$ to each wedge factor in turn,
including the inserted particle. The positive-band
part of the sum already has form (8). In the negative
band take the output basis to be the image basis and
$\eta_-$. The creation on the missing occupied vector
immediately after $J$ gives zero. On the image use
the intertwining relations and exchange creation
and annihilation by the CAR. The scalar produced is
$\operatorname{Tr}(\Pi V^*D\Pi)$, and the remaining
image term uses $-\overline{D_{ij}}a(i)J a^*(j)$,
since $V^*D$ is Hermitian. The last term of (9)
is exactly the same expression for $i=\eta_-$ by
anticommuting the two fields. Thus the nonconstant
terms are (8) with the packet expansions of $D$.
These manipulations extend by trace norm from finite
sums, including the scalar contraction.

The total scalar equals $-4/\pi$. In fact with
$h_-=h\Pi$ it is
$$
   \operatorname{Tr}(V^* h_- V-h_-)
                 +\sum_{\sigma=\pm}\langle\eta_\sigma,
                                             h_-\eta_\sigma\rangle.
$$
The trace exists by the commutator estimate. This
sum is unchanged on replacing $V$ by $T_b$ and
the missing vectors by $e_0,e_1$. Indeed the
unitary $W$ carrying the bare columns and missing
vectors to the new ones differs from identity by
a trace-class operator. The difference of the two
sums is $\operatorname{Tr}(W^*h_-W-h_-)=0$ by cyclicity.
For the bare shift the trace term has zero diagonal
in position. Each missing site contributes
$\int_{-\pi/2}^{\pi/2}(-2\cos k)\,dk/(2\pi)=-2/\pi$.
This proves the first formula of (7).

## Displacement and its phase

Let $R=V_2 V^*+\sum_\sigma|\eta_{\sigma,2}\rangle
\langle\eta_\sigma|$. This is a band-preserving unitary
and $J_2=\Gamma(R)J$. The estimates for $[S^2,V]$
give the two packet bounds for $R-I$ on writing it
as $(V_2-V)V^*$ plus the missing-column differences.
In particular $R-I$ is trace class. The vacuum
phase is important here. We claim
$$
                          \det(R|_{\Pi})=1.                    \tag{10}
$$

In each of the two bands use the basis
$w_n=\sqrt2\,{\bf1}_{\rm band}e^{2ink}$, $n\in\mathbb Z$.
Take the comparison isometry $V^0$ acting as
$w_n\mapsto w_n$ for $n<0$, $w_n\mapsto-w_{n+1}$
for $n\ge0$, with the two missing vectors $w_0$.
Then $R^0$ maps $w_0\mapsto w_1$, $w_1\mapsto-w_0$
in each band, and fixes all other basis vectors.

To compare, $V^0-T_b$ is trace class. It is $\phi$
times the difference between the two-band nonnegative
index projection and $P$. Within one band its kernel
off the diagonal before multiplying by $\phi$ is
$$
         \frac{2}{1-e^{2i(k-l)}}-\frac{1}{1-e^{i(k-l)}}
                    =\frac{1}{1+e^{i(k-l)}} .
$$
The diagonal distribution cancels since both
projections have the same local half-identity and
principal singularity. Equivalently use the geometric
series with radial factors $r^2$ and $r$ before
passing to the limit on compact subintervals.
Across bands just use $-1/(1-e^{i(k-l)})$. Singularities
can occur only at corner pairs. Split the arguments
into the same dyadic patches of sizes $\delta,\delta'$.
Near a singular corner the denominator is comparable
to $\delta+\delta'$, so the kernel after multiplication
by $\phi$ has weight
$O(\sqrt{\delta\delta'}\,\delta/(\delta+\delta'))$
with scaled derivatives. Away from the corners the
bound is immediate. These weights are summable.
The identity holds first on test functions avoiding
the endpoints, then on the whole space by density.

The band-preserving unitary $W_0$ carrying the $V^0$
columns and missing vectors to those of $V$ thus
differs from identity by a trace-class operator.
Now $R=S^2 W_0 S^{-2} R^0 W_0^*$. Multiplicativity
and unitary invariance of the Fredholm determinant
give (10), since $S^2$ preserves the band. These
properties also follow by finite-rank approximation
in trace norm.

## Factoring the displacement

Choose a skew-adjoint spectral logarithm $B$ of $R$
in the interval of angles $(-\pi,\pi]$. It is trace
class and band preserving. Put
$U_t=e^{-t\operatorname{Tr}(\Pi B)}\Gamma(e^{tB})$,
$0\le t\le1$. By (10), $U_1=\Gamma(R)$. Therefore
$$
 J_2-J=\int_0^1 U_t
            \left(d\Gamma(B)-\operatorname{Tr}(\Pi B)\right)J\,dt .
$$
Normal ordering on the two bands gives one creation
and one annihilation of particles or holes. Move
the right annihilation through $J$ by applying $V^*$
to its packet. The two missing directions give zero
for the corresponding annihilations. Move the left
creation past $U_t$ by transforming its argument by
$e^{tB}$. This gives (8).

Both $B$ and $e^{tB}-I$ satisfy the same packet
bounds as $R-I$, uniformly in $t$. Indeed use their
spectral Taylor polynomials in $R-I$ at the identity
through any fixed order, leaving a bounded spectral
function between two large powers of $R-I$. The
possible jump at $-1$ only affects the bounded
remainder away from the identity. To detail the
weight bookkeeping, a power of order $b$ has row
weight $O_b(\delta^{2b})$ at scale $\delta$ for
the part with comparable steps throughout. If a
step is off scale, take its decay exponent at least
$2b$ in the original expansion. The first such step
then gives the same row bound by summing over all
remaining scales. The column statement is identical.
This suffices for the arbitrary-pair estimate on the
remainder. Finite products keep the two types of
bounds by the same reasoning. These observations
also justify the two packet changes at the ends
of (8).

Finally $J=\Gamma(W)J_{\rm bare}$. For either of
the one-body unitaries $W,e^{tB}$ write its
difference from identity in an orthonormal eigenbasis
with eigenvalues $z_i-1$. Its second quantization is
the norm-convergent product
$\prod_i(1+(z_i-1)a^*(i)a(i))$. The absolute weights
after multiplying a word of degree $d$ by $e^{c d}$
sum to at most $\exp(e^{2c}\sum_i|z_i-1|)$.
This is bounded uniformly here. Approximation by
finite products of compactly supported fields proves
the stated norm locality, also uniformly in $t$ by
norm continuity and compactness. All statements
concern the relative operators. The infinite half-line
translation itself is not norm approximated by a
finite translation.

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
