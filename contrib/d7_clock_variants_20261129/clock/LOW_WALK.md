# An all-length obstruction for fixed left and right conversion weights

2026-11-29. **[Proved for the leading selected-sector quadratic coefficient.
Independently derived and checked by a second AI agent.]** For every fixed
payload length $n\ge1$, a balanced port and any fixed left and right
conversion weights $(r,\ell)\ne(0,0)$ give **zero Fermi roots for even
$n$ and exactly two simple Fermi roots for odd $n$** once the common
active walk is sufficiently small. A one-sided conversion, including the
previous seven-letter bond, is covered. The weak onsite and payload-swap
backgrounds are set to zero.

The result uses the physical endpoint ordering and the full-Fock
coefficient. A complex relative conversion phase can be a physical flux,
and the proof includes it. A change of vacuum clock that only changes the
vacuum energy and port visibility cannot remove the obstruction. A
walk-dependent ratio of the conversions, unequal carrier generators,
finite walks outside the proved interval, and additional background
operators are separate cases. The proof also extends to shared positive
active-clock profiles, including a physical endpoint bias. [Biased-clock
proof and finite checks](ACTIVE_BIAS.md)

## Physical bond and coefficient

The alphabet is $L_0,L_1,R_0,R_1,W,A,B$. Write one copy of each following
matrix unit plus its Hermitian conjugate on every nearest-neighbour bond.

| Input | Output | Coefficient |
|---|---|---|
| $W R_b$ | $L_b W$ | $-t_W$, $b=0,1$ |
| $A R_b$ | $L_b A$ | $-w(-1)^b$, $b=0,1$ |
| $B R_b$ | $L_b B$ | $-w$, $b=0,1$ |
| $WW$ | $BA$ | $+\lambda$ |
| $WW$ | $AB$ | $-\lambda$ |
| $A R_1$ | $B R_0$ | $g r$ |
| $L_1 A$ | $L_0 B$ | $g \ell$ |

Take $t_W>0,w>0,g,\lambda$ real, $r,\ell$ complex. The diagonal
part is the symmetric bond split of
$\nu(P_W+P_A+P_B)+\Delta(P_A+P_B)$, with the optional penalty
$K\sum_{b,c}|L_b R_c\rangle\langle L_b R_c|$, $K\ge0$.
These are ten Hermitian transition supports when both conversions are
present, twenty directed off-diagonal matrix units. The one-sided
version has nine supports. The additions relative to the one-sided
model without background terms are one Hermitian support and a relative
complex amplitude. The walk scale of $A,B$ is allowed to differ from
that of $W$. For nonzero $r$, its phase can be absorbed into a head
phase and its modulus into $g$. One independent complex ratio remains
for the extra conversion.

Each move preserves the count of $LR$ pairs, the frozen boundaries
$[x_i\notin L][x_{i+1}\notin R]$, head number and the additive charges
$0,2,0,2,0,-1,1$ in the displayed state order. A legal cell has $j$
left data bits, one head, and $n-j$ right data bits at positions
$j=0,\ldots,n$. For a vacuum clock of energy $e_v$, let
$v_j$ be its normalized bit-independent clock ground vector, with
$v_0v_n\ne0$. The table gives the flat path vacuum. One can also
use a bit-independent vacuum-only clock modification with the stated
properties. The charged one-cell Hamiltonian in the parity gauge and
relative to the vacuum energy is

$$
H=a I-w A_{n+1},\qquad a=\Delta-e_v>0 ,
$$

where $A_{n+1}$ is the adjacency of the path on $0,\ldots,n$.
The two charged species have exactly the same real $H$. Use
$2w<a$, which always holds far enough into the limit at fixed $a$.
The physical $\Delta$ stays fixed across competitor lengths.

Multiply each $A$-word by the parity of its already crossed bits. The
right conversion acts on mode $i$ as $r f_i P_i$, where $P_j$
projects on clock position $j$. For the left conversion the occupied
bit being removed has already been crossed. This contributes a minus
sign and gives $-\ell f_i P_{i+1}$. Thus the $A\to B$ conversion
acts on the **whole Fock code** by
$\sum_i f_i(rP_i-\ell P_{i+1})$. The reverse conversion is its adjoint.

Set $K(t)=\exp(-tH)$, and define the real return filters and the
weighted conversion filters

$$
F_d^e(t)=\int_0^t K_{ed}(t-u)K_{de}(u)\,du,\qquad
G_i^e(t)=r F_i^e(t)-\ell F_{i+1}^e(t).
$$

After removing $\lambda^2g^2|v_n v_0|^2$, the two-conversion
coefficient of $f^\dagger_{x,i} f_{x+1,j}$ is

$$
T_{ij}=-\int_0^\infty \overline{G_i^n(t)}G_j^0(t)\,dt. \tag{1}
$$

Indeed, with $R=(H\otimes I+I\otimes H)^{-1}$ and $u=R|n,0\rangle$,
the real undressed endpoint integral
$\int F_i^n F_j^0$ equals
$2[(P_i\otimes I)u]^T R[(I\otimes P_j)u]$. Split the two
conversion times according to their order in the two Dyson insertions.
Each ordering is the same three-resolvent matrix element by time
reversal. The opposite signed $BA,AB$ ports give the overall minus
sign. The two same-cell contributions with opposite initial head
species have equal weights because the port moduli match. Their real
propagators are transposes under time reversal. With the conjugate
conversion weights included, normal ordering uses
$f_i^\dagger f_j+f_j f_i^\dagger=\delta_{ij}$, leaving only a
scalar. The bulk symbol at this coefficient is therefore exactly

$$
h(k)=e^{ik}T+e^{-ik}T^\dagger . \tag{2}
$$

The order $\lambda^2g^0$ contributes a scalar and the single-conversion
coefficient vanishes. A direct check of the physical word matrix on the
entire two-cell Fock source is in the [independent audit](../audit/).
The balanced-port hypothesis matters for the same-cell cancellation.

## Shortest walks determine a positive moment minor

Set $x=(w/(2a))^2$, and write $f_d=F_d^0$. Reflection gives
$F_i^n=f_{n-i}$. To leading order, traversing $d$ links in each
direction gives

$$
f_d(t)=w^{2d}e^{-at}\frac{t^{2d+1}}{(2d+1)!}
     + O(w^{2d+2})\quad\text{at fixed }t.
$$

The leading coefficient in $\int f_d f_e$ can be integrated directly.
The remainder has a convergent expansion near $w=0$ because the
three finite pair-clock resolvents in (1) have Neumann series converging
for $2|w|<a$. Each return has an even number of steps because its graph
is a path. Consequently

$$
\int_0^\infty f_d(t) f_e(t)\,dt
 =(2a)^{-3} x^{d+e}\big[C_{de}+O(x)\big],\qquad
C_{de}=\frac{(2d+2e+2)!}{(2d+1)!(2e+1)!}. \tag{3}
$$

Here all expansions are at fixed $n$. Index the left cell by
$d_i=n-1-i$, the distance from its last bit. Define the shifts and
the complex constant $c$ by the following table.

| Rung choice | $b$ | $d$ | $c(2a)^3$ |
|---|---:|---:|---|
| $r\ell\ne0$ | 0 | 0 | $\overline\ell r$ |
| $r\ne0,\ell=0$ | 1 | 0 | $-\lvert r\rvert^2$ |
| $r=0,\ell\ne0$ | 0 | 1 | $-\lvert\ell\rvert^2$ |

The emission and absorption filters are
$G_i^n=r f_{d_i+1}-\ell f_{d_i}$ and
$G_j^0=r f_j-\ell f_{j+1}$. Equations (1)–(3) give

$$
T_{ij}=c\,x^{b+d+d_i+j}\big[M_{d_i,j}+O(x)\big],\qquad
M_{uv}=C_{u+b,v+d}. \tag{4}
$$

When $r\ell\ne0$, holding their ratio fixed ensures that the other
three products really are smaller. The same hierarchy also holds for
fixed one-sided conversion without invoking this comparison.

Every leading square minor $M_{0:s,0:s}$, with half-open indices, has
positive determinant. Removing its positive row and column factorials
leaves the Gram matrix of $1,t^2,\ldots,t^{2(s-1)}$ for the positive
measure $t^{2b+2d+2}e^{-t}dt$ on $(0,\infty)$. In particular its
determinant ratios are strictly positive also when $b\ne d$, although
the unscaled $M$ is then nonsymmetric.

## Pairing the two ends of the cell

Write $s_i=\min(i,n-1-i)$ and $E_{ii}=x^{s_i}$. Remove the common
positive scalar $x^{b+d}$ and conjugate the quadratic form by
$E^{-1}$, i.e.

$$
\widehat h(k,x)=x^{-b-d} E^{-1}h(k)E^{-1}. \tag{5}
$$

This nonsingular positive congruence at finite $x>0$ preserves zeros.
Physical velocities use the original orthonormal code metric.

Order the left half $0,\ldots,m-1$ by distance from the left endpoint
and the right half $n-1,\ldots,n-m$ by distance from the right endpoint,
where $m=\lfloor n/2\rfloor$. Equation (4) divided by $E_{ii}E_{jj}$
and the common $x^{b+d}$ has exponent
$(d_i-s_i)+(j-s_j)\ge0$. Equality holds precisely for a row on the
right half or center and a column on the left half or center. All other
entries are $O(x)$. Put $K=M_{0:m,0:m}$, $z=c e^{ik}$.
For even $n=2m$, the limit in the order (left,right) is

$$
\widehat h(k,0)=
\begin{pmatrix}0&\overline z K^T\\ z K&0\end{pmatrix}.
$$

This is invertible for every $k$, with a strictly positive least
singular value independent of $k$. Entry convergence is uniform,
so (2) has no Fermi roots for all sufficiently small $x>0$.

For odd $n=2m+1$, order the center last. Write
$u=M_{0:m,m}$, $v=M_{m,0:m}$ as a column and row, and $s=M_{mm}$.
The full limit is

$$
\begin{pmatrix}
0&\overline z K^T&\overline z v^T\\
z K&0&z u\\
z v&\overline z u^T&2s\,\mathrm{Re}(z)
\end{pmatrix}. \tag{6}
$$

The joint edge block stays uniformly invertible at small $x$. Its
Schur complement on the center converges in $C^1(k)$ to

$$
2\mathrm{Re}(z)\,[s-vK^{-1}u]
 =
2\mathrm{Re}(z)\,
\frac{\det M_{0:m+1,0:m+1}}{\det K}. \tag{7}
$$

The ratio is strictly positive. For $n=1$ the edge blocks are empty
and (7) means $2 M_{00}\mathrm{Re}(z)$. The $C^1$ convergence
follows directly from the linear dependence on $e^{\pm ik}$, uniform
invertibility of the edge block, and finite-dimensional differentiation
of the inverse. The limit has two simple zeros. Away from two disjoint
small neighborhoods it has a positive absolute minimum. Within each
neighborhood its derivative has fixed nonzero sign and its endpoint
values have opposite signs. These properties persist. Thus (2) has
exactly two determinant-simple Fermi roots for small finite $x$, with
one physical zero eigenvalue of nonzero slope at each. The identity
$h(k+\pi)=-h(k)$ pairs the roots. This establishes the claimed
parity count for all fixed $n$.

## Finite discriminator and scope

The accompanying [standard-library check](check_rungs.py) constructs both
charged paths and their tensor-sum inverse using exact rational arithmetic.
It computes $(1+t^2)^n\det h(2\arctan t)$ by interpolation in
Gaussian rationals, verifies the $k=\pi$ projective endpoint and
counts real roots by a rational Sturm chain. The source $R|n,0\rangle$
and all $n+1$ clock positions are retained. At $t_W=1,a=2,w=1/4$,
$x=1/256$, the explicitly chiral $r=1,\ell=1/2+i$ has

| $n$ | Sturm variations at $-\infty$ | At $+\infty$ | Simple real roots |
|---:|---:|---:|---:|
| 1 | 2 | 0 | 2 |
| 2 | 2 | 2 | 0 |
| 3 | 4 | 2 | 2 |
| 4 | 4 | 4 | 0 |

For $n=3,4$ the same counts hold at $(r,\ell)=(1,0),(0,1),(1,1),(1,-1)$.
All twelve checked polynomials are square-free. The integer coefficients,
controls and Sturm counts are in [check_rungs.json](check_rungs.json).
The one-sided path at $n=2,a=2,w=1$ first reproduces the earlier
seven-state rational hopping matrix. Reproduce from the repository root
with `python3 contrib/d7_clock_variants_20261129/clock/check_rungs.py`.

For the flat neutral clock these diagnostics use
$\Delta=2-2\cos[\pi/(n+2)]$, fixed on all physical ring lengths
for the chosen member. At $\lambda=0$, $w\le t_W$ and
$\Delta>|g|(|r|+|\ell|)$, each charged cell costs more than a
vacuum cell of the same length. The unperturbed difference is
$\Delta+2(t_W-w)\cos[\pi/(m'+2)]$ on a cell with $m'$ bits, and
each of the two conversions is a matching of norm at most its modulus.
The earlier flat-vacuum head chemical-potential selector can therefore
be applied at zero port. Selection at nonzero port, higher-order
matching and the microscopic infrared theory are open. The limiting
argument selects $w_n$ at each finite $n$, independent of chain length.
Its threshold can depend on $n$. It also leaves open choices of $\ell/r$ that vanish or
diverge with $x$, which can cancel a leading moment minor.

Derivation and exact Sturm code by OpenAI Codex agent `/root/d7clock`,
GPT-6.2 Astra, max reasoning. Independent derivation and full-Fock
finite-word check by `/root/d7audit`, same model and setting. The
team manager independently obtained the endpoint pairing. There has
been no independent human review. All computations here used local
finite coefficient calculations.
