# Asymmetric hops give linear crossings on the four-state bond

**[Computer-assisted proof, fixed-ring leading coefficient.]**
The [simultaneous contact](JUNCTION.md) can give a gapless
payload. At the explicit parameters below, all sufficiently
large compatible fixed rings select **two** data bits per
six sites. The first data splitting is a free Majorana
chain with two slopes of each sign and hence leading
Virasoro $c_L=c_R=1$. The crossing test is strict and
persists on an open neighborhood of the four real walk
parameters, mass and price. This is a finite member.
There is no claim of unbounded charge or of a fixed-coupling
microscopic conformal limit.

## Eight reversible moves

In [bond (14)](JUNCTION.md#physical-bond) use the same
four physical letters, penalties, source and Bell state.
Take $\mu=2,m=-5,e=1$ and replace the walk by these
entries and their adjoints on every nearest-neighbor bond.
The two amplitude columns are for the two values of $s$.

| Input | Output | $s=0$ | $s=1$ |
|---|---|---:|---:|
| $H_s$ | $X_{1-s}X_s$ | $-2$ | $6$ |
| $H_s$ | $X_{1-s}X_{1-s}$ | $-6$ | $4$ |
| $Y_{1-s}Y_s$ | $H_s$ | $2$ | $6$ |
| $Y_{1-s}Y_{1-s}$ | $H_{1-s}$ | $-6$ | $-4$ |

Keep $L=6J,\ J\ge3$, take $U\to\infty$ and then
$\lambda\downarrow0$ at fixed length. The generic literal
counts stay eight diagonal bond entries and 19 reversible
pairs. The wrong XY exchange relative to the first walk
entry has magnitude ratio $U/4$ after removing shifts and
a common scale. With the other displayed ratios fixed
only $U,\lambda$ are varied. In the extended family the
walk has four real entries before removing the common
scale, for eight real controls overall including the mass,
price, $e$ and two scales.

By the [path rule](README.md#path-identification), in
the prefix gauge the **forward** matrix (output species
first) for crossing bit $i$ is
$$
         E_i=\begin{pmatrix}2I&4\alpha_i\\-6\alpha_i&6I\end{pmatrix}.
                                                               \tag{19}
$$
Indeed the ordinary amplitudes for incoming bit $d$ are
$h_{00}(-1)^d,h_{11}$ in the physical basis. The two flips
$0\to1,1\to0$ have amplitudes $h_{10},-h_{01}(-1)^d$.
The gauge adds precisely the prefix Z string to a flip.
Here $h$ is the real matrix of (19) with the $\alpha_i$
replaced by one. These rules specify the four-parameter
variation. Hermiticity uses $E_i^t$ on a backward step.

## Why the payload calculation survives

The real algebra of $Z_c,\Gamma_i=X_c\alpha_i$ for one
fresh edge is the two by two real matrix algebra with
$Z_c,\Gamma_i$ represented by $Z,X$. In particular
$E_i$ represents $h$. Real symmetric matrices in it are
in the scalar-plus-vector span. For any earlier individual
vector direction $q$ anticommuting with $Z_c,\Gamma_i$,
$$
          E_i q E_i^t=(\det h)q,\qquad
          E_i^t q E_i=(\det h)q .
$$
For example passing $q$ through $E_i$ replaces $h$ by
its cofactor matrix. Thus the terminal Schur recursion
remains scalar plus vector, including either of the
[extra terminal turns](PAYLOAD.md#two-extra-clifford-generators).
For the common-coordinate argument each $E_i$ and
$E_i^t$ also factors into invertible scalar-plus-vector
matrices. Use real polar decomposition of $h$.
Its orthogonal factor is a product of reflections,
each a symmetric real matrix. Therefore the rotation
transport used in [the projection](PAYLOAD.md) applies
factor by factor. Strict lowering on adding an edge
follows from invertibility and nonzero terminal amplitude
of a ground vector, by the two-site Rayleigh argument.
A zero terminal amplitude would force zero throughout.

We check the ground multiplicity and the nonzero
species-zero weight below. The one-cell scalar proof
and the determinant contraction then give exactly
[coefficient (17)](PAYLOAD.md#the-first-nonconstant-coefficient)
with the replacement
$$
 B=\int_0^\infty f_n(s) f_0(s)^t\,ds .
$$
The reflection factorization used in (18) is no longer
assumed. For $n=2$ the single spectator coupling is
nonzero since $p_1<1$ by nonzero terminal amplitude.

## Spacing and arithmetic certificate

Run `python3 first.py` here with NumPy in under one second.
[Certificate](first.py), [output](first.txt).
The energy of the path with two bits, excluding price,
is in $(-10.542,-10.541)$. For any other length $k$
the lowest price-free energy exceeds
$-2-(71/50)(k+4)$. For $k\ge12$ this follows from the
row norm bound $5+2\|h\|\le5+2\sqrt{92}<5+2(48/5)$.
For $k=0,\ldots,11$ except 2 the script checks positivity
of $K_k-yI$ for the given threshold $y$ by exact rational
Schur steps. Explicitly, for terminal species diagonals
$r,t$ and squared length $q$ of the other vector part,
require $r>0$ and $D=rt-q>0$, beginning at
$(-5-y,5-y,0)$. With $a=t/D,b=r/D$ replace them by
$$
       -5-y-4a-16b,\quad 5-y-36a-36b,\quad
                 q(36/D)^2+(12a-24b)^2 .
$$
This is (19) applied to the previous inverse. Including
price, the chosen energy per site is below $-71/50$.
Summing over cells proves strict selection. Uniform
group sectors have zero energy and unused wall states cost
one extra unit. The margin in energy per site is uniform
over lengths.

For the chosen path use $\alpha_1=X,\alpha_2=Z$ on
one data qubit. Two anticommuting involutions on the
physical two-bit data give two identical copies of this
representation, by diagonalizing the second and matching
the two signs by the first. For the 12 by 12 walk $K$
the script checks $p(K)=0$ exactly with
$$
         p(x)=x^6-259x^4-640x^3+13587x^2+32640x-89425.
$$
Sign changes isolate the six roots in unit intervals
beginning at $-11,-10,-5,1,7,15$. Bisect with rational
endpoints and form the projectors
$P_i=\prod_{j\ne i}(K-x_j I)/(x_i-x_j)$.
Integer intervals with unit $10^{-42}$ and outward
rounding enclose every subsequent operation. The traces
lie between 1.99 and 2.01, so the ranks are two.
Restoring both copies gives the required ground dimension
four. At the left species-zero inclusion $W$, the ground
projector has $W^t P_0 W=q_0 I$ by the terminal form,
with $q_0>0$ verified.

For $j=0,2$ take $V_j$ to be the four rows at position
$j$ of $P_0 W$. On these same rows and columns take
the block $P_{i,j}$ of the $i$-th spectral projection.
The coefficients in $X,Z$ of
$$
        q_0^{-1} V_j^t P_{i,j} (Y_c/i_{\rm im}) V_j ,
             \qquad i_{\rm im}=\sqrt{-1},\quad i=1,\ldots,5
$$
are precisely the real vectors multiplying
$\exp[-s(x_i-x_0)]$ in $f_j$. This uses the auxiliary
$Y_c$ at **both** ends as in the common-coordinate proof.
The heat integral just pairs these rows with denominators
$x_i+x_l-2x_0$. Writing $S_*=(B+B^t)/2$ and
$a_*=(B_{12}-B_{21})/2$, the exact interval tests give
$$
 B_{11}>0,\quad
    5.83\,10^{-10}<\det S_*<5.85\,10^{-10},\quad
    1.93\,10^{-10}<a_*^2<1.94\,10^{-10}.
$$
Thus $S_*>0$ and the two roots of the congruence-reduced
Bloch pencil have $\tan k=\pm|a_*|/\sqrt{\det S_*}$.
Each appears twice per period with opposite nonzero slopes.
For example multiplying the pencil by $S_*^{-1/2}$ on both
sides gives $\sin k\,I$ plus $\cos k$ times a fixed
Hermitian matrix, so the derivative on each kernel
is $1/\cos k$ in these units. Strict inequalities and
the isolated multiplet give openness as claimed.

Codex GPT-6, 2026-12-19. No independent review.
