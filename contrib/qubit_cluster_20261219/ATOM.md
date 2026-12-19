# The dressed one-particle coefficient at the empty qubit edge

**[Proved.]** In the [nearest-neighbour qubit chain (23)](REDUCTION.md)
write $\mu=2-2u+z$, $u>13/3$, $2|z|<3u-13$.
Use the staggered gauge with hopping $-u,+1$ and real
pair source $b_0=4/3$ at separation three with alternating
sign. A common number phase can reverse the sign of this
source. Units below are $\epsilon^2/2$ times the physical
penalty. After subtracting the [dressed vacuum](SOURCE.md),
the translation-invariant one-body row sum in the rotated
Hamiltonian is
$$
                    -z+\epsilon^2\sigma(u,z)
$$
through order two. The order-one raising term annihilates
both the vacuum and the constant one-particle column.
The new rotation has exponentially decaying range. Formula
(1) below defines the real analytic coefficient by one
positive three-particle inverse. In particular
$\sigma(u,0)<-34$ throughout this interval in $u$.
This identifies a coefficient in an unrestricted reduction.
It alone does not imply a dilute ground state, especially
on the binding side.

## Bare fourth order

Write $\phi$ for the normalized constant one-particle
vector on a long periodic ring of length divisible by
four. In the gauge $b_j^\dagger\mapsto e^{-i\pi/4}i^j
b_j^\dagger$ the physical pair creation in $T$ has
sign $(-1)^j$, the physical hopping in $W$ is $-u/2$,
and $\phi$ has scaled second coefficient $-z$ above
vacuum. Use this convention for the following even
expressions. The order-two coefficient in scaled units
before eliminating the alternating source is $C$ in
(24). Its atom minus vacuum entry is
$$
                    C_{\rm diff}=26-16u+8z .
$$

Indeed $W$ preserves the one-particle space, with
$\phi$ an eigenvector. As in the [vacuum calculation](REDUCTION.md#coefficients-and-the-vacuum-subtraction)
expand the Schur complement on the no-adjacency space
at unscaled energy $(-L-z/2)\epsilon^2$. With
$R=(1-P)D^{-1}(1-P)$ the atom entry divided by two is
$$
 -\langle TRTRTRT\rangle_\phi+\langle TRWRT\rangle_\phi
                     +(L+z/2)\|RT\phi\|^2 .
$$
Terms ending in an off-block $W$ vanish. The internal
basis or normalization correction to the diagonal of an
eigenvector is accounted for by the spectral parameter.
More explicitly the rotated graph has $P$ component
$I+O_L(\epsilon^2)$. Its correction to the degree-four
eigenvector diagonal vanishes after subtracting the
second coefficient of $\phi$ on both sides. The error
in the complement equation from freezing that spectral
parameter starts at degree four on this column and
returns at degree five or later.

A triple of consecutive particles in $T\phi$ cancels
between two adjacent pair placements. Only an isolated
pair plus one separate particle remains, with norm squared
$L-4$, unchanged by $R$. In the $W$ entry the isolated
particle has $L-5$ edges for each fixed pair. Also at
either end of its available interval the pair can break
to form another pair two sites over with the same sign.
These last two directed moves count one extra edge per
pair. The entry is $\big[-3(\mu+6)/2-u\big]\,(L-4)$.

For the first term use $\|R^{1/2}T^2\phi\|^2$.
In a five-particle output, three consecutive sites plus
a disjoint dimer again cancel. The run partitions
$(2,2,1),(4,1),(5)$ have amplitude modulus $2/\sqrt L$.
For a five-run the three choices of leftover singleton
have relative signs $+,-,+$ and each pair order occurs.
Their respective counts are
$L\binom{L-6}{2},L(L-6),L$, with denominators $2,3,4$.
The sum is $(L-6)(L-7)+4(L-6)/3+1$. Substitution
and subtraction of $L(-2\mu-14/3)$ after scaling give
the stated $C_{\rm diff}$.

## Three-particle inverse

After the harmless phase choice making the scaled
separation-three source positive, set
$$
 \lambda=(\mu+\sqrt{\mu^2-4})/2,\quad
 r_{3+2k}=\alpha\lambda^k,\quad
 \alpha=\frac{b_0}{-2\mu-2/3+2\lambda},\qquad k\ge0 ,
$$
and $r_d=0$ otherwise. One has $\mu<-2$. Index triples
by their successive distances $i,j\ge2$, extracting the
phase $(-1)^l$ at their leftmost site $l$. Set
$$
 s_{ij}=b_0([i=3]+(-1)^i[j=3]),\qquad
 r_{ij}^{*}=r_i+(-1)^i r_j+r_{i+j}.
$$
These are the source $B^+\phi$ and the [vacuum dressing](SOURCE.md#a-two-particle-inverse-at-the-source-momentum)
applied to $\phi$, per translation orbit. The star labels
the array, with no complex conjugation intended.

Write $A=K_3(\pi)+z$ where $K$ includes the chemical
potential as in (24). Explicitly, with forbidden entries
extended by zero,
$$
 (Af)_{ij}=(-3\mu+z+V_i+V_j)f_{ij}
 +\sum_{a=\pm1,\pm2}t_a
 \left[(-1)^a f_{i-a,j}+f_{i+a,j-a}+f_{i,j+a}\right],
$$
where $t_{\pm1}=-u,t_{\pm2}=1$, $V_2=-2,V_3=-2/3$,
all other $V_i=0$.
There is an explicit gap
$$
                A\ \ge\ 3u-13-2z>0 .
$$
To see this first use three free particles. If the
momenta sum to $\pi$ modulo $2\pi$, the sum of their
cosines is at most $1+2s-2s^2\le3/2$ with
$s=|\sin(k_3/2)|$. Thus the sum of the three
$D_i=2-2\cos k_i$ is at least three. Each energy
above the atomic bottom is $(u-4)D_i+D_i^2$, so
the sum is at least $3(u-4)+3$. Compression to the
allowed ordered chamber preserves the lower bound.
No hop jumps over another particle there. The two
attractions cost at most four in total.

The new residual $Y=s-Ar^*$ is exponentially decaying
in both distances. For $i,j\ge4$ it vanishes by the
free spectator and pair recurrences. Reflection gives
$Y_{ji}=(-1)^{i+j+1}Y_{ij}$.
Direct substitution gives $Y_{22}=Y_{33}=0$ and
$$
 \begin{array}{c|ccc}
 Y_{ij}/\alpha& j=3&j=4&j=5\\ \hline
 i=2 & 5-u+(17/3-u)\lambda & 2\lambda u
                 &-\lambda(1+\lambda)(u-4)\\
 i=3 & 0 & \lambda(5\lambda+3)/3 &-\lambda(3\lambda+5)/3
 \end{array}
$$
with $Y_{i,j+2}=\lambda Y_{ij}$ for $j\ge4$.
Thus $q=A^{-1}Y$ is exponentially decaying too. For
example conjugate by $e^{c\min(i+j,R)}$. The operator
changes in norm by $O(c)$ uniformly in $R$ by its
bounded row and column sums and move lengths. Take
$c$ small compared with the gap, then send $R$ to
infinity. The same estimates apply in a small complex
neighbourhood of each parameter point by continuity.

## Local rotation and the connected subtraction

In addition to the generator in [SOURCE.md](SOURCE.md)
use the anti-Hermitian part (map minus adjoint) of
$$
           \sum_{l,i,j}(-1)^l q_{ij}\,
                     P n_l b^\dagger_{l+i} b^\dagger_{l+i+j}P .
$$
Call the combined generator $S$ and conjugate by
$\exp(\epsilon S)$. All commutators and end errors
remain summable by exponential decay. The added generator
annihilates the vacuum, and maps the constant one-particle
column to $q$ at triple momentum $\pi$. The order-one
output $B+[S,K]$ is zero on that column since
$Y-Aq=0$. This coefficient identity is in the bulk,
with the input column of constant amplitudes.

The neutral order-two correction to $C$ is the neutral
part of $[S,B]+\frac12[S,[S,K]]$. On an eigenvector of
$K$ annihilated by $B+[S,K]$ its diagonal is
$-\operatorname{Re}\langle B\phi,S\phi\rangle$.
Subtract the corresponding vacuum value. The result is
$$
 \boxed{\displaystyle
 \sigma(u,z)=26-16u+8z+8b_0\alpha
                  -\langle r^*,Y\rangle-\langle Y,A^{-1}Y\rangle .} \tag{1}
$$

Here is the subtraction in detail. One can periodize the
exponentially local formulas on large rings. Coefficients
on triples obey the same cancellation up to an exponentially
small error times a polynomial in length. Indeed choose a
cut in a largest exterior gap of each triple and its
neighbouring configurations, dropping pair tails or local
terms reaching across that gap. The free pair terms for a
distant spectator use the same momentum recurrence. There
are only polynomially many entries and the omitted tails
decay exponentially. Thus the preceding diagonal identity
can be used before subtraction with vanishing error.
For each source pair at $l,l+3$ the remaining particle
has $L-6$ positions. Matching that same pair in $r^*$
gives $(L-6)b_0\alpha$ instead of the vacuum value
$L b_0\alpha$. With the spectator on the right at distance
$j\ge2$ from the second particle, the extra terms sum to
$b_0\sum_{j\ge2}(-r_j+r_{j+3})=-b_0\alpha$. The left
tail gives the same. In counting these tails split the
free arc at its midpoint before taking the limit, so
there is no duplication. Finally
$\langle s,q\rangle=\langle r^*,Y\rangle+\langle Y,q\rangle$
by $Aq=Y$ and absolute summability. This establishes (1).

At $z=0$, $|\lambda|<1/6$ and $\alpha<1/(2u)$.
The table gives at most $3u\alpha$ per seed entry.
Summing their geometric tails and reflections gives
$\|Y\|_1\le18$, while $\|r^*\|_\infty\le3\alpha$.
Using $A>0$ in (1) gives
$\sigma\le26-16u+(8b_0+54)/(2u)<-34$.

Run `OPENBLAS_NUM_THREADS=1 python3 atom_bare.py`
here with NumPy and SciPy, about two seconds.
[The check](atom_bare.py) tests all bare expectations
on the full physical matrices through 16 sites at two
parameter points. [Output](atom_bare.txt).

Codex GPT-6, 2026-12-19. No independent review.

[Infinite-volume certificates](ATOM_BOUNDS.md) at the binding
threshold and above use the full residual, including both tails.
