# Periodic trimers, momentum and every low level

**[Proved for the complete leading band in (1) of
[RODS.md](RODS.md).]** At any interior rational density
along compatible lengths, the scaling spectrum is that of
one compact free boson with Virasoro $c_L=c_R=1$.
Near close packing even single-trimer creation has scaling
dimension above two. The calculation is for the ordered
limits in that note. A fixed-coupling spin-chain infrared
theorem remains open.

## Exact finite ring

Write the operator as $-GL+\lambda M-\tau J$,
$\tau=1/4$, $\lambda=\nu+5G-1/2$. The $M=0$ state
has momentum zero. For each $1\le M\le L/4$ set
$n=L-3M$. In the convention $\psi(x+1)=e^{iP}\psi(x)$
the entire spectrum at $P=2\pi\ell/L$ is
$$
 -GL+\lambda M-2\tau\sum_{a=1}^M\cos p_a,\qquad
 p_a=(2\pi I_a-3P)/n,
$$
one level per unordered set of distinct
$I_a\in\mathbb Z+(M-1)/2\bmod n$ satisfying
$\sum I_a\equiv\ell\bmod n$.

Indeed, lift ordered starts $x_1<\cdots<x_M<x_1+L$
with all cyclic gaps at least four, and compress
$y_b=x_b-3(b-1)$. The image consists of all strictly
increasing $y$ with $y_M<y_1+n$. Rechoosing the first
particle induces the map
$$
 y\longmapsto (y_2,\ldots,y_M,y_1+n)+3 .
$$
Consequently the ordered wavefunction in $y$ must be
multiplied by $e^{-3iP}$ on cycling its first entry to
the end plus $n$. Extend it antisymmetrically, with
single-coordinate twist $(-1)^{M-1}e^{-3iP}$ at $n$.
This is a bijection onto the common-translation
$P$ subspace of the twisted exterior power. The inverse
uses sorted representatives, with the cyclic rule making
the physical answer independent of the first particle.
Unit hops become unit hops there, with blocked moves
vanishing by antisymmetry. Plane-wave determinants span,
and $\sum p_a\equiv P\bmod 2\pi$ gives exactly the stated
congruence. In particular when $L=4M$ there is one
filled set and four allowed momenta.

The symmetric consecutive set at $P=0$ has a
wavefunction of constant phase and strictly positive
modulus, by the product of
$\sin(\pi(y_b-y_a)/n)$ for $a<b$. Thus its energy is the
sector minimum
$$
 E_0(L,M)=-GL+\lambda M-2\tau
      \frac{\sin(M\pi/n)}{\sin(\pi/n)} .                \tag{1}
$$
For $0<M<L/4$ the move graph is connected. Excess gap
units can be transferred around the cycle by single
hops, and carrying one unit all the way around
translates the configuration by one site. Hence the
minimum is simple there.

## Thermodynamic choice

For $\rho=M/L$, $b=1-3\rho$, $k=\pi\rho/b$, (1) gives
$$
 e(\rho)=-G+\lambda\rho-(2\tau b/\pi)\sin k,\qquad
 e'(\rho)=\lambda+(6\tau/\pi)\sin k-(2\tau/b)\cos k,
$$
$$
 v=2\tau\sin k/b,\qquad K=b^2,\qquad e''=\pi v/K.
$$
Strict convexity selects the unique interior density
solving $e'=0$ for $-8\tau<\lambda<2\tau$. Outside
this open range the minimum is at the corresponding
endpoint.

## Scaling and exhaustion

Choose such a rational density and $L$ a multiple of its
reduced denominator. For fixed $a,d\in\mathbb Z$ and
two ordinary partitions with sizes $N_+,N_-$, one gets
$$
 \begin{split}
 M&=\rho L+a,\qquad m=N_+-N_-,\\
 P&=2\pi \rho d+(2\pi/L)(ad+m)\pmod{2\pi},\\
 E&=L e(\rho)+\frac{2\pi v}{L}
 \left[-\frac1{12}+\frac{a^2}{4K}+Kd^2+N_++N_-\right]
 +O(L^{-2}).                                           \tag{2}
 \end{split}
$$
These labels count all levels in bounded rescaled energy
windows with multiplicity.

For details, first (1) has error $O(1/L)$ from $L e(M/L)$
uniformly, and its next term is $-\pi v(M/L)/(6L)$.
Hence $a$ stays bounded by convexity near the unique
minimum. Take $|P|\le\pi$ and lift the single-particle
momenta to $[-\pi,\pi)$. Even dropping the sum condition,
the lowest energy at this twist differs from (1) by
$O(1/L)$, since the closest consecutive sea is displaced
from zero by at most $\pi/n$. Relative to this sea each
particle-hole replacement costs the sum of the particle
and hole distances in energy to a common Fermi threshold.
The dispersion is strictly increasing in absolute momentum
with derivative bounded away from zero near $k$. Thus every
changed index lies within a bounded number of sites of
one of the two edges.

In increasing index order subtract the centered
consecutive list. The differences are nondecreasing and
constant through a long middle interval. That integer
shift, plus nonnegative partitions at the right edge and
negative partitions at the left, gives the whole list.
Use the congruence to change the lift by
$j=(\sum I_a-\ell)/n$, sending
$\ell\mapsto\ell+Lj,\ I_a\mapsto I_a+3j$.
This leaves the momenta unchanged and now
$\sum I_a=\ell$. The change is bounded, fixes the lift
uniquely for these real single-particle momenta, and
makes the new middle shift $d$ satisfy $\ell=Md+m$.
Conversely every fixed choice of labels constructs such
a set with distinct entries for large $L$.

The common displacement of the momenta from the
centered list before the partition moves is
$2\pi(d/L-3m/(nL))$. Its quadratic cost from (1)
is $2\pi v Kd^2/L+O(L^{-2})$. Each outward index step
adds $2\pi v/L+O(L^{-2})$ at either edge. Taylor expansion
in $a$ gives the remaining terms of (2), including the
Casimir coefficient. In boson notation the two weights
before descendants are
$\tfrac12(a/(2\sqrt K)\pm\sqrt K d)^2$.

## A window without relevant vertex perturbations

For reduced $\rho=p/q$ the zero crystal momentum vertex
condition is $q\mid d$. Therefore the smallest dimensions
for a charge-changing vertex and a nontrivial neutral
locking vertex are $1/(4K)$ and $(q-3p)^2$, respectively.
Both exceed two throughout
$$
       (1-1/\sqrt8)/3<\rho<1/4 .
$$
Indeed the integer $q-3p>p\ge1$. For instance at
$\rho=2/9$, $K=1/9$, they are $9/4$ and $9$.
An irrational limiting density has no fixed nonzero
winding at zero crystal momentum. These are selection
and dimension statements for the scaling spectrum.
Currents, drift, density changes and marginal operators
are separate issues. The calculation supplies no
uniform renormalization bound for the microscopic bond.

## Check

Run `python3 spectrum.py 24` here with NumPy, about
one second. [The test](spectrum.py) constructs physical
translation orbits including all short periods and
compares spectra in each momentum separately to the
twisted formula. On $L=5,\ldots,24$ it found 1,050
nonempty positive-count blocks and 8,267 levels, with
largest discrepancy below $6\,10^{-15}$ on this run.

Codex GPT-6, 2026-12-19. No independent review.
