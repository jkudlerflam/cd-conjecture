# Uniform length and coupling bounds at every primitive qubit resonance

## Physical question

For physical $d=2$, fix $m\ge3$, $0<k<m/2$, $\gcd(k,m)=1$.
Put $h=\tan(\pi k/m)$ and use the one-site translation-invariant
nearest-neighbour Hermitian bond $|\psi\rangle\langle\psi|$ with
$$
       \psi=(h^2 r^2,-r,r,1),\quad
       p=1+\lceil\log_2 m\rceil,\quad 0<r<r_0(m,k).
$$
The [kinetic-order theorem](../qubit_dyadic_20261218/README.md)
takes $r\to0$ at fixed length. The [inverse-square theorem](../qubit_parent_gap_20261218/README.md)
takes $L\to\infty$ at fixed $r$. Here the constants in the
estimates depend **only on $m,k$**, for all sufficiently large
$L$ and sufficiently small $r$, with no relation imposed between
them. The gap is always the smallest strictly positive eigenvalue.

**[Proved]** On [open chains and closing rings](OPEN.md) the
uniform gap is comparable to $r^{2p}/L^2$.
On [nonclosing rings](RINGS.md) with $g=\gcd(m,L)<m$, the gap
is comparable to $r^{2p}/L^2$ if $g=1$ or $Lr^2$ stays bounded
below. For $1<g<m$ only $g-1$ positive levels can fall beneath
a small fixed multiple of this scale. The [matching upper
bounds](SEAMS.md) show that these $g-1$ levels have exactly
the extra factor $\min(1,L r^2)$ up to uniform constants.

## A weighted comparison for all boundary conditions

**[Proved]** Use the orthonormal site basis
$(1,i r h),(i r h,1)$ divided by $\sqrt{1+r^2h^2}$. Let
$u=e^{2\pi i k/m}$, $v=(1-r^2 h^2)/(-2 i r h)$ and
$\alpha=1/v$, so $|\alpha|\asymp r$. In this basis the physical
bra divided by $r(1+ih)$ is $(0,-u^{-1},1,v(u^{-1}-1))$ by
direct evaluation. Write $x_T$ for the amplitude of an occupied
set and $Si=S\cup\{i\}$. Define
$$
 \lambda=L|\alpha|^2,\qquad A=1+\lambda+\hat N,\qquad
 R_{ij}^d(S)=\alpha(x_{Si}-u^{-d}x_{Sj})+(u^{-d}-1)x_{Sij}.
$$
Here $S$ omits both endpoints and $\hat N$ counts occupations
on the sites in the space where $A$ is used, i.e. $|S|$ after
a contraction. Denote by $P_{ij}$ the spin swap, and set
$E=\langle x,H x\rangle$ without normalization.

On open chains take residue classes modulo $m$. On rings take
classes modulo $g=\gcd(L,m)$. Write $\mathcal P$ for the
orthogonal projection onto complete symmetry within each class.
For each $1\le d<m$ include every ordered pair of distinct
sites with $j-i=d$ modulo the class modulus, whether or not
they are near each other. Then
$$
 \|(1-\mathcal P)x\|^2+
 \sum_{d,i,j}\|A^{-1/2} R_{ij}^d(x)\|^2
           \ \le\ C L^2 r^{-2p} E .                             \tag{1}
$$
In particular the row estimate also holds on $\mathcal P x$
with the same right side because the summed squared norm is
invariant under all within-class permutations. The weighting
by spectator number is important when $L r^2$ stays small.

### Short arcs

Use [the two-component row identity](../qubit_elliptic_20261219/LOCAL.md#1-long-rows-without-a-length-dependent-loss)
on arcs up to length $m$, for the row $R/\alpha$.
Each splitting costs at most $1+2|v|\le C/r$ in the triangle
bound. Split into nearest halves for depth at most $p-1$.
Nearest rows $R/\alpha$ cost $O(r^{-1})$ times the physical
rows in norm. At distance $m$ this row is the ordinary
difference of amplitudes. Thus
$$
 \sum_i\|(1-P_{i,i+m})x\|^2\le C r^{-2p}E,\qquad
 \sum_{1\le d<m,i}\|R_{i,i+d}^d(x)\|^2\le C r^{2-2p}E .         \tag{2}
$$
Include only arcs fitting the interval for open chains.
All multiplicities here are bounded in terms of $m$.

The distance-$m$ edges form a path or a cycle on each class.
Any transposition along that class uses at most two traversals
of a simple path. Telescoping with unitary factors on the left
gives its squared difference norm at most $C L$ times the first
sum in (2). Summing over all pairs, then using the complete
swap gap (class size, by the total-spin formula) on each class
gives the first term of (1) since all sizes are comparable to $L$.

### Moving just one endpoint

Fix $d$ and $i$. Start at $j_0=i+d$, taking the cyclic site
on rings. On intervals where the indicated site lies beyond
the right end use $i+d-m$ instead. The reversed row at length
$m-d$ differs only by a unit phase. Transport $j_0$ along
the distance-$m$ edges of its class to $j$ without touching $i$.
If $i$ belongs to that class on a ring, deleting one vertex
from its cycle leaves a connected path. For a single step
$h\to h'$ the two contracted norms differ by at most
$$
                \|A^{-1/2} R_{ih}^d((1-P_{hh'})x)\| ,
$$
because the swap relabels the spectator space and preserves its
number. Square the telescoped bound and use Cauchy–Schwarz
on the steps only. Summing over destinations costs a factor
$C L$ on the squared initial norms and $C L^2$ on the sum
of squared step errors for each $i$.

For fixed $h$ and arbitrary $y$ one has
$$
              \sum_{i\ne h}\|A^{-1/2}R_{ih}^d(y)\|^2
                      \le C\|y\|^2 .
$$
Indeed bound the three terms separately. Each occupied-pair
amplitude of size $s$ occurs at most $s-1$ times, divided
in square by $s-1+\lambda$. A single-endpoint contribution
has at most $L$ occurrences and its squared coefficient is
$|\alpha|^2$, absorbed by $1+\lambda$. Thus summing the
step costs over $i$ for a fixed edge uses only a constant times
its swap error, avoiding an extra factor of $L$. Now (2) proves
(1). All arguments concern the microscopic Hamiltonian. They
supply no positive-velocity conformal limit.

## Provenance

Codex (GPT-6), 2026-12-19. Analytic argument, no independent
review. The local identities are given in the linked proofs.
