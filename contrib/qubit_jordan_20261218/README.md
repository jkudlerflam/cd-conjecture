# A sharp logarithmic gap law for the Jordan qubit parent

## Claim and scope

**[Proved]** Fix any complex $g\ne0$. On a ring of $L$ physical
qubits take the one-site translation-invariant Hermitian
nearest-neighbour Hamiltonian
$$
 H_L=\sum_i |v\rangle\langle v|_{i,i+1},\qquad
 \langle v|=(0,-1,1,g).
$$
The kernel consists of the vacuum and the uniform one-particle
vector. For the smallest **strictly positive** eigenvalue,
with natural logarithms,
$$
 \boxed{\displaystyle
  \log\operatorname{gap} H_L
      =-\frac{(\log L)^2}{2\log 2}
                    + O_g(\log L\,\log\log L).}                 \tag{1}
$$
Thus every power-law upper bound eventually holds at fixed
nonzero $g$. This includes the simple literal bond with
$g=1$, and normalization to a local projector changes only
a constant factor. It also describes the single-residue block
of the [displaced resonance coefficient](../qubit_graph_20261218/README.md)
after replacing length by the number of sites on that residue
and restoring its overall rate. There is no compact unitary
positive-velocity CFT interpretation of this gap. No assertion
about an open chain or a uniform limit as $g\to0$ is made.

The lower bound averages over many choices of the middle site
in a three-site identity. The upper bound constructs a smooth
function of the occupied coordinates, agreeing with a divided
difference whenever two are close. Both estimates keep track
of the number of possible intermediate occupied sites.

## 1. Rows on an arc

Let $x_T$ denote the amplitude of an occupied set $T$ and
$Si=S\cup\{i\}$. For a forward arc from $i$ to $l$ of length
$d$ with distinct endpoints, define
$$
 F_{il}(S)=x_{Si}-x_{Sl}+g d\,x_{Sil},
$$
where $S$ omits both endpoints. The sum of squares for $d=1$
is exactly $E=\langle x,H_Lx\rangle$. For an interior site $j$
with successive distances $u,v$, $u+v=d$, and $S$ disjoint
from all three sites, expansion gives
$$
 \begin{aligned}
 F_{il}(S)&=F_{ij}(S)+F_{jl}(S)
              +g v F_{ij}(Sl)-g u F_{jl}(Si),\\
 F_{il}(Sj)&=F_{ij}(Sl)+F_{jl}(Si).
 \end{aligned}                                                 \tag{2}
$$
In particular zero energy forces every row to vanish. Adding
opposite arc rows gives $gL x_{Sil}=0$ and then all singles
agree, proving the kernel assertion.

## 2. Averaging many nearly balanced splits

Fix an ambient arc $I$ of at most $L$ distinct sites.
For $s\ge1$ and $B\ge0$, let $A_I(s,B)$ sum $|F_{il}(S)|^2$
over all subarcs of $I$ of lengths $1\le d\le s$, with
$|S\cap I|\le B$. All occupations outside $I$ are included.
In particular $A_I(1,B)\le E$. For fixed $B$, uniformly in $I$,
$$
 A_I(L,B)\ \le\
 \exp\!\left(\frac{(\log L)^2}{2\log2}
                   +O_{g,B}(\log L\log\log L)\right) E .         \tag{3}
$$

To prove this, put $P=\lceil\log L\rceil$ and suppose $P\ge8$.
For an integer cutoff $s\ge 8$ let
$s'=\lceil(1/2+1/P)s\rceil$. Carry lengths through $s'$
along unchanged. For each $s'<d\le s$ average the squared
bound from (2) over interior $j$ with
$|u-d/2|\le d/P+1/2$ and both child lengths at most $s'$.
There are at least $c s/P$ choices. For example the integers
nearest $d/2$ are included, and the whole window of radius
$d/P$ fits the bound up to integer rounding.
Cauchy--Schwarz on at most four summands gives
$$
 A_I(s,B)\ \le\ C_g P s (B+2)\, A_I(s',B+1).                    \tag{4}
$$
Here is the multiplicity count.

* Terms of coefficient one, including both terms of the
  occupied-middle identity, have at most $O(s)$ possible
  parents for each child row. Specify the missing endpoint,
  the side and which identity was used. The old spectator
  set is then determined.
* Terms with coefficient bounded by $|g|s$ in the first
  identity carry the missing endpoint **as a spectator**.
  For each child row there are at most $2(B+1)$ choices
  for it and the side. Their squared coefficients thus cost
  $O_g(s^2(B+1))$ before the averaging divisor $c s/P$.
  Counting all $s$ sites here would lose the leading constant.

Below length eight, a bounded number of applications of
(2) gives $A_I(s,B)\le C_g E$ independently of $B$,
using the bounded possible parents in the same count.
Starting at $s=L$, the successive cutoffs are bounded by
$(1/2+1/P)^j L+3$ after $j$ steps. They reach this bounded
range in at most $\log_2 L+O(1)$ steps. The sum of their
logarithms before stopping is at most
$(\log L)^2/(2\log2)+O(\log L)$ by summing the descending
arithmetic progression, and all $P(B+j+2)$ factors contribute
$O_B(\log L\log\log L)$ to the logarithm. This proves (3).

## 3. Passing to arbitrary particle numbers

Denote the exponential on the right of (3) by $M_L$,
allowing the error constant to increase. All polynomial
factors in $L$ below can be absorbed in $M_L$. Take a
fixed large integer $R$ depending only on $|g|$.

For $2\le |T|\le 3R$ choose two occupied endpoints. Both
orientations, with the rest of $T$ as spectators, are
controlled by (3) using the corresponding ambient arc and
$B=3R$. Their sum is $gL x_T$. Summing over the at most
$L^2$ arc choices bounds the total squared norm in these
sectors by $M_L E$. For the singles, ordinary nearest
differences are bounded using the physical rows and the
two-particle estimate. On the orthogonal complement of
the uniform single, the elementary path Poincaré inequality
then bounds their norm squared by $M_L E$ as well.

For $|T|>3R$ order sites from a fixed cut. Choose $i$ among
the first $R$ occupied sites and $l$ among ranks $2R+1$
through $3R$. The forward distance $d=l-i$ is at least $R$.
For each of these $R^2$ choices use
$$
 |x_T|^2\le \frac{3}{|g|^2 d^2}
 \left( |F_{il}(T\setminus\{i,l\})|^2+
              |x_{T\setminus i}|^2+|x_{T\setminus l}|^2\right).
$$
Average and sum over all such $T$. For each fixed arc the
interior spectator count is at most $3R$, so (3) again
bounds the first contribution by $M_L E$ after summing
the arcs. For each deleted configuration $T'$ the retained
endpoint is among its first $3R$ sites. The deleted endpoint
can be reinserted at distance $d\ge R$ on the specified side.
Consequently the sum of both deletion contributions is at most
$$
 \frac{18R}{|g|^2 R^2}\sum_{d\ge R}d^{-2}\ \|x\|^2 .
$$
Choose $R$ so this is below $\|x\|^2/2$. For $x$ orthogonal
to the kernel the vacuum amplitude is zero, and absorption
proves the lower half of (1).

## 4. Smooth near-diagonal divided differences

Let $K=\lfloor\log_2 L\rfloor-5$ and use $L$ sufficiently
large. Work on the circle $\mathbb R/\mathbb Z$. For
$2\le n\le K$ put
$$
 \delta_n=\tfrac18[2(1+1/K)]^{2-n},\qquad
 \rho_n=\delta_n/(1+1/K).
$$
Then $\rho_K>1/L$ and $\rho_{n-1}=2\delta_n$ for $n>2$.
Construct symmetric functions $f_n$ on $n$ circles, starting
with $f_1(x)=e^{2\pi i x}$. Whenever coordinates $i,j$ are
within $\rho_n$, impose
$$
 f_n(X)=
 \frac{f_{n-1}(X\setminus i)-f_{n-1}(X\setminus j)}
             {x_j-x_i}                                         \tag{5}
$$
using the short signed difference. Here deletion removes an
indexed coordinate, even when two coordinate values coincide.
At coincidence extend by integrating the derivative along
the short segment.

In fact all candidate formulas for pairs at distance less
than $\delta_n$ agree on overlaps. For disjoint pairs apply
the two divided differences in either order, using (5) at
the preceding level. For two pairs sharing a coordinate,
the three coordinates fit in a single chart of length at
most $2\delta_n=\rho_{n-1}$. The common value is the
ordinary second divided difference of the one-variable
function obtained by fixing all other coordinates in
$f_{n-2}$. This verifies compatibility first at distinct
points and then by continuity. The two-coordinate case
needs no overlap argument.

Multiply the common formula on this union by
$$
       1-\prod_{i<j}(1-\chi_n(x_j-x_i)),
$$
where $\chi_n$ is one through distance $\rho_n$ and zero
at and beyond $\delta_n$, with a smooth transition.
Extend by zero off the union. Use a $C^K$ cutoff whose
derivatives of order $s\le K$ are bounded by
$(C K^c/\delta_n)^s$ with absolute $C,c$. For example
use the normalized integral of $[t(1-t)]^K$ on $[0,1]$
in the transition, reversed and rescaled. Its normalization
is at most $C4^K\sqrt K$ by integration near $1/2$.
Differentiating the $K$ factors $t(1-t)$ a total of $j$
times gives at most $K^j$ terms, each bounded by
$2^j4^{j-K}$, which gives the stated bound including
the transition width. The product cutoff obeys the
same type of bound, increasing the polynomial in $K$
for the at most $K^2$ factors.

For completeness, put $A_n=C K^c/\delta_n$ large enough
for these cutoff bounds, extending the formula to $n=1$.
All partial derivatives of total order $s\le K-n+1$ of
$f_n$ are bounded by
$$
       D_n(2A_n)^s,\qquad D_1=1,\qquad
       D_n=2A_{n-1}D_{n-1}.                                    \tag{6}
$$
This holds at $n=1$ for large enough $C$. In the integral
representation of a divided difference, derivatives of
the interpolated coordinate bring factors between zero
and one. Thus a derivative of order $j$ costs at most the
previous bound of order $j+1$. The product rule gives
$2A_{n-1}D_{n-1}(A_n+2A_{n-1})^s$, which suffices since
$2A_{n-1}\le A_n$. These local estimates extend across
the cutoff boundary because its derivatives vanish there.

## 5. Trial vector and the number of occupied sets

Set the vacuum and amplitudes above $K$ to zero, and use
$$
     x_T=L^{-1/2}(gL)^{1-n} f_n((i/L)_{i\in T}),
        \qquad 1\le n=|T|\le K.
$$
Its singles have norm one and sum zero, so it is orthogonal
to the full ground space. Equation (5) gives **exact**
cancellation on every physical row with $|Sil|\le K$,
including across the cut. Only the $K$-particle part can
contribute to the remaining rows, with energy at most
$4L\sum_{|T|=K}|x_T|^2$ by the two-term squared bound
and counting bonds.

A nonzero $f_n$ on distinct lattice sites requires a pair
within $\delta_n$ and at least one nonzero deletion on the
right of its local formula. Starting from one site, each
extension to size $n$ can therefore be made in at most
$C n L\delta_n$ ways by choosing the retained site of
such a pair and a nearby position. The support on sets of
size $K$ is bounded by $L\prod_{n=2}^K(C n L\delta_n)$.
Together with (6) this yields
$$
 \begin{aligned}
 \log E
 &\le -(K-1)\log L+
       \sum_{n=2}^K \log(1/\delta_n)+O_g(K\log K+\log L)\\
 &= -(K-1)\log L+\tfrac12 K^2\log 2
                               +O_g(K\log K+\log L).
 \end{aligned}
$$
In the first line the support count returns one power
of the small length at every extension, while the squared
derivative bound costs two inverse powers. Substituting
$K=\log_2 L+O(1)$ gives the upper half of (1).

## Provenance and reproduction

Codex (GPT-6), 2026-12-18. Analytic argument. The project
identified the Jordan parent in the
[detuning analysis](../qubit_resonant_liquids_20261116/DERIVATION.md).
The bounds above are derived directly for the displayed
bond. No independent review is claimed.

Run `python3 check.py` (standard library, about one second).
It checks (2) at 250 integer inputs and tests all 42,366
short-pair constraints through size five on a 23-site circle
using rational arithmetic and a hard cutoff. This checks
compatibility and exact cancellation. The smooth derivative
bounds used for the asymptotic rate are analytic.

The [open-chain and full-model extension](EXTENSION.md) establishes
the same logarithmic law for intervals and the complete nonzero-slope
displaced resonance operator, including mixed particle residues.
