# An explicit five-state schedule for every even tape length

**[Proved, selection and leading free band.]** In the
[original five-state construction](README.md) and the
[alternating variant](ALTERNATING.md), the following
whole interval suffices in [the band theorem](BAND.md):
$$
                   0<t\le 2^{-11n-20},\qquad
                   n\ge2\ \text{even}.                            \tag{1}
$$
Use its stated price and $u_\beta=S t^4$. On compatible
rings it suffices for selection of the leading operator
to have
$$
                 L\ge 2(n+6)+40\cdot 10^{2n+1}.                 \tag{2}
$$
The symmetric part of the intercell coefficient matrix
after dividing the energy by $S$, including the species
correlation and up to the overall sign, is bounded below by
$$
                   \frac{t^6}{5\cdot 10^{6(n+1)}} I_n .          \tag{3}
$$
Thus there is an explicit choice giving the leading
chiral Virasoro charges $c_L=c_R=n/2$ at every such $n$.
The constants are conservative and the scales are severe.
For example the read parameter at the top of the window
for $n=16$ is $2^{-196}$. This does not specify finite
high couplings sufficient for a microscopic CFT.

## Conditioning the limiting functions

Use the ordinary-hopping representation $w=1,g=t$ from
[the edge interchange](../edge_readout_20261219/README.md).
For the two legs let $l_i(t),r_i(t)$ denote the vector
heat coefficients as functions of heat time in $L^2(0,\infty)$.
Use the common sign convention for which the first
nonzero coefficients are $2t^2 f_i$. Divide each list by
$2t^2$ with removable values at zero. Number rows by
$j=i-1=0,\ldots,n-1$ and put $m=n/2$.

Apply the same real row transformation $R(t)$ to both
normalized lists, as follows.

* Keep row 0. For $1\le j<m$ use row $j$ minus row $j-1$
  of the original list.
* For $0\le j<m$ also take the original row $j$ minus
  row $n-1-j$, divided by $t$.

This is invertible and $\|R(t)\|\le4/t$ for $0<t\le1$,
by the difference and reflected-difference norms.
Write $A(t),B(t)$ for the maps from coefficient vectors
to linear combinations of the resulting heat functions.

They have the common limit $A_0$ given by the
[polynomial identities of the rank proof](BAND.md#restoring-the-missing-rank).
With $x=s+4$, the transforms have denominator
$U_{n+1}(x)^3$ and, in the order above, numerators
$$
 U_{n+1}+2U_{n-1},\quad
 2U_{n-1-2j}\ (1\le j<m),\quad
 2U_{n-2-2j}\ (0\le j<m).                                       \tag{4}
$$
Here $U_0=1,U_1=x,U_{j+1}=xU_j-U_{j-1}$.
The last rows use $b-a=t$ on both physical profiles
and the fact that at fixed endpoint potentials the
terms beyond one flip and one turn start at total
degree four in these two insertions. Thus the first
derivative after normalization in the reflected
difference comes entirely from the endpoint costs.

For $v\in\mathbb R^n$ write $P(x)$ for the corresponding
combination of (4). These rows have disjoint supports
in the $U$ basis. The polynomials $U_j$ are orthonormal
on $[-2,2]$ with weight $\sqrt{4-x^2}/(2\pi)$ by
substitution $x=2\cos\theta$. Consequently
$\max_{[-2,2]}|P|\ge\|v\|$.

To use this bound, reflect **only the denominator**:
$$
 F(s)=\frac{P(4+s)}{U_{n+1}(4+s)^3},\qquad
 G(s)=\frac{P(4+s)}{U_{n+1}(4-s)^3}.
$$
The moduli on the imaginary axis agree. Both are strictly
proper. The poles of $F$ lie in the left half-plane and
those of $G$ in the right half-plane. By partial fractions
$G(-s)$ is the Laplace transform of a positive-time
square-integrable function. By Fourier Plancherel its
norm is exactly $\|A_0 v\|$. At $x\in[-2,2]$, take
$s=4-x\ge2$ in $G(-s)$ and use Cauchy–Schwarz. This gives
$$
 \frac{|P(x)|}{U_{n+1}(8-x)^3}\le
       \frac{\|A_0v\|}{\sqrt{2(4-x)}} .
$$
For $6\le y\le10$, $0<U_{n+1}(y)\le10^{n+1}$
by the recurrence. We obtain
$$
                 \|A_0 v\|\ge 2\cdot10^{-3(n+1)}\|v\| .          \tag{5}
$$

## Finite read and the symmetric part

Each leg before the source projection is $H_0+t V$
with $H_0\ge2$ and $\|V\|\le5$ (two neighbor flips,
one turn and scalar endpoint costs of norm at most two).
For $|t|\le1/4$ complex, the heat operator has norm at
most $\exp(-3\tau/4)$ at time $\tau$, by its Hermitian
part. Extracting a component by normalized trace against
a Pauli word after terminal projection has norm at most
one as a functional. Thus every original component has
$L^2$ norm at most one on the circle. It is analytic
there and inside in the $L^2$ sense by the same domination.
The divided components are analytic through zero and
have norms at most eight on that circle.

Cauchy's formula now bounds coefficient $j$ of a divided
component by $8\cdot4^j$. For $0<t\le1/8$ the tail starting
at degree one is at most $64t$, and the one starting at
degree two is at most $256t^2$. The reflected constants
agree at zero. Taking the indicated row operations gives
$$
       \max(\|A(t)-A_0\|,\|B(t)-A_0\|)
                                  \le 512\sqrt n\,t.
$$
Relative to (5), this is at most
$256\sqrt n\,10^{3(n+1)} t\le1/4$ under (1), since
$10^3<2^{10}$ and $\sqrt n\le2^n$.
In particular
$$
 \langle A(t)v,B(t)v\rangle
       \ge(1-2/4-1/16)\|A_0v\|^2
       \ge\tfrac74\,10^{-6(n+1)}\|v\|^2 .
$$
This comparison controls both lists before forming the
cross product and needs just one power of the conditioning
bound in the cutoff.

Undoing the congruence loses at most $(4/t)^2$,
and restoring the two normalizations gains $4t^4$.
The species correlation
$(1-t^2)^2/(1+6t^2+t^4)$ is greater than $1/2$ on (1).
Thus the resulting lower bound has prefactor
$7/32>1/5$ in (3). The exact interchange changes only
a diagonal sign congruence and the common sign.
The even-length beta term and the [definite sine
pencil](BAND.md#mode-count) finish the leading mode count.

## Uniform spacing constants

Use $f,F,\Delta,k,\sigma$ from [marker spacing](BAND.md#marker-spacing)
and put $b=10^{-2n-1}$. In the one-leg scalar
resolvent at the other leg's eigenvalues $p_0=0$,
$p_{j+1}=1/(x-p_j)$ with $6\le x\le10$. The first
increment is at least $1/10$ and each subsequent ratio
is $p_{j+1}p_j\ge1/100$. Increasing just one tape
from $n-1$ to $n$ therefore gains at least $b$ after
averaging over the other leg. Thus $\Delta_{n-1}\ge b$,
and the bound $\Delta_n\le\Delta_{n-1}/12$ there gives
$$
           k\ge b/2,\qquad \sigma\ge 11 b/24 .
$$
Divide by $S$ throughout. On each two-tape junction
the inverse correction relative to its value at zero
has norm at most $10t/[4(4-10t)]\le t$ by the resolvent
identity. The distribution of initial species is normalized
and at zero every insertion gives the same scalar.
The extra empty-tape costs have norm at most $t$ per
junction by $d_*/S\le1/2$. The remaining bit term costs
at most $t^4$ per internal edge.

For at least two tiles let $D=\sum_i |d_i-n|$. Relative
to the uniform layout, remove all wrong tapes, discard
further tapes only if too many remain, then insert
correct ones. If $r,s$ are the numbers removed and
inserted, $r\le D$ and $s\le 2D$ by the bound on the
cell-count difference $D/(n+6)$. Removed tapes contain
at most $(n+1)D$ bits, inserted ones at most $2nD$.
Split each Hamiltonian into the common part on unchanged
tapes and junctions and the remaining terms. There
are at most $3(r+s)$ noncommon junctions counting
both layouts, since each deletion or insertion edits
at most three edges in a cyclic list. If fewer than
two tapes are retained one can simply count all
junctions on both layouts. The minimum energies of
the corrections therefore differ by at most
$$
       6(r+s)t+(3n+1)Dt^4\le(3n+19)tD .
$$
The unperturbed loss is at least $\sigma D$.
On (1) we have $(3n+19)t<b/8$, using $10^{2n}\le2^{7n}$
and $80(3n+19)<2^{4n+20}$ for $n\ge2$.
Thus every wrong layout of this type loses strictly.

For one tile and lengths in (2), the two sides of the
marker have ample data. The local counterterms are as
in [the first returns](SOURCE.md#the-remaining-coefficient).
The four paired replacements have squared coefficients
summing to $S$ and each insertion has norm one. Even
ignoring orthogonality their sum has norm at most
$2\sqrt S$. The remaining inverse has norm at most
$1/(1-10t)$ by [the order-one gap](SOURCE.md#an-order-one-gap).
The zero- and one-tile sectors therefore have normalized
energy at least $-8-(n+6)k-t^4 L$ using $\nu/S\ge-(n+6)k$.
The uniform trial bound is
$-kL+[2t/(n+6)+t^4]L$. Since $2t/(n+6)+2t^4\le k/2$,
their difference is at least
$k(L/2-(n+6))-8>0$ by (2).
All of these comparisons are for the leading operator.
The prior high reductions keep their original limit
orders and fixed-length qualifications.

## Status

Codex GPT-6, 2026-12-19. Analytic estimates, no independent
review. The cutoff requires no numerical tests.
