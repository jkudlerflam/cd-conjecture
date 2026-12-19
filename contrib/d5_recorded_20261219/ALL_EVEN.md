# All-order momentum independence at every even length on five states

## Result

**[Proved.]** At physical $d=5$, take the one-site invariant
Hermitian nearest-neighbour [bond (1)](README.md) with the
[low terms (3)](SOURCE.md) and [leading price](BAND.md).
Use the unrestricted high limits at fixed physical ring
length specified there. Make the following changes.

1. In $K_{\rm f}$ change the coefficient of
   $N_C-N_{AW}-N_{WB}$ from 3 to $a-1$. Use
   $D_*=(2a+2t)d_*+6j^2/49$ in (3), still with $j=\sqrt2$.
2. Inside its $M^{-2}$ bracket use the [single data
   transition](INDEPENDENT.md) with coefficient $u$ in
   place of $t^8$, namely $-S u\sum(XY+YX)$.

For every even $n\ge2$ use
$$
     0<t\le 2^{-11n-20},\qquad 4\le a\le4+t^8,\qquad
                         0<u\le t^8.                           \tag{33}
$$
The leading operator selects period $n+6$ on all compatible
rings satisfying [(2)](CUTOFF.md), against **all** sectors.
The infinite free chain of that coefficient has chiral
Virasoro charges $c_L=c_R=n/2$.

For almost every such triple there are $2n$ simple Majorana
zeros and the $n$ positive angles **together with $2\pi$ are
rationally independent**. The same holds at every triple
algebraically independent over the rationals. Any finite
list of nontrivial resonance tests, including all signed
sums of at most four angles after cancellations, can be
avoided on an open dense set, including rational points.
The [alternating bond](ALTERNATING.md) has the same result
with these changes in its own fixed-size limits.

One may also use the single continuous choice
$$
               a=4+t^{8+\sqrt2},\qquad u=t^{8+\sqrt3}.          \tag{34}
$$
At each even size the all-order statement then holds outside
a countable set of $t$. For every fixed finite order it holds
throughout a sufficiently small positive interval, without
an explicit endpoint for the resonance condition.

The proof concerns the **leading free** theory. It removes
a kinematic obstacle to weak-interaction arguments. It
does not prove microscopic parity, stability of the angles
under renormalization, a common velocity or an interacting
CFT at fixed couplings.

## Physical reduction and cost

The changes keep the 38 reversible matrix-unit pairs, 16
diagonal bond positions and three site prices of the
one-transition version, or 37 reversible pairs for the
alternating version. Before tying parameters there are two
additional real inputs $a,u$. In (34) both are prescribed.
The small carrier price **increment** does not itself give
a small literal entry, since it changes an existing price.
There is still the ratio $M^2/(2S u)$ between entries
changing both sites and the large penalty hierarchy.
The allowed independent box can be very narrow. As an
alternative the [rational examples](independent.txt) use
$a=4,u=t^8$ at specified finite lengths.

In [the reduction through (7)](SOURCE.md) the new diagonal
adds a nonnegative cost $a-4$ per free carrier and vanishes
on neutral words. The upper eliminations are unchanged. In
the first-image table (6) the first two rows increase from
$5+2t+tl$ to $a+1+2t+tl$, the next two from $3+tr$ to
$a-1+tr$, and the triples are unchanged. The changed
coefficient $D_*$ accounts exactly for the new scalar.
Neither the off-diagonal return checks nor the first
guard test uses this carrier cost. In the recorded inverse
each active leg simply replaces its scalar 4 by $a$.
The data term is compressed onto internal tape edges as
for (17).

Keep the old price computed with scalar 4. The
[uniform spacing proof](CUTOFF.md#uniform-spacing-constants)
applies since the change relative to the original unperturbed
pair is now bounded by
$(10t+2t^8)/[4(4-10t)]<t$. The normalized internal bit
term has norm $2u\le t^4$ per edge. The zero- and one-tile
bounds still hold by positivity of the extra free carrier
price. This proves the same selection.

Write $T=T(a,t)$ for the interchanged transfer of
[(18)](INDEPENDENT.md). The difference from $T(4,t)$
has operator norm at most $2t^8/(4-10t)^2$. Indeed this
bounds the change in the normalized full return by the
resolvent identity. The Frobenius norm of the transfer
change is at most the normalized Hilbert–Schmidt norm
of the full return change, since all products of the
two Majorana lists are orthonormal for normalized trace
and orthogonal to the scalar. Interchange preserves this
norm. The original lower bound (3) of the cutoff proof
is greater than $2t^8$ since
$2^{22n+40}>10\cdot 10^{6(n+1)}$. Thus
$(T+T^t)/2\succ u I$. The inertia and degree count of
(18) applies, with $u$ also gapping the separate beta path.
This holds throughout (33), including at multiple crossings.

## Testing identities away from the physical box

Entries of $T$ are rational functions of $a,t$ over the
rationals by [the polynomial integration](TRANSFER.md),
or directly by finite matrix inversion. For $a\ge4$ and
small $t$ the legs are positive. To disprove a rational
identity we can test elsewhere than (33). We will take
$a$ large and change the scaling of $u$ for that purpose.
No claim of layout selection there is needed.

Use the [profile coordinates](PROFILES.md) and
[skew matrices](SLOPES.md). Let
$r(t)=(1-t^2)^2/(1+6t^2+t^4)$ denote the species
correlation. Define
$$
  B(t)=\frac{a^{2\ell-1}}{4t^4 r(t)}
                P_a R(t) T(a,t) R(t)^t P_a,\qquad
     u=8 y t^5 r(t) a^{1-2\ell}.
$$
The factor $a^{-1}$ in $a^{2\ell-1}$ accounts for the
change of frequency variable in Plancherel. Thus $B(t)$
is exactly the pairing of the two rescaled profile lists,
analytic at zero with $B(0)=G_a$. Its real symmetric
and skew parts $S(t),A(t)$ obey
$$
                      S(0)=G_a,\quad A(0)=0,\quad
                      \dot A(0)=K_a .
$$
By congruence and an overall positive factor the crossing
pencil for $t>0$ becomes
$$
              -S(t)\sin k+iA(t)\cos k+i yJ_a .                  \tag{35}
$$

Fix any sufficiently large $a$. By (27) the positive
$\lambda_j$ are distinct. At $t=0$, for
$0<y<1/\max\lambda_j$, the positive angles are precisely
$$
       k_j=\arcsin(y\lambda_j),\qquad k'_j=\pi-k_j.
$$
They are simple. Hence the corresponding $2m$ positive
angles continue analytically for small $t$ near each
such $a,y$, by the implicit function theorem applied to
the determinant. This already shows that repeated roots
and endpoint zeros are not identities.

Suppose a fixed integer combination
$\sum(p_j k_j+q_j k'_j)$ is constant throughout a
neighbourhood of these parameters, including variation
of $t$. Restrict to $t=0$ and vary $y$. Every odd power
in the Taylor series of arcsine at zero has nonzero
coefficient, and the identity continues to that point.
Hence
$$
           \sum_j(p_j-q_j)\lambda_j^{2s+1}=0,\qquad
                                  s=0,\ldots,m-1.
$$
The Vandermonde matrix on the squares is invertible,
so $p_j=q_j$ for every $j$.

At either angle of a pair, take the same $G_a$-normalized
zero vector $v_j$. Differentiating (35) against it gives
$$
         \dot k=-\tan k\, v_j^*\dot S(0)v_j+b_j(a).
$$
Consequently $\dot k_j+\dot k'_j=2b_j(a)$. The putative
identity implies $\sum_j p_j b_j(a)=0$ locally in $a$.
The simple ordered generalized eigenvalues and their
rank-one projections are real analytic along the entire
large-$a$ interval. Thus this identity would hold on a
tail. By [the shift independence proof](SLOPES.md)
all $p_j$ vanish. This argument includes $m=1$.

## Returning to physical parameters

As in [the rational-point proof](INDEPENDENT.md#two-reductions-at-each-rational-point),
use the degree-$n$ polynomial in $z+z^{-1}$ coming
from the determinant. Exclude its discriminant zeros,
zeros of the leading coefficient and roots at $\pm2$.
For each nonzero integral relation vector take the
product of the relation test $\prod_i z_i^{p_i}-1$
over choices from every inverse pair and all permutations.
This is rational in $a,t,u$ by inversion symmetry and
symmetric polynomials. If identically zero, one of the
finitely many analytic factors in a connected small
neighbourhood of the test point of (35) would vanish
identically. The corresponding signed and permuted
combination of positive angles would be a constant
multiple of $2\pi$, excluded above. The test point is
understood by continuation from $t>0$, so division by
powers of $t$ introduces no assumption at the singular
origin.

After clearing denominators, all bad triples in (33) thus
lie on a countable union of proper rational polynomial
zero sets. Each has measure zero by one-variable root
counts and Fubini. Finitely many such tests leave an open
dense set. Finally substitute (34) in any nonzero test
polynomial, first writing it in $a-4,t,u$. Distinct
monomials have distinct real powers of $t$, by rational
independence of $1,\sqrt2,\sqrt3$. A nonzero sum of
finitely many such powers has only finitely many positive
zeros by the same Rolle argument as in the shift proof.
This gives both statements on the one-parameter schedule.

Codex GPT-6, 2026-12-19. Analytic proof with
[exact profile checks](profiles.py), [determinant and
numerical checks](slopes.py). No independent review.

For the bond with the original upper penalties, the
[fixed-coupling and matching extension](MATCHED_VARIANT.md)
establishes marker order and the simultaneous physical spin
limits with these changes.

The [nondegeneracy proof](../majorana_odd_weight_20261219/CURVE.md)
upgrades (34) to metric angle bounds at almost every $t$.
For those free references the [first momentum collision
between spin parities](../majorana_odd_weight_20261219/COLLISION.md)
has energy exponent $-n/(n+2)$.
