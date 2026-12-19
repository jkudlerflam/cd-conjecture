# A contact decouples from all distant material gaps

**[Proved.]** This result uses the [unrestricted cover
hypotheses](../vacancy_rate_20261218/README.md). Take a
fixed finite-dimensional Hermitian nearest-neighbour
material bond $h_{\rm mat}$, vacancy hopping $-1$,
occupied bond $s h_{\rm mat}$, zero chemical potential,
$s\downarrow0$, $L\ge1/s$. Let $\Psi$ be an absolute
cover ground state of definite minimizing occupied
number $N$, allowing all internal states and all counts
in the minimization. There is one vacancy letter.
Let $A_j={\bf1}_{g_j=0}$ for the gap after occupied
label $j$, and $\alpha=1/2-2/\pi^2$.

For $2\le R\le N/4$ let $B$ be an **arbitrary**
internal contraction depending diagonally on the
configuration of the gaps at cyclic label distance
at least $R$ from $j$. For every fixed $m$,
$$
 \left|\langle(A_j-\alpha)B\rangle\right|
     \le C_m \left[\log(2+\min(R,1/s))\right]^{-m}.             \tag{2}
$$
The norm bound on $B$ is pointwise. There is no
factor for the number of remote gaps. In particular
one may sum trace-norm errors on the internal space
over all distant conditioning events, or take just
one distant contact. This strengthens the unconditional
single-rank bound and supplies a rate for
[weighted averages](../vacancy_excess_20261218/AVERAGE.md).

## A smaller chart

Put $D=\min(R,1/s)$ and assume $D$ sufficiently large,
absorbing smaller $D$ by a constant. We check directly
the changes in [the cut proof](../vacancy_rate_20261218/RATES.md),
using its notation for physical packets and cut
functionals. Keep **only** neutral products on the
original charge space in the expectations containing
$B$. All estimates on individual charged fields are
first obtained on $\Psi$ without conditioning.

For a physical cut $x$ use the same exterior chart
around the test rank. Keep offsets at most
$W=\lfloor D/100\rfloor$ and allow $O_m(\log D)$
changes of the tested or intermediate cut rank.
A neutral charge word supported on these offsets
preserves every gap at distance at least $R$ on
the relevant rows. Indeed the two counts outside
this physical window do not change and all affected
labels lie within $2W+O_m(\log D)+3$ of $j$.
An empty stretch reaching past the window causes
no problem since at most the two neighbouring gaps
extend past its ends. Thus such a neutral word
commutes with $B$ there. The argument applies
to the entire finite list of shifted test ranks
with **the same** $B$, and also to linear combinations
of these words. This last property permits taking
finite differences without differentiating the condition.

In step 1 of the cut proof retain its single
quasiparticle estimate (3) with the following
truncation. For $\|f\|_{1/4}\le D^{1/1000}$ first
apply that estimate at the full chart since
$D\le1/s$. Then truncate the resulting packets
to $W$. The change in ordinary norm is bounded by
$C D^{-1/4+1/1000}$ by the weighted Fermi projection
bound, hence also in the single-rank seminorm by
the bandwidth estimate there. This gives error
$O(D^{-1/1000})$. Half-line and Fermi projections
through a fixed number of iterations preserve the
weighted bounds up to constants as in that proof.

Choose transfer pairs in step 2 up to
$2A_k\le D^{1/1000}$. Thus $k\asymp\log D$.
The Gram estimates are unchanged, and the
orthonormalized packets before chart truncation
have weighted norm $O(\sqrt{k}D^{1/4000})$.
Truncating to $W$ and orthonormalizing again costs
at most $C k^C D^{-1/4+1/4000}$ per packet in
ordinary norm. The same filled and empty projection
argument therefore gives a single-rank error at
most $C k^C D^{-1/1000}$ in (4) there. In particular
the high powers of the centred transfer in step 3
have the bounds (6) with this smaller chart.

## Inserting the condition

All neutral transfers and their powers commute
with $B$ on the selected rows as above. Thus when
bounding the iterated commutator with a cut projection
one can put $B$ **next to that projection**, between
the two vectors estimated by (6). It disappears
by the contraction bound. The Taylor-polynomial
inversion in step 3 is unchanged.

In step 4, for clarity, consider the two end errors
in the Wick recursion for an original neutral word.
When the left field is an annihilator, move it to
the right through the other fields by the CAR.
Move $B$ to the far left through each surviving
**neutral** term and the cut projection before
estimating the rightmost annihilator. The left
vector with the cut projection has norm bounded by
the unconditioned cut count, and the right vector
uses the bandwidth and single-quasiparticle bounds.
For a creator on the left keep $B$ at the far right.
Commute the creator through the cut projection,
retaining the first differences as in that proof.
The left endpoint now uses the unconditioned
annihilator estimate. On the right the remaining
charged word acts on $B\Psi$ with bounded norm by
bandwidth, since all input cut counts there are
bounded by the unconditioned counts. This argument
does not require the distant condition to commute
with a field that changes the total particle number.
All resulting first differences still involve neutral
words on the original space.

Consequently (8)–(9) of the cut proof hold at any
fixed difference order $p$ with error
$O_p(k^{1-p/2})$ and with the specified condition.
The normalization $\phi_i(n_0)=\langle B\rangle$
is still exact at every required rank $i$, since
that particle occurs at precisely one physical cut.
The same finite inversion now gives
$\phi_j(n_0 n_1)=2\omega(n_0n_1)\langle B\rangle+
O_p(k^{1-p/2})$. The left side is $\langle A_j B\rangle$,
and the free factor is $\alpha$. Choose $p\ge 2m+2$
to get (2).

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.

## Matrix weights and arbitrary subintervals

For any material interval $I$ of length $n\le N$
and arbitrary internal matrices $\|b_i\|\le1$, let
$\Psi(q)$ denote the internal vector on charge
configuration $q$, including the root position.
Then for every fixed $m$
$$
 \left(\sum_q\max_{U\subset I\ \mathrm{interval}}
     \left\|\sum_{i\in U}(A_i(q)-\alpha)b_i\Psi(q)\right\|^2
                                                  \right)^{1/2}
       \le \frac{C_m n}{[\log(2+\min(n,1/s))]^m}.               \tag{3}
$$
Any fixed moment of a normalized gap count may
multiply the summand on the left with its own
constant, where the count is the mean of $1+g_i$
over any nonempty fixed set of labels (which may
grow with $N$).

First bound any fixed partial sum by expanding
the square on $\Psi$. For pairs at cyclic separation
at least $\sqrt n$ use (2) with
$B=(A_k-\alpha)b_i^*b_k$ and $R=\lfloor\sqrt n\rfloor$
at rank $i$. For smaller separations use the trivial
bound on at most $C n^{3/2}$ ordered pairs. Thus any
one prefix has the squared bound with an arbitrarily
large fixed inverse logarithmic power. Take prefixes
on a mesh of spacing at most
$1+n/[\log(2+\min(n,1/s))]^{m+1}$ using only
$O_m([\log(2+\min(n,1/s))]^{m+1})$ mesh points.
Sum the squared estimates on this mesh and interpolate
by the trivial operator bound times the spacing.
Two prefixes give any subinterval. The moment
extension follows by Cauchy–Schwarz with a larger
power in (3), the pointwise bound $n\|\Psi(q)\|$
and all uniform gap moments from
[the gap tail](../vacancy_excess_20261218/PACKETS.md#empty-intervals-have-uniform-tails).
The latter also apply to the normalized count by
convexity. These estimates concern unrestricted
cover minima only.
