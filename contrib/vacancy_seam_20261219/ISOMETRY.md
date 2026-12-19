# A half-line shift with two invariant Fermi bands

Use the notation of [the claim](README.md). Take the
Fourier convention $e_j(k)=e^{ijk}$ with normalized
Lebesgue measure and write $P$ for the projection onto
the site half-line $j\ge0$. Use multiplier notation for
functions. The bare isometry
$$
               T_b=I+\phi P,\qquad \phi=-e^{2ik}-1
$$
leaves the two positions 0 and 1 unused. The function
$\phi$ vanishes at $k=\pm\pi/2$, and $|1+\phi|=1$.
These two facts allow cutting its action apart in
momentum without changing the index.

## Packet convention

Take real smooth $\chi_i$ on the two open bands such
that $\sum_i\chi_i^2=1$ almost everywhere. Use finitely
many interior patches and a dyadic partition approaching
each end on each side. Each patch of size $\delta_i$
is supported in a closed subinterval of one band with
$|h|\asymp\delta_i$, of length $O(\delta_i)$, with
derivatives of order $a$ bounded by $C_a\delta_i^{-a}$.
There are boundedly many patches of a given size and
bounded overlap even after a fixed small enlargement.
One obtains this by normalizing overlapping rescalings
of a fixed bump by the square root of their sum of
squares. Interior sizes count as one.

A packet on a patch is smooth, supported in its small
enlargement, with derivative bounds
$C_a\delta_i^{-1/2-a}$ including $a=0$. Different
fixed enlargements inside the band are harmless.
Use the following rules for kernel bounds.

1. A smooth kernel supported on two patches of sizes
   $\delta,\delta'$ with mixed derivatives bounded by
   $C_{ab} w\delta^{-a}(\delta')^{-b}/\sqrt{\delta\delta'}$
   is a sum of packet outer products of total absolute
   coefficient at most $Cw$. One may use any prescribed
   finite number of packet derivatives with its own
   constant. Indeed rescale both variables to fixed
   boxes and expand in a double Fourier series, with
   smooth cutoffs returning to the enlarged supports.
   Arbitrarily many integrations by parts pay for
   the derivatives of the individual exponentials.
   This bounds the trace norm too.
2. On a packet of scale $\delta$ the projection $P$
   followed by a smooth cutoff on a comparable scale
   has the same packet bounds there. The Fourier
   coefficients of the packet are bounded by
   $C_b\sqrt\delta(1+\delta|j|)^{-b}$ for every $b$,
   so retaining one half of them preserves every
   required derivative estimate. The same argument
   applies in one variable of a smooth rescaled kernel.
3. The kernel of $[P,f]$ is the divided difference
   $(f(l)-f(k))/(1-e^{i(k-l)})$ with respect to
   normalized measure, with the diagonal filled in.
   This follows by radial summation of the geometric
   series. Restricted to a common scale $\delta$
   this kernel has the first rule's bounds with
   $w=O(H)$ if $f$ has derivative bounds
   $C_a H\delta^{-a}$ on the patch and its neighbours.
   For a fixed smooth $f$ the bound improves to
   $w=O(\delta)$ by the smooth divided difference.
   Separated patches of comparable size obey the same
   estimates by the denominator bound.

## Cutting the shift

Set
$$
             B=\sum_i\chi_i\phi P\chi_i,\qquad T=I+B .
$$
This defines a bounded operator by the quadratic
partition of unity. It preserves both bands. $B$ and
$B^*$ send a packet of size $\delta$ to a bounded
sum of comparable packets with coefficient $O(\delta)$
by the second rule. For either $a=h$ or $a=e^{2ik}$,
$$
               [a,T]=\sum_i\chi_i\phi[a,P]\chi_i              \tag{1}
$$
is a sum of comparable-scale packet outer products
of total weight $O(\delta^2)$ at each scale.
We will keep this bound under polar normalization.

Also $T-T_b=\sum_i\phi\chi_i[P,\chi_i]$ is trace
class. To see the spatial locality, for a patch of
size $\delta$ restrict first the second variable to
an $O(\delta)$ neighbourhood, using an ordinary smooth
cutoff which can cross a band endpoint. Rules 1 and 3
give weight $O(\delta)$. For the rest partition the
second variable into smooth annuli of distance
$r\gtrsim\delta$ of dyadic sizes up to order one.
There $\chi_i(l)=0$ and the kernel has magnitude
$O(\delta/r)$ with the corresponding scaled derivative
bounds. The outer product weight is at most
$C\delta\sqrt{\delta/r}$ on that annulus. Sum in
$r$ and then $\delta$. If either spatial argument
is restricted to $|j|>R$ the trace norm is $O(1/R)$,
by multiplying each bound by
$C_b(1+\delta R)^{-b}$ from the packet Fourier tails
and summing. The packet decomposition here uses
ordinary intervals even across the endpoints, which
is allowed for this locality estimate.

Thus $T$ is Fredholm of index $-2$ by compact stability.
Complex conjugation of site coefficients followed by
multiplication by $(-1)^j$ interchanges the bands and
preserves $T$ if the partition is chosen symmetric
under $k\mapsto\pi-k$. Make this choice. The two
restrictions are Fredholm and each has index $-1$.
In each band we may add a smooth finite-rank kernel
supported away from the ends to make $T$ injective.
Indeed an exact finite-rank isometry from its kernel
into the orthogonal complement of its range first
gives an operator bounded below. Approximate this
correction in norm by outer products of smooth
functions compactly supported inside the band.
The lower bound persists and the index is unchanged.
Keep the notation $T$ for this corrected operator.
All the preceding packet and locality statements
hold with additional interior terms.

## Polar normalization

Both $E=T^*T-I$ and $E'=TT^*-I$ are sums of smooth
kernels on comparable patches, of weight $O(\delta)$
at each scale. Here are details for $E$. Before
the finite-rank repair, write
$$
 B^*B=\sum_{i,j}\chi_i P(\chi_i|\phi|^2\chi_j)P\chi_j .
$$
Only overlapping patches occur. Commute the first
$P$ through the middle function and use $P^2=P$.
The main sum becomes $\sum_j\chi_j|\phi|^2P\chi_j$.
Together with $B+B^*$ this leaves just
$\sum_j\chi_j[P,\bar\phi]\chi_j$ since
$\phi+\bar\phi+|\phi|^2=0$. This has weight
$O(\delta)$. The commutator error has weight
$O(\delta^2)$ by the three rules. More explicitly,
for $f=\chi_i|\phi|^2\chi_j$ the factor $[P,f]P$
can be evaluated as $P f P-f P$. To control its
smooth kernel use $[P,f]$ first, whose second
argument away from the patch has the annular bound
of the preceding section with height $O(\delta^2)$.
Applying $P$ in this argument and restricting back to
the patch preserves the near bound by rule 2.
For an annulus at distance $r\gg\delta$ the extra
projection kernel is bounded by $C/r$, integrated
over length $O(r)$, so the contribution to the
pointwise kernel is at most $C\delta^2/r$ with
the same rescaled derivative bounds. The geometric
sum is $O(\delta)$ in pointwise magnitude, or
$O(\delta^2)$ in weight. For $BB^*$ the middle
function is $\chi_i\chi_j$ instead, with $\phi$
and $\bar\phi$ outside. After that commutation
also commute the right $\bar\phi$ across $P$.
The same estimates apply. The interior correction
affects only smooth kernels away from the ends.

Define
$$
            V=T(I+E)^{-1/2},\qquad
      (I+E)^{-1/2}=I-\tfrac12 E+E C E,
$$
where $C$ is bounded by functional calculus since
$T$ is bounded below. Then $V$ is an isometry with
the same range as $T$ on each band. The correction
$TE$ consists of kernels of weight $O(\delta)$ on
comparable scales, since $T$ preserves packet bounds.
In $TE C E$ the two outer decompositions give
weight $O(\delta\delta')$ for arbitrary pairs of
scales, using boundedness of $C$. Thus the trace
norm tail bound $O(1/R)$ relative to $T_b$ persists.

On a packet of size $\delta$ both $h$ and
$e^{2ik}+1$ cost a factor $O(\delta)$. Consequently
for $a=h$ or $a=e^{2ik}$, $[a,V]$ is the sum of

* comparable-scale outer products of weight
  $O(\delta^2)$ per scale, and
* arbitrary pairs of scales of weight
  $O(\delta\delta'(\delta+\delta'))$ per pair.

This uses (1) for the leading part and the preceding
decomposition for the polar correction. Dividing the
two argument packets by $|h|^{1/2}$ costs at most
$C/\sqrt{\delta\delta'}$ in the product of norms.
Both resulting dyadic sums converge absolutely,
proving the stated weighted commutator bounds.

Finally any missing vector $\eta$ satisfies
$\eta=-E'\eta$. The comparable-patch kernel estimate
gives, on a patch of size $\delta$, norm bounded by
$C\delta$ times the sum of its norms on boundedly
many comparable patches. Iterating any fixed number
of times gives $O_b(\delta^b)$ for every $b$.
Differentiating the last kernel in the iteration
costs only the corresponding inverse powers of
$\delta$, so the vector is smooth and flat at
both endpoints. Its Fourier coefficients decrease
faster than any inverse power. Since the two bands
are invariant and each missing space has dimension
one, filling just the negative missing line proves
the covariance identity in the [claim](README.md).

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
