# Changing the circumference with every material term prescribed

**[Proved.]** On the [labelled cover](../tagged_vacancy_20261218/INTERVAL.md)
let
$$
       H=H_0+s\sum_{j=1}^N A_j h_j,\qquad A_j=1_{\{g_j=0\}},
       \quad \|h_j\|\le B .
$$
Here $H_0$ has unit hopping, $g_j$ counts holes following label
$j$ and the $h_j$ are arbitrary Hermitian operators on a common
internal space. All may depend on $L,N,s$. Write $E(L,N,h)$
for the minimum **at this count and with these operators**.
For $|N/L-1/2|\le w(s)+o_L(1)$ where $w(s)=o(\sqrt s)$,
$$
        E(L+2,N,h)-E(L,N,h)=-4/\pi+o(\sqrt s).                 \tag{27}
$$
Here and below take $L\to\infty$ at fixed $s$ first, allowing
densities tending to any point in the indicated closed interval.
Equivalently take upper limits over joint sequences with
arbitrarily large $L$ and vanishing distance to this interval at
each fixed $s$, then send $s\downarrow0$. There is no material
translation symmetry assumption.

## Long-gap compression at fixed count

For density in a fixed compact subinterval of $(0,1)$ and
sufficiently small $s$, the compression of $H-E$ to $g_j\ge K$
is at least $cK$ for all sufficiently large $K$, uniformly.
Indeed take any unit vector in that subspace. There is a block
of $m=\lfloor a K\rfloor$ consecutive other gaps, disjoint
also from the immediate neighbours of $j$, with mean hole count
at most $C m$. Here $a>0$ is a small fixed constant so $m<N/4$
even at the maximal possible $K$. Average over the allowed
starts. Measure the block hole count $q$. With probability at
least $1/2$ it is at most $2Cm$. On these outcomes remove $K$
holes from gap $j$ and replace the block by its open hopping
ground state with $q+K$ holes, leaving all internal factors and
the reduced state elsewhere unchanged. Use an exterior root as
in [the block comparison](../tagged_vacancy_20261218/INTERVAL.md#proof-by-an-auxiliary-reservoir-of-gaps).
This is a trial channel, with a fixed decrement on the indicated
gap and results kept in separate summands. Both measurement and
replacement can cost at most a constant in boundary hopping, since
only the ends of the block and the two links at $j$ need be
dropped. The changed contacts cost at most $2sB(m+1)$.

The open minimum at count $q$ is $m e(q/m)+O(1)$ with
$e(u)=-(2/\pi)(1+u)\sin(\pi/(1+u))$ strictly decreasing.
On $0\le q/m\le2C$ adding $K/m\ge1$ to the argument
decreases $e$ by a fixed positive amount. The kinetic saving in
mean is therefore at least $c' m-O(1)$. This proves the claim.
The projection argument of [(11)](WINDOW.md) now gives uniform
factorial gap tails on each spectral window $[E,E+C_0s]$.
All constants may depend on $B$ and the density compact set.

## The global positive estimate

Let $\Psi$ be a ground vector. At density $\rho=N/L$ let
$\alpha_\rho=\rho-\sin^2(\pi\rho)/(\pi^2\rho)$.
The fixed-count [tagged theorem](../tagged_vacancy_20261218/README.md)
gives
$$
  \langle \sum_j A_j h_j\rangle
       =\alpha_\rho\langle\sum_j h_j\rangle+o(L).
$$
The same holds for the free cover ground state tensored with
the incoming internal density matrix. Compare the two energies.
It follows that the excess in $H_0$ above its fixed-count
minimum is $o(sL)$, in the order of limits specified above.
The free sum and the density hypothesis thus give
$\langle H_0\rangle+2L/\pi=o(sL)+O(1)$.

Fix one material root particle, drop its hopping and condition
on its physical position, using the open word on the other
$L-1$ sites. This costs $O(1)$. Formula (2) in
[INTERVAL](../tagged_vacancy_20261218/INTERVAL.md) with chemical
potential zero bounds the two positive traces for these open
words by $o(sL)+O(1)$ in mean. With $d(f_x)$ a particle or
hole annihilator in a packet of scale $\delta$ as in
[(8)](FOCK.md), we have
$$
  \left(L^{-1}\sum_x\|d(f_x)\Psi\|^2\right)^{1/2}
                \le C\min(1,\eta/\delta),\quad
       \eta^2=o(s)+O(1/L).                                    \tag{28}
$$
Use the compression of each packet to the open word and place
the centers relative to the root. Indeed the sum of outer
products over all translates has multiplier $|\widehat f|^2$
bounded by $C/\delta^2$ times the appropriate positive energy.
These formulas concern charge only. Conditioning on the root
leaves arbitrary internal and exterior entanglement.

## A neutral trial

For either sign $\epsilon$ change $L$ to $L+2\epsilon$.
Put $R=\lceil A/\sqrt s\rceil$ with $A$ a large fixed constant.
Use the truncated insertion $K_x=J_{x,R}$ for the positive
sign or its adjoint for the negative sign, as in
[the finite cuts](CUT.md). Follow this operation by a single
physical field $D_x$ on the output at distances $3R$ to $4R$
to the right of $x$, annihilation for insertion, creation for
deletion. Use the normalized profile
$$
 f_x(y)=c_R R^{-1/2}F((y-x)/R)
                       \exp(i k_*(y-x)),
$$
with a nonzero smooth $F$ supported inside $(3,4)$ and
$k_*=\pi/2-M/R$ for annihilation, $\pi/2+M/R$ for creation.
Take $M$ fixed sufficiently large. The ordinary hopping
commutator with this field has norm at most $C_M/R$ by the
nearest-neighbour difference. The product $T_x=D_x K_x$
preserves count. Keep all material labels in order and do
nothing on the internal Hilbert space.

Average over the physical positions of the cut $x$ in squared
norms and energies with weight $1/L$. Omit a margin of $10R+20$
around the root by a diagonal input restriction for each $x$.
Here $x$ has an absolute coordinate, the same root label is
kept, and the physical enumeration seam lies opposite $x$.
The root moves with the exterior on its side of the insertion.
Count the sign of $D_x$ from this root. In the allowed rows all
exterior hopping commutes through the relative map, also across
the enumeration seam or at the root, as in [(12)](CUT.md).
A root hop through the end of an omission margin costs
$O(L^{-1/2})$ in the averaged norm since only boundedly many
cuts per input can meet it. For the bulk estimates condition
on the root and sum over translates in the open word. All
finite support formulas below then have their ordinary CAR
meaning. The two choices of exterior starting site related by
a cyclic translation use the same relative sign from the root.

The averaged squared norm is bounded below by a positive
constant. In fact the packet, moved to the input by the
exterior translation, has all but an arbitrarily small fixed
part of its norm in the intended occupied or empty band at
distance comparable to $M/R$ from the Fermi point. This follows
by summation by parts with $M$ large. Insert a smooth cutoff to
that band and apply (28) to the field of the opposite type.
Its averaged norm on this packet tends to zero at fixed $A,M$,
since $\eta R\to0$. The CAR give the lower bound for the desired
field. Moving the field through $K_x$ just translates the
profile by two and gives an irrelevant sign, since the relative
unitary is supported near $x$. Insertion is isometric. For
deletion the range projection lost is bounded in expectation
by the sum of the two missing-orbital defects, up to $O(1/R)$
by truncation. The defects tend to zero in mean by (28) and
the missing-vector expansions in [FOCK](FOCK.md). The truncated
projection commutes with the distant field. Infinite packet
formulas here and below can first be cut to finite supports
at fixed $s$ and then evaluated away from the root, discarding
a vanishing fraction of translates as $L\to\infty$.

After subtracting the kinetic shift $-4\epsilon/\pi$, the
averaged norm of the hopping commutator is at most
$$
                     C_M/R+o(\sqrt s).
$$
Indeed (8), also in reverse by taking the negative adjoint,
gives a bound $C\eta$ by (28) and the summable weights
$\delta^2$ on comparable scales and arbitrary powers on separated
scales. Truncation costs $C/R$ in ordinary norm by
[CUT](CUT.md#truncation-with-bounded-degree-sums). The additional
field and boundary errors were estimated above.
## The interaction estimate

Write $V=\sum A_i h_i$, with a prime on the larger or smaller
ring. We claim
$$
 \left(L^{-1}\sum_x\|(V'T_x-T_x V)\Psi\|^2\right)^{1/2}=o(R).
                                                                    \tag{29}
$$
Only labels meeting a physical interval of length $O(R)$ can
matter. Split the rows by the last label $j$ before the left
end of that interval, choosing both ends outside the supports.
This label and all labels beyond the interval are unchanged,
since the net count change is zero. For given $j$ drop the
identical exterior terms. The remaining difference has norm
$O(R)$ times the norm of the relative map, by using a fixed
list of $O(R)$ labels starting at $j$. We may thus replace
$K_x$ by the same map of fixed large radius $b$ at cost
$O(R/b)$ by [CUT](CUT.md). This comparison also works when
the nearest left particle is the root.

Split the field at the right into $p$ pieces on physical
intervals of lengths at most $1+R/p$, with packet norms
$a_i$ satisfying $\sum_i a_i\le\sqrt p$. For one piece the
contacts meeting the two active intervals, including their
ends, cost $O((b+1+R/p)a_i)$. To see this with fluctuating
endpoint ranks, split also by the incoming counts up to the
two intervals and inside them. Each active interval changes
its particle count by the prescribed unit, so these are
orthogonal rows before and after. In each row the number
of contacts to retain at the active intervals is bounded
by their physical lengths plus a constant. A gap straddling
an endpoint may simply be charged to that endpoint.

On the intervening unchanged word the difference is the map
applied to an incoming sum
$$
                 \sum_{l\in I} A_l(h_{l+\epsilon}-h_l)
$$
with $I$ a subinterval of the $O(R)$ labels after $j$.
The constant part with $\alpha_\rho$ telescopes to a bounded
matrix. For the centered sum take the pointwise maximum over
all subintervals in the gap representation. Its squared mean
is $o(R^2)$ uniformly in starting label, by the
[fixed-count maximal prefix estimate](../vacancy_excess_20261218/AVERAGE.md)
applied to these bounded matrices. To sum the restriction to
$j$ over $x$, each $j$ occurs at most $1+g_j$ times. The same
squared-mean bound holds with this weight by the factorial
moment bound and the pointwise $O(R)$ norm of the maximum.
Here the maximum means the maximum of the internal vector
norms after applying each matrix sum to the incoming vector
at that configuration. Thus the middle costs $a_i o(R)$ in
averaged norm. Orthogonality of the count restrictions avoids
a factor for the number of possible ranks. Summing the pieces,
dividing by $R$, and taking the volume and coupling limits
at fixed $p,b$ leaves at most $C/b+C/\sqrt p$. This proves (29).

Use the eigenvector equation before applying $T_x$. Normalize
the direct sum of the trials by the norm lower bound. For
each fixed $A$ the upper energy change after the kinetic shift
is at most $C_M\sqrt s/A+o_A(\sqrt s)$ by (29). Let $A$
increase, then use the reverse inequality on the other ring.
This proves (27). Only the global placement of this auxiliary
change was averaged. There is no average over material patterns.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
