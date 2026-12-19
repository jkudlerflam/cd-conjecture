# Uniform pressure comparison on physical four-state rings

**[Proved.]** For [the literal bond](RODS.md#literal-physical-rule)
use $\lambda$ as energy unit and $q=\sqrt{U/\lambda}$.
Let $P^{\rm spin}_L$ be $T\log Z/L$ on the unrestricted
physical ring, including the ground-energy convention
at zero temperature. For bounded $|\mu|$ and bounded
$T\ge0$, the [leading pressure](PRESSURE.md)
satisfies
$$
             |P^{\rm spin}_L-P|\le C(q^{-1}+L^{-1})             \tag{3}
$$
for all sufficiently large $q,L$. In particular both
[thermal onset laws](PRESSURE.md#edge-laws) hold for
the physical model when $q^{-1}+L^{-1}=o(\epsilon^{3/2})$.
For the density read $j$ as half the expected number
of mixed bonds per site in the original physical chain,
since this is the quantity conjugate to $\mu$.
The conclusion holds for all choices of ground
state by the slope argument.

## Local elimination

Use the notation $q^2D+q(R+W)+K$ of the
[selection proof](RODS.md#selection), $K=\mu P_m/2$
summed over bonds. The following details adapt the
[local high rotation](../d4_crossings_20261219/LOCAL.md).
Here adjacent swaps do contribute, and the extra
order-$q$ price is needed.

A high fault is a singleton group or a wrong label
on a mixed bond whose two runs have lengths at least
two. Call such bonds isolated. A singleton's two
tests sum to at least $1-1/\sqrt2$ there. Allocating
half of each adjacent test to each incident singleton
and keeping isolated tests separately gives
$D\ge c_0 N_H$, with $N_H$ the number of high faults.
Change basis on isolated bonds to simultaneously
diagonalize $Z\otimes X,Y\otimes Z$, using the
product code $00$ for $p$. This is a bounded-depth
group-controlled change of basis since all targets
are disjoint within each word. Use the new basis
for counting faults and the original one for
writing the following rotation.

Let $P_i$ impose absence of high faults within
ten sites of bond $i$. These projectors commute with
$D$. On $P_i$ inputs set $Y_i=W_iP_i$ and let $Z_i$
apply after $Y_i$ the high inverse on the three
central mixed bonds and any touching exterior
tests. These form an isolated cluster after the
swap, bounded in size and invertible by the singleton
bound. Before the swap the affected tests annihilate
the input. Other tests commute through, which gives
$[D,Z_i]=Y_i$ on the whole space. The same argument
works for either direction of the group exchange.

Conjugate by boundedly many layers of disjoint
gates $\exp((Z_i-Z_i^\dagger)/q)$ using a fixed
coloring of supports. Taylor expansion through
second order on $D$, first order on $R,W$ and
zeroth order on $K$ leaves operator norm error
$O(L/q)$ by the bounded number of gates per local
term. Besides $R$, the order-$q$ terms are
$W_i-Y_i-Y_i^\dagger$, each requiring a nearby
high fault at both matrix endpoints. They can
be paid by a fraction of $q^2D$.

The bounded terms on locally high-fault-free
endpoints are $K$ and the negative high return.
For detail let $S_i=Z_i-Z_i^\dagger$.
On these endpoints $[S_i,R]$ vanishes, since
$R$ preserves local regularity and high labels
between the regular and excited subspaces.
The entries of $[S_i,W_j]$ are
$-Z_i^\dagger Y_j-Y_j^\dagger Z_i$.
For a pair of distinct centers the ordered term
$[S_i,[S_j,D]]$ cancels one of the two such
commutators, since $[S_j,D]=-Y_j-Y_j^\dagger$
and
$$
               Z_i^\dagger Y_j=Y_i^\dagger Z_j
$$
on the local regular block. In this identity
both sides use the high inverse on the same
intermediate word, with any other tests still in
their kernels. Disjoint clusters cannot return to
a locally regular endpoint. For a repeated center
the nested term has coefficient $1/2$. This gives
the full negative return including the directed
hops of the [five-site calculation](RODS.md#contact-and-motion).

## Counting bad sites

The exact group identity
$$
    R=\sum_i P_{m,i}(I-Y\otimes Z)+\# BBB-\# ABA
$$
follows by counting B runs, including uniform words.
The negative term counts only singletons. Each
mixed-bond term is positive and on an isolated
allowed label it charges two unless the label is
$p$. Thus after the high payments the two large
orders still pay at least
$$
          c_1 q^2 N_H+c_1 q N_R,
$$
where $N_R$ counts BBB triples and isolated allowed
labels different from $p$. Both counts are diagonal
in the new basis.

In this basis recognize a rod as ABBA with all
four bits zero and an A immediately outside at
both ends. Recognized rods are disjoint. Call a
B site outside all recognized rods bad, with set
$F$. Each bad site sees a fault counted by $N_H$
or $N_R$ within a bounded distance. Indeed a long
B run has a BBB triple at each site or next to it,
a singleton is already charged, and a failed
two-site run has an adjacent singleton A or an
incorrect label. Consequently $|F|\le C(N_H+N_R)$.
No bad sites means exactly an admissible tiling.
## A local operator on the remaining intervals

At fixed nonempty $F$ inject the product basis into
the following space. Keep the bits at the bad sites.
Remove those sites from the ring. Encode each
recognized rod as a length-four tile and every
remaining uncovered A as a single qubit. The image
is a subset of the tensor product of open tilings
on the remaining intervals and the $|F|$ retained
bits. For $F=\varnothing$ use the complete ring
of tilings.

Define $H_a$ there by compressing the sum of ideal
open rod Hamiltonians to this image, acting as the
identity on the retained bit factors. Take the
direct sum over $F$, including the ideal ring when
$F$ is empty. This is a bounded-range sum. In fact
recognition of a rod and membership in $F$ use
fixed neighborhoods. A proposed replacement of
five sites must preserve $F$, change only the
indicated rod and qubit, and preserve all other
tile identities. Only the changed sites and a
fixed buffer can enter these tests. The number
price and contact terms are also local.

On locally fault-free endpoints the computed
bounded terms agree with this lift. This assertion
uses both counts, so all mixed labels are pinned
and all interior B runs have length two. The
return calculation can be made term by term in
its three cases of a same-bond swap and the two
adjacent directions, and the price $K$ splits
equally between the two mixed bonds of each rod.
Thus each bounded difference is a local matrix
with zero block between states with no nearby
fault on either side. More explicitly for the
nearby fault indicator $E_i$ and such a matrix
$M_i$ one has $(1-E_i)M_i(1-E_i)=0$. Cauchy
bounds the absolute expectation by
$C\|E_i\psi\|\|\psi\|$. Use Young's inequality
with a sufficiently small multiple of $qE_i$,
summing the $O(1/q)$ errors and using the bounded
incidence of each fault. In the rotated basis
this proves
$$
      \widehat H\ge H_a+c_2q |F|-C L/q .
$$
Compression to $F=\varnothing$ agrees with the
ideal periodic model up to $O(L/q)$ in norm
because the unpaid errors on this block are just
the Taylor remainders.

## Pressure bound

Use the last compression as a variational lower
bound on physical pressure. In the other direction
the lower operator bound and eigenvalue interlacing
allow the full open tiling spaces for each nonempty
$F$. There are at most $|F|$ nonempty intervals.
By the [bounded cut estimate](PRESSURE.md#proof),
the sum of their total pressures is bounded above
by $LP+C'|F|$ for bounded price and temperature.
The retained bits add at most $T |F|\log2$.
The empty set costs only a constant in the cut
estimate. Thus for $T>0$, summing over sets gives
$$
 P^{\rm spin}_L\le P+C(q^{-1}+L^{-1})
                 + T\log(1+2e^{-(c_2 q-C')/T}).
$$
The last term is uniformly exponentially small
and the same conclusion follows at $T=0$ by
continuity. This proves (3).

The comparison does not assert residual spin
entropy at fixed $q$ and zero temperature. It
controls pressures while the high ratio diverges.

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
