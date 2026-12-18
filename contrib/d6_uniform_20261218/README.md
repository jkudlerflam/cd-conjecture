# Uniform removal of the mobile carriers at six states

## Claim and status

**[Proved]** In the [six-state nearest-neighbour trimer](../d6_trimer_20261218/README.md)
one can eliminate the carriers for the unrestricted **ground energy
and pressure** with an error smaller than the leading Majorana energy
scale, uniformly in volume. The reduced model includes all moving
marker layouts. This step needs no commensurability or spacing test.

Fix all controls except $t$, with the physical ranges there. Let
$H_0$ consist of all carrier terms including the switch, bridges,
conversion and diagonal penalties. It excludes pair emission and
all terms surviving on neutral words. Write $H=H_0+V+W_0$, where
$V=k\sum_b(E_b+E_b^\dagger)$, $E_b=|XA\rangle\langle WW|_b$,
and $W_0$ contains the two marker potentials and weak data exchange.
Put $A=\sum_b E_b$, and let $H_2$ be $H_0$ with exactly two carriers.
On the three-letter neutral space $\{0,1,W\}^{\otimes L}$ define
$$
 H_{\rm neu}= W_0-k^2 A^\dagger H_2^{-1} A .                        \tag{1}
$$
This is a reduced operator. All six states still count in the
physical spin dimension. Write $F_T$ for free energy, with the
ground energy at $T=0$. For some $c,C,t_0>0$ independent of
$L\ge6$, $0<t<t_0$ and $T\ge0$,
$$
 -Ct^{27}-T\log(1+3e^{-c/T})\ \le\
 \frac{F_T(H)-F_T(H_{\rm neu})}{L}\ \le\ Ct^{27}.                 \tag{2}
$$
The thermal term is zero at $T=0$. The band scale is $h^2t^{25}$.
In particular (2) permits the thermodynamic limit first. The bound
by itself does not give the thermal coefficient as $T\to0$ at fixed
$t$, nor selection, marker order or a microscopic Virasoro charge.

## Local inverse with the full initial penalty

Let $N$ count carriers and $M$ count adjacent carrier pairs.
The [bond squares](../d6_trimer_20261218/REDUCTION.md) without
emission give $H_0\ge c_0 N+UM$ for small $t$. Use the norm of
an interaction given by the supremum over sites of the sum of
incident term norms, with an exponential weight on interval
length when indicated. Anchored terms at distance radius $r$ from
a bond with norm $\le C e^{-\gamma r}$ give a bounded such norm
with some positive exponent. All estimates are uniform on rings,
stopping interval growth when the whole ring is reached.

There is a sum $S^+=\sum_b S_b^+$ of local two-carrier creation
operators, with exponentially weighted norm $O(k/U)=O(t^{10})$,
which on neutral words agrees bond by bond with $k H_2^{-1} E_b$.
Each summand acts only on an input with no carriers in its support
and leaves the exterior unchanged.

To construct it split $H_2=D_2+B_2$ into the terms preserving
carrier positions and the rest. The first block includes all
divergent terms. The rest has bounded operator norm by the two-head
row sums. With $a_0>\|B_2\|+1$ fixed uniformly put
$L_2=D_2+a_0 I$, $P_2=a_0 I-B_2$. Then $0\le P_2$ and
$L_2=H_2+P_2\le C H_2$. Thus
$\|L_2^{-1/2}P_2 L_2^{-1/2}\|\le q<1$ independently of volume
and $t$. In the Neumann series
$$
 H_2^{-1}E_b=\sum_{r\ge0} L_2^{-1}(P_2 L_2^{-1})^r E_b
$$
the rightmost inverse on the fresh adjacent pair costs $O(1/U)$,
since the position block retains $U$. For $r\ge1$ group the
remaining $r$ inverses symmetrically to obtain a norm bound
$Cq^{r-1}/U$. Each position-preserving inverse needs only the
heads and immediate neighbours, since all other bonds act as
zero there. Each $P_2$ moves a head at most one site. Consequently
a radius $r+2$ about the emission suffices on neutral inputs.
Extend that restricted matrix by zero on inputs with any local
carrier. The norm does not increase. This constructs $S^+$ and
also proves exponential locality of (1), since the annihilating
bond on a neutral return must meet the created heads.

## Rotation and a large commutator

Set $S=S^+-(S^+)^\dagger$ and $D'=V+[S,H_0]$. The part
$D_b^+=kE_b+[S_b^+,H_0]$ annihilates the global neutral space
by construction. Its norm bound as an anchored interaction is
$O(t^{-3})$, but this large part has **an adjacent pair on output**.
Indeed $[S_b^+,UM]$ can only add adjacency, since the creation
maps leave existing carriers untouched. The rest
$[S_b^+,H_0-UM]$ is $O(t^{10}D)=O(t^4)$ with exponential decay.

For clarity, one can impose local annihilation while keeping both
bounds. Group the terms $d_r$ of $D_b^+$ on increasing intervals
$I_r$ of radius $r+O(1)$, and put
$B_r=\sum_{j\le r}d_j$, $P_r$ the projector to no carriers on
$I_r$, $Q_r$ the projector to at least one adjacent pair there.
Include all bonds contributing to a commutator inside its label.
On local neutral inputs, extending the exterior by fixed data and
using global annihilation gives
$$
 \|B_rP_r\|\le Ct^{-3}e^{-\gamma r},\qquad
 \|(1-Q_r)B_rP_r\|\le Ct^4e^{-\gamma r}.
$$
For the second bound project the tail also onto the unchanged
exterior. An adjacent pair in that projected output must be entirely
inside $I_r$. The bounds hold after reducing the decay exponent
to absorb polynomial factors. Replace $d_r$ by
$d_r+B_{r-1}P_{r-1}-B_rP_r$, with empty initial sum. This telescopes,
annihilates $P_r$ and retains the two output bounds, since an
inner adjacent pair is still adjacent in the larger interval.
For a summand of norm $a_r$ with input outside $P_r$ and output
in $Q_r$ the expectation is bounded by
$a_r\sqrt{\langle1-P_r\rangle\langle Q_r\rangle}$.
Sum over anchors and radii, using the counts of carriers and
adjacent pairs in each interval, and include the adjoints. Thus
$$
 |\langle D'\rangle|\le C t^4\langle N\rangle+
 C t^{-3}\sqrt{\langle M\rangle\langle N\rangle}
 \le \tfrac14 U\langle M\rangle+C(t^4+t^7)\langle N\rangle.        \tag{3}
$$

## The remaining terms

Expand $e^S H e^{-S}$, keeping the following terms,
$$
 H_0+D'+W_0+R_2+[S,W_0]+
 \tfrac12[S,[S,V]]+\tfrac16[S,[S,[S,H_0]]],\qquad
 R_2=\tfrac12[S,V+D'] .
$$
The omitted norm is $O(Lt^{27})$. Indeed the starting norms of
$H_0,V,W_0$ per site are $O(t^{-13}),O(t^{-3}),O(t^7)$ and the
first omitted commutator counts are four, three and two. For these
finitely many commutators, summing over intersecting intervals
costs a polynomial in their lengths absorbed by the exponential
weights. The integral Taylor remainder uses unitary conjugation
of the last nested commutator, so no extensive exponential is
introduced.

The last three retained terms have local norm $O(t^{17})$ and
change carrier number by a nonzero amount. $R_2$ has local norm
$O(t^7)$ and changes the count by zero or four in absolute value.
Its four-creation part has output containing an adjacent pair
except for terms of norm $O(t^{14})$ locally. Indeed use the
original, untelescoped commutators here. Either $V^+$ or the
large part of $D'^+$ leaves an adjacent pair, preserved by any
following creation in $S^+$. The other part costs $O(t^4)$
before the extra $S^+$. The four-annihilation part is the adjoint.
By summing local squares these terms together cost at most
$$
 \tfrac14 U\langle M\rangle+\tfrac14 c_0\langle N\rangle+
 C L(t^{14}/U+t^{28}+t^{34})
$$
in absolute expectation. For example an output with a pair gives
$O(t^7)\sqrt{L\langle M\rangle}$ by the same incidence sum as
in (3), without an input restriction. For the others use $N$.

The number-preserving terms $W_0+R_2^{(0)}$ compress to (1).
Indeed $D'$ vanishes on the neutral space from both sides and
the compression of $[S,V]/2$ is the negative return. Compress
each labelled term to local neutrality and extend it by zero on
the complement. The difference annihilates local neutral words
from both sides by local number conservation and costs
$O(t^7)\langle N\rangle$. Call the sum of the extended terms
$K$. Combining the estimates gives the operator lower bound
$$
 e^S H e^{-S}\ \ge\ K+c_1 N-C L t^{27},\qquad c_1>0 .
$$
The compression of the transformed operator to all neutral words
is (1) up to $O(Lt^{27})$ directly, giving the opposite variational
bound.

## Tracing over missing sites

$K$ preserves the set of carrier sites. On any such set $I$ it
acts on the remaining sites with the terms touching $I$ dropped.
Embed these sites in the all-neutral space by fixing data zero at
$I$. The compressed (1) differs from this operator by at most
$C t^7|I|$ by the incident norm estimate. Restricting trial
states in the free-energy principle can only raise the free
energy. Each missing site has three carrier labels. Thus the
upper bound on the partition function relative to the neutral
trace, apart from $\exp(CLt^{27}/T)$, is
$\sum_I 3^{|I|}e^{-c|I|/T}$ after reducing $c_1$ slightly.
This proves (2), including its zero-temperature limit. The
neutral thermodynamic density exists for fixed $t$: truncating
the inverse series gives fixed-range interactions with the same
local rules on all sufficiently large rings and uniformly vanishing
tail per site.

## Provenance

Codex (GPT-6), 2026-12-18. Analytic proof and self-check by
retaining the carrier count in every commutator and comparing the
neutral compression with the original two-carrier calculation.
No additional numerics or independent review. This step complements
the [finite-size packet estimate](../d6_packet_20261218/README.md),
which controls actual levels but requires a size-dependent coupling.
