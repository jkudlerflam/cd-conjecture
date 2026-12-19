# Local neutral expansion and cutting the chain

## A norm suitable for comparing different volumes

**[Proved]** Use the notation of the
[six-state rotation](../d6_uniform_20261218/README.md) and the
[neutral expansion](../d6_pressure_20261218/COMPARISON.md).
Fix the finite controls and take $t>0$ sufficiently small. In
units $\tau=h^2t^{20}$ write
$$
 \mathcal A_t=\nu N_W+ Z_{\rm rem}-Y_P^\dagger K_0(t)^{-1}Y_P,
 \qquad
 \mathcal C_t= (2D/h^2)N_1+\mathcal A_t .
$$
Here $N_1$ counts singleton runs of markers, $D=t^{-6}$,
$Y_P=S_2+S_3$ and $Z_{\rm rem}$ is the short-range diagonal
term of the [physical reduction](../d6_trimer_20261218/REDUCTION.md).
The following expansion is exact on the neutral space.
$$
 H_{\rm neu}/\tau=\mathcal C_t+t^3 \mathcal B_t .                  \tag{1}
$$
Both $\mathcal A_t$ and $\mathcal B_t$ have bounded exponentially
weighted interaction norm, uniformly in $t$ and volume. They can
be chosen with common local rules on rings. Thus cutting a bounded
number of bonds and joining the pieces in any order, preserving
orientation, costs $O(1)$ for each of these two interactions in
operator norm, even if the number of rings changes. The singleton
term is kept separately. Its coefficient diverges.

For precision, use sums over anchors and range labels $r\ge0$,
with each piece of norm $\le C e^{-a r}$, supported on a radius
$r+O(1)$ interval, agreeing on any rings where this neighbourhood
does not wrap. Constant factors in the definition of radius are
immaterial. More generally one may sum the norms of many pieces
with the same label. For a fixed set of cuts only $O(1+r)$ anchors
per cut can differ at label $r$. On a short component all its sites
can be charged when the radius reaches around it. Summing proves
the cutting bound. This argument also applies to the difference
in expectations under tracing a part out and closing the remaining
piece, provided the separate energy of the deleted part is included.

## Analyticity before the large cancellations

In the [local inverse construction](../d6_uniform_20261218/README.md)
let $X(t)=(D_2+a_0 I)^{-1}$ and $P_2=a_0 I-B_2$ where $D_2$
preserves carrier positions. All terms moving a carrier are
independent of $t$. Thus $P_2$ is positive with spectrum in
$[1,C]$ by the choice of $a_0$. Each position block of $X$ is
one of finitely many local matrices tensored with an identity.
Each entry is rational in $t$, bounded as $t\downarrow0$ on
the real axis. It therefore extends holomorphically through
zero on one common disk. On adjacent positions the entries are
$O(t^{13})$ there, by the real-axis bound with the adjacent
penalty retained. The uniform contraction estimate on the positive
real axis gives
$$
   \|P_2^{1/2} X(0) P_2^{1/2}\|\le q<1
$$
by continuity and equality of the two positive sandwich norms.
Uniform continuity of the local blocks now gives the same bound
with $q'<1$ on a smaller **complex** disk. In the Neumann series
for $H_2^{-1}E_i$, the factor $X(t) E_i$ retains $t^{13}$.
The remaining powers of $X(t)P_2$ are bounded by $C(q')^r$
by this similarity estimate. They have the same local support
as in the real construction. There are only $O(1+r)$ possible
annihilation bonds at the end of such a path. Including $k^2$
and $W_0$ proves uniform analytic locality of $t^{-7}H_{\rm neu}$.

The return in $\mathcal A_t$ has the same property without a
prefactor. The low two-head matrix $K_0(0)$ has spectrum in
$[c,C]$. For a sufficiently large constant $C'$ the series
in powers of $1-K_0(t)/C'$ converges geometrically and uniformly
on a disk, by the bounded conversion norm. The allowed heads and
the source restrictions at each step involve only local tests.
Only sinks in the reached interval can contribute. This gives
the asserted common local rules. The rational diagonal
$Z_{\rm rem}$ is analytic at zero.

Apply these results to
$t^{-7}(H_{\rm neu}-\tau\mathcal C_t)$. Its Taylor coefficients
of degrees below $16$ vanish as **global operators on every
ring** by (2) of the
[neutral calculation](../d6_pressure_20261218/COMPARISON.md),
since $\tau t^3=h^2t^{23}$. Subtract these Taylor polynomials
piece by piece. Their sum is exactly zero, so the operator has
not changed. Cauchy's estimate on the common disk bounds the
remaining terms after division by $t^{16}$ by the same exponential
envelope times a fixed constant. This proves (1). No cancellation
of estimates proportional to the volume is required.

## Lifting to the rotated chain

Let $\Phi$ be the product channel from the rotated to the neutral
space with onsite Kraus operators $P_{\rm neu}$ and
$|W\rangle\langle c|$ for $c=A,B,X$. In this notation the first
Kraus operator identifies the neutral subspace with its copy in
the output. It maps the material indicator to the neutral marker
indicator exactly in the sense that measuring any function of
the indicators commutes with the channel, including for each
individual measurement outcome. Use a hat for the adjoint lift
$\Phi^*$, which is local and contractive. Then the exact rotated
Hamiltonian can be written as
$$
 \widetilde H=H_0+\tau\widehat{\mathcal C_t}
           +\tau t^3\widehat{\mathcal B_t}+\mathcal R .          \tag{2}
$$
The remainder satisfies (3) of the [carrier bound](CARRIERS.md).
Indeed, the neutral extension $K$ there differs from the lift of
$H_{\rm neu}$ only on locally occupied summands. The difference
on any such term is bounded by its local norm times the local
carrier probability. This costs $O(t^7)$ times exponentially
weighted local counts and is absorbed in that estimate. Linearity
of the channel allows (1) after summing the compressions.

The remainder labels too can be taken to agree away from cuts.
Use the local inverse series and the commutator construction
there, labelling by the intervals reached before truncation to
the ring. Terms telescoped at the last radius agree until the
interval wraps. For nested commutators add the support lengths
of the participating terms as a range bound. The same exponential
loss estimate works with this additive weight, since the actual
length is at most the sum. Thus when comparing two ways of
closing intervals one needs to bound only the terms reaching
the cuts. The estimate (3) there still applies with the enlarged
labels, since its incidence sums absorb polynomial factors.
In particular a fixed number of cuts has a remainder cost bounded
by a constant times local exponentially weighted carrier and
adjacency counts on both sides plus $O(t^{27})$.

## Scope and provenance

Codex (GPT-6), 2026-12-19. Analytic proof. This transfers the
neutral expansion to local changes of the volume and of the
state. An $O(1)$ cutting bound on $\mathcal A_t$ alone would
be too large to establish the cost of an individual defect.
