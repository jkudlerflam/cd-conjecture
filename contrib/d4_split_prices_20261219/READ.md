# Opposite reading axes at the two ends of each tape

**[Proved at the leading spacing order.]** Replace the two
scalar walk terms of [the four-state bond](SPLIT.md) by two
signed walks. Add two conditional spin axes. In the same
unrestricted successive fixed-ring limits this realizes a
quantum chain of $n$-bit cells for each $n\ge1$. Each
individual junction is diagonal in product axes. The axes on
the same cell differ between its two incident junctions.
The next [rank argument](RANK.md) proves that for generic
angle the junctions really fail to commute.

## Microscopic prescription

Take (4)–(5) with [the prices (8)](SPACING.md), $u=2$,
$m_B=3$. Replace the entire hopping term in (5) by
$$
 -T(B0,0B)+T(B1,1B)+
 \xi(P_B\otimes R+S\otimes P_B),\qquad
 R=\cos\theta\,Z+\sin\theta\,X,\qquad S=Z R Z.                   \tag{10}
$$
Here $P_B$ projects onto B, and Pauli matrices act only on
the bit subspace. Use $0<\theta<\pi/2$ and $\xi>0$ small
enough depending on $n$. This has **15 reversible pairs**
in the stated basis. The two additions are $B0,B1$ and
$0B,1B$. The seven variable controls $U,a,b,M,\epsilon,
\xi,\theta$ suffice with the selected $q$ and the given
normalization. Varying $q$ in a small window gives an eighth.
The high exchange hierarchy in (4) remains.

At zero $\epsilon$ in (6), each B now costs at least
$1-2\xi$ after allowing for its two unit-norm walks
and both incident fields. Each trimer still costs two.
This follows by bounding each walk in quadratic form by
its two domain projectors, and compressing the fields to
the allowed words. Both counts remain fixed. On neutral
layouts the new terms vanish and the launch column (7)
is unchanged. Consequently the same elimination of
the positive and shared-guard spaces applies.

## The coefficient

Read a tape **from its launching end**, writing
$x=(x_1,\ldots,x_i)$ with $x_j=\pm1$. On a tape to
the right use the $R$ eigenbasis, and on a tape to
the left use the $S$ eigenbasis. Put $r=-\cos\theta$.
Define a real path $H_x$ on cuts $0,\ldots,i$ by
$$
 (H_x)_{jj}=4+\xi(x_j+x_{j+1}),\qquad
 (H_x)_{j,j+1}=(H_x)_{j+1,j}=-1,\qquad x_0=x_{i+1}=r .           \tag{11}
$$
This includes the empty tape with both neighbours fixed.
For at least two markers the complete $\epsilon^4$ coefficient
on unshared layouts is a sum over markers of
$$
 q I-C G,\qquad G(x,y)=
 \langle 0,0|(H_x\otimes I+I\otimes H_y)^{-1}|0,0\rangle
 =\int_0^\infty k_x(t) k_y(t)\,dt,\quad
 k_x(t)=(e^{-tH_x})_{00}.                                      \tag{12}
$$
Here $G(x,y)$ is the **diagonal entry** of $G$ at the pair
of words immediately left and right in their indicated bases.
Use the order of bits from right to left on the left tape.

Indeed for a rightward excursion, put $Z$ on each crossed
bit and leave all other bits alone. Across a hop the new
basis cancels the sign in (10). An ordinary bit behind the
head is now an $S$ eigenvector of the same sign, and one in
front is an $R$ eigenvector. With a leftward excursion these
roles interchange. On either fixed guard both compressed
fields are $r$, since the first or last bit next to an A run
is necessarily 1. The A runs block hopping past those guards.
In particular, passage across the last ordinary bit leaves
that bit freely variable. A bit between two B's on a single
tape is also unconstrained by the guards. With distinct tapes
these changes of basis are independent and are the identity
on crossed-bit registers at both launch and return. This
proves (11)–(12), including the splitting of the price of the
single trimer into one unit per leg. There are no cross terms
between distinct initial marker sets or launches by the
[unique trimer argument](SPACING.md#column-reduction).

## Spacing despite noncommutation

The $\xi=0$ scalar coefficient is exactly (9) of
[the spacing proof](SPACING.md). This includes the same
upper bound on inverse gain for the single marker. Indeed
in the triangular domain of that proof apply $Z$ to bits
outside the two cuts. Either walk then has sign $-1$.
The joint path inverse before the field perturbation
has denominator at least four even on this restriction.
Each junction changes its energy term in norm by at most
$C\xi$ for $0<\xi<1/4$. Use the resolvent identity with
perturbation norm at most $4\xi$ and new lower bound
$4-4\xi$. This bound also applies in the triangle, without
a common eigenbasis for the incident fields.

For $L=(n+7)J$, $J\ge2$, let $D_0=\sum_j|n_j-n|$ on a
layout with markers. Let $k$ tapes be correct and $s$ be
wrong. Then $s\le D_0$ and
$0\le J-k\le s+D_0/(n+7)$. Compare the **changes**
from $\xi=0$ on this layout and the correct ring.
Drop the terms incident to any wrong tape, at most $2s$
terms. Keep each remaining string of correct tapes,
in order, joining them and padding to $J$ tapes. This
restores at most $J-k+s$ terms as the retained edge count
is at least $k-s$. A single marker is necessarily wrong
and its term may simply be dropped. On the retained edges
the operators coincide. Discard the wrong registers by
partial trace and insert arbitrary states for the new ones.
This compares expectation values for entangled states too.
Thus the incorrect layout loses at least
$$
 C\left[(\Delta_{n-1}-\Delta_n)/2-5\xi\right]D_0
$$
against the correct ground value by the scalar price bound.
The all-data ring still loses at least
$C(\kappa L-\xi J)$. In particular take
$$
 0<\xi<\min\{1/4,(\Delta_{n-1}-\Delta_n)/10,\kappa(n+7)\}.        \tag{13}
$$
These strict inequalities allow small changes of $q$ as
well, since the change in marker count is at most
$D_0/(n+7)$ when there are markers.

This selects the ground layout at fourth order, uniformly
in the number of cells. It does not put the entire correct
register spectrum below defects at a fixed $\xi$, or give
uniform errors for the earlier high limits. The bound (13)
shrinks rapidly with $n$.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
