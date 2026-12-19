# Cancelling the interaction cost outside the changed ranks

**[Proved.]** Use [(11)](WINDOW.md) and the anchored
operation (12). Let
$$
 V=\sum_i A_i h_i,\quad H_{\rm mat}=\sum_i h_i,
 \qquad V'=\sum_k A'_k h'_k,\quad H'_{\rm mat}=\sum_k h'_k
$$
be the old and new occupied interactions without the
factor $s$, and their full-contact material versions.
The incoming model is the physical lift of the fixed
bond in (11). Use a fixed internal isometry $T$ into
the output internal space, possibly retaining old
tensor factors in a passive register. Suppose that
outside a bounded interval of ranks about the tested
label $j$, old and new bonds are paired by the list
identification of (12), with
$h'_{k(i)}T=T h_i$. The index is unchanged on the
left and shifted by $\epsilon$ on the right. All
matrices have a fixed norm bound. Only boundedly
many bonds are unpaired. This allows a change of
one occupied rank and any bounded rearrangement
of nearby internal factors, even in an entangled
state. Write $U=\mathcal U T$ with charge and
internal maps acting on separate factors, and
$B=T^*H'_{\rm mat}T-H_{\rm mat}$. Then
$$
  \langle U\Psi,(V'U-U V)\Psi\rangle
                         =\alpha\langle B\rangle+o(1).          \tag{20}
$$
The error tends to zero in the order of (14), uniformly
with the stated bounds. In particular there is no
multiple of the length of either unchanged exterior.
The argument also works with a pairing holding on
a fixed incoming internal subspace containing the
charge components of $\Psi$, since no exterior matrix
needs to be moved through a second material matrix.

## Centering and a norm estimate for changed vectors

Subtract $\alpha$ at every contact in $V,V'$ and
call the resulting interactions $Z,Z'$. The uniform
parts give exactly
$\alpha\langle\Psi,\mathcal U^*\mathcal U B\Psi\rangle$,
equal to the desired term up to $o_D(1)$ by (18)
since $B$ is bounded on the tested input. If pairing
holds only on the specified subspace, restrict $B$
on its right to that subspace here.

For an interval $I$ of $n$ ranks, put
$Z_I=\sum_{i\in I}(A_i-\alpha)h_i$. For each $a$
write $q(n)=\log(2+\min(n,1/s))$. The following
rank-summed bounds hold with $\mathcal U_r$ the same
map as (12) using physical radius $r\le R$ for its
relative unitaries. Use the **same** origin margins,
output rows and offset $D$ at every radius. For
$r$ above a fixed constant,
$$
 \begin{split}
 \|\mathcal U_r Z_I\Psi\| &\le C_a n q(n)^{-a},\\
 \|(\mathcal U-\mathcal U_r) Z_I\Psi\|
                      &\le C_a r^{-1}n q(n)^{-a},\\
 \|(\mathcal U-\mathcal U_r)\Psi\|&\le C/r .
 \end{split}                                                    \tag{21}
$$
The first two also hold for a union of boundedly
many such intervals with the sum of their bounds.
Indeed in the degree argument of (12) each input
count $1+g_i$ now multiplies the squared conditional
norm of $Z_I\Psi$. Apply the moment version of
[(3)](CONDITIONAL.md#matrix-weights-and-arbitrary-subintervals).
The cost of $d$ fields in the summand is still at
most $C\sqrt{1+d}$, summed with the degree bounds
or their $O(1/r)$ differences. Output rows are
orthogonal. Tensoring by $T$ does not change (21).

## The distant intervals

Choose a fixed large constant $C_1$, say 100, and
start the distant region at label distances
$n_0=\lceil C_1 D\rceil$, beyond the unpaired bonds.
Enlarge $D$ as needed before taking the estimates
in this paragraph. Partition paired labels into
intervals with distances $n$ to $2n$ on either
side, doubling $n$ from $n_0$. One can use a common
start on the unaffected arc as in (12). Write $I'$
for the paired interval, and $U_r=\mathcal U_r T$.

For $r=\lfloor n/10\rfloor$ or $R$ if smaller,
$$
                        Z'_{I'}U_r\Psi=U_r Z_I\Psi .             \tag{22}
$$
In every contributing row the output anchor is at
$x-D$ or $x-D+1$. All changed occupations are within
distance $r+O(1)$ of $x$ except for the prescribed
translation of one side. Thus all affected gaps
on either list are within $2r+2D+O(1)$ ranks of
the anchor. To check the assertion even if the anchor
is inside the support, count the particles from the
unchanged exterior on the left to the end of that
support. The total count change is exactly $\epsilon$.
Outside this segment the ranks on the two lists
differ by zero or $\epsilon$ and the physical
adjacency is identical, also across the enumeration
seam. This reasoning uses the full charge conservation
and support of $K_{x,r}$, independently of the degree
of individual terms in an expansion. The output
tests are diagonal, so (22) follows by the internal
pairing. In particular one can stop at distances
larger than $C(R+D+1)$: on the entire remaining
arc (22) holds with $U$ itself.

Compare the contribution to (20) from $I,I'$ with
zero using (22). For the input expression change both
occurrences of $U$ to $U_r$, at cost $O_a(q(n)^{-a})$
by (21) when $r<R$. For the output expression expand
$U=U_r+(U-U_r)$. Each cross term costs the same,
by (22), (21) and hermiticity. The term quadratic
in $U-U_r$ costs $C n/r^2=O(1/n)$ by the trivial
operator bound. For clipped endpoint intervals
use the same upper estimates (or enlarge the
interval for the maximum in (3)).

These errors are summable in the required order.
Up to $1/s$ the series over dyadic $n\ge C_1D$
of $q(n)^{-a}$ has vanishing tail for $a>1$.
From $1/s$ to $C(R+D+1)$ there are at most
$O_D(1+\log(1/s))$ scales, and each has the full
logarithmic saving. The $1/n$ series costs $O(1/D)$.
Hence the total distant contribution vanishes.

## The bounded part at fixed offset

On the output the remaining $O(D)$ centred terms
have expectation $o_D(1)$ by (18) with their
individual pulled-back internal matrices. This is
a fixed number of terms before $D\to\infty$.
On the input write $Z_{\rm near}$ for the remaining
sum. Replace both maps in
$\langle U\Psi,U Z_{\rm near}\Psi\rangle$
by $U_b$, $b=\lfloor D/3\rfloor$, with error
$O_a(q(D)^{-a})$ by (21). At this shorter radius
every relative operation is strictly on the right
of the anchor test. Thus the tested positions and
rank at that cut are unchanged. In evaluating
$U_b^* U_b$ we can use the same position pair
projectors on the input side.

For insertion $K_{x,b}^* K_{x,b}=I$, so the answer
is just $\langle Z_{\rm near}\rangle+o_L(1)$ by
the origin count. For deletion $K_{x,b}^* K_{x,b}$
is the projection onto one prescribed occupied
and one prescribed empty orbital of the truncated
insertion. The missing projection in the position
pairs has squared norm on $\Psi$, summed over
$x$ and averaged over origins, at most
$$
                              C/b^2+o_D(1).                    \tag{23}
$$
Indeed for fixed $b,D$ it is a finite charge test
on the right of the tested sites, commuting with
the count. The cut calculation of (19) on the
input gives twice the free expectation with the
anchor occupation for each relative position,
weighted by its origin fraction. This is bounded
by twice the free probability of failing the
orbital test because the two projections commute.
Each truncated orbital differs in norm by $O(1/b)$
from the corresponding exact missing vector by the
polar truncation estimate. In the free sea an
occupied test fails with probability the squared
norm outside the occupied band, and conversely for
an empty test. Use the sum of these two probabilities
to get (23).

The missing input contribution is therefore at most
$(C/b+o_D(1))\|Z_{\rm near}\Psi\|$ by Cauchy–Schwarz
on the position pairs. Its limsup is at most
$C_a[\log(2+D)]^{-a}$ by (3). Finally the remaining
input expectation $\langle Z_{\rm near}\rangle$
tends to zero for fixed $D$ by the single-contact
estimate in (11). Letting $D$ increase proves (20).

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
