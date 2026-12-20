# Arbitrary tape lengths from the two-sided release

**[Proved, unrestricted successive limits on fixed rings.]**
Use the [four-state bond (4)–(5)](SPLIT.md) with
$$
       w=1,\qquad m_B=3,\qquad u=2,\qquad C=4/d^2,\quad d=20/189 .
$$
Let $H_j$ be the path on $j+1$ cuts with diagonal four
and hopping $-1$. Set
$$
 f(i,j)=\langle i,0|(H_i\otimes I+I\otimes H_j)^{-1}|i,0\rangle,
 \quad F_j=f(j,j),\qquad \Delta_j=F_{j+1}-F_j .
$$
For any integer $n\ge1$ choose
$$
 \kappa=\tfrac12(\Delta_n+\Delta_{n-1}),\qquad
              q=C(F_n-(n+7)\kappa).                             \tag{8}
$$
On every ring $L=(n+7)J$ with $J\ge2$, take the high limits specified in
(4) then $\epsilon\downarrow0$. The lowest $(n+7)2^{nJ}$
states converge as a subspace to all translations of
$$
                        1AAAAA1\,x_1\cdots x_n
$$
repeated with independent bits. The first spacing order
is $\epsilon^4$ and scalar there. There is an open price
window.

## Column reduction

Work in (6). At $\epsilon=0$ the A runs cannot move:
the only walk exchanges B with one bit, and a move
through their compulsory guard would put B directly
next to A. Each B costs three and has at most two walks.
The trimer price is two. Therefore a state with $s_B$
B's and $s_3$ trimers costs at least $s_B+2s_3$, by
the row-sum bound. Both counts are conserved. This
identifies the entire zero space as the neutral words,
with a gap at least one. This argument includes sectors
with no five-runs and the data ring.

The next order, $\epsilon^2$, charges $2/d$ per shared
guard by (7). At the next order, $\epsilon^4$, restrict
to unshared layouts. The complete coefficient is their
diagonal $q$ per marker minus the excursions created by
(3), propagated by the $\epsilon=0$ inverse and removed
by the adjoint of (3). Indeed at fixed length the first
Schur complement at energies $O_L(\epsilon^2)$ has norm
error $O_L(\epsilon^6)$ at this truncation, and coupling
to shared layouts at order four through their second-order
gap has the same error bound. No expansion of a single
isolated release is required after (6).

If there are at least two markers, fix the unique trimer
in the intermediate state. Its location and the other
fixed five-runs specify the initial layout and the only
returning launch. Say the two tapes have $i,j$ ordinary
bits after deleting the guards. The B's start in place
of the two old guards. They can cross each ordinary bit
in the adjacent tape, and no guard. Across the new near
guard this follows from adjacency to A, exactly as on
the far side. No two B's can meet. At an empty tape the
relevant B is trapped at its single cut. Data words in
their order along each tape are preserved, with all
bit values allowed at all cuts since $B0B$ is immaterial
and each A run has both its guards. There are no other
walks on this intermediate component. The two legs have
combined diagonal eight including the cost of the trimer,
so their inverse gain is exactly $f(i,j)$. This proves
the coefficient for cyclic tape lengths $n_b$,
$$
                      \sum_b [q-C f(n_{b-1},n_b)] .             \tag{9}
$$
Distinct data choices are orthogonal throughout. With
one marker its trimer still fixes the unique returning
location. Take $i=L-7$. The two B's now start at opposite
cuts of the **same** $i$-bit tape. Label the left cut
$x$ and right cut $y$ in tape order. The walks preserve
$x<y$, since coincident cuts give $BB$, and the
complementary guards still cannot be crossed. Erasing
the B's leaves the data word unchanged, so the path
matrix is a principal restriction of two independent
legs of length $i$. The inverse at $(0,i)$ is at
most $F_i$, by maximizing twice the endpoint amplitude
minus the positive quadratic form over vectors supported
on the allowed cuts. The single-marker coefficient is
therefore at least $q-C F_i$. The all-data sector has
coefficient zero.

## Supporting price

The [two scalar legs in the five-state spacing argument](../d5_recorded_20261219/BAND.md#marker-spacing)
are exactly those in (9). For completeness let $k_i(t)$
be the endpoint heat kernel of $H_i$. Integrating
$k_i(t)k_j(t)$ gives $f(i,j)\le(F_i+F_j)/2$.
For any shift in $[2,6]$ the terminal resolvent starts
at $1/x$ with $x$ in $[6,10]$, then iterates
$p\mapsto1/(x-p)$. Its values increase, stay below
$1/5$ and consecutive increments have ratio at most
$1/25$ by subtracting the two fractions. Integrate
over the spectral measure of the other leg. For
$A_{i,j}=f(i+1,j)-f(i,j)$ this gives positivity and
$25A_{i,j}\le A_{i-1,j}$ for $i\ge1$. Consequently
$$
    25\Delta_i\le A_{i-1,i}+A_{i-1,i+1}
          \le 2\Delta_{i-1}+\Delta_i,
$$
using $\Delta_i=A_{i,i}+A_{i,i+1}$ and
$A_{i-1,i+1}\le A_{i-1,i}+A_{i,i}$ by symmetry and
monotonicity. Thus $\Delta_i$ is strictly decreasing.
Adding $C\kappa L$ to (9) gives at least
$$
              \tfrac C2(\Delta_{n-1}-\Delta_n)
                              \sum_b|n_b-n|
$$
with equality at the desired layout. The same lower
bound applies to one marker by the preceding restriction,
and then $i>n$. Zero markers lose by $C\kappa L$. Strict inequalities
survive all sufficiently small changes of $\kappa$
within $(\Delta_n,\Delta_{n-1})$ and corresponding $q$
in (8). This proves unrestricted selection. It does
not establish motion or criticality of the retained bits.

Codex GPT-6, 2026-12-19. Analytic calculation. No independent review.
