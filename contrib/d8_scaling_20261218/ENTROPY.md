# A growing interval in the actual ground state

**[Proved]** Assume the hypotheses in [README](README.md). For a
cell-translation and charge invariant ground state in one selected
sector, on $\ell$ consecutive whole cells, take

$$
 t\downarrow0,\qquad J,\ell\longrightarrow\infty,\qquad
 \ell(t^2+J^{-1})\longrightarrow0 .
$$

Then the von Neumann entropy in the original microscopic basis obeys

$$
 S_{\rm phys}(\ell)=(F/3+o(1))\log\ell .
$$

This permits $Jt^2$ to diverge. It also applies to physical translation
and charge invariant ground states on the full ring. Bounded partial
cells at the endpoints affect the answer by $O_n(1)$. All logarithms
are natural.

## Step 1. Microscopic to decoded

Use (4) of [PHYSICAL](PHYSICAL.md). The local generators of the wall,
carrier and endpoint rotations have summed norm per cell $O(t^5)$ or
less. For an interval observable of norm one, a single exponential
changes it in norm by at most twice the sum of incident generator
norms, by integrating the commutator. Telescope the conjugations,
using the original observable for each difference and norm invariance
under the outer conjugations. Thus rotation changes the interval state
by $O(\ell t^5)$ in trace norm. These rotations preserve cell translation
and charge. The probability of any out-of-code cell in the rotated
interval is at most
$C\ell t^7(t^4+J^{-2})$ by translation and (4). Projecting onto the
interval code and then comparing to the re-embedded decoded state
costs at most twice the square root of this probability plus the
probability itself in trace norm (purify and project, then use the
decoder on the discarded diagonal block). The total trace-norm
error times $\ell$ tends to zero. Entropy continuity in dimension at
most $8^{b\ell}$ therefore costs $o(1)$.

The decoded state is number and cell-translation invariant. Decompose it
into its two number parities. The reduced entropy of this mixture differs
from the weighted sum by at most $\log2$. Place the Jordan–Wigner seam
just outside the interval. Translation of fermions in a sector has the
twist appropriate to the parity. Specifically if $s$ of the $N$ particles
wrap, the permutation sign $(-1)^{s(N-s)}$ is cancelled by
$((-1)^{N-1})^s$. Thus the interval density matrices in spin and ordered
fermion coordinates have identical entropy, and the excitation density
is translation invariant in each twist. In the following, $d_\nu$ is
the excitation density in twist $\nu$ relative to its own free sea.
Its **weighted average** is $O(t^2+J^{-1})$. We will handle the finite
mixture even when one of its weights tends to zero.

## Step 2. The restricted free covariance

Let $C_J$ be the restriction of the finite-sea covariance $P_J$ to
the $\ell$ cells in one twist, and $C_\infty$ the restriction of
the infinite covariance. The free result proved in
[FREE_ENTROPY](../d8_microscopic_matching_20261207/FREE_ENTROPY.md)
gives

$$
 \operatorname{Tr} h_2(C_\infty)=(F/3+o(1))\log\ell,\qquad
 \operatorname{Tr}\sqrt{C_\infty(1-C_\infty)}=O(\log\ell),
$$

where $h_2$ is binary entropy. The first statement uses the block
Toeplitz jump formula of [Basor, Ehrhardt and Virtanen, Corollary 2.4](https://arxiv.org/pdf/2307.00825).
The second is the trace-norm estimate for the cross-boundary block.

Here is a uniform finite-grid comparison,

$$
 \|C_J-C_\infty\|_1\le C\ell/J\quad (4\ell\le J).               \tag{1}
$$

The matrix symbol $P$ is piecewise analytic of bounded variation.
It suffices by integration against its derivative measure to check
a scalar interval indicator, for example $[a,b')$ on the momentum
circle lifted to a real interval. Changes of values at finitely many
jumps cost $O(\ell/J)$ by rank one. Let $a',b''$ be the first grid
points at or after $a,b'$, respectively, with grid spacing $2\pi/J$.
At displacement $r=x-y$ the difference of grid and integral
coefficients is the difference of two endpoint contributions of the form

$$
 \frac{e^{ira}}{J}
 \left[\frac{e^{i\sigma z}}{1-e^{2\pi i z}}+
             \frac{1}{2\pi i z}\right],
 \qquad z=r/J,\quad \sigma=J(a'-a)\in[0,2\pi).
$$

Use the removable value at zero, taking the endpoint difference.
The bracket is analytic for $|z|<1$, uniformly bounded on $|z|=3/4$.
The matrix with entries $(x-y)^m/J^m$, $0\le x,y<\ell$, has trace
norm at most $\ell(2\ell/J)^m$ by the binomial rank-one decomposition.
The phase is a unitary conjugation. The Taylor series sums to (1).

Write $\lambda_j$ for the eigenvalues of $C_J$ and
$\mu_j=\min(\lambda_j,1-\lambda_j)$. Sorted eigenvalues differ in
total absolute deviation from the infinite ones by at most (1).
For binary entropy the total discrepancy is at most
$n\ell h_2(C/(nJ))=o(\log\ell)$, using
$|h_2(x)-h_2(y)|\le h_2(|x-y|)$ and concavity, or equivalently
$u\log(e n\ell/u)$ for total deviation $u=o(1)$.
For fixed $0<\xi<1/8$ the following consequences will be used.

* The number of middle modes $\mu_j\ge\xi$ is $O_\xi(\log\ell)$.
* The tail $\sum_{\mu_j<\xi}h_2(\mu_j)$ is at most
  $\eta(\xi)\log\ell+o(\log\ell)$, where $\eta(\xi)\to0$.

Indeed the corresponding infinite eigenvalues are within $o(1)$
uniformly. For the tail use
$\sup_{0<x<2\xi}h_2(x)/\sqrt{x(1-x)}\to0$ and the trace bound above.
For the middle use the same trace bound with $\mu\ge\xi/2$.

## Step 3. Control only the modes carrying the logarithm

Take interval eigenvectors $f_j$ of $C_J$, extended by zero. Split the
annihilation operator of $f_j$ into an excitation annihilator for
$(1-P_J)f_j$ and an excitation creator for the conjugate of $P_J f_j$.
Call these two one-particle vectors $u_j,v_j$ in the particle and hole
spaces. Each family is orthogonal, with squared norms $1-\lambda_j$
and $\lambda_j$, respectively. Define

$$
 d_j=\langle b^\dagger(u_j)b(u_j)+b^\dagger(v_j)b(v_j)\rangle.
$$

Summing over the interval basis gives $\sum_j d_j=\ell d_\nu$
by translation. On the span of the particle and hole vectors for the
middle modes the total expected excitation number is at most
$\ell d_\nu/\xi$, by normalizing the two orthogonal families.
The vacuum complement projector is bounded by this number operator.
Consequently the state restricted to this span is within trace
distance $\min(1,\sqrt{\ell d_\nu/\xi})$ of its excitation vacuum,
using the pure-state fidelity bound (trace distance is half trace
norm). Restriction to the physical middle-mode algebra can only
decrease the distance. Its vacuum reference is exactly the free
Gaussian marginal with parameters $\lambda_j$ for those modes.

Entropy continuity on the middle modes now costs $o(\log\ell)$
**after averaging over parity** for each fixed $\xi$, since the
dimension logarithm is $O_\xi(\log\ell)$ and
$\sum_\nu p_\nu\sqrt{\ell d_\nu}\le\sqrt{\ell\sum_\nu p_\nu d_\nu}=o(1)$.
Here $p_\nu$ are the mixture weights. The binary continuity cost is at
most $\log2$.

For a tail mode let $r_j$ be the actual probability of the minority
occupation of the reference (occupied for $\lambda_j<1/2$, empty
otherwise). The split field and the squared triangle inequality give
$r_j\le 2\mu_j+2d_j$. By subadditivity the tail entropy is at most
$\sum_j h_2(r_j)$ over the tail. This is bounded by

$$
 \sum_{\mu_j<\xi}2h_2(\mu_j)
        +\sum_j h_2(\min(2d_j,1/2)).
$$

For example cap $r_j$ at $1/2$ for an upper bound, split the capped
value into portions at most $2\mu_j$ and $\min(2d_j,1/2)$ and use
subadditivity and monotonicity of binary entropy below $1/2$.
The average of the last sum is $o(\log\ell)$ by concavity since the
average total of the capped arguments tends to zero. This does not
require a lower bound on either parity weight. Restrictions to mode
subsets have the usual factor entropies by choosing middle modes
first in the Fock ordering and using evenness of the state for the
tail.

By subadditivity and Araki–Lieb, adding the tail changes the middle
entropy by at most its own entropy. Divide by $\log\ell$, first take
the simultaneous limit with fixed $\xi$, then send $\xi$ to zero.
Steps 1–3 give the claim.

Finally in the full ring every ground sector is a translate at the
assumed lengths. The reduced off-diagonal blocks between translates
vanish because the exterior contains a site on which wall membership
differs. The mixture changes the averaged entropy by at most $\log b$.
Each diagonal sector is invariant under translations through $b$ sites
and under charge rotations. Shifting the interval ends to whole cells
costs at most $2b\log 8$ by the entropy inequalities. This proves the
full-chain version.
