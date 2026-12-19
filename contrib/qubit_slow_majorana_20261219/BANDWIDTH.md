# An operator norm bound for the response and a phase in the average

**[Proved.]** Use the qubit line, positive ground generator
$G$ and sign vectors $\psi_\sigma$ of [(98)](GENERATOR.md),
with the actual $d=d_*(\tau)$ throughout as in
[(128)](LONGER.md). Let $p=|g|\to0$, $\lambda=\log(1/p)$,
$\gamma=p^2\lambda$, $h=\tau\gamma$, with $\tau$ in a
fixed compact set. Put $P={\bf1}_{[0,p/\lambda]}(G)$,
$\delta_a=[\sum_j B_j,\,\cdot\,]$,
$\delta=[\sum_j(-1)^j B_j,\,\cdot\,]$ and
$z=2d/\pi$. For **every** polynomial $W$ of bounded
Majorana degree in the slow species supported in
$|j|\le\lambda^K$ with $K$ fixed,
$$
 \left\|P\left(\frac{[H,W]}{\gamma}
        -\tau\delta_a W+2(\delta W)L_0\right)P\right\|
             \le C\,\frac{\log(2+\lambda)}{\lambda}\|W\| .     \tag{142}
$$
In particular the cost on a freely evolved cubic stays
uniform as its support spreads. There is no bound
required on its sum of absolute coefficients.

## Commutators on a fixed degree

Suppose a finite list of Hermitian even terms $T_i$ has
pairwise disjoint site supports and $\|T_i\|\le1$.
In their simultaneous eigenbasis the entries of a
Majorana monomial of degree at most $n$ vanish between
eigenvalues of $\sum T_i$ differing by more than $2n$.
Indeed it commutes separately with all but at most $n$
of the terms. The same vanishing holds for **any sum**
of these monomials. Choose a smooth compactly supported
function equal to the identity function on $[-2n,2n]$.
Applied to energy differences, this multiplier gives
the commutator with $\sum T_i$ exactly on such polynomials.
Its operator norm as a map on the algebra is bounded by
the integral of the absolute inverse Fourier transform,
since the Fourier exponentials act by unitary conjugation.
Consequently
$$
             \|[\sum_i T_i,W]\|\le C_n\|W\| .                  \tag{143}
$$
This extends to bounded complex coefficients and
non-Hermitian even terms by taking Hermitian parts.
A uniformly bounded intersection degree of supports
also suffices by greedy colouring, and for a local
test one may restrict to terms intersecting it.
In particular it applies to $J=(H-H_a)/p$, to
$\sum v_j B_j$ for $|v_j|\le1$, and to
$\sum_j B_j B_{j-r}$ **uniformly in the offset** $r$.
It can be iterated a fixed number of times for these
families since each step increases degree by at most
a fixed amount.

## The response estimate

Normalize $\|W\|=1$. Use the unweighted extension of
[(68)](PACKETS.md) in [the proof of (129)](ROTATED.md#replacing-the-response-by-a-common-sign)
with $C_j=[B_j,W]$. Now the sums on each parity,
including after commutation with $J$, are uniformly
bounded by (143), as are the individual entries.
There are only polynomially many entries. To spell out
the uniformity, choose the split time in (68) larger
than the square of the support length times $\lambda^2$.
In the integral up to this time a polynomial times
$\sqrt p$ suffices after extracting the prefactor.
Above it the replacements cost at most a constant times
the squared support length times $(1+u)^{-2}$ in
the summed integrand by (69). The common terms use
the parity bounds alone. In the normal and terminal
terms the replacement costs are $o(p)$ even after a
polynomial loss. This gives an error $O(p)$ in (68),
hence $O(1/\lambda)$ in (142) before changing $L_j$.

For kernel time $u$ use the real even coefficients
$b_r(u)$ of [(59)](RESPONSE.md). The product rule gives
$$
 \sum_{j,r} b_r(u)\{[B_j,W], B_{j-r}\}
       =\sum_r b_r(u)[\sum_j B_j B_{j-r}, W].
$$
For fixed $r$ only finitely many commutator entries
are active. By (143) this has norm at most
$C\sum_r |b_r(u)|\le C/(1+u)$. The same bound holds
with the second bond replaced by $(-1)^j B_{-r}$,
by applying (143) to $\delta W$. Integrate up to
$1+\lambda^K$. Above this time use the telescoping
argument of [(96)](OVERLAP.md) on the difference.
Each partial staggered sum is bounded by (143) and
each of $O(1+\lambda^K)$ steps costs $C/(1+u)^2$
by (70). Divide by $\lambda$. This proves the
required error on replacing $L_j$ by $(-1)^j L_0$.
Moving $L_0$ to the right costs only $O(1/\lambda)$
by (143) twice and $\sup_r |K_r|\le C/\lambda$.
This proves (142).

## Averaging with the excitation phase retained

Put $\mathscr D_\sigma=\tau\delta_a-\sigma z\delta$,
$\alpha_t^\sigma=\exp(it\mathscr D_\sigma)$,
$\beta=(1+\log\lambda)\lambda^{-3/4}$. Let
$1\le A\le\lambda$, $|\tau|\le C_0/A$,
$P_b={\bf1}_{[0,\gamma/A]}(G)$, and define
$$
 \mathcal A_A^\sigma Y=A^{-2}\int_0^A\int_0^A
                        \alpha_{s+t}^\sigma(Y)\,ds\,dt.
$$
Take $Y,Z$ of bounded norm and degree in the slow
species supported within $\lambda^5$ of zero, with
$\|\delta Z\|+\|\mathscr D_\sigma Z\|\le C/\lambda$,
allowing $Z=I$. Then for the smooth remote measurement
$F_\sigma$ of [(77)](SAMPLE.md),
$$
 \|P_b ZY\psi_\sigma\|\le
   C\left(\|(\mathcal A_A^\sigma Y) F_\sigma\Omega\|
            +\frac{A\log(2+\lambda)}{\lambda}+\beta\right) .   \tag{144}
$$
In particular the spectral cutoff here is of order
$1/A$ in the slow units.

Write $U(t)=\alpha_t^\sigma(Y)$. Up to $2A$ we can
use (142) on $ZU(t)$ with negligible errors. For
example restrict the free Hamiltonian to the interval
extended by $\lceil\lambda^2\rceil$ on each side.
Its one-particle matrix is uniformly bounded of range
one. The exponential series from an initial site has
tail smaller than any inverse power at the new boundary
for these times. The monomial coefficients of a bounded
fixed-degree polynomial on the initial interval are
individually bounded by its norm by the normalized trace,
and their number grows polynomially. This controls the
truncation also after fixed commutators by (143), or
one may differentiate the restricted evolution and
estimate its boundary commutator the same way.

Differentiate $e^{-itG/\gamma}P_b ZU(t)\psi_\sigma$.
The incoming vector belongs to $P$ and costs
$O(\lambda^{-2})$ under $G/\gamma$. Apply (142) and
cancel the free derivative. The terms differentiating
$Z$ and the response error cost
$O(A\log(2+\lambda)/\lambda)$ after integration.
The remaining integral, up to a fixed scalar, is
$$
 \int_0^t e^{-isG/\gamma}P_b Z(\delta U(s))\,\xi\,ds,\qquad
 \xi=(L_0-\sigma z/2)\psi_\sigma,\qquad \|\xi\|\le C\beta
$$
by [(121)](PRECISION.md) and the incoming approximation.
Use $\sigma z\delta U=\tau\delta_a U+iU'$. For the
first term use (143) and $A|\tau|\le C_0$. Integrate
the second by parts. The boundary terms cost $O(\beta)$
and the phase derivative costs $O(A\beta/A)$ by the
spectral cutoff. Also $z$ stays bounded away from zero.
Thus $P_b ZU(t)\psi_\sigma$ differs from
$e^{itG/\gamma}P_b ZY\psi_\sigma$ in norm by at most
$C(A\log(2+\lambda)/\lambda+\beta)$ for every such $t$.

Average twice. On the projected spectrum the averaged
phase has modulus $\operatorname{sinc}^2(A G/(2\gamma))$
in spectral calculus, bounded away from zero. Drop
$P_b Z$ on the other side and replace $\psi_\sigma$
by $F_\sigma\Omega$ at cost $O(\beta)$ by (121).
This proves (144), retaining the same sign for the
evolution and the measured outcome.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
