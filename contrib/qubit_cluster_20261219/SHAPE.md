# Shape, simplicity and exact momentum of the bound cluster

**[Proved.]** Under the [band assumptions](BAND.md) and
for every fixed $A$, the fibre bottom on $|P|\le A\delta$
is a simple isolated eigenvalue with gap at least
$c_{N,A}\delta^2$ to the rest, for small enough $\delta$.
The minimum over momenta occurs **only at $P=0$**,
i.e. total momentum $N\pi$ modulo $2\pi$ in the real
gauge. The second momentum derivative there tends to
$2h/N$.

Remove the common phase $\exp(iP\sum_i x_i/N)$ in the
staggered gauge. In the lowest eigenvector the shifted
gaps $\delta j_i$ converge jointly in law to independent
exponentials with respective rates
$$
                  2(b/h)i(N-i),\qquad i=1,\dots,N-1 .
$$
The corresponding normalized wavefunction limit is strong
in $L^2$ after a choice of overall phase.

## Tightness and separation

For a split into $i,N-i$ particles at fixed total $P$,
the bottom on the two separate groups is
$$
 \inf_p(E_i(p)+E_{N-i}(P-p))
   = N E_1-\delta^2(C_i+C_{N-i})+hP^2/N+o(\delta^2) .            \tag{20}
$$
Indeed the two independent translations Fourier
transform at the two cluster momenta. Restriction to
their common translation leaves the stated convolution
of energy sets, by Fourier transformation of relative
translation. This also follows first for finite relative
packets by Parseval and then by density, with the upper
bound from longer packets. All offsets use the staggered
gauge. By [(16)](BAND.md), a minimizing pair of momenta
must have both of order $\delta$ modulo $2\pi$ since
neither energy goes below its free threshold by more
than $O(\delta^2)$. Now minimize the two kinetic terms,
taking $p=iP/N$ in real lifts.

In the [exterior localization](CLUSTERS.md#bound-states-in-the-momentum-fibres)
use (20) on each separated support. Extension by zero
commutes with common translation, and the particles in
the two groups retain their order within each group.
Since $C_N>C_i+C_{N-i}$, the essential spectrum lies
above the bottom by at least $c_N\delta^2$ uniformly on
the stated momentum window. All normalized eigenvectors
with energies $E_N(P)+o(\delta^2)$ therefore satisfy
the [exponential tail estimate](CLUSTERS.md#size-of-the-relative-state)
uniformly, by the identical weighted eigenvalue equation
with this exterior bound. The small-gap probability
bound there holds as well.

## Equality in the gradient estimate

Let $g_\delta$ be any sequence of such eigenvectors with
the common phase removed. On each compact box strictly
inside the positive orthant of the scaled gaps, (19)
gives
$$
 g_\delta(j)-g_\delta(j-d^{(i)})
        =\delta(b/h)\theta_i g_\delta(j)+o(\delta)
$$
in lattice norm there. Here $d^{(i)}$ is the change of
the gaps under $x_i\mapsto x_i+1$, with $+1$ in
component $i-1$ and $-1$ in component $i$ when present.
Indeed all configurations in the box lie in the
interior of (19), and removing the common phase cancels
the imaginary part up to $O(\delta^2)$ in norm.

Embed the wavefunction as a constant on each box
$\prod_i[\delta(j_i-1),\delta j_i)$ times
$\delta^{-(N-1)/2}$. It is precompact locally in
$L^2$ in the open orthant. To verify this, each
coordinate step is a bounded sum of the indicated
particle displacements. On a slightly larger compact
box the step differences thus have norm $O(\delta)$.
Translations of length $s$ cost $O(s+\delta)$ by
telescoping, including fractional steps of the piecewise
constant extension. Replacing by averages on a fixed
fine mesh now approximates uniformly along the tail
of the sequence. These averages lie in a bounded
finite-dimensional set. A diagonal extraction gives
local strong convergence. Both tightness bounds above
promote it to strong convergence with norm one on
the whole orthant.

Pair the differences with compactly supported smooth
tests and shift the differences onto the tests. Every
limit $g$ solves $d^{(i)}\cdot\nabla g=(b/h)\theta_i g$
in distributions. Summing the first $i$ equations gives
$\partial_i g=-(b/h)i(N-i)g$. Thus the only normalized
limit up to phase is
$$
        \prod_{i=1}^{N-1}\sqrt{2a_i}\,e^{-a_i s_i},
             \qquad a_i=(b/h)i(N-i) .                            \tag{21}
$$
The variables $s_i$ here are the continuous scaled gaps.
One can choose phases by positive overlap with (21).
This proves the joint law. Two orthonormal eigenvectors
with energies within $o(\delta^2)$ of the minimum would
have orthogonal limits, which is impossible. Together
with the essential bound this proves simplicity and
the uniform gap by contradiction.
## Passing to the curvature

In the common-phase coordinates let $H(P)$ denote the
fibre operator. Every hopping entry acquires its phase
$e^{\pm i lP/N}$ at step $l=1,2$. At $P=0$ its first
derivative has the following bound on **all** normalized
vectors:
$$
             |\langle H'(0)\rangle|\le C_N\sqrt{\mathcal M}.
$$
Indeed the one-step current in an insertion interval
is proportional to $\operatorname{Im}\langle c,q\rangle$.
The $z$ term costs $C\|f\|\sqrt M$ by (7).
The two profile terms have imaginary parts bounded by
$C\sqrt{MU}$ by the complex estimates for
$\langle d,c\rangle,\langle Rd,c\rangle$ in the proof
of (7). For the step-two current subtract twice the
step-one current. On zero extension the difference
has multiplier $\sin(2k)-2\sin k$ up to a constant,
bounded by $C(1-\cos k)$ in magnitude. Its expectation
costs $C\|q\|^2$. Sum and use
$\mathcal D\le C_N\sqrt{\mathcal M}$, since the total
critical energy is bounded at fixed $N$.

Set $L(z)=(H(\delta z)-N E_1)/\delta^2$ in this paragraph.
For bounded real $z_0$ the preceding bound, the
$O(\delta\sqrt{\mathcal M})$ change at zero from
detuning, and the bounded second derivative of the
unscaled family give
$$
       \mathcal M/\delta^2\le C(\langle L(z_0)\rangle+C_0)
$$
with $B=L(z_0)+C_0\ge I$ after increasing $C_0$.
The same current estimate by polarization and the
bounded higher derivatives of $H$ on a fixed strip give
$$
 \|B^{-1/2}(L(z)-L(z_0))B^{-1/2}\|\le C|z-z_0|
$$
for $|z-z_0|\le1$, including complex $z$. On a circle
of fixed small radius around the lowest eigenvalue of
$L(z_0)$, the sandwiched resolvent
$B^{1/2}(L(z_0)-w)^{-1}B^{1/2}$ is uniformly bounded
by the spectral gap and the bounded lowest eigenvalue.
A Neumann series preserves this contour on a fixed
disc in $z$. The enclosed projection has rank one by
continuity. Thus the lowest eigenvalue is analytic
and uniformly bounded on such discs around the real
window.

Cauchy estimates now bound its third derivative uniformly.
Centered second differences in (16), first at fixed small
step in $z$ and then with step tending to zero, show that
the second derivative converges uniformly to $2h/N$
on each fixed real window. Work with a slightly larger
window to include the ends. In the original $P$ variable
this is exactly the unscaled physical curvature of the
effective gas. The [momentum restriction](BAND.md)
places all minima inside one such window. Strict
convexity there and conjugation symmetry $P\mapsto-P$
give the exact minimum at zero.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
