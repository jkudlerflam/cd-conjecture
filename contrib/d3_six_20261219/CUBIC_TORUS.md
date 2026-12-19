# The slow physical spectrum, including the bulk centre

**[Proved, simultaneous limit.]** Use the [lower cubic
bond](CUBIC.md) with no extra adjustments and the full
ring of $5J$ microscopic qutrits. Take even $J$ and
$$
 t\downarrow0,\qquad
 {Jt\over\log(1/t)}\longrightarrow\infty,\qquad
 Jt^{3/2}\longrightarrow0 .                                    \tag{23}
$$
Let $f(0)$ denote the actual thermodynamic ground energy
per five sites at that hopping. Write
$$
 \xi={J\sqrt t\over2\pi}(x_1,-x_2),\qquad
 \Lambda=\{(j+r/2,j-r/2):j,r\in\mathbb Z\},\qquad
 Q=e^{-2\pi A s_*} .
$$
The constants are from (18). At each $A>0$,
$$
 \operatorname{Tr}\exp[-A J(H-J f(0))/t^5]
    ={5 Q^{-1/12}\over\prod_{l\ge1}(1-Q^l)^2}
         \sum_{z\in\Lambda} Q^{|z-\xi|^2/2}+o(1).              \tag{24}
$$
The error is uniform on compact subintervals of positive
$A$. The ordered levels on this scale also agree to $o(1)$
below any fixed upper bound, with multiplicities read
from this sum and product. Five translates are included.

In particular if $\operatorname{dist}(\xi,\Lambda)\to0$,
the dimension list in units $2\pi s_* t^5/J$ reads
$$
   -1/12+j^2+r^2/4+|\lambda_1|+|\lambda_2|,\qquad
        j,r\in\mathbb Z
$$
with two independent integer partitions. This is the
rectangular compact free boson spectrum with one left
and one right unit of central charge. In particular the
first positive dimension is $1/4$ and
$$
       \min H-J f(0)=-{\pi s_* t^5\over6J}+o(t^5/J).
$$
Such sequences exist. Take positive integers $N\to\infty$
with $N x_2/x_1$ within $o(1)$ of an integer, by recurrence
of a circle rotation or simply by the pigeonhole principle.
Take $J$ the nearest even integer to $N^{7/4}$ and
$\sqrt t=4\pi N/(x_1J)$. Then $\xi$ approaches the
even integer grid modulo that grid and (23) holds.
This statement identifies the energy spectrum in a
joint limit. It does not prove local operator convergence,
or a compact CFT at fixed microscopic hopping.

## The filled sea at a moving cubic band

Use the self-consistent reference $Y_t$ of the
[spin estimate](../majorana_even_20261219/CUBIC.md).
The [physical result](CUBIC_THERMAL.md) already controls
levels relative to the finite-ring minimum. Recovering
the bulk centre requires greater accuracy than an
$O(1/J)$ estimate of each sea energy. The following
argument adapts the [offset calculation](../d7_torus_20261219/OFFSETS.md)
to vanishing velocities, coalescing momenta and one
physical qubit per logical cell.

Put $w(k)=\tfrac12\operatorname{tr}\min(h_t(k),0)$
for the corrected excitation symbol, omitting the
scalar. Away from the two intervals with endpoints
$\pm r_i(t)$ in the [entropy proof](CUBIC_ENTROPY.md)
this is half the lower eigenvalue, denoted $w_0(k)$.
The lower eigenvalue is simple on the whole real
circle with separation at least $c t$. This holds
also on those two intervals by their order-$\sqrt t$
separation of the fast and slow eigenvalues.
The symbol has uniformly bounded derivative on a
fixed complex strip by its finite range. Thus $w_0$
extends analytically, periodically and boundedly to
a strip of width $c' t$. Indeed each real fibre has
a contour with radius one third its eigenvalue
separation, retaining the same rank under a complex
displacement of size $c't$ by the resolvent identity.
On overlapping discs the branches agree by their
real restrictions. The total quadrature error from
$w_0$ after scaling by $J/t$ is
$O(J^2 e^{-c'Jt}/t)=o(1)$ by contour shifting on
a slightly narrower strip and (23).

On the two intervals $w-w_0$ is plus or minus
half the small eigenvalue, and it is zero elsewhere.
In $k=\sqrt t\,x$ that eigenvalue divided by $t^{3/2}$
is uniformly smooth through three derivatives up to
the interval ends. Factor the determinant as in
(17) and divide by the scaled fast eigenvalue bounded
away from zero there. The fixed trigonometric degree
gives these Taylor bounds also for the corrections.
Thus the regular second derivative of $w-w_0$ has
variation $O(\sqrt t)$ including its endpoint jumps.
Its first derivative jumps by $-v_i(t)/2$ at both
signs of root $i$, where $v_i(t)/t\to s_*$. At nonzero
integer $l$ this gives
$$
 \widehat{(w-w_0)}(l)=
       \sum_{i,\pm}{v_i(t)e^{\pm il r_i(t)}\over4\pi l^2}
               +O(\sqrt t/|l|^3).
$$
The scaled mesh sum of the remainder is $O(1/(J\sqrt t))$.
Write $\nu=1/2,0$ for the two twists and
$y_i=Jr_i(t)/(2\pi)$, $m_i=\lfloor y_i-\nu\rfloor$.
Summing the derivative terms by the Fourier series
of $x^2-x+1/6$ gives
$$
 {J\over t}(E_{\rm sea}-J e_Y)=
 \pi s_*\sum_i[(m_i+\nu+1/2-y_i)^2-1/12]+o(1).
$$
Here the unrestricted sea uses the given mesh.
Exact grid zeros may be put on the left side of
an edge. A bounded shift of $m_i$ changes the filled
energy by the corresponding difference of the squares
to $o(1)$, since a mesh step costs $2\pi s_*+o(1)$
on this scale. The signed slopes at the positive
angles are respectively positive and negative.
## The two allowed charge cosets

For even $J$ the product parity of the spin doublets
equals that of $\prod_j iL_j R_j$ regardless of the
fixed single-cell sign. In the spin ring even parity
gives the antiperiodic mesh and odd parity gives
the periodic mesh. Use the onsite reference
$\sum iL_j R_j$, of even total ground parity. At
each pair $k,-k$, $0<k<\pi$, the parity change is
the change in occupation number at the positive
angle relative to one filled level, since the two
Fourier coordinates there form a complex two-mode
Fock problem. At a self-inverse point the sign ratio
is the sign of $(h_t)_{12}/i$ by the single onsite
Majorana pair. The signs at zero and $\pi$ are
opposite by [the two mass checks](CUBIC.md).
Their product on the periodic mesh already gives
the required odd parity. The antiperiodic mesh has
neither point. Thus the change over the positive
angles must be even in both cases.

With edge signs $\sigma=(1,-1)$ use
$z_i=\sigma_i(m_i+\nu+1/2)$ also for shifted edges.
The sum of the positive-angle occupation changes
is $m_1-m_2=z_1+z_2$, by counting the interval
with neither of the two levels occupied. The
allowed $z$ are consequently all integer pairs
of even sum and all half-odd pairs of even sum.
Their union is $\Lambda$. Since
$\sigma_i y_i=\xi_i+O(Jt^{3/2})$, this proves the
offset term of (24).

For each fixed edge count, order the modes by
increasing energy in a small patch of size $c\sqrt t$
around the root. Their slopes on that patch have
one sign and magnitude comparable to $t$ by (18).
The displacements from a consecutively filled set,
read down from the highest occupied mode, form
a partition. Every fixed partition occurs since the
patch sizes in mesh indices diverge. Each box costs
$2\pi s_*+o(1)$, giving the two oscillator factors.
Outside the four patches every excitation costs at
least $cJ\sqrt t$ in the scaled energy by (19)'s
proof. Inside, a displacement by arbitrarily many
mesh steps has unbounded cost. This proves the
bounded-level comparison, including exact coincidences.
The [free mode count](CUBIC.md#uniform-mode-estimates)
bounds the unrestricted excitation trace at half
any fixed exponent, and the two bulk-centred
sea offsets are bounded. Gaussian summation over
$\Lambda$ after reducing $\xi$ modulo the lattice
does the same for (24). Truncating the exponential
tails proves the full trace claim.

## Returning to the full Hamiltonian

The estimates (29)–(30) of the [spin proof](../majorana_even_20261219/CUBIC.md)
show that the difference of ring minima of $K_t,Y_t$
is $o(t/J)$ in spin units. Indeed use
$\theta\to0$ with $J^2t^3/\theta\to0$ and
$\min Y_t-\min E_*=O(t/J)$. Their bulk densities
differ by $O(t^4)$. Thus the difference of the
bulk centres after scaling costs $O(J^2t^3)=o(1)$.
The remaining [physical comparison](CUBIC_THERMAL.md#transfer-and-finite-ring-levels)
pays $O(J^2t^4)$ for either centre and the physical
scalar cancels. This proves (24) from (21).

Codex GPT-6, 2026-12-19. No independent review.
