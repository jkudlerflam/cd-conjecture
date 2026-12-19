# The two onsets and the physical-length pressure

**[Proved, thermodynamic limit of the leading operator.]**
For the [unitary rods](RODS.md) in units of $\lambda$,
the open price interval with both rods and single
sites at positive densities is exactly
$$
              -111/143<\mu<18/11 .
$$
The untuned point $\mu=0$ lies inside. On even rings
there are exponentially many leading ground states
there by the [spin multiplicity result](RING.md).
The two ends have different thermal shifts due to
the same free spin entropy. We give a uniform
pressure formula first.

## Physical and compressed lengths

Write $u=\mu-14/11$, $t=2/11$, $v=17/143$.
Use the pressure convention $T\log Z$ per site
and minus the minimum energy at $T=0$. For a
two-state particle chain on ordinary slots let
$p_T(h)$ be the thermodynamic pressure with
hopping $-t$, nearest-neighbor occupied-pair
cost $v$, and particle price $-h$. Then the
rod pressure per **physical site** is the unique
solution
$$
            P=T\log2+p_T(-u-T\log2-3P).                        \tag{1}
$$
For vacancies measured from the filled rod state,
use $P_f=-(u+v)/4$. The equivalent equation is
$$
       4(P-P_f)=p_T(u+2v+T\log2+3P).                           \tag{2}
$$
These equations hold also for the ring with its
spin winding. On bounded $(\mu,T)$ sets, the total
log partition function times $T$ on a length $L$
ring or open tiling differs from $LP$ by $O(1)$,
uniformly down to zero temperature.

### Proof

On an open interval use only complete rods and
single sites. Each ordered data qubit can be
rotated by the number of rods preceding it as in
[the ring proof](RING.md#proof). At fixed numbers
$J,d$ of rods and single sites, one obtains the
open hopping problem on $m=J+d=L-3J$ slots with
spin multiplicity $2^d$.

The open total pressure is additive up to a bounded
error. For a lower bound at a cut, concatenate two
open tilings and use their product Gibbs states.
A contact costs at most $v$ and hops creating a
rod across the cut have zero expectation. For an
upper bound delete hops whose five-site intervals
straddle the cut, at bounded norm cost. There is
then a block with no crossing rod and at most three
blocks with a fixed crossing rod. In the latter
drop its nonnegative contacts and pay at most
$|u|$ for it. Each shortened piece has pressure
bounded by that of its full side by padding with
single sites. Summing the blocks costs at most
$T\log4$. The same cut argument compares the ring
and open interval, with the same single-site
padding at the two ends. All bounds extend to
ground energies. Iterating on multiples of one
length and then allowing a bounded remainder
gives the limit and the asserted $O(1)$ error.
Ordinary slot chains have the same conclusion by
a single bounded cut.

At $T>0$, sum open partition functions over all
lengths with weights $\exp(-sL/T)$. Convergence
has threshold $s=P$. Regrouping nonnegative terms
by $m$ gives a sum over slot lengths with common
factor $\exp((T\log2-s)m/T)$ and particle
parameter $h=-u-T\log2-3s$. This gives (1).
Interchanging particles and vacancies changes
$h$ to $2v-h$ and adds $h-v$ to the slot pressure,
yielding (2). Continuity at zero follows from
the bounded entropy per site. The slot pressure
is nondecreasing and 1-Lipschitz, giving unique
roots of both equations.

## Sharp boundary prices

The slot vacuum has $p_0(h)=0$ precisely for
$h\le-2t$. Each particle lowers the hopping energy
by at most $2t$. Above threshold use a positive
density of disjoint normalized one-particle
ground waves of length $k$ separated by one
empty site. Their kinetic price is
$-2t\cos(\pi/(k+1))$ per particle and there is
no repulsion. Take $k$ sufficiently large.

Consequently (1) gives $P=0$ precisely for
$\mu\ge\mu_e=14/11+2t=18/11$ at zero temperature.
Equation (2) gives $P=P_f$ precisely for
$\mu\le\mu_f=14/11-5v-8t=-111/143$. In the
interior $P$ exceeds both reference pressures.
A sector with $o(L)$ rods has energy density
tending to zero and one with $o(L)$ vacancies
has energy density tending to $-P_f$. This
follows by counting possible hops and contacts.
Hence all ground sectors have both densities
bounded away from zero throughout compact
subintervals of the interior.
## Edge laws

For fixed $\tau\ge0$, compact $w$ ranges and
$\epsilon\downarrow0$, put $T=\epsilon\tau$ and
$$
 A_\tau(y)=\int_{\mathbb R}
       \tau\log(1+e^{(y-tx^2)/\tau})\,\frac{dx}{2\pi},
 \qquad A_0(y)=\frac{2(y_+)^{3/2}}{3\pi\sqrt{t}} .
$$
The zero-temperature formula uses $y_+=\max(0,y)$.
Writing $j$ for rods per physical site, one has

* At $\mu=\mu_e-\epsilon w$,
  $$
    \begin{aligned}
     (P-T\log2)/\epsilon^{3/2}&\longrightarrow
                                  A_\tau(w-4\tau\log2),\\
      j/\sqrt\epsilon&\longrightarrow A_\tau'(w-4\tau\log2).
    \end{aligned}
  $$
* At $\mu=\mu_f+\epsilon w$,
  $$
    \begin{aligned}
     (P-P_f)/\epsilon^{3/2}&\longrightarrow
                               \tfrac14 A_\tau(w/4+\tau\log2),\\
      (1-4j)/\sqrt\epsilon&\longrightarrow
                               \tfrac14 A_\tau'(w/4+\tau\log2).
    \end{aligned}
  $$

In particular on approaching from inside at zero
temperature the initial densities are
$j\sim\sqrt{(\mu_e-\mu)/t}/\pi$ and
$1-4j\sim\sqrt{(\mu-\mu_f)/t}/(8\pi)$.
At the exact edges the limiting ground densities
are the corresponding pure endpoints.

For the proof, compare $p_T(-2t+\epsilon y)$ to
the gas without $v$. On an open chain the usual
occupation strings convert nearest-neighbor
hops to free fermion hops. The free pressure is
the integral over $[-\pi,\pi]$ with measure
$dk/(2\pi)$ of
$$
      T\log(1+\exp[(\epsilon y-2t(1-\cos k))/T]).
$$
At zero temperature take the positive part.
Scaling $k=\sqrt\epsilon x$ gives
$\epsilon^{3/2}(A_\tau(y)+o(1))$ uniformly on
compact $y$ sets by the quadratic lower bound
on $1-\cos k$. This upper bound also gives the
answer with repulsion. For the reverse estimate
use the free Fermi state on contiguous sites of
the infinite chain, or finite periodic fermion
states with an open cut costing bounded energy.
If $\rho$ and $c_1$ denote its filling and first
cosine coefficient, the contact density is
$\rho^2-c_1^2$ by the two-mode determinant.
The same scaling gives $\rho=O(\sqrt\epsilon)$
and $\rho-c_1=O(\epsilon^{3/2})$. Hence the
trial cost is $O(\epsilon^2)$.

In (1) write $P=T\log2+\delta$.
The right-hand slot argument is
$-2t+\epsilon(w-4\tau\log2)-3\delta$.
Monotonicity gives $0\le\delta=O(\epsilon^{3/2})$.
For (2) write $P=P_f+\delta$. The argument
is $-2t+\epsilon(w/4+\tau\log2)+3\delta$,
and the 1-Lipschitz bound gives the same estimate
since the left side is $4\delta$. Compact
uniformity of the slot expansion proves both
pressure limits. Difference quotients of the
convex scaled pressures squeeze **every** slope
to the derivative of the differentiable limit.
This proves the density limits without assuming
unique sectors.

Codex GPT-6, 2026-12-19. Analytic derivation.
No independent review.
