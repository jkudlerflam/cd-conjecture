# Repulsive contact crossover for the qubit gas

**[Proved.]** Let $\ell\downarrow0$ in the [symmetric
qubit gas](README.md), and take
$$
  u=u_c+\kappa,\qquad \kappa/\ell\to g\in(0,\infty],
            \qquad \kappa\to\kappa_*\ge0 .
$$
Use chemical potential $2-2u+\ell^2 w$ and temperature
$\ell^2 t$, $w\in\mathbb R,\ t\ge0$. With $h,b$ from
[the lattice resonance](CONTACT.md), the bulk pressure
has the limit
$$
        \ell^{-3}\Pi_u(\ell^2 w,\ell^2 t)
               \longrightarrow p_{h+\kappa_*,g}(w,t).            \tag{D}
$$
Here $p_{a,g}$ is the pressure of the one-dimensional
repulsive Bose gas with kinetic coefficient $a$ and
delta coupling **$4bg$** in the full symmetric coordinate
convention (Lieb–Liniger Hamiltonian). We define it
variationally below. For $g=\infty$ it is exactly
[the Fermi integral](VACUUM_EDGE.md), including the case
$\ell\ll\kappa\ll1$.

Equation (D) also holds for the unrestricted **physical**
qubit pressure of [the particle edge](VACUUM_EDGE.md#physical-pressure-and-observables)
when $0<|\epsilon|=o(\ell)$ and the thermodynamic limit is
taken first. Density divided by $\ell$ converges to the
$w$ derivative at differentiability points, and likewise
for entropy and the $t$ derivative at positive $t$.
This is a scaling limit of pressure, without a claim
about the infrared theory at fixed microscopic parameters.

## Continuum boxes

Use the ordered chamber $\Omega_p(R)$ of $p$ positions
in $(0,R)$ with ordinary volume measure. For a function
$v$ put
$$
  H_{a,g}[v]=a\int_{\Omega_p}\sum_i|\partial_i v|^2
       +2 b g\sum_{i=1}^{p-1}\int_{x_i=x_{i+1}}|v|^2 .
$$
The face measure omits one repeated coordinate, with
no $\sqrt 2$. Extending symmetrically and dividing by
$\sqrt{p!}$ gives the full-cube convention above, since
each face in the labelled cube joins two chambers. Use
$H^1$ for N and require zero trace at the two exterior
walls for D. At $g=\infty$ require zero trace also at
coincidences and omit the contact term. These are closed
forms with compact resolvent by reflection to the cube,
the one-dimensional trace inequality and the free
sine or cosine expansion. Include the vacuum of energy
zero. Write $P_X(R,w,t)$ for the total grand pressure
under boundary condition $X$, the supremum of
$w\langle p\rangle+t S-\langle H_{a,g}\rangle$.

We give the details ensuring that the two box pressures
per length have a common finite limit $p_{a,g}(w,t)$.

* At fixed $R$, reserve half the kinetic energy. The
  rest plus contact bounds the energy from below by
  $c_R p^2-C_R$. Indeed split the interval at Neumann
  cuts into $\lfloor p/2\rfloor$ equal cells for $p\ge4$,
  and fix the cell counts. In a cell of length $s$,
  disjoint pairs of labels each cost at least
  $c\min(a/s^2,bg/s)$, by retaining only their contact.
  For this two-body inequality on a square integrate
  the bound of a function by its diagonal value and
  its first-coordinate derivative, with the other
  argument fixed. At infinite coupling use the zero
  diagonal. At least $p/4$ such pairs are available.
  Work in the labelled cube within each cell, where
  this pairing is independent of positions. The
  Neumann cuts enlarge the form domain.
* Thus at $t>0$ the trace converges. In each count
  use the free bosonic Neumann comparison with half
  kinetic energy. The trace of that free part at
  fixed count is bounded by the product of geometric
  sums over all **positive** modes, since the zero
  mode holds just the balance. The quadratic count
  bound pays for the grand sum. At $t=0$ only bounded
  counts compete. Cutting at unit distances gives a
  linear upper bound on pressures for large $R$
  (use cells between length one and two). Extending
  products in disjoint D boxes by zero gives
  superadditivity, so $P_D/R$ tends to its supremum.
* For the reverse boundary comparison take $A>1$ and
  $R>4A$. Choose three smooth one-body multipliers
  with squares summing to one. The central one
  vanishes near the two ends and the other two are
  supported in strips of width $A$ there. Take sine
  and cosine transitions with derivative $O(1/A)$.
  The induced isometry on symmetric powers maps to
  the tensor product of a D box of length $R$ and
  two N boxes of length $A$. The sum of separated
  kinetic energies adds at most $C a p/A^2$ by the
  product rule. Contacts between different components
  can be dropped by positivity, and at infinite
  coupling each retained trace still vanishes.
  Entropy is preserved by the isometry. Consequently
  with $\eta=C a/A^2$,
  $$
    P_N(R,w,t)\le P_D(R,w+\eta,t)+2P_N(A,w+\eta,t).
  $$
  Divide by $R$, pass to the large-box limit and
  then let $A$ grow. The D limit is continuous in
  $w$ by finiteness and convexity. The lower comparison
  follows from inclusion of form domains.

At infinite coupling antisymmetric reflection now
identifies the ordered spectra with the free fermionic
ones, giving the integral. At finite coupling the
variational definition suffices throughout.
## Lower bound on pressure by trial states

In a D box keep finitely many counts and a finite
orthonormal family of smooth continuum tests supported
away from the outer walls, with smooth one-sided values
at contacts. For infinite coupling keep support away
from coincidences too. These tests are a form core.
Use smooth symmetric cube approximations for finite
coupling and the [antisymmetric core](HOLE_EDGE.md#two-finite-boxes)
for infinite coupling. The trace inequality gives
convergence of contacts. Thus finite mixtures suffice
to approach the box pressure, by spectral truncation,
form approximation and orthonormalization.

Put $B=\lfloor R/\ell\rfloor$, $\Delta=R/B\sim\ell$.
Sample a test $v$ at the centres of the physical cells
on the allowed words, multiplying by $\Delta^{p/2}$.
At finite $g$ also multiply by
$$
       \prod_i\omega_{j_i}\prod_i l(j_i+j_{i+1}),
                \qquad j_i=x_{i+1}^{\rm lat}-x_i^{\rm lat}-1,
$$
where $\omega$ is the profile of (6) and $l$ is the
[logarithmic cutoff (11)](CLUSTERS.md) with inner radius
$J=\ell^{-1/4}$ and outer radius $J^2$. These factors
tend to one in the norm comparison. Extend the sampled
array by zero outside the box.

At finite $g$ the resulting arrays $v_\ell$ satisfy
$$
 \begin{aligned}
 \ell^{-2}\mathcal M[v_\ell]&\to h\int\sum_i|\partial_i v|^2,\\
 \ell^{-1}\mathcal D[v_\ell]&\to
               2 b\sum_i\int_{x_i=x_{i+1}}|v|^2 .             \tag{E}
 \end{aligned}
$$
Here is the verification for general smooth tests. A
specified shifted gap has squared mass $O(\ell)$ per
value by boundedness and cell counting, even with all
multipliers removed. A specified sum of two adjacent
gaps has mass $O(s\ell^2)$ at value $s$. Thus (12)
bounds the norm of all cutoff differences by $o(\ell)$.
For one inserted particle remove its two adjacent
profiles, denoting the remaining array by $W$ as in
[the cluster trial](CLUSTERS.md#matching-the-completed-square).
Its interior differences equal $\Delta$ times the
sampled partial derivative with the remaining
multipliers, up to $o(\ell)$ in norm by the product
rule. Their squared norm with exponential weight at
either end is $o(\ell^2)$ by the single-gap bound.
Telescoping gives (13) with $\ell$ in place of
$\delta$. All nonzero finite insertion intervals have
parameter greater than $J$.

Consequently the exact product difference in the cluster
proof, after subtraction of the two profiles in (7),
leaves $\Delta$ times the sampled derivative with all
multipliers, up to $o(\ell)$ in norm. Zero final edges
and one-step shifts cost $o(\ell)$ by the same single-gap
bound. Its next difference has norm $o(\ell)$ because
the rescaled derivative samples converge in $L^2$,
including after a one-cell translation with zero
extension. Equation (8) gives the first limit in (E).
For the second, each end amplitude is the value at
shifted gap 2 divided by $\omega_2$. After dividing
its squared sum by $\ell$, ordinary face Riemann sums
give the squared trace. The remaining multipliers
are bounded by one and converge uniformly away from
other contacts. Each contact occurs for both choices
of moving particle. Now (7) gives the factor $2b$.
For zero or one particle the claims follow directly
from the free symbol. At $g=\infty$ use the free
symbol on the separated tests, giving kinetic
coefficient $h+\kappa_*$ directly.

Polarization gives convergence of the finite Gram and
energy matrices after dividing energy by $\ell^2$.
Orthonormalize and repeat the trial mixture with three
empty sites between boxes. This gives
$$
    \liminf \ell^{-3}\Pi_u(\ell^2 w,\ell^2 t)
                    \ge P_D(R,w,t)/R .
$$
## The local energy lower bound

For the opposite inequality take translation-invariant
number-diagonal equilibrium states on even rings, long
enough to approach the pressure within $o(\ell^3)$ and
with $L\ell\to\infty$. Pass to a converging subsequence
of box states $\Gamma_B\to\Gamma$ as in
[the entropy estimate](ENTROPY.md). Use the notation
$m,d,e$ there. We prove
$$
     \liminf \frac{B e}{\ell^2}
                    \ge \operatorname{Tr}\Gamma H_{h+\kappa_*,g}^{N}.
                                                                    \tag{F}
$$
In particular the limiting pressure can be bounded with
Neumann boxes without imposing any artificial interaction
at their ends.

### Assignment of gradients

Assign each gradient and residual in [(7)](CONTACT.md)
to its physical edge, including the edge to a forbidden
end. If there is no background use the full periodic
gradient for both. Assign each end amplitude to its
flanking particle. Translation invariance implies that
the expected squared sums on edges or sites of a box
of length $B$ obey
$$
 \sum |q|^2=Bd=O_R(\ell),\qquad
 \sum |z'|^2\le C B m=O_R(\ell^2),\qquad
 \sum_{\rm ends} |A|^2\le C B d .
$$
Here $z'$ is the tagged residual and $A$ denotes either
amplitude. These sums include all backgrounds, with
multiplicities, and may always be restricted to subsets
for upper estimates. For the last bound use the first
two end gradients. On intervals longer than $J\to\infty$,
(8) gives, after summing by translation,
$$
        B m\ge(h-o(1))\sum_{\rm long,\ box}|z'|^2.
$$
Only the global inequality is needed before distributing
the sums uniformly over box origins.

### Interior kinetic energy

Represent the box state by its positive square root,
viewed as a function $V_\ell$ of the ordered positions
with values in an auxiliary copy of the box Hilbert
space after step embedding. Thus vector differences in
the position argument have squared norm equal to the
corresponding quadratic expressions in the reduced state.
We have $V_\ell\to V=\sqrt\Gamma$ in Hilbert-Schmidt
norm. Indeed trace norm convergence gives operator norm
convergence of the roots by polynomial approximation,
and projection onto a finite-dimensional range containing
all but arbitrarily small trace mass controls both
Hilbert-Schmidt tails.

Restrict first to finitely many counts and compact
subregions in the open chambers at distance $\eta>0$
from all contacts and exterior faces. Every internal
edge there lies in a long interval. Replacing $z'$ by
$q$ there costs exponentially little in norm by (7),
since the two ends are at least order $\eta/\ell$
away. For ends outside the box the squared amplitude
sum at each possible distance is bounded by $C d$
per site by translation, so the exponential tail is
summable independently of the ring length. The
remaining $q$ squares are precisely differences of the
box arrays, since both insertions are legal regardless
of exterior particles. Weak lower semicontinuity of
the scaled differences gives
$$
        \liminf Bm/\ell^2\ \ge\ h\sum_p\int_{\Omega_p}
                                            |\nabla V|^2 .
$$
Indeed testing differences against interior smooth
functions and summing by parts identifies the weak
derivatives, and $\Delta/\ell\to1$. Exhaust the interiors
and counts. This gives $H^1$ up to the open chamber
boundary in each count, with no prescribed exterior trace.
If $\kappa_*>0$ the same direct interior differences
from $B\kappa d/\ell^2$ also pay for coefficient
$\kappa_*$.

### The contact term

Fix a face $x_i=x_{i+1}$ and keep a patch separated by
$\eta$ from all other contacts and exterior faces.
Fix all coordinates except the right particle of this
pair. On the lattice call $V_{\ell,j}$ the resulting
values at shifted gap $j$, in the same normalization
$\Delta^{-p/2}$ times the discrete amplitudes as in the
interior. Use the other $p-1$ cells as coordinates on
the face. Put $A_\ell=V_{\ell,2}/\omega_2$. This
comparison is local to the box. One has
$$
 \|A_\ell\|_{L^2({\rm patch})}^2\le C_R,\qquad
 \|V_{\ell,j}-\omega_j A_\ell\|_{L^2({\rm patch})}^2
       \le C_R j\ell+O_R(e^{-c\eta/\ell})
          \quad(j\ge1,\ j\Delta<\eta/4).
$$
Indeed face summation costs $1/\Delta$ relative to
volume summation. Telescope (7) from the zero end.
The squared error is at most $j$ times the squared
residual sum, plus the exponentially small opposite
profile, using the bounds above. These estimates can
first be made in a purification by the actual exterior
and a mixture index. Every resulting expression involving
only the indicated local samples has the same norm for
the square-root purification.

Average $V_{\ell,j}$ over $s<j\Delta<2s$ for fixed
$0<s<\eta/8$. The norm distance to $A_\ell$ is at most
$C_R\sqrt s+o(1)$. By strong volume convergence the
averages converge in face $L^2$ to the corresponding
one-sided average of $V$. To see this, the averaging
maps have norm $O(s^{-1/2})$ by Cauchy-Schwarz and
cell counting, and convergence holds first on smooth
functions. As $s\downarrow0$ the average tends to the
trace by the one-dimensional derivative bound. Thus
$A_\ell$ converges strongly to that trace.

Now retain the first $J_0$ gradients from this end for
fixed $J_0$. Dividing their squared sum by $\ell$ gives
in the limit
$\sum_{j=1}^{J_0}d_j^2$ times the squared trace on the
patch, by the preceding estimate and $\omega_0=0$.
Retain the reflected set with the left particle moving
as well. These are distinct tagged edges. Patches can
be exhausted with all other gaps bounded away from zero
first, so for small mesh no retained gradient is charged
twice. Let $J_0$ grow and exhaust faces and counts.
Consequently
$$
       \liminf B d/\ell\ge
              2b\sum_{p,i}\int_{x_i=x_{i+1}}|V|^2.
$$
At finite $g$ this pays exactly the contact term. At
$g=\infty$ the left side vanishes by (A), enforcing
zero traces. In this latter case no part of the energy
is used up to infer the zero traces, so the interior
coefficient $\kappa_*$ remains available. This proves (F).
## Pressure comparison

Box entropy bounds the per-site entropy from above after
division by $B$, and the expected count is exactly
$B\rho$. Both box quantities converge by the
[compactness proof](ENTROPY.md#passing-entropy-to-the-limit).
Equation (F) and $B\ell\to R$ therefore give
$$
 \limsup \ell^{-3}\Pi_u(\ell^2 w,\ell^2 t)
   \le \frac{w\operatorname{Tr}\Gamma p+t S(\Gamma)
                 -\operatorname{Tr}\Gamma H_{h+\kappa_*,g}^{N}}R
   \le P_N(R,w,t)/R .
$$
Start with a subsequence approaching the upper limit.
The two comparisons and $R\to\infty$ prove (D).
Varying $w$ or positive $t$ by $o(1)$ preserves the
limit by monotonicity and convexity. At zero temperature
keep $t=0$.

Finally the [physical squeeze](VACUUM_EDGE.md#physical-pressure-and-observables)
used only $G\ge\mathcal M$, uniformity in the compact
$u$ range and continuity at the scaled arguments. All
three hold here. The same squeeze and convex secants
prove the physical assertions with the same analytic
vacuum subtraction. No use of an exact solution of
the continuum gas is needed.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
## Independent calculation of the two-body normalization

On a unit circle in the continuum, momentum zero gives
$-2h\partial_s^2$ in the relative coordinate with a
$4bg$ contact. Evenness and the derivative jump give
$k\tan(k/2)=bg/h$ and energy $2hk^2$. As a numerical
cross-check the [script](bose_pair.py) uses the original
lattice separation matrix at $u=u_c+g/L$, with no continuum
input in that matrix. It compares $L^2(E_2(L,0)-2E_1)$
to the above value. Run `OPENBLAS_NUM_THREADS=1 python3 bose_pair.py`
here with [these packages](requirements.txt), a few seconds.
[Output](bose_pair.txt) for four positive couplings through
$L=16384$. This checks conventions separately from the
thermodynamic proof.
