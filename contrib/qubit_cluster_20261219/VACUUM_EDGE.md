# Sharp pressure at the dilute particle edge

**[Proved.]** Fix $u>u_c$ in the [symmetric gas](README.md).
Write $\Pi_u(z,\tau)$ for its pressure per original site at
chemical potential $2-2u+z$ and temperature $\tau$, equal
to $P(z,u)$ of [the density bounds](DENSITY.md) at zero
temperature. With $a=u-4$, fixed $w\in\mathbb R,t\ge0$ and
$\ell\downarrow0$,
$$
 \ell^{-3}\Pi_u(\ell^2 w,\ell^2 t)
   \longrightarrow \mathcal P_a(w,t)
   =\frac1\pi\int_0^\infty t\log(1+e^{(w-a k^2)/t})\,dk .
$$
Use $(w-a k^2)_+$ at $t=0$. In particular
$$
 F(\rho,u)\sim\frac{\pi^2 a}3\rho^3,\qquad
 P(z,u)\sim\frac{2z^{3/2}}{3\pi\sqrt a},\qquad
 \rho_{\rm gs}\sim\frac{\sqrt z}{\pi\sqrt a}
$$
at positive density or positive $z$ tending to zero, as
applicable. Every ground density obeys the last asymptotic.
The strict condition $u>u_c$ matters. At equality the
[density has a logarithmic enhancement](DENSITY.md).

The same pressure and density limits hold for the **physical
nearest-neighbour qubit** under the subtraction and scales
specified below. This is a quadratic edge, with no inference
of a Virasoro charge.

## Local positive terms at strict detuning

Work in the staggered gauge. Split the form above $NE_1$ as
$$
  (\kappa/2)\mathcal D+(\mathcal M+(\kappa/2)\mathcal D),
       \qquad \kappa=u-u_c,\quad h=u_c-4.
$$
The first term uses the ordinary nearest-neighbour Laplacian,
compressed to the blockade. Equivalently sum the positive
bond terms with matrix $|10-01\rangle\langle10-01|$
and then compress. This includes diagonal costs even when
the destination is blocked.

For the second term use tagged insertion intervals as in
[the threshold proof](THRESHOLD.md). In the variables of
[the contact proof](CONTACT.md) each interval contributes
$$
  (h+\kappa/2)\sum_{j=1}^m|q_j|^2+
   \sum_{j=1}^{m-1}|q_{j+1}-q_j|^2
      -\tfrac13\big(|q_1+q_2|^2+|q_{m-1}+q_m|^2\big).
$$
Omit missing ends and use zero extension to define end
gradients. For $m=2$ both subtractions vanish. Take $R\ge2$
so that for $v=e_1+e_2$ and the Neumann path Laplacian
$D_R^N$,
$$
         v^t((h+\kappa/2)I+D_R^N)^{-1}v < 3 .
$$
Such a finite $R$ always exists. At mass $h$ the half-line
test is exactly 3 by (6), and increasing the mass strictly
decreases it. Finite path tests converge by approximating
the reciprocal uniformly by polynomials on the common
positive spectral interval. Every fixed-degree moment
eventually agrees.

For $m<2R$ retain the whole positive form by (4). On
longer intervals put the first $R$ gradients, their $R-1$
internal differences and the first subtraction together.
This is positive by the inverse test. Do the same at the
other end. All remaining squares are positive separately.
On the whole line with no ends there are just squares.

These pieces have bounded physical support **after summing
over backgrounds**. For a short interval specify both
flanking particles and an empty background between them.
For a left end specify the flanking particle and enough
empty background to test $m\ge2R$, with a reflected rule
at the right. In a remaining square the distances to
ends need only be tested up to $2R$ plus a fixed margin,
since these decide whether its gradients or its difference
belong to an end piece. In each case take the matrix of
the square or positive group on states with one added
particle in the tested region, fixing the tested background
after its removal. Include the nearest neighbours of all
possible added sites to test legality. Extend the matrix
by zero outside those states. This gives local positive
matrices whose compression to allowed words sums to the
stated form. A one-particle row in a region free of other
particles can only come from ordinary first and second
difference squares. Each annihilates a constant.

## Two boxes and the thermodynamic limit

In a box of $B$ sites use for N all the positive terms
supported inside, including the reserved bonds, compressed
to its allowed words. For D use the compression of the
full excess to words with all particles in the box and
empty exterior. Each dominates $\kappa/2$ times the free
hard-core path Laplacian of its boundary type compressed
to the extra spacing constraint. For D use the full-line
bond sum, which includes the two boundary diagonal costs.

At each fixed count $p$, the eigenvalues at fixed indices
of $B^2$ times either box excess converge with multiplicity
to the sums of $p$ distinct $a\pi^2 j^2$, $j\ge0$ for N
and $j\ge1$ for D. Here are the details of applying
[the box argument at the other edge](HOLE_EDGE.md#two-finite-boxes).

* Extend the arrays by zero at adjacent particles before
  antisymmetric extension and normalization on the cube.
  The reserved kinetic energy is exactly the corresponding
  free path form on that extension. Thus the free sine or
  cosine expansion gives compactness and the antisymmetric
  continuum form domain, including the required outer trace
  in D. It also bounds scaled ordered energies below by the
  ordered sums of $c j^2$ with $c>0$ independent of $B,p$.
* The same smooth form core vanishing near coincidences
  obeys the extra spacing constraint for large $B$. On
  it the bulk symbol is $2u(1-\cos k)-2(1-\cos 2k)$, with
  quadratic coefficient $a$. The N boundary rows sum to
  zero in each moving coordinate there, have bounded range,
  and act on functions with zero normal derivative. Thus
  their scaled discrepancy is bounded on a layer of
  vanishing volume. D tests vanish near the ends. This
  proves strong convergence on the sampled core.
* Positivity against each core test, followed by the
  supremum over tests, gives the sharp continuum lower
  form bound. The sampled spans give the upper one. This
  proves the eigenvalue assertion by min-max.

Cutting into N boxes drops positive terms. The global
allowed space embeds into the tensor product of box
spaces and compression can only raise ordered energies.
For the opposite comparison restrict to D boxes with
three empty sites between them. In the original entries
no interactions remain between boxes and hops into the
padding disappear under compression. Hence the bulk
pressure lies between the D total pressure divided by
$B+3$ and the N total pressure divided by $B$. A single
end or gauge seam costs bounded energy in the bulk
limit. Existence at fixed parameters also follows by
concatenating open boxes with the three empty sites,
using superadditivity in padded length and a linear
upper bound.

Set $B=\lfloor S/\ell\rfloor$. In each comparison at
fixed $S$ take $\ell\to0$ first. The free level bound
dominates the thermal sums by
$\prod_{j\ge0}(1+\exp((w-cj^2/S^2)/t))$ for $t>0$.
At zero only finitely many levels can compete at
bounded $w$. After division by $\ell^3$ both limits are
Riemann sums for the displayed integral, with mesh
$\pi/S$ and the respective starting indices. Let $S$
grow. Convex secants give the density, including every
minimizer at zero temperature. The dual at $\rho\downarrow0$
uses $z=O(\rho^2)$ by the positive pressure coefficient
and convexity, giving the stated canonical limit.
## Physical pressure and observables

For [(23)](REDUCTION.md) put $\mu=2-2u+z$ and use
[the source subtraction](SOURCE.md) at that chemical
potential, replacing ground energy by the unrestricted
bulk free energy at temperature $\epsilon^2\tau/2$.
Call the resulting pressure $P_{\rm spin}(z,u,\tau)$.
Then for $0<|\epsilon|=o(\ell)$,
$$
     \ell^{-3}P_{\rm spin}(\ell^2 w,u,\ell^2 t)
                \longrightarrow\mathcal P_a(w,t).
$$
The physical density divided by $\ell$ tends to
$\partial_w\mathcal P_a$ and for $t>0$ the entropy per
site divided by $\ell$ tends to $\partial_t\mathcal P_a$.
In particular $\rho_{\rm spin}\sim\sqrt z/(\pi\sqrt a)$
for $\epsilon^2\ll z\ll1$ at zero temperature.

Indeed [the thermal reduction](HOLE_SPIN.md#reduction-at-positive-temperature)
costs $O(\epsilon^4+\tau e^{-c/(\epsilon^2\tau)})$ in
scaled pressure with zero thermal error at $\tau=0$.
Equation (27) applies uniformly for $u$ in compact
subsets of $[u_c,\infty)$ and $z$ near zero. In its proof
the profile and triple bounds always use $u_c$, the
microscopic expansion uses bounded parameters and the
source inverse needs only the uniformly decaying root
and nonzero denominator, both immediate at $\mu<-6$.
With $G=\mathcal M+\kappa\mathcal D\ge\mathcal M$, the
rotated gas is thus between
$$
        (1\pm\eta)G-(z\mp C\epsilon^2/\eta)N
                       \ \pm C\epsilon^4 L/\eta
$$
up to bounded end errors. Apply min-max, taking
$\eta=|\epsilon|/\ell$. Both pressures have the same
limit, since the scaled chemical shifts are $o(1)$
and the scaled temperatures change by a factor tending
to one. This follows also by monotonicity in $w,t$
and continuity of the integral. For the density secants
remove $\epsilon^2\gamma$ first. Its unscaled slope in
$z$ is $O(\epsilon^2)=o(\ell)$. Entropy secants have
no such correction.

Codex GPT-6, 2026-12-19. Analytic proof. No independent
review. A [rational check](vacuum_windows.py) gives
[examples](vacuum_windows.txt) of sufficient finite
path sizes, including $u=4.44744$. Run `python3 vacuum_windows.py`
with the standard library here in under a second.
