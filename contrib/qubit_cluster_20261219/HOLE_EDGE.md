# The exact pressure and density at the packed edge

**[Proved.]** Keep $u\ge139/200$ fixed in the
[symmetric effective qubit model](HOLES.md). Write
$\mu=4u-14/3-2z$. Let $P(z,\tau)$ denote the bulk
pressure per original site at temperature $\tau$ **minus**
the fully packed pressure $(2+\mu)/2$. Use the ground
energy at $\tau=0$. For fixed $b\in\mathbb R$, $t\ge0$
and $\lambda\downarrow0$,
$$
 \frac{P(\lambda^2 b,\lambda^2 t)}{\lambda^3}
 \longrightarrow \frac12\mathcal P_u(b,t),\qquad
 \mathcal P_a(b,t)=\frac1\pi\int_0^\infty
         t\log(1+e^{(b-a k^2)/t})\,dk .                          \tag{37}
$$
Use $(b-a k^2)_+$ at zero temperature. Thus at zero
temperature, for **every** minimizing density,
$$
    P(z,0)\sim \frac{z^{3/2}}{3\pi\sqrt u},\qquad
    \frac12-\rho\sim\frac{\sqrt z}{4\pi\sqrt u}
                    \qquad (z\downarrow0).                      \tag{38}
$$
The factor $1/2$ in (37) counts sites of the squeezed
chain. A separate factor $1/2$ converts the missing
mass to missing particles. At positive scaled temperature
the density deficit divided by $\lambda$ tends to
$\partial_b\mathcal P_u/4$ and entropy per site divided
by $\lambda$ tends to $\partial_t\mathcal P_u/2$.
This describes a quadratic band edge. It is not a
Virasoro central charge measurement.

## Two finite boxes

Use the operators $D,V,G$ from (33). On $m$ squeezed
sites take the following restrictions.

1. For a lower energy bound take the sum $G_m^N$ of all
   translates of the positive eight-site operator (34)
   fitting the interval, with the extra $(u-u_0)$
   times the bond average of $D$ included. It dominates
   $c_1D$ with path endpoints, since every bond occurs
   at least once for $m\ge8$. In the interior this sum
   is exactly $G(u)$, since the correction telescopes.
2. For an upper energy bound take $G_m^D$ by setting
   all exterior holes absent in the full line form. It
   dominates $c_2$ times the hard-core Laplacian with
   Dirichlet endpoints by (35). In particular it includes
   the two diagonal boundary kinetic costs.

Fix a hole count $h$. After multiplication by $m^2$ the
ordered eigenvalues at each fixed index in either box
converge with multiplicity to the sums of $h$ distinct
one-body energies
$$
 u\pi^2 j^2,\qquad
 j=0,1,\ldots\ \text{for N},\qquad j=1,2,\ldots\ \text{for D}.
                                                                    \tag{39}
$$

Here are details of the form limit. Represent the hard-core
vectors by normalized antisymmetric arrays on $h$ coordinates,
zero on coincidences. Identify them isometrically with
step functions on the unit cube, multiplying entries by
$m^{h/2}$. For the path Laplacians these are Slater
determinants of discrete cosine or sine vectors. At fixed
indices they converge to the corresponding continuum
determinants and the scaled energies converge to the
sums of $\pi^2 j^2$. All scaled energies dominate a
constant times the sum of $j^2$, by the elementary sine
bound. These facts follow by diagonalizing the one-site
path, with half-grid cosine points for N and sine points
$i/(m+1)$ for D. Antisymmetry is compatible with nearest
hops because passing another particle is impossible.

Consequently a sequence with bounded norm and bounded
scaled box energy has a strongly convergent subsequence.
Indeed truncate in that free basis and use the uniform
tail bound. Its limit belongs to the corresponding
continuum form domain by the squared-index bound. In
particular the limit has zero trace on coincidences.

Take smooth antisymmetric test functions vanishing near
all coincidences, with zero normal derivative at the
outer faces for N, or vanishing near those faces for D.
These are a form core. Start with finite sums of continuum
determinants. Cutting out strips of width $\eta$ at
coincidences costs $O(\eta)$ in squared gradient norm
of the difference since those functions vanish linearly
there. The same applies to Dirichlet boundary strips.
For N one may use smooth even reflections at outer faces
and cut out reflected coincidences too, preserving the
normal derivative condition. The additional cuts are at
corners where the same linear bound holds.

On their sampled arrays the scaled box operator converges
strongly to $-u\sum_i\partial_i^2$. In fact two holes
cannot enter a common window on the support or within
its fixed lattice neighbourhood. Away from the outer
faces only the one-hole Laplacian remains. At a Neumann
end the one-hole rows still sum to zero and have bounded
range. The test function varies there by $O(m^{-2})$
per move since its normal derivative vanishes. The
scaled discrepancy is bounded on a layer of vanishing
volume. In D there are no boundary contributions on
these tests. For arrays $f_m$ converging as above and
test samples $v_m$, positivity gives the lower bound
$$
 m^2\langle f_m,G_m f_m\rangle\ge
     m^2\left(2\operatorname{Re}\langle f_m,G_m v_m\rangle
                             -\langle v_m,G_m v_m\rangle\right).
$$
Take the supremum over the form core after passage to
the limit. This gives the **full** continuum gradient
coefficient $u$, independent of $c_1,c_2$. Test spans
give the upper bound. Applying the argument to each
linear combination of a fixed finite family of low
eigenvectors proves (39) by min-max.
## Thermal and ground pressures

Let $\Pi(y,\tau)$ be the hole pressure per squeezed site
for $G-yh$. Tile a long squeezed chain by $m$-boxes.
Dropping positive terms across cuts bounds the pressure
above by that of $G_m^N$ divided by $m$ (using the
total pressure in a box). Conversely restrict to boxes
separated by two empty sites. Compression gives the
$G_m^D$ sum, since the original $G$ has range three.
This gives a lower bound with denominator $m+2$.
End errors are bounded independently of the long chain
length at fixed couplings.

Take $m=\lfloor R/\lambda\rfloor$, $y=\lambda^2 b$,
$\tau=\lambda^2 t$. Divide by $\lambda^3$ and take the
weak limit. By (39) the two bounds become
$$
        \frac1R\sum_j t\log\big(1+
               e^{(b-u\pi^2 j^2/R^2)/t}\big)
$$
with the two index sets there. To justify trace convergence
for fixed $R,t>0$ use min-max domination in each hole
count by the free comparison. The resulting majorant
sums to at most
$\prod_{j\ge0}(1+e^{(b-c j^2/R^2)/t})<\infty$. At
$t=0$ the same bound on energies leaves only finitely
many competing free levels. As $R\to\infty$ both sums
tend to $\mathcal P_u(b,t)$, proving the squeezed
pressure limit for all $t\ge0$.

## Undoing the variable length

In original units the exact pressure satisfies
$$
                2P(z,\tau)=\Pi(z+P(z,\tau),\tau).               \tag{40}
$$
At zero temperature this is just (36) maximized over hole
density. At positive temperature sum the open partition
functions relative to full packing over lengths $L$ with
weight $e^{-xL/\tau}$. This converges for $x>P$ and
diverges for $x<P$ by the bulk limit. Reindex every sector
using $L=2M-h-1$, $0\le h\le M$. By (33) its relative
energy is $G-zh$ up to a bounded end correction. Thus
convergence is unchanged if the series is replaced by
the squeezed partition functions at $y=z+x$ with weights
$e^{-2Mx/\tau}$. Omitted short chains do not affect
convergence. Since $\Pi$ is nondecreasing and 1-Lipschitz
in $y$, the unique crossover is (40).

Now $0\le P\le\Pi(z,\tau)=O(\lambda^3)$. Thus
$(z+P)/\lambda^2=b+o(1)$ and monotonicity with the
continuous squeezed limit gives (37). Differentiation
of the limiting pressure is justified by convex secants
in either parameter. The derivative in $z$ is $1-2\rho$.
At zero temperature $\mathcal P_u(b,0)=
2(b_+)^{3/2}/(3\pi\sqrt u)$, giving (38). In canonical
variables the same result reads
$$
 e(\rho,u)+2\rho-\gamma(1-2\rho)
     \sim \frac{u\pi^2}{3}\frac{(1-2\rho)^3}{(1-\rho)^2}.
$$
Indeed the convex dual gives $g(p)\sim u\pi^2p^3/3$.
The maximizer in the dual lies at $y=O(p^2)$ by the
positive pressure asymptotic and convexity, so the scaled
convergence suffices. This uses only the
[verified hole inequality](HOLES.md#reproduction) and
analytic estimates. Codex GPT-6, 2026-12-19.
No independent review.
For a finite check run `OPENBLAS_NUM_THREADS=1 python3 hole_boxes.py`
with NumPy and SciPy here in a few seconds. The
[two-hole calculation](hole_boxes.py) uses the corrected
window sum for N and direct physical hole entries for D,
with $u=1$. [Values](hole_boxes.txt) at lengths 16, 32
and 64 are illustrations of (39).
