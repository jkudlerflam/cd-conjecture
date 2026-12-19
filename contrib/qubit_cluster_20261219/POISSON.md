# Local particle counts and coexistence near the qubit resonance

**[Proved.]** Use the [critical thermal window](CRITICAL_HEAT.md)
of the effective gas, taking the thermodynamic limit first.
Consider translation-invariant states diagonal in total count.
It suffices throughout to be within $o(\lambda^3/B)$ per site
of the grand optimum. Include also canonical states of density
$\rho/\lambda\to p$ whose energy per site is within
$o(\lambda^3/B)$ of the ground value.

In coordinates scaled by $\lambda$ the occupation measurement
converges locally to a **homogeneous Poisson process of
possibly random intensity $X$**. Conditional on $X$, disjoint
interval counts are independent. The whole reduced state on
an interval of scaled length $R$ converges in trace norm
in the chamber embedding to
$$
      \mathbb E\sum_{j\ge0}
       e^{-RX}\frac{(RX)^j}{j!}
                    |v_{j,R}\rangle\langle v_{j,R}|,\qquad
            v_{j,R}=\sqrt{j!/R^j}.                              \tag{R}
$$
Its entropy converges to the Shannon entropy of this
mixed count law. There are only two possible cases.

* Away from coexistence $X$ equals the limiting scaled
  mean density. In particular at $\beta=0$, $w>0$ it
  is $\sqrt{w/(3 C_3)}$.
* At $\beta<0$ put $p_0=-b\beta/C_3$. For canonical
  $0\le p\le p_0$ the intensity is $p_0$ with probability
  $p/p_0$ and zero otherwise. In the grand problem this
  alternative is possible only at
  $w=-b^2\beta^2/C_3$. There the statement holds along
  subsequences with converging scaled density $p$.

The state is in the staggered gauge. This describes
coexistence in a joint scaling limit. It does not select
an interface or prove a first-order transition at any
fixed microscopic coupling.

## Why only mixtures of constant intensities occur

Write $m,d,\rho$ as in (Q). The same estimates apply
to the canonical states by (L) and the upper bound on
their energy. Extract convergent states on all nested
integer-length intervals using local compactness. By
[the zero-gradient argument](CRITICAL_HEAT.md#local-states-and-entropy)
each limiting count has just the constant wavefunction.
Conditional on count $j$ the measured positions are
therefore the ordered values of $j$ independent uniform
samples. These limits are consistent under restriction,
since endpoints have probability zero and trace norm
convergence gives convergence of all the cell probabilities
in total variation after uniform interpolation.

In an interval of length $R'$ write $N'$ for its limiting
count. The laws of $N'/R'$ are tight by the mean bound.
Take a subsequence converging in law to $X$ as $R'\to\infty$.
For fixed disjoint intervals of lengths $r_i$ inside it,
the joint count generating function at $0\le z_i\le1$ is
$$
        \mathbb E\Big(1-\sum_i r_i(1-z_i)/R'\Big)^{N'}
        \longrightarrow \mathbb E e^{-X\sum_i r_i(1-z_i)} .
$$
This proves (R) on the fixed intervals. Their count
expectations converge by local compactness, so
$\mathbb E X=\lim\rho/\lambda$ when that limit exists.
## A lower bound sensitive to fluctuations

It is essential to use more than the convexified energy
at the mean density. We claim on the same subsequence
$$
       \liminf\frac{B}{\lambda^3}
                 (m+\beta\lambda d/B)\ \ge\ \mathbb E Q_\beta(X).
                                                                    \tag{S}
$$
For fixed $k\ge3$ take the intensity measure $\nu_k^\lambda$
of spans from an occupied site to the $(k+1)$st next
particle. Sum unit masses at the scaled distances $r=\lambda s$
and take expectation divided by $\lambda L$. Omit sectors
with fewer than $k+2$ particles. Their entire contributions
to this intensity and to the scaled energies vanish in the
thermodynamic limit at fixed $\lambda$.

For compactly supported continuous functions of $r$ the
limit of this measure is
$$
      \nu_k(dr)=\mathbb E\left[
              X\, e^{-Xr}\frac{(Xr)^k}{k!} X\,dr\right].
$$
Indeed by translation one can count left endpoints in
a unit scaled interval and look out only to a fixed
distance beyond it. The observable is bounded by a
constant times that local count, which is uniformly
integrable. The limiting point process has no ties or
fixed endpoints. Conditional on intensity $X$, put
particles in two infinitesimal endpoint cells and exactly
$k$ in the intervening interval. This gives the stated
density by independent Poisson counts. The total mass
of the limit is $\mathbb E X$, the limit of the masses,
so no spans escape.

For span $s$ let $H_k(s)$ be the bottom of the conditional
form $M+\beta\lambda D/B$ in the [flank estimate](CAPACITY.md).
That proof of (K) gives
$$
 \frac{B}{\lambda^2}H_k(s)\ge -C_k,\qquad
 \liminf_{\lambda s\to r}\frac{B}{\lambda^2}H_k(s)\ge
         C_3\,\frac{k(k-1)(k-2)}{r^2}+2b\beta\frac{k^2}{r}
                  \quad (0<r<\infty).
$$
Sum the entire moving forms over cyclic blocks as there.
Divide by $k$ since each moving tag is counted $k$ times.
Integrate the last lower limit against $\nu_k$ to get
$$
 \liminf \frac B{\lambda^3}(m+\beta\lambda d/B)
      \ge \mathbb E\left[C_3\frac{k-2}{k} X^3+2b\beta X^2\right].
$$
For clarity, add $C_k$ before restricting to compact
subintervals of $(0,\infty)$ with continuous cutoffs.
The displayed lower comparison is uniform up to $o(1)$
on compacts by its sequential form. Exhaust the axis
and use convergence of total masses. The two inverse
moments at fixed positive $X$ are $X^2/(k(k-1))$ and
$X/k$ under the normalized span law, by integration.
There is no mass at $X=0$ in the span measure. The
bounded left side implies a finite third moment, since
the polynomial is bounded below and grows cubically.
Now let $k$ grow. This proves (S).

In the grand case (Q) makes the entropy term negligible.
By (P),(S), $X$ must maximize $wx-Q_\beta(x)$ almost
surely. In the canonical case (L),(S) force equality
in
$$
   \mathbb E Q_\beta(X)\ \ge\
   \mathbb E(\operatorname{co}Q_\beta)(X)
              \ \ge\ (\operatorname{co}Q_\beta)(\mathbb E X).
$$
The exposed points or endpoints of the straight segment
of the [cubic envelope](DROPLET.md#matching-the-bulk-bounds)
give exactly the alternatives above. The conclusion
therefore holds along all sequences with the stated mean,
since all extracted limits agree.

## Separate contact and kinetic expectations

On these same optimizing sequences,
$$
               d/\lambda^2\to 2b\,\mathbb E X^2,\qquad
               Bm/\lambda^3\to C_3\,\mathbb E X^3 .
$$
Indeed (S) applies also to the energy of the **same**
states at either shifted parameter $\beta\pm q$, $q>0$,
since its proof only uses local convergence and the
bounds in (Q). The inequality is an equality in the
limit at $\beta$, and $Q_\beta$ is affine in $\beta$
at each intensity. Subtract to get both bounds on the
coefficient of $\beta$, then use equality of the sum.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
