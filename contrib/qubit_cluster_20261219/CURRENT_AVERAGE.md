# The squared local current coefficient in a large dilute block

**[Proved.]** Fix the averaging parameter $m\ge8$ of
[the localized current](LOCAL_CURRENT.md). Take $K>2d_m$
consecutive moving particles between fixed flanks as in
[the capacity proof](CAPACITY.md), with distance $s$.
Write $S=s-2(K+1)$, so their weak coordinates satisfy
$0\le y_1\le\cdots\le y_K\le S$. Retain the coefficients
$a_i$ for $i$ in the central set
$I=\{d_m+1,\dots,K-d_m\}$. On forbidden edges set them
to zero. All constants in the finite block estimates
may depend on $m,K$.

For any array $g$ on the ordered block,
$$
   \sum_{y,i\in I} a_i(y)^2 |g(y)|^2
        \le C_{K,m}\left(\sum_{\rm edges}|\nabla g|^2
                                               +s^{-2}\|g\|^2\right).
                                                                    \tag{BB}
$$
For strictly ordered $x$ in the open unit chamber,
the coefficients $s a_i(y)$ at $y/s\to x$ and
$c\to1$ have limits $A_i(x)$ almost everywhere.
They converge in squared mean with respect to the
uniform chamber law. In particular define
$$
     V_{K,m}=K!\int_{\Omega_K(1)}\sum_{i\in I} A_i(x)^2\,dx .
$$
Then for any $K=K(m)$ with $K/m\to\infty$,
$$
                V_{K,m}/K^3\ \longrightarrow\ 16 B_1^2 .        \tag{BC}
$$
Here $B_1$ is as in [(AB)](FIRST_CLUSTER.md). These
facts are estimates for the actual coefficients of a
quadratic form. No equilibrium sampling assumption
is imposed.

## Inverse spans on the lattice

By (BA) and Cauchy-Schwarz it is enough to prove (BB)
for the weight $(1+y_{l+m}-y_l)^{-2}$. Sort the full
cube into the chamber and extend $g$ by this sorting.
Edge norms and counting norms increase at most by a
factor depending on $K$. On the ordered chamber the
weight is bounded by the inverse squared diameter
with one added to the diameter for any four positions
among these $m+1$. Bound on the cube by the sum over
all such choices of four labels. Freeze one of the four
at position $a$ and the coordinates outside this group.
It remains to use, on the lattice cube $[0,S]^3$,
$$
   \sum_z\frac{|v(z)|^2}{(1+|z-(a,a,a)|)^2}
       \le C\left(\sum_{\rm edges}|\nabla v|^2
                                    +(S+1)^{-2}\sum_z |v(z)|^2\right).
$$
For $S\ge1$ reflect each coordinate once at each end,
then taper to zero over length $S$ outside the original
cube. The squared edge cost is bounded by the right
side by the product rule, including neighbours of
the boundary. Interpolate multilinearly. Its Dirichlet
integral is bounded by a constant times that edge cost.
On each original unit cube the integral of its squared
modulus controls the sum of the squared vertex values
by finite-dimensional norm equivalence. The continuum
weight $|x-(a,a,a)|^{-2}$ there dominates a constant
times each corresponding lattice weight. Integrating
the divergence of $x/|x|^2$ in dimension three, after
translation and Cauchy-Schwarz, bounds the weighted
integral by four times the Dirichlet integral. The
origin can be excised and the radius sent to zero
since the interpolant is bounded. At $S=0$ the norm
term suffices. This proves (BB).

## The continuum coefficient at fixed count

For a strictly ordered tuple delete $x_i$ and a partner
$x_j$ and call the remaining list $v$. Write
$$
   D_v(t)=\sum_l\frac{\mathbf1_{v_l<t<v_{l+m}}}{v_{l+m}-v_l}.
$$
Then
$$
 A_i(x)=2 B_1\sum_{j\ne i}\frac{D_v(x_j)}m
       \zeta'\!\left(\frac1m
        \int_{\min(x_i,x_j)}^{\max(x_i,x_j)}D_v(t)\,dt\right).
                                                                    \tag{BD}
$$
For central $i$ only partners within $3m+10$ indices
are needed. Indeed all weights $W$ in (BA) tend to one
at strict macroscopic separations. The two orientations
in the boundary prescription give (BD) by a one-step
difference at the partner position. There are no ties
in this comparison, and the profile limit is $c=1$.
For uniform ordered lattice sampling, the probability
that $1+y_{l+m}-y_l\le t$ is at most $C_K(t/s)^m$
for $t\ge1$, by retaining one coordinate and counting
choices of the other $m$ in its neighbourhood. Hence
(BA) gives uniform integrability even of fourth powers
of $s a_i$. Away from collisions use ordinary Riemann
convergence. This gives the claimed squared mean
convergence, including vanishing measure near ties
and walls.
## Many spacings

Under the uniform ordered law, the $K+1$ spacings
including walls have the distribution of independent
mean-one exponential variables divided by their sum.
This follows by changing variables to the sum and
normalized spacings, giving constant simplex density.
For a central $i$, uniformly over $|j-i|\le3m+10$,
the following events have probability tending to one
in the sense that the maximum indicated errors tend
to zero in probability.
$$
 \begin{aligned}
   K(x_j-x_i)&=j-i+o(m),\\
   K(v_{l+m}-v_l)&=m+o(m)
 \end{aligned}
$$
in the second line for all spans entering (BD) or
its integral. Indeed on $O(m)$ neighbouring gaps the
maximum absolute deviation of partial sums from their
lengths is $o(m)$ by the second-moment maximal inequality
for independent centred increments. One may obtain it
directly by stopping at the first deviation exceeding
$\eta m$ and bounding its probability by the variance
of the final sum divided by $\eta^2 m^2$. Deleting two
labels changes the number of original spacings in any
of the relevant spans by at most two. The common
normalizing sum divided by $K$ tends to one. The
bounds are uniform in the choice of central index,
without any simultaneous maximum over $K$ indices.

At every non-knot in the integration range exactly $m$
spans cover the point. Thus $D_v/K=1+o(1)$ uniformly
there and at the deleted partner, in probability.
The argument of $\zeta'$ is $|j-i|/m+o(1)$.
The two sides of the sum in (BD) therefore each give
one after dividing by $2B_1 K$, by a Riemann sum and
$\int_0^\infty\zeta'=1$. This proves
$A_i/K\to4 B_1$ in probability.

For squared means, the fourth moments of $A_i/K$
are bounded uniformly. The absolute value is bounded
by a fixed constant times averages over $O(m)$ partners
and $m$ covering spans of $m/(K(v_{l+m}-v_l))$.
Each span includes at least $m$ original consecutive
spacings. The endpoints used at $x_j$ are determined
by ranks alone. A sum $Y$ of $m$ specified original
spacings has beta density proportional to
$y^{m-1}(1-y)^{K-m}$ by simplex volume. Hence
$$
   \mathbb E(m/(KY))^4=(m/K)^4
                \prod_{l=0}^3\frac{K-l}{m-1-l}=O(1).
$$
Use Jensen's inequality, then $|I|/K\to1$, proving
(BC).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
Run `OPENBLAS_NUM_THREADS=1 python3 current_average.py`
with NumPy here, a few seconds. The [script](current_average.py)
checks 20 independent lattice square sums and illustrates
(BD) at the central index with $K=44m$, 80 samples per
row and seed 11981. [Output](current_average.txt). Its
transition is a twice continuously differentiable quintic,
which suffices for all the above estimates.
