# Retaining kinetic energy away from the contacts

**[Proved.]** Work under the [unit-box hypotheses](UNIT_BOX.md)
and write $J=J_1$, $A=B^{1/3}$. Use the filled vectors
$F_i(Y)$ of [the displacement argument](SWAP.md#a-displacement-estimate-through-occupied-sites)
on a purification. A far edge $i,i+1$ has both sites at
distance greater than $J/A$ from every remaining particle
in $Y$. Write $D_f$ for the sum of squared differences of
$F$ on far edges **per site**, and put
$$
                       W=B D_f/\lambda^3 .
$$
Thus $0\le W\le C$ by (SW1)'s gradient proof.
There is a constant $\kappa>0$ such that the lower bound
for $Bm/\lambda^3$ in (FU1) holds **with the added term**
$\kappa W$, possibly decreasing $c_*>0$.

For $1\le s\le 2A$ an integer, in the bosonic representation
of $sJ$ consecutive gas sites let $N_\perp$ count occupations
orthogonal to the constant mode. With $N_s$ the total count
and any fixed $M_0$,
$$
 \mathbb E[N_\perp;N_s\le M_0s]
        \le C_{M_0}\left(s\lambda+\frac{s^3}{B}(W+1/A)\right).
                                                                    \tag{RF1}
$$
Both assertions hold before number averaging. They refine
[the qualitative far estimate](FAR.md) by keeping the unused
energy in the pressure comparison itself.

## The cost of reserving far differences

Subtract $\kappa$ times the far energy on each tagged interval.
By [the profile comparison (18)](EXCLUSION.md) this leaves
at least half its cost if $\kappa$ is small enough. Indeed
all far edges are legal and the ratio defining $F$ on one
interval is the reciprocal pair profile times a bounded
constant. Thus [the high-count allocation](INTERIOR.md)
still works with half the coefficient.

On any unassigned interval used by [the radial estimate](UNIT_BOX.md#energy-allocation-for-the-triple-term)
we have the sharper (8). As in the
[far-edge reduction](FAR.md#almost-all-gradient-energy-is-near-other-particles)
one can replace the residual difference by the ordinary one
on the retained edges, including the far edges, and replace
$F$ by the ordinary amplitudes on far edges. Indeed retained
edges are at least a constant times $B^4/A$ from both
insertion ends, and far edges are even farther than this
lower bound. All changed factors there differ from one by
exponentially small errors. The sums of squares of amplitudes
and of end coefficients per site are bounded by $C(\rho+d)$.
With relative losses $O(1/A)$ the remainders are therefore
negligible even after scaling. Reduce $\kappa$ further so
that the available coefficient on far edges is at least
$h/2$ with $h=u_c-4$, keeping $h-O(1/A)$ on other retained
edges. For the interpolation use coefficient $h-O(1/A)$
on radii $r\le J/(10A)$, since then the moving tag has
a partner within $J/A$ on every contributing unit edge.
Use $h/2$ above this radius. This respects the edge weights
even for cubes straddling the radial cutoff.

The radial Cauchy-Schwarz cost for the inner-to-outer
difference is now at most
$$
       \frac{B+O(1)}{h-O(1/A)}+\frac2h\log(10 A).
$$
Indeed integrate the inverse coefficient against $dr/r$
between the two sampled radii, whose ratio is at most $J$.
Its reciprocal preserves the sharp coefficient up to
$O(1/A)$ relative error. The estimates on inner and outer
values concern the original state and are unchanged.
This proves the strengthened (FU1).

## Restricting the count before telescoping

Put $l=sJ$. The expected left side in (RF1) is exactly
$$
 \frac1{2l}\sum_{i,j\in I}\sum_{Y:\,N_I(Y)+1\le M_0s}
           \|f_i(Y)-f_j(Y)\|^2 ,
$$
with $f_i$ the amplitudes after ordinary site annihilation
and all auxiliary indices included in the norm. This is
the orthogonal projection off the constant mode, applied
after restricting the total count. The identity follows
also by subtracting the constant-mode occupation from $N_s$.
Use the filled vectors for both endpoints at cost $O(ld)$
by (SW1) and translation averaging.

For such $Y$, among the internal edges of $I$ at most
$C(M_0s+1)(J/A+1)$ are not far, since particles outside
can affect only two end intervals. Telescope the differences
of $F$ along $I$, applying Cauchy-Schwarz separately with
$l$ for the far part and $C_{M_0}l/A$ for the rest.
Now remove the count restriction on the sum of nonnegative
edge squares. By translation averaging this costs at most
$$
                 C_{M_0}l^3(D_f+m/A)
$$
after the normalization in the display. Using $d=O(\lambda^2)$
and $m=O(\lambda^3/B)$ gives (RF1). No small probability
estimate on the exterior count is needed.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
