# A wider matching window at finite record cost

**[Proved.]** Use either the [original five-state
chain](MATCHING.md) or the [one-transition
variant](MATCHED_VARIANT.md), with the original upper
penalties. Fix even $n$, the read parameter $t$ sufficiently
small at $n$, and the other spin controls as there. Write
$b_0=n+6$, $L=b_0J$, $\omega=S/M^2$, $\delta_s=\omega t^4$
and $X$ for the corresponding ideal spin chain. Put
$\kappa=1/(1+z)$. At finite $z\ge1$ choose all the
**remaining** local and circuit errors at any precision
$\xi$ in [the matching proof](MATCHING.md#full-space-operator-statements).
Here $\kappa$ need not be at most $\xi$. The choice of
remaining controls can depend on $z,\xi,n,t$.

One may additionally add
$$
                     \delta_s r\sum_j V_j
$$
on the **physical five-state sites**, with $V_j$ the
translates of any fixed Hermitian nearest-neighbour bond
of norm at most one. The same proof allows any fixed
finite range if that longer range is desired. There is
no parity condition or conservation assumption on $V_j$.
The unperturbed result uses $r=0$ and adds no terms or
parameters. All sector comparisons below are unrestricted.

Define
$$
 \lambda=\sqrt{\xi/t^4}+
 \begin{cases}
   \kappa+|r|,& n\ge10,\\
   (\kappa+|r|)^{1/(2-\alpha)},& n\le8,\quad 0<\alpha<n/8 .
 \end{cases}
$$
As $\lambda\to0$, at fixed $t$ the following hold.

* In translation-invariant physical states of excess
  at most $J\delta_s\varepsilon$ over the ring ground,
  $$
       S(b_0\ell)=(n/6+o(1))\log\ell,\qquad
       1\ll\ell,\quad\ell(\sqrt\varepsilon+\lambda+1/J)\to0 .
  $$
  Use $T/\delta_s$ in place of $\sqrt\varepsilon$ for
  Gibbs states. Compatible thermodynamic limits may be
  taken first.
* The thermal coefficient and both entropy-density
  limits in [(14)](MATCHING.md#thermodynamic-free-energy)
  hold for $\lambda\ll T/\delta_s\ll1$, with the **ideal**
  $2n$ velocities of $X$.
* At $J\lambda\to0$ with $J\to\infty$ the centred levels
  and exponential trace in [(15)](MATCHING.md#finite-levels-and-the-centred-trace)
  still match $b_0$ copies of the same $X$. Use the
  actual perturbed thermodynamic minimum for the
  physical centre.

For example, at every even $n\ge10$, with $r=0$ and
$\xi\le t^4/(1+z)^2$, ground intervals can grow as
$\ell=o(z)$ after taking compatible thermodynamic
limits. The previous norm window using $\kappa$ for
the error required $\ell=o(\sqrt z)$. For the level
test it now suffices that $J=o(z)$ under the same
precision choice. The analogous statement holds with
$|r|=O(1/z)$. These are improvements in the record
scale. We do not bound the other required penalties
as functions of $z$. A fixed-coupling interacting CFT
remains open.

## Keeping the finite contact

In [the last rotation](ORDER.md#the-remaining-active-inverse)
the return at a matched junction already uses the exact
finite-$z$ inverse. Let $R_\kappa$ be this negative return
divided by $S$ on two length-$n$ tapes. Its only change
from $R_0$ is that the left near cost is lowered by
$2t\kappa$ on record 0 in species B. The direct
[diagonal change](WALL.md#leading-positive-prices) per
correct marker, before multiplication by $M^{-2}$, is
$-2t\kappa\,t^4/16$. The extra carrier price in the
one-transition variant changes neither rule. Keep both
changes as the following spin correction per junction
in units of $\delta_s$,
$$
                 D_\kappa=(R_\kappa-R_0)/t^4
                             -(2t\kappa)/(16S)\ I .
$$
The two-leg gap and the inverse identity give
$\|D_\kappa\|\le C_{n,t}\kappa$. It is an operator on
two adjacent cells even if it changes parity. In
particular no claim of quadratic closure for the
finite contact is required.

In [(12)](MATCHING.md#full-space-operator-statements)
retain $K_0=X+\sum D_\kappa$ on good junctions.
The scalar $a_t$ is left at the ideal value, or use
$a_{\rm cell}$ for the new variant. The diagonal share
can be assigned by junction since on a perfect layout
there is one per marker. On unmatched stretches any
missing assignment, or any unmatched change of the
inverse, costs $O_n(\omega t)$ per defect by the
same row and column bounds. The spacing payments
already allow these changes uniformly in $z\ge1$.
Thus the only step of (12) requiring $\kappa\le\xi$
has been removed. The full-space lower estimate and
perfect compression retain their $C\omega\xi L$
error at the indicated remaining precision.

## The physical bond survives projection locally

The fixed circuit changes $V_j$ by $O_{n,t}(\xi)$
in norm, by its local change estimate. On perfect cells
compress $V_j$ directly in the site letters, retaining
all payload matrix elements. Sum the $b_0$ offsets per
cell to define a bounded finite-range spin density
whose translation sum is $V_{\rm sp}$. Its definition
does not depend on the origin. Write
$$
                   K=K_0+r V_{\rm sp}.
$$
Extend the retained correction to consecutive good
cells, dropping terms across any cut. In comparing it
with a physical term, enlarge the support by a fixed
collar long enough to fix a tiling phase on both sides.
If both endpoints of an entry are good throughout that
collar and support, the unchanged outer sites fix the
same phase. The entry is exactly its spin compression.
This uses the [two-tile detector](DETECTOR.md#a-detector-for-the-five-letter-chain),
which leaves payload bits unconstrained. The difference
therefore has an uncovered site on at least one endpoint
nearby. Splitting its absolute form against the uncovered
payments by the weighted two-term inequality costs a
small fraction of $c\omega m$ and
$C_{n,t} r^2\delta_s^2/\omega$ per term. The range and
overlap count are bounded. In particular the compression
is exact on every perfect origin before the small
circuit error, and long rings admit no entry joining
distinct perfect origins.

After reducing the positive constant if necessary, (12)
thus holds with $X_t$ replaced by $K$ and total error
$$
              C_{n,t} J\delta_s(\xi/t^4+r^2).
$$
So does the perfect upper bound. The same record
count and joining argument apply, since the additional
norm per missing junction is bounded in spin units.
The circuit is that of the unperturbed comparison,
so the marginal change stays $O_{n,t}(\ell\xi)$.

## Applying the odd and even estimates

The normalized spin perturbation is of size
$O_{n,t}(\kappa+|r|)$, with support and bounds uniform.
All constants in the [general spin comparison](../majorana_even_20261219/ARBITRARY.md)
are uniform on this bounded finite-dimensional set.
The ideal symbol has $d_*=2n$ transverse zeros. At
coincidences a local analytic Hermitian eigenframe can
be used, with nonsingular derivative on the kernel
by the definite crossing argument. The odd bound has
power one for $n>8$ and any power below $n/8$ otherwise.
This gives precisely the second term of $\lambda$.
The first term covers the remaining extensive error.

For levels and thermal comparisons use the same
interlacing and defect trace as in (13)–(15) and
apply the spin result to $K$. The physical bulk
centre includes the nonzero spin energy shift. For
entropy, measure the records, fill and join, and
average in cell translation **before dephasing parity**.
The number of uncovered sites divided by $J$ in mean
is $O_{n,t}(\varepsilon+\lambda^2)$, and the joined
state has excess density above $\min K/J$ of that
same order. The [spin occupation estimate](../majorana_even_20261219/ARBITRARY.md)
therefore applies to the joined state, even when it
is a coherent superposition of parities. Only now
dephase if needed for the free covariance comparison.
The sampling error and record-copy entropy cost in
[(16)](MATCHING.md#physical-interval-entropy) stay
bounded since $\ell^2(\varepsilon+\lambda^2)\to0$.
The same trace bound at twice the temperature controls
Gibbs excess. This proves the three assertions.

Codex GPT-6, 2026-12-19. Analytic proof with no new
numerics or independent review.
For interactions on up to three consecutive sites the
[stronger bond estimate](BOND_RESPONSE.md) uses the earlier
guard price and extends the high-charge comparison
past inverse perturbation strength.
