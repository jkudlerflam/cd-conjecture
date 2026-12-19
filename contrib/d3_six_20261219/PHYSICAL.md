# Physical scaling of the six-mode qutrit

**[Proved.]** Take [(1)](README.md) with the [certified
tuning](CERTIFICATE.md) at any fixed allowed $p,\mu$.
All statements below include every physical sector.
The microscopic chain has three states and the cell
has length five. Write $X$ for the free chain (2),
$\Delta=t^4$ and $v_j$ for its six signed slopes.

1. At sufficiently small **fixed** $t>0$ the
   [wall conclusions (19)–(20)](../d3_flat_wall_20261219/ORDER.md)
   hold with period five, including positive cost of
   incompatible rings and exponentially accurate momentum
   copies near the ground. In compatible invariant ground
   limits the physical wall correlations have Bragg masses
   $1/25+O(t^2)$ at $2\pi j/5$.
2. On compatible rings $L=5J$ use a translation-invariant
   physical state with energy at most $J\Delta\varepsilon$
   above the unrestricted minimum. In natural units
   $$
     S(5\ell)=(1/2+o(1))\log\ell,\qquad
     1\ll\ell,\quad\ell(\sqrt\varepsilon+t+J^{-1})\to0 .          \tag{5}
   $$
   For Gibbs states replace $\sqrt\varepsilon$ by
   $u=T/\Delta$. Compatible thermodynamic limits may
   be taken first.
3. With $f$ the unrestricted thermodynamic free energy
   per five sites and $t\ll u\ll1$,
   $$
       f(0)-f(T)=\left(\frac\pi{24}\sum_{j=1}^6 |v_j|^{-1}
                      +o(1)\right)\frac{T^2}{\Delta}.             \tag{6}
   $$
   Either one-sided entropy density is twice the same
   coefficient times $T/\Delta$ up to a relative $o(1)$.
4. For $J\to\infty$ with $Jt\to0$ the bounded low levels
   and exponential traces at every fixed positive inverse
   temperature of
   $$
      (J/\Delta)(H-J f(0))
         \quad\text{and five copies of}\quad J(X-J e_X)
   $$
   agree up to $o(1)$, with $e_X$ the spin ground density.
   This compares actual finite meshes and their occupations.

Only the first statement holds here at fixed hopping.
An interacting conformal limit on arbitrarily long
distances at a fixed bond remains open.

## The diagonal spin changes in the order proof

Use the [short-gap code and long-gap payments](../d3_flat_wall_20261219/ORDER.md#coding-short-gaps).
The [new static margins](static.txt) are strict and the
same positive bulk surplus applies. The exchange $V$
always changes the wall record. The new order-one-in-$t$
term $W_1$ preserves this record. Subtract its unperturbed
mean per cell times $L/5$. Group all contributions on
gaps of length four, including their initial wall and
the corresponding scalar shares. On such a gap the sum
has zero compression to the good prefix by the scalar
first-order calculation. All remaining bond and site
terms have an uncovered site near their support on
both sides of each entry, since they are outside those
gaps. The grouping uses only finite pattern tests.

Thus every remaining entry at degree one has a local
cost at one or both endpoints, enough for the
weighted two-term inequality, giving arbitrarily small
payment fraction plus $C t^2$ per site. Higher terms
cost $O(t^2)$ directly. This verifies the same
[pattern and momentum hypotheses](../d3_flat_wall_20261219/ORDER.md#applying-the-pattern-and-momentum-criteria),
proving assertion 1. The code leaves wall measurements
unchanged.

## Keeping the fifth coefficient

Use [the five local rotation steps](../d3_flat_wall_20261219/LOCAL.md#a-bounded-rotation-at-each-degree)
with the new perturbations. The original gap inverse
on each fixed interval and the formal gate order do
not depend on the perturbation. Degrees one through
three are scalar after summing on a perfect layout.
At degree four the perfect answer modulo a scalar is
(2), by the [cluster calculation](REDUCTION.md) and the
same near-identity coordinate argument. We **retain**
the entire degree-five perfect coefficient $V_5$ as a
bounded finite-range cell interaction, taking out an
arbitrary fixed scalar convention. No odd-degree
vanishing is used.

Each physical term preserves the product of $Z+P$
over all sites. The four-spin doublet has one vector of
each parity since $x_2$ changes it. Use a parity-preserving
coding gate by taking a fixed even prefix and the last
spin for the doublet, extending in each parity block.
Each local inverse, good-pattern test and resulting gate
can then preserve parity on its support. Thus $V_5$ is
a sum of **even** spin densities. This fact allows the
[even perturbation theorem](../majorana_even_20261219/README.md)
even if the fifth coefficient has interactions.

Write $K=X+t V_5$ and let $a(t)$ collect the scalar
shares per cell through degree five. With $m_*$ the
uncovered count the rotated Hamiltonian satisfies
$$
 \begin{aligned}
 \widetilde H&\ge (L/5)a(t)+\Delta K^{\rm cut}+c m_*-Ct^6L,\\
 \|P_0(\widetilde H-J a(t)-\Delta K)P_0\|&\le Ct^6 L \quad(L=5J).
 \end{aligned}                                                   \tag{7}
$$
Here $K^{\rm cut}$ keeps whole interactions inside
consecutive good cells and $P_0$ retains every perfect
origin. Indeed the [Pauli-word grouping](../d3_flat_wall_20261219/LOCAL.md#identification-on-perfect-cells)
transfers the perfect coefficients to each good stretch
up to bounded end terms. All lower-degree remainders
from the rotations require a defect at both endpoints
of a matrix entry and are absorbed into the positive
payments. The Taylor remainder is bounded in local norm
by $Ct^6$. This proves (7) uniformly in ring size.

## Thermal and spectral comparisons

On a record with $m_*>0$ concatenate the good cells in
order and insert $m_*/5$ free spins at a cut. This
adds dimensions to the comparison and restoring $K$
costs at most $C m_*$ in spin norm by bounded range.
Half the payment covers the physical cost. There are
at most $\binom{L}{m_*}3^{m_*}$ such records since
their uncovered letters fix the remaining tilings.
The same [two trace inequalities](../d3_flat_wall_20261219/MATCHING.md#free-energy-and-levels)
therefore hold with $X$ replaced by $K$. In particular
$$
    f(T)=a(t)+\Delta f_K(T/\Delta)+O(t^6+T e^{-c'/T}).
$$
The [even thermal limit](../majorana_even_20261219/LIMITS.md#thermal-limit)
applies. Indeed the symbol in (3) is $\sin k$ times
a Hermitian matrix with distinct eigenvalues near both
endpoint zeros since $H'\pm C$ are nonzero. Its crossing frames are smooth
and all six slopes nonzero. This gives (6), with the
derivative statement by secants.

At $Jt\to0$ the rescaled extensive remainder is
$O(J^2 t^2)=o(1)$. The lower comparison with defects
lies above a fixed physical gap after joining, with
its trace cost negligible at $T=\Delta/(zJ)$ for
fixed $z>0$. Interlacing on the perfect compression
gives the other inequality. The [even spectral
comparison](../majorana_even_20261219/LIMITS.md#finite-size-spectra)
now gives assertion 4, including the centering by $f(0)$.

## Physical entropy

Apply the [interval sampling proof](../d3_flat_wall_20261219/MATCHING.md#physical-interval-entropy)
with the circuit of (7). The coding commutes with
translations, and permuting the bounded-depth small
gates under a translation costs $O(\ell t^2)$ on a
sample by overlapping swaps. Translation averaging
therefore changes the rotated entropy by $o(1)$
under (5). The whole circuit itself costs $O(1)$
across the two ends. Measure the coded records, join
and fill as above, and average in cell translation
and parity to obtain a spin state $\sigma$. By (7)
and the perfect upper trial,
$$
 \mathbb E\,m_*/J\le C\Delta(\varepsilon+t^2),\qquad
  (\langle K\rangle_\sigma-\min K)/J\le C(\varepsilon+t^2).
$$
Averaging preserves the spin energy since $K$ is even.
The local record copies cost bounded entropy at the
ends. The failure probability on the enlarged sample
is $O(\ell\Delta(\varepsilon+t^2))$. Its entropy cost
including the sample dimension vanishes. The successful
sample has five possible origins. Trimming to $\ell-1$
whole cells and accounting for starts lost to the joins
gives $S_\sigma(\ell-1)+O(1)+o(1)$ by the same argument.
Use [the even spin entropy bound](../majorana_even_20261219/LIMITS.md#spin-entropy)
with $d_*=6$. This proves (5).

For Gibbs states, (7)'s finite-ring traces and the
[even Gibbs estimate](../majorana_even_20261219/LIMITS.md#thermal-limit)
bound the free drop at $2T$ per cell by
$C\Delta(u^2+t^2+J^{-2})$ including the exponentially
small defect term. The Gibbs variational principle
then bounds $\varepsilon$ by the same expression without
$\Delta$, giving the stated replacement. Taking compatible
thermodynamic limits first follows by approximation on
each finite sample.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
